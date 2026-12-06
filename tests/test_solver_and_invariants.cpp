#ifdef NDEBUG
#undef NDEBUG
#endif

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "test_macros.h"
#include "../include/experiments/common_simulation_helpers.h"
#include "../include/experiments/pbc_stress_control.h"
#include "../include/geometry/DomainDimensions.h"
#include "../include/geometry/DomainInfo.h"
#include "../include/geometry/LatticeGenerator.h"
#include "../include/interatomic/inter_atomic.h"
#include "../include/lattice_energy/EnergyFunctions.h"
#include "../include/lattice_energy/ReferenceFrame.h"
#include "../include/lattice_energy/SquareLatticeCalculator.h"
#include "../include/lattice_energy/Strain_Energy_LatticeCalculator.h"
#include "../include/lattice_energy/TriangularLatticeCalculator.h"
#include "../include/mesh/ElementTriangle2D.h"
#include "../include/mesh/MeshGenerator.h"
#include "../include/mesh/Remesher.h"
#include "../include/optimization/LatticeOptimizer.h"
#include "../include/optimization/PreconditionedLBFGS.h"
#include "../include/optimization/StiffnessSpectrum.h"
#include "../include/reductions/LagrangeReduction.h"

namespace {

struct PbcTestMesh {
    ReferenceSetup setup;
    std::vector<Point2D> points;
    std::vector<ElementTriangle2D> elements;
    std::vector<size_t> active_elements;
    std::vector<std::pair<int, int>> interior_mapping;
    std::vector<std::pair<int, int>> full_mapping;
    alglib::real_1d_array x;
    Eigen::Matrix2d F_ext = Eigen::Matrix2d::Identity();
    double a0 = 1.0;
    std::function<double(double)> pot;
    std::function<double(double)> dpot;
    std::function<double(double)> d2pot;
};

PbcTestMesh build_pbc_mesh(const std::string& lattice_type,
                           int potential_mode,
                           ReferenceFrame ref_frame,
                           int nx,
                           int ny,
                           const Eigen::Matrix2d& F_ext,
                           double noise_amp,
                           unsigned int seed) {
    PbcTestMesh m;
    m.F_ext = F_ext;

    if (potential_mode == 3) {
        energy_functions::set_parameters(-0.25, 5.0);
        m.pot = [](double) { return 0.0; };
        m.dpot = [](double) { return 0.0; };
        m.d2pot = [](double) { return 0.0; };
        m.a0 = 1.0;
    } else {
        m.pot = lennard_jones_energy_v2;
        m.dpot = lennard_jones_energy_der_v2;
        m.d2pot = lennard_jones_energy_sder_v2;
        m.a0 = find_optimal_lattice_parameter(m.pot, lattice_type, 2.5, m.dpot, m.d2pot);
    }

    set_reference_frame(ref_frame);
    const double r_cutoff = (potential_mode == 3) ? 1.86602540378444 : 2.5;
    m.setup = make_reference_setup(lattice_type, potential_mode, m.a0, r_cutoff, m.pot);

    m.points = LatticeGenerator::generate_2d_lattice(nx, ny, m.a0, lattice_type);
    const DomainInfo dom_info = compute_domain_size(m.points);
    const DomainDimensions domain_dims(dom_info.get_width(), dom_info.get_height());
    const std::array<double, 2> offsets = (lattice_type == "triangular")
        ? std::array<double, 2>{m.a0 / 2.0, (std::sqrt(3.0) / 2.0) * m.a0}
        : std::array<double, 2>{m.a0, m.a0};
    const Point2D domain_dims_point(domain_dims.size_x, domain_dims.size_y);

    auto [original_domain_map, translation_map] =
        MeshGenerator::create_domain_maps(static_cast<int>(m.points.size()), domain_dims, offsets);
    std::tie(m.interior_mapping, m.full_mapping) =
        create_dof_mapping_original(m.points, 1e-5, true);

    AdaptiveMesher mesher(domain_dims_point, offsets, original_domain_map,
                          translation_map, m.full_mapping, 1e-6 * m.a0 * m.a0, true);
    mesher.setUsePeriodicCopies(true);

    const int n_vars = static_cast<int>(m.interior_mapping.size());
    m.x.setlength(2 * n_vars);
    for (auto& pt : m.points) {
        pt.coord = F_ext * pt.coord;
    }
    if (noise_amp > 0.0) {
        std::mt19937 rng(seed);
        std::uniform_real_distribution<double> dist(-noise_amp, noise_amp);
        for (auto& pt : m.points) {
            pt.coord.x() += dist(rng) * m.a0;
            pt.coord.y() += dist(rng) * m.a0;
        }
    }
    map_points_to_solver_array(m.x, m.points, m.interior_mapping, n_vars);

    std::tie(m.elements, m.active_elements) = mesher.createMesh(m.points, m.x, F_ext, &m.setup.dndx);
    MTM_CHECK(!m.active_elements.empty());
    for (auto& el : m.elements) {
        el.set_dof_mapping(m.full_mapping);
        el.set_reference_mesh(m.points);
        el.setExternalDeformation(F_ext);
    }
    return m;
}

using ObjFn = void (*)(const alglib::real_1d_array&, double&, alglib::real_1d_array&, void*);

void check_gradient_fd(ObjFn fn, alglib::real_1d_array& x, UserData* ud, double tol_rel) {
    const int n = static_cast<int>(x.length());
    double f0 = 0.0;
    alglib::real_1d_array g, gt, xt;
    g.setlength(n);
    gt.setlength(n);
    xt.setlength(n);
    for (int i = 0; i < n; ++i) xt[i] = x[i];

    fn(x, f0, g, ud);
    const double h = 1e-6;
    for (int i = 0; i < n; ++i) {
        const double orig = xt[i];
        double fp = 0.0, fm = 0.0;
        xt[i] = orig + h;
        fn(xt, fp, gt, ud);
        xt[i] = orig - h;
        fn(xt, fm, gt, ud);
        xt[i] = orig;
        const double fd = (fp - fm) / (2.0 * h);
        const double scale = std::max(1.0, std::abs(g[i]) + std::abs(fd));
        MTM_CHECK(std::abs(g[i] - fd) <= tol_rel * scale);
    }
}

void check_hessian_fd(ObjFn fn, const Eigen::SparseMatrix<double>& K,
                      const alglib::real_1d_array& x, UserData* ud, double tol_rel) {
    const int n = static_cast<int>(x.length());
    MTM_CHECK(K.rows() == n && K.cols() == n);
    Eigen::MatrixXd K_dense(K);
    // Exact symmetry check
    MTM_CHECK((K_dense - K_dense.transpose()).cwiseAbs().maxCoeff() < 1e-10);

    alglib::real_1d_array xt, gp, gm;
    xt.setlength(n);
    gp.setlength(n);
    gm.setlength(n);
    for (int i = 0; i < n; ++i) xt[i] = x[i];

    const double h = 1e-6;
    for (int j = 0; j < n; ++j) {
        const double orig = xt[j];
        double fp = 0.0, fm = 0.0;
        xt[j] = orig + h;
        fn(xt, fp, gp, ud);
        xt[j] = orig - h;
        fn(xt, fm, gm, ud);
        xt[j] = orig;

        for (int i = 0; i < n; ++i) {
            const double fd_ij = (gp[i] - gm[i]) / (2.0 * h);
            const double k_ij = K_dense(i, j);
            const double scale = std::max(1.0, std::abs(k_ij) + std::abs(fd_ij));
            MTM_CHECK(std::abs(k_ij - fd_ij) <= tol_rel * scale);
        }
    }
}

void test_gradient_and_hessian_fd() {
    Eigen::Matrix2d F_def;
    F_def << 1.03, 0.07,
             -0.02, 0.98;

    // 1. Zanzotto (Strain_Energy_LatticeCalculator, square lattice)
    {
        PbcTestMesh m = build_pbc_mesh("square", 3, ReferenceFrame::SquareZ2, 4, 4, F_def, 0.015, 101);
        UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                    m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
        check_gradient_fd(minimize_energy_with_triangles, m.x, &ud, 1e-6);

        FastStiffnessAssembler assembler;
        const auto& K1 = assembler.assembleStiffness(m.x, &ud, /*project_psd=*/false);
        check_hessian_fd(minimize_energy_with_triangles, K1, m.x, &ud, 1e-5);

        // Verify FastStiffnessAssembler rebuilds pattern when mesh connectivity changes
        if (m.elements.size() > 1 && m.active_elements.size() > 2) {
            std::vector<size_t> modified_active = m.active_elements;
            modified_active.pop_back();
            m.active_elements = modified_active;
            const auto& K2 = assembler.assembleStiffness(m.x, &ud, /*project_psd=*/false);
            check_hessian_fd(minimize_energy_with_triangles, K2, m.x, &ud, 1e-5);
        }
    }

    // 2. Pair-potential SquareLatticeCalculator (LJ mode 1, square lattice)
    {
        PbcTestMesh m = build_pbc_mesh("square", 1, ReferenceFrame::SquareZ2, 4, 4, F_def, 0.015, 202);
        UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                    m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
        check_gradient_fd(minimize_energy_with_triangles, m.x, &ud, 1e-6);

        FastStiffnessAssembler assembler;
        const auto& K = assembler.assembleStiffness(m.x, &ud, /*project_psd=*/false);
        check_hessian_fd(minimize_energy_with_triangles, K, m.x, &ud, 1e-5);
    }

    // 3. minimize_energy_with_triangles_noreduction (Triangular frame, LJ triangular lattice)
    {
        Eigen::Matrix2d F_tri_def;
        F_tri_def << 1.02, 0.04,
                     0.00, 0.99;
        PbcTestMesh m = build_pbc_mesh("triangular", 1, ReferenceFrame::Triangular, 4, 4, F_tri_def, 0.01, 303);
        UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                    m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
        check_gradient_fd(minimize_energy_with_triangles_noreduction, m.x, &ud, 1e-6);
        set_reference_frame(ReferenceFrame::SquareZ2);
    }

    std::cout << "[PASS] Analytic gradient, FastStiffnessAssembler Hessian, and noreduction FD checks passed." << std::endl;
}

void test_rotation_invariance_and_degenerate_guards() {
    Eigen::Matrix2d F_def;
    F_def << 1.04, 0.08,
             -0.01, 0.97;
    PbcTestMesh m = build_pbc_mesh("square", 3, ReferenceFrame::SquareZ2, 4, 4, F_def, 0.015, 404);
    UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);

    const int n_vars = static_cast<int>(m.interior_mapping.size());
    alglib::real_1d_array g1;
    g1.setlength(2 * n_vars);
    double e1 = 0.0;
    minimize_energy_with_triangles(m.x, e1, g1, &ud);

    // Rotate everything (nodal coordinates and F_ext) by theta = 37 deg
    const double theta = 37.0 * M_PI / 180.0;
    Eigen::Matrix2d Q;
    Q << std::cos(theta), -std::sin(theta),
         std::sin(theta),  std::cos(theta);

    alglib::real_1d_array x_rot;
    x_rot.setlength(2 * n_vars);
    for (int i = 0; i < n_vars; ++i) {
        const Eigen::Vector2d qr = Q * Eigen::Vector2d(m.x[i], m.x[n_vars + i]);
        x_rot[i] = qr.x();
        x_rot[n_vars + i] = qr.y();
    }
    const Eigen::Matrix2d F_rot = Q * m.F_ext;
    for (auto& el : m.elements) {
        el.setExternalDeformation(F_rot);
    }
    UserData ud_rot(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                    m.a0, F_rot, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);

    alglib::real_1d_array g2;
    g2.setlength(2 * n_vars);
    double e2 = 0.0;
    minimize_energy_with_triangles(x_rot, e2, g2, &ud_rot);

    MTM_CHECK_NEAR(e1, e2, 1e-11);
    for (int i = 0; i < n_vars; ++i) {
        const Eigen::Vector2d qg = Q * Eigen::Vector2d(g1[i], g1[n_vars + i]);
        MTM_CHECK_NEAR(g2[i], qg.x(), 1e-10);
        MTM_CHECK_NEAR(g2[n_vars + i], qg.y(), 1e-10);
    }

    // Degenerate / non-finite / indefinite metric guards (must terminate immediately & remain finite where defined)
    Eigen::Matrix2d C_zero = Eigen::Matrix2d::Zero();
    Eigen::Matrix2d C_indef;
    C_indef << 1.0, 2.0,
               2.0, 1.0; // det = -3 < 0
    Eigen::Matrix2d C_nan = Eigen::Matrix2d::Constant(std::numeric_limits<double>::quiet_NaN());

    const auto r0 = lagrange::reduceAndCount(C_zero);
    const auto r1 = lagrange::reduceAndCount(C_indef);
    const auto r2 = lagrange::reduceAndCount(C_nan);
    MTM_CHECK(!r0.third_condition_satisfied && r0.third_condition_count == 0);
    MTM_CHECK(!r1.third_condition_satisfied && r1.third_condition_count == 0);
    MTM_CHECK(!r2.third_condition_satisfied && r2.third_condition_count == 0);

    SquareLatticeCalculator sq_calc(1.0, 2.5);
    TriangularLatticeCalculator tri_calc(1.0, 2.5);
    const auto pot = lennard_jones_energy_v2;
    const auto dpot = lennard_jones_energy_der_v2;
    const auto d2pot = lennard_jones_energy_sder_v2;
    MTM_CHECK(std::isfinite(sq_calc.calculate_energy(C_indef, pot, 0.0)));
    MTM_CHECK(sq_calc.calculate_derivative(C_indef, dpot).allFinite());
    const auto hsq = sq_calc.calculate_dseconderivative_components(C_indef, dpot, d2pot);
    MTM_CHECK(std::isfinite(hsq.c11_c11) && std::isfinite(hsq.c12_c12));

    MTM_CHECK(std::isfinite(tri_calc.calculate_energy(C_indef, pot, 0.0)));
    MTM_CHECK(tri_calc.calculate_derivative(C_indef, dpot).allFinite());
    const auto htri = tri_calc.calculate_dseconderivative_components(C_indef, dpot, d2pot);
    MTM_CHECK(std::isfinite(htri.c11_c11) && std::isfinite(htri.c12_c12));

    std::cout << "[PASS] Objective rotational invariance and degenerate metric guards verified." << std::endl;
}

void test_pbc_virial_fd_and_box_stability() {
    Eigen::Matrix2d F_bar;
    F_bar << 1.03, 0.06,
             0.00, 0.99;
    PbcTestMesh m = build_pbc_mesh("square", 3, ReferenceFrame::SquareZ2, 4, 4, F_bar, 0.015, 505);
    const int n = static_cast<int>(m.interior_mapping.size());

    // Internal coordinates w = F_bar^{-1} x held fixed while varying F_bar
    const Eigen::Matrix2d F_inv0 = F_bar.inverse();
    std::vector<Eigen::Vector2d> w_nodes(n);
    for (int i = 0; i < n; ++i) {
        w_nodes[i] = F_inv0 * Eigen::Vector2d(m.x[i], m.x[n + i]);
    }

    auto eval_at_F = [&](const Eigen::Matrix2d& F_test, Eigen::Matrix2d* virial_ptr) -> double {
        alglib::real_1d_array xt, gt;
        xt.setlength(2 * n);
        gt.setlength(2 * n);
        for (int i = 0; i < n; ++i) {
            const Eigen::Vector2d xi = F_test * w_nodes[i];
            xt[i] = xi.x();
            xt[n + i] = xi.y();
        }
        for (auto& el : m.elements) el.setExternalDeformation(F_test);
        UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                    m.a0, F_test, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
        ud.virial_out = virial_ptr;
        double e = 0.0;
        minimize_energy_with_triangles(xt, e, gt, &ud);
        return e;
    };

    Eigen::Matrix2d virial = Eigen::Matrix2d::Zero();
    (void)eval_at_F(F_bar, &virial);
    const Eigen::Matrix2d dE_dF = virial * F_bar.inverse().transpose();

    const double h = 1e-6;
    const std::array<std::pair<int, int>, 3> comps = {{{0, 0}, {0, 1}, {1, 1}}};
    for (const auto& [r, c] : comps) {
        Eigen::Matrix2d Fp = F_bar, Fm = F_bar;
        Fp(r, c) += h;
        Fm(r, c) -= h;
        const double fd = (eval_at_F(Fp, nullptr) - eval_at_F(Fm, nullptr)) / (2.0 * h);
        const double scale = std::max(1.0, std::abs(dE_dF(r, c)) + std::abs(fd));
        MTM_CHECK(std::abs(dE_dF(r, c) - fd) <= 1e-6 * scale);
    }

    // Box stability on a pristine 4x4 square Zanzotto crystal under nominal shear preset
    Eigen::Matrix2d F_id = Eigen::Matrix2d::Identity();
    PbcTestMesh m0 = build_pbc_mesh("square", 3, ReferenceFrame::SquareZ2, 4, 4, F_id, 0.0, 1);
    PBCStressControl sc;
    sc.preset = "shear";
    sc.comp_free[0] = true;
    sc.comp_free[1] = true;
    sc.comp_free[2] = true;
    sc.F_bar = &m0.F_ext;
    sc.A0 = 0.0;
    for (size_t idx : m0.active_elements) sc.A0 += m0.elements[idx].getReferenceArea();

    UserData ud0(m0.points, m0.elements, *m0.setup.calc, m0.pot, m0.dpot, m0.setup.zero,
                 m0.a0, m0.F_ext, m0.interior_mapping, m0.full_mapping, m0.active_elements, false, &m0.d2pot);
    const PBCBoxStability box = pbc_box_stability(ud0, sc, /*alpha=*/0.0, /*loaded=*/true);
    const auto ec = energy_functions::calculate_elastic_constants(-0.25, 5.0, "square");
    MTM_CHECK(box.has_lambda && box.lambda_min > 0.0);
    MTM_CHECK(box.has_tangent && std::abs(box.tangent - ec.C66) <= 1e-3 * std::abs(ec.C66));

    std::cout << "[PASS] PBC virial dE/dF_bar FD and box stability tangent (C66="
              << ec.C66 << ", measured=" << box.tangent << ") verified." << std::endl;
}

void test_stiffness_spectrum_vs_dense_eigen() {
    Eigen::Matrix2d F_def;
    F_def << 1.02, 0.05,
             0.00, 0.99;
    PbcTestMesh m = build_pbc_mesh("square", 3, ReferenceFrame::SquareZ2, 4, 4, F_def, 0.012, 606);
    UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);

    FastStiffnessAssembler assembler;
    const Eigen::SparseMatrix<double>& K = assembler.assembleStiffness(m.x, &ud, /*project_psd=*/false);
    MTM_CHECK(stiffness_has_translation_modes(K));

    StiffnessSpectrumOptions opt;
    opt.n_modes = 4;
    opt.deflate_translations = -1;
    opt.tol = 1e-10;
    opt.compute_vectors = true;
    const StiffnessSpectrum spec = lowest_stiffness_modes(K, opt);
    MTM_CHECK(spec.converged);
    MTM_CHECK(spec.translations_deflated);
    MTM_CHECK(spec.num_computed == 4);

    const Eigen::MatrixXd K_dense(K);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> dense_eig(K_dense);
    MTM_CHECK(dense_eig.info() == Eigen::Success);
    const Eigen::VectorXd all_evals = dense_eig.eigenvalues();
    std::vector<double> non_zero_evals;
    for (int i = 0; i < all_evals.size(); ++i) {
        if (std::abs(all_evals(i)) > 1e-7) {
            non_zero_evals.push_back(all_evals(i));
        }
    }
    MTM_CHECK(non_zero_evals.size() >= 4);
    for (int k = 0; k < 4; ++k) {
        const double scale = std::max(1.0, std::abs(non_zero_evals[k]));
        MTM_CHECK(std::abs(spec.eigenvalues(k) - non_zero_evals[k]) <= 1e-6 * scale);
    }

    // Zero matrix must return cleanly without hanging or claiming convergence
    Eigen::SparseMatrix<double> K_zero(6, 6);
    K_zero.setZero();
    const StiffnessSpectrum spec_zero = lowest_stiffness_modes(K_zero, opt);
    MTM_CHECK(!spec_zero.converged && spec_zero.num_computed == 0);

    std::cout << "[PASS] StiffnessSpectrum eigenvalues match dense SelfAdjointEigenSolver & handle K=0 safely." << std::endl;
}

void test_preconditioned_lbfgs_parity() {
    Eigen::Matrix2d F_def;
    F_def << 1.00, 0.05,
             0.00, 1.00;
    double e_ref = 0.0;
    const std::array<LBFGSPreconditioner, 4> preconds = {
        LBFGSPreconditioner::None,
        LBFGSPreconditioner::Diagonal,
        LBFGSPreconditioner::Laplacian,
        LBFGSPreconditioner::Stiffness
    };
    for (size_t idx = 0; idx < preconds.size(); ++idx) {
        PbcTestMesh m = build_pbc_mesh("square", 3, ReferenceFrame::SquareZ2, 6, 6, F_def, 0.025, 707);
        UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                    m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);

        PreconditionedLBFGSOptions opt;
        opt.type = preconds[idx];
        opt.grad_tol = 1e-7;
        opt.maxits = 2000;
        opt.verbose = false;
        PreconditionedLBFGS solver(opt);
        const PreconditionedLBFGSReport rep = solver.optimize(m.x, &ud);
        MTM_CHECK(rep.grad_max < 1e-6);
        if (idx == 0) {
            e_ref = rep.energy;
        } else {
            MTM_CHECK_NEAR(rep.energy, e_ref, 1e-9);
        }
    }

    std::cout << "[PASS] PreconditionedLBFGS parity (None, Diagonal, Laplacian, Stiffness) verified." << std::endl;
}

} // namespace

void run_solver_and_invariants_tests() {
    test_gradient_and_hessian_fd();
    test_rotation_invariance_and_degenerate_guards();
    test_pbc_virial_fd_and_box_stability();
    test_stiffness_spectrum_vs_dense_eigen();
    test_preconditioned_lbfgs_parity();
    set_reference_frame(ReferenceFrame::SquareZ2);
}
