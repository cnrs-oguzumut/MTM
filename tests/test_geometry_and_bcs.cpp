#ifdef NDEBUG
#undef NDEBUG
#endif

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "test_macros.h"
#include "../include/experiments/common_simulation_helpers.h"
#include "../include/geometry/DomainDimensions.h"
#include "../include/geometry/DomainInfo.h"
#include "../include/geometry/LatticeGenerator.h"
#include "../include/geometry/MacroscopicGeometry.h"
#include "../include/lattice_energy/EnergyFunctions.h"
#include "../include/lattice_energy/ReferenceFrame.h"
#include "../include/mesh/ElementTriangle2D.h"
#include "../include/mesh/MeshGenerator.h"
#include "../include/mesh/Remesher.h"
#include "../include/optimization/LatticeOptimizer.h"

namespace {

struct StudioTestMesh {
    MacroscopicGeometryConfig cfg;
    ReferenceSetup setup;
    std::vector<Point2D> points_ref;
    std::vector<Point2D> points;
    std::vector<ElementTriangle2D> elements;
    std::vector<size_t> active_elements;
    std::vector<std::pair<int, int>> interior_mapping;
    std::vector<std::pair<int, int>> full_mapping;
    std::vector<int> bc_role;
    std::vector<Eigen::Vector2d> bc_vel;
    alglib::real_1d_array x;
    Eigen::Matrix2d F_ext = Eigen::Matrix2d::Identity();
    double a0 = 1.0;
    std::function<double(double)> pot;
    std::function<double(double)> dpot;
    std::function<double(double)> d2pot;
};

StudioTestMesh build_studio_square_mesh(const MacroscopicGeometryConfig& cfg_in, int nx, int ny) {
    StudioTestMesh m;
    m.cfg = cfg_in;
    m.cfg.enabled = true;
    m.cfg.a0 = 1.0;

    energy_functions::set_parameters(-0.25, 5.0);
    set_reference_frame(ReferenceFrame::SquareZ2);
    m.pot = [](double) { return 0.0; };
    m.dpot = [](double) { return 0.0; };
    m.d2pot = [](double) { return 0.0; };
    m.a0 = 1.0;
    m.setup = make_reference_setup("square", 3, m.a0, 1.86602540378444, m.pot);

    auto [raw_pts, domain] = m.cfg.generateMicrostructureLattice("square", nx, ny, m.a0, 0.0, 3);
    m.cfg.setPhysicalBoundsFromPoints(raw_pts, m.a0);
    m.points_ref = m.cfg.carveLatticePoints(raw_pts, m.a0);
    m.points = m.points_ref;
    MTM_CHECK(!m.points.empty());

    m.cfg.buildBoundaryDOFs(m.points_ref, m.interior_mapping, m.full_mapping, m.bc_role, m.bc_vel);
    const std::array<double, 2> offsets = {m.a0, m.a0};
    auto [orig_map, trans_map] = MeshGenerator::create_domain_maps(m.points_ref.size(), domain, offsets);
    Point2D dims_pt(domain.size_x, domain.size_y);
    AdaptiveMesher mesher(dims_pt, offsets, orig_map, trans_map, m.full_mapping, 1e-6 * m.a0 * m.a0, false);
    mesher.setUsePeriodicCopies(false);
    AdaptiveMesher::setGlobalGeometryFilter(&m.cfg, &m.points);

    const int n_vars = static_cast<int>(m.interior_mapping.size());
    m.x.setlength(2 * n_vars);
    map_points_to_solver_array(m.x, m.points, m.interior_mapping, n_vars);
    std::tie(m.elements, m.active_elements) =
        mesher.createMesh(m.points, m.x, Eigen::Matrix2d::Identity(), &m.setup.dndx);
    AdaptiveMesher::setGlobalGeometryFilter(nullptr, nullptr);
    MTM_CHECK(!m.elements.empty());

    for (auto& el : m.elements) {
        el.set_dof_mapping(m.full_mapping);
        el.set_reference_mesh(m.points);
        el.setExternalDeformation(Eigen::Matrix2d::Identity());
    }
    return m;
}

void test_dead_load_traction_fd() {
    MacroscopicGeometryConfig cfg;
    cfg.outer_shape = OuterDomainShapeType::Rectangle;

    BoundaryZoneRule bottom;
    bottom.enabled = true;
    bottom.region = BoundaryRegionType::BottomEdge;
    bottom.kind = BoundaryConditionKind::FixedClamped;
    bottom.thickness_a0 = 1.5;

    BoundaryZoneRule top_trac;
    top_trac.enabled = true;
    top_trac.region = BoundaryRegionType::TopEdge;
    top_trac.kind = BoundaryConditionKind::PrescribedTraction;
    top_trac.traction_mode = "cartesian";
    top_trac.tx = 0.0;
    top_trac.ty = 0.08;
    top_trac.thickness_a0 = 1.5;

    cfg.boundary_rules = {bottom, top_trac};

    StudioTestMesh m = build_studio_square_mesh(cfg, 6, 6);
    MTM_CHECK(m.cfg.finalizeBoundaryTractions(m.points_ref, m.elements));
    MTM_CHECK(m.cfg.hasExternalTractionForces());

    const int n_vars = static_cast<int>(m.interior_mapping.size());
    const double alpha = 1.0;
    for (int i = 0; i < n_vars; ++i) {
        // Small vertical stretch so state is non-trivial and free of corner kinks
        m.x[n_vars + i] += 0.02 * (m.x[n_vars + i] - m.cfg.y_min);
    }
    map_solver_array_to_points(m.x, m.points, m.interior_mapping, n_vars);

    // Check accumulateExternalForcePotential vs computeExternalForcePotential
    alglib::real_1d_array g_dummy;
    g_dummy.setlength(2 * n_vars);
    for (int i = 0; i < 2 * n_vars; ++i) g_dummy[i] = 0.0;
    const double w_acc = m.cfg.accumulateExternalForcePotential(m.x, m.interior_mapping, g_dummy, alpha);
    const double w_cmp = m.cfg.computeExternalForcePotential(m.points, alpha);
    MTM_CHECK_NEAR(w_acc, w_cmp, 1e-11);

    // Central FD check of full objective (elastic + dead load traction) on all DOFs
    UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
    ud.macro_geom_ptr = &m.cfg;
    ud.current_alpha = alpha;

    double f0 = 0.0;
    alglib::real_1d_array g0, gt, xt;
    g0.setlength(2 * n_vars);
    gt.setlength(2 * n_vars);
    xt.setlength(2 * n_vars);
    for (int i = 0; i < 2 * n_vars; ++i) xt[i] = m.x[i];
    minimize_energy_with_triangles(m.x, f0, g0, &ud);

    const double h = 1e-6;
    for (int q = 0; q < 2 * n_vars; ++q) {
        const double orig = xt[q];
        double fp = 0.0, fm = 0.0;
        xt[q] = orig + h;
        minimize_energy_with_triangles(xt, fp, gt, &ud);
        xt[q] = orig - h;
        minimize_energy_with_triangles(xt, fm, gt, &ud);
        xt[q] = orig;
        const double fd = (fp - fm) / (2.0 * h);
        const double scale = std::max(1.0, std::abs(g0[q]) + std::abs(fd));
        MTM_CHECK(std::abs(g0[q] - fd) <= 1e-6 * scale);
    }

    std::cout << "[PASS] Dead-load PrescribedTraction energy & gradient FD checks passed." << std::endl;
}

void test_rigid_force_grip_fd_and_equilibrium() {
    MacroscopicGeometryConfig cfg;
    cfg.outer_shape = OuterDomainShapeType::Rectangle;

    BoundaryZoneRule bottom;
    bottom.enabled = true;
    bottom.region = BoundaryRegionType::BottomEdge;
    bottom.kind = BoundaryConditionKind::FixedClamped;
    bottom.thickness_a0 = 1.5;

    BoundaryZoneRule top_grip;
    top_grip.enabled = true;
    top_grip.region = BoundaryRegionType::TopEdge;
    top_grip.kind = BoundaryConditionKind::RigidForceGrip;
    top_grip.tx = 0.0;
    top_grip.ty = 0.05;
    top_grip.lock_x = true;
    top_grip.lock_y = false;
    top_grip.thickness_a0 = 1.5;

    cfg.boundary_rules = {bottom, top_grip};

    StudioTestMesh m = build_studio_square_mesh(cfg, 6, 6);
    MTM_CHECK(m.cfg.finalizeBoundaryTractions(m.points_ref, m.elements));
    MTM_CHECK(m.cfg.hasForceGrips());
    MTM_CHECK(m.cfg.cached_force_grips.size() == 1);

    const int n_vars = static_cast<int>(m.interior_mapping.size());
    UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
    ud.macro_geom_ptr = &m.cfg;
    ud.current_alpha = 1.0;

    // 1. Verify force_probe_out sum on rigid grip matches FD dE/dU_y
    const std::vector<int>& grip_nodes = m.cfg.cached_force_grips[0].nodes;
    std::vector<Eigen::Vector2d> f_probe;
    ud.force_probe_nodes = &grip_nodes;
    ud.force_probe_out = &f_probe;

    alglib::real_1d_array g_tmp;
    g_tmp.setlength(2 * n_vars);
    const Eigen::Vector2d U_test(0.0, 0.03);
    m.cfg.setGripPositions(0, U_test, m.points);
    double e0 = 0.0;
    minimize_energy_with_triangles(m.x, e0, g_tmp, &ud);
    Eigen::Vector2d f_sum = Eigen::Vector2d::Zero();
    for (const auto& fv : f_probe) f_sum += fv;

    const double h = 1e-6;
    double ep = 0.0, em = 0.0;
    m.cfg.setGripPositions(0, U_test + Eigen::Vector2d(0.0, h), m.points);
    minimize_energy_with_triangles(m.x, ep, g_tmp, &ud);
    m.cfg.setGripPositions(0, U_test - Eigen::Vector2d(0.0, h), m.points);
    minimize_energy_with_triangles(m.x, em, g_tmp, &ud);
    ud.force_probe_nodes = nullptr;
    ud.force_probe_out = nullptr;

    const double fd_y = (ep - em) / (2.0 * h);
    MTM_CHECK_NEAR(f_sum.y(), fd_y, 1e-6 * std::max(1.0, std::abs(fd_y)));

    // 2. Relax under rigid force grip and verify grip equilibrium f_sum.y == alpha * F0.y
    m.cfg.setGripPositions(0, Eigen::Vector2d::Zero(), m.points);
    configure_relaxation_solver(PreconditionedLBFGSOptions{}, 0);
    relax_configuration(m.x, &ud, 13);
    map_solver_array_to_points(m.x, m.points, m.interior_mapping, n_vars);

    const Eigen::Vector2d U_eq = m.cfg.gripDisplacement(0, m.points);
    MTM_CHECK(U_eq.y() > 0.0);

    ud.force_probe_nodes = &grip_nodes;
    ud.force_probe_out = &f_probe;
    minimize_energy_with_triangles(m.x, e0, g_tmp, &ud);
    ud.force_probe_nodes = nullptr;
    ud.force_probe_out = nullptr;
    Eigen::Vector2d f_eq = Eigen::Vector2d::Zero();
    for (const auto& fv : f_probe) f_eq += fv;
    const double target_fy = ud.current_alpha * m.cfg.cached_force_grips[0].F0.y();
    MTM_CHECK_NEAR(f_eq.y(), target_fy, 1e-5);

    std::cout << "[PASS] RigidForceGrip force_probe_out FD and relaxed equilibrium verified (Uy="
              << U_eq.y() << ", Fy=" << f_eq.y() << ")." << std::endl;
}

void test_bc_roles_rollers_and_torsion() {
    // 1. Rollers (RollerX role=4, RollerY role=3) and FixedClamped role=1
    {
        MacroscopicGeometryConfig cfg;
        cfg.outer_shape = OuterDomainShapeType::Rectangle;

        BoundaryZoneRule bottom;
        bottom.enabled = true;
        bottom.region = BoundaryRegionType::BottomEdge;
        bottom.kind = BoundaryConditionKind::FixedClamped;
        bottom.thickness_a0 = 1.2;

        BoundaryZoneRule left_ry;
        left_ry.enabled = true;
        left_ry.region = BoundaryRegionType::LeftEdge;
        left_ry.kind = BoundaryConditionKind::RollerY;
        left_ry.thickness_a0 = 1.2;

        BoundaryZoneRule top_rx;
        top_rx.enabled = true;
        top_rx.region = BoundaryRegionType::TopEdge;
        top_rx.kind = BoundaryConditionKind::RollerX;
        top_rx.thickness_a0 = 1.2;

        cfg.boundary_rules = {bottom, left_ry, top_rx};
        StudioTestMesh m = build_studio_square_mesh(cfg, 6, 6);

        bool saw_fixed = false, saw_rx = false, saw_ry = false;
        for (int r : m.bc_role) {
            if (r == 1) saw_fixed = true;
            if (r == 3) saw_ry = true;
            if (r == 4) saw_rx = true;
        }
        MTM_CHECK(saw_fixed && saw_rx && saw_ry);

        // Apply non-zero load step and check constrained axes on rollers stay locked to ref
        m.cfg.applyLoadStep(m.points, m.points_ref, m.bc_role, m.bc_vel, 0.1, 0.1, true, 42, 0.0);
        for (size_t j = 0; j < m.points.size(); ++j) {
            if (m.bc_role[j] == 3) {
                MTM_CHECK_NEAR(m.points[j].coord.x(), m.points_ref[j].coord.x(), 1e-12);
            } else if (m.bc_role[j] == 4) {
                MTM_CHECK_NEAR(m.points[j].coord.y(), m.points_ref[j].coord.y(), 1e-12);
            }
        }

        // zeroConstrainedComponentGradients masks ONLY the constrained axis
        const int n_vars = static_cast<int>(m.interior_mapping.size());
        alglib::real_1d_array g;
        g.setlength(2 * n_vars);
        for (int k = 0; k < 2 * n_vars; ++k) g[k] = 3.25;
        m.cfg.zeroConstrainedComponentGradients(m.interior_mapping, g);
        for (int i = 0; i < n_vars; ++i) {
            const int node_idx = m.interior_mapping[i].first;
            const int dof_idx = m.interior_mapping[i].second;
            if (m.bc_role[node_idx] == 3) {
                MTM_CHECK_NEAR(g[dof_idx], 0.0, 1e-15);
                MTM_CHECK_NEAR(g[n_vars + dof_idx], 3.25, 1e-15);
            } else if (m.bc_role[node_idx] == 4) {
                MTM_CHECK_NEAR(g[dof_idx], 3.25, 1e-15);
                MTM_CHECK_NEAR(g[n_vars + dof_idx], 0.0, 1e-15);
            }
        }
    }

    // 2. Torsion rim radius invariance around computeAffineOrigin()
    {
        MacroscopicGeometryConfig cfg;
        cfg.outer_shape = OuterDomainShapeType::Disk;
        cfg.disk_radius = 0.45;

        BoundaryZoneRule rim;
        rim.enabled = true;
        rim.region = BoundaryRegionType::OuterPerimeter;
        rim.kind = BoundaryConditionKind::AffineDeformation;
        rim.affine_mode = "torsion";
        rim.thickness_a0 = 1.6;
        cfg.boundary_rules = {rim};

        StudioTestMesh m = build_studio_square_mesh(cfg, 10, 10);
        MTM_CHECK(m.cfg.hasTorsionDrivenNodes());
        const Eigen::Vector2d origin = m.cfg.computeAffineOrigin();
        m.cfg.applyLoadStep(m.points, m.points_ref, m.bc_role, m.bc_vel, 0.25, 0.25, true, 42, 0.0);

        int checked_rim = 0;
        for (size_t j = 0; j < m.points.size(); ++j) {
            if (m.bc_role[j] == 2) {
                const double r0 = (m.points_ref[j].coord - origin).norm();
                const double r1 = (m.points[j].coord - origin).norm();
                MTM_CHECK_NEAR(r0, r1, 1e-12);
                checked_rim++;
            }
        }
        MTM_CHECK(checked_rim > 8);
    }

    std::cout << "[PASS] RollerX/Y masking and Torsion radius preservation verified." << std::endl;
}

void test_remesher_invariants() {
    energy_functions::set_parameters(-0.25, 5.0);
    set_reference_frame(ReferenceFrame::SquareZ2);
    const std::function<double(double)> pot = [](double) { return 0.0; };
    ReferenceSetup setup = make_reference_setup("square", 3, 1.0, 1.86602540378444, pot);

    const int nx = 6, ny = 6;
    std::vector<Point2D> pts = LatticeGenerator::generate_2d_lattice(nx, ny, 1.0, "square");
    const DomainInfo dom = compute_domain_size(pts);
    const DomainDimensions dims(dom.get_width(), dom.get_height());
    const std::array<double, 2> offsets = {1.0, 1.0};
    auto [orig_map, trans_map] = MeshGenerator::create_domain_maps(static_cast<int>(pts.size()), dims, offsets);
    auto [int_map, full_map] = create_dof_mapping_original(pts, 1e-5, true);

    Eigen::Matrix2d F_shear;
    F_shear << 1.0, 0.35,
               0.0, 1.0;
    for (auto& pt : pts) pt.coord = F_shear * pt.coord;
    pts[7].coord += Eigen::Vector2d(0.12, -0.09); // local shear perturbation to provoke edge flips

    alglib::real_1d_array x;
    const int n_vars = static_cast<int>(int_map.size());
    x.setlength(2 * n_vars);
    map_points_to_solver_array(x, pts, int_map, n_vars);

    AdaptiveMesher mesher(Point2D(dims.size_x, dims.size_y), offsets, orig_map, trans_map, full_map, 1e-6, true);
    mesher.setUsePeriodicCopies(true);
    auto [elems, active] = mesher.createMesh(pts, x, F_shear, &setup.dndx);

    MTM_CHECK(elems.size() == 2 * pts.size());
    MTM_CHECK(active.size() == elems.size());
    for (size_t idx : active) {
        auto& el = elems[idx];
        MTM_CHECK(el.isInitialized());
        for (int v = 0; v < 3; ++v) {
            const int ni = el.getNodeIndex(v);
            MTM_CHECK(ni >= 0 && static_cast<size_t>(ni) < pts.size());
        }
        el.set_dof_mapping(full_map);
        el.set_reference_mesh(pts);
        el.setExternalDeformation(F_shear);
        el.calculate_deformation_gradient(x);
        MTM_CHECK(el.getReferenceArea() > 0.0);
        MTM_CHECK(el.calculateCurrentArea(pts) > 0.0);
    }

    std::cout << "[PASS] AdaptiveMesher periodic element count (2N=" << elems.size()
              << "), index bounds, and positive areas verified." << std::endl;
}

} // namespace

void run_geometry_and_bcs_tests() {
    test_dead_load_traction_fd();
    test_rigid_force_grip_fd_and_equilibrium();
    test_bc_roles_rollers_and_torsion();
    test_remesher_invariants();
}
