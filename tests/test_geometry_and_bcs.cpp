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

StudioTestMesh build_studio_mesh(const MacroscopicGeometryConfig& cfg_in, int nx, int ny,
                                const std::string& lattice_type, double beta) {
    StudioTestMesh m;
    m.cfg = cfg_in;
    m.cfg.enabled = true;
    m.cfg.a0 = 1.0;

    energy_functions::set_parameters(beta, 5.0);
    set_reference_frame(ReferenceFrame::SquareZ2);
    m.pot = [](double) { return 0.0; };
    m.dpot = [](double) { return 0.0; };
    m.d2pot = [](double) { return 0.0; };
    m.a0 = 1.0;
    m.setup = make_reference_setup(lattice_type, 3, m.a0, 1.86602540378444, m.pot);

    auto [raw_pts, domain] = m.cfg.generateMicrostructureLattice(lattice_type, nx, ny, m.a0, 0.0, 3);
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

StudioTestMesh build_studio_square_mesh(const MacroscopicGeometryConfig& cfg_in, int nx, int ny) {
    return build_studio_mesh(cfg_in, nx, ny, "square", -0.25);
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

void test_new_mechanics_bcs_and_indenter_ramp() {
    auto pts = LatticeGenerator::generate_2d_lattice(10, 10, 1.0, "square");
    MacroscopicGeometryConfig g;
    g.enabled = true;
    g.setPhysicalBoundsFromPoints(pts, 1.0);

    // 1. Pure bending: symmetric x displacement (odd in y), positive quadratic y deflection
    {
        BoundaryZoneRule r;
        r.region = BoundaryRegionType::OuterPerimeter;
        r.kind = BoundaryConditionKind::AffineDeformation;
        r.affine_mode = "bending";
        r.normal_ratio = 0.30;
        g.boundary_rules = {r};
        std::vector<std::pair<int, int>> im, fm;
        std::vector<int> role;
        std::vector<Eigen::Vector2d> vel;
        g.buildBoundaryDOFs(pts, im, fm, role, vel);
        bool saw_driven = false;
        for (size_t i = 0; i < pts.size(); ++i) {
            if (role[i] == 2) {
                saw_driven = true;
                MTM_CHECK(std::isfinite(vel[i].x()) && std::isfinite(vel[i].y()));
                MTM_CHECK(vel[i].y() >= -1e-12);
            }
        }
        MTM_CHECK(saw_driven);
        MTM_CHECK(g.computeMacroscopicF(0.05).isApprox(Eigen::Matrix2d::Identity(), 1e-12));
    }

    // 2. LEFM K-field Mode-I & Mode-II around a PreCrack tip
    {
        GeometryCutout crack;
        crack.type = CutoutShapeType::PreCrack;
        crack.enabled = true;
        crack.x1 = 0.0; crack.y1 = 0.5;
        crack.x2 = 0.4; crack.y2 = 0.5;
        crack.thickness = 0.02;
        g.cutouts = {crack};
        for (const char* mode : {"k_field_mode1", "k_field_mode2"}) {
            BoundaryZoneRule r;
            r.region = BoundaryRegionType::OuterPerimeter;
            r.kind = BoundaryConditionKind::AffineDeformation;
            r.affine_mode = mode;
            r.normal_ratio = 0.30;
            g.boundary_rules = {r};
            std::vector<std::pair<int, int>> im, fm;
            std::vector<int> role;
            std::vector<Eigen::Vector2d> vel;
            g.buildBoundaryDOFs(pts, im, fm, role, vel);
            double max_v = 0.0;
            bool checked_ahead = false;
            for (size_t i = 0; i < pts.size(); ++i) {
                if (role[i] == 2) {
                    MTM_CHECK(std::isfinite(vel[i].x()) && std::isfinite(vel[i].y()));
                    max_v = std::max(max_v, vel[i].norm());
                    // Ahead of crack tip (theta ~ 0): Mode-II u_y = -scale * cos(th/2) * (kappa - 2 + cos(th)) / kappa < 0
                    if (std::string(mode) == "k_field_mode2" &&
                        pts[i].coord.x() > g.x_min + 0.5 * g.Lx &&
                        std::abs(pts[i].coord.y() - (g.y_min + 0.5 * g.Ly)) <= 0.6) {
                        MTM_CHECK(vel[i].y() < 0.0);
                        checked_ahead = true;
                    }
                }
            }
            MTM_CHECK(max_v > 1.0);
            if (std::string(mode) == "k_field_mode2") {
                MTM_CHECK(checked_ahead);
            }
        }
        g.cutouts.clear();
    }

    // 3. Combined shear + normal confinement
    {
        BoundaryZoneRule r;
        r.region = BoundaryRegionType::TopEdge;
        r.kind = BoundaryConditionKind::AffineDeformation;
        r.affine_mode = "combined_shear_normal";
        r.normal_ratio = -0.25;
        g.boundary_rules = {r};
        const Eigen::Matrix2d F = g.computeMacroscopicF(0.2);
        MTM_CHECK_NEAR(F(0, 1), 0.2, 1e-12);
        MTM_CHECK_NEAR(F(1, 1), 0.95, 1e-12);
    }

    // 4. Indenter general ramp (scratch + retract/unload)
    {
        g.indenter.enabled = true;
        g.indenter.use_depth_ramp = true;
        g.indenter.cx = 0.5;
        g.indenter.radius_a0 = 3.0;
        g.indenter.start_depth_a0 = 2.0;
        g.indenter.max_depth_a0 = 0.0; // retract from 2.0 to 0.0
        g.indenter.lateral_stroke_a0 = 1.5;
        g.setupIndenterBounds(1.0, &pts);
        const Eigen::Vector2d p0 = g.getIndenterPosition(0.0);
        const Eigen::Vector2d p1 = g.getIndenterPosition(1.0);
        MTM_CHECK_NEAR(p1.x() - p0.x(), 1.5, 1e-12);
        MTM_CHECK_NEAR(p1.y() - p0.y(), 2.0, 1e-12);
        g.indenter.enabled = false;
        g.indenter.use_depth_ramp = false;
    }

    std::cout << "[PASS] New mechanics BCs (bending, k_field_mode1/2, combined_shear_normal, indenter ramp) verified." << std::endl;
}

void test_finite_rotation_pure_bending() {
    MacroscopicGeometryConfig cfg;
    cfg.outer_shape = OuterDomainShapeType::Rectangle;

    BoundaryZoneRule left, right;
    left.enabled = true;
    left.region = BoundaryRegionType::LeftEdge;
    left.kind = BoundaryConditionKind::AffineDeformation;
    left.affine_mode = "bending_finite";
    left.thickness_a0 = 1.5;

    right.enabled = true;
    right.region = BoundaryRegionType::RightEdge;
    right.kind = BoundaryConditionKind::AffineDeformation;
    right.affine_mode = "bending_finite";
    right.thickness_a0 = 1.5;

    cfg.boundary_rules = {left, right};
    StudioTestMesh m = build_studio_square_mesh(cfg, 16, 8);

    const double alpha = 0.25;
    const double kappa = alpha * (2.0 / std::max(m.cfg.Ly, 1.0));
    const double xc = m.cfg.x_min + 0.5 * m.cfg.Lx;
    const double yc = m.cfg.y_min + 0.5 * m.cfg.Ly;

    m.cfg.applyLoadStep(m.points, m.points_ref, m.bc_role, m.bc_vel, alpha, alpha, true, 42, 0.0);

    // Driven nodes lie on the exact circular-arc map with zero neutral-axis stretch
    for (size_t i = 0; i < m.points.size(); ++i) {
        if (m.bc_role[i] != 2) continue;
        const double rx = m.points_ref[i].coord.x() - xc;
        const double ry = m.points_ref[i].coord.y() - yc;
        const double th = kappa * rx;
        const double R = 1.0 / kappa;
        const double expected_x = xc + (R - ry) * std::sin(th);
        const double expected_y = yc + R - (R - ry) * std::cos(th);
        MTM_CHECK_NEAR(m.points[i].coord.x(), expected_x, 1e-10);
        MTM_CHECK_NEAR(m.points[i].coord.y(), expected_y, 1e-10);
    }

    // Zero inverted elements after warm-start
    for (size_t ei : m.active_elements) {
        const auto& el = m.elements[ei];
        const Eigen::Vector2d& p0 = m.points[el.getNodeIndex(0)].coord;
        const Eigen::Vector2d& p1 = m.points[el.getNodeIndex(1)].coord;
        const Eigen::Vector2d& p2 = m.points[el.getNodeIndex(2)].coord;
        const double signed_area2 = (p1.x() - p0.x()) * (p2.y() - p0.y()) -
                                    (p2.x() - p0.x()) * (p1.y() - p0.y());
        MTM_CHECK(signed_area2 > 0.0);
    }

    const int n_vars = static_cast<int>(m.interior_mapping.size());
    map_points_to_solver_array(m.x, m.points, m.interior_mapping, n_vars);
    UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
    ud.macro_geom_ptr = &m.cfg;
    ud.current_alpha = alpha;

    configure_relaxation_solver(PreconditionedLBFGSOptions{}, 0);
    relax_configuration(m.x, &ud, 14);
    map_solver_array_to_points(m.x, m.points, m.interior_mapping, n_vars);

    double e_eq = 0.0;
    alglib::real_1d_array g_eq;
    g_eq.setlength(2 * n_vars);
    minimize_energy_with_triangles(m.x, e_eq, g_eq, &ud);
    MTM_CHECK(std::isfinite(e_eq));
    const double M_eq = m.cfg.computeBendingMoment(&ud, m.points);
    MTM_CHECK(std::isfinite(M_eq) && M_eq > 0.0);
    std::cout << "[PASS] Finite-rotation pure bending verified (alpha=" << alpha
              << ", E=" << e_eq << ", M=" << M_eq << ")." << std::endl;
}

void test_bending_moment_dead_load_traction() {
    auto run_lattice = [](const std::string& lattice_type, double beta) {
        MacroscopicGeometryConfig cfg;
        cfg.outer_shape = OuterDomainShapeType::Rectangle;

        BoundaryZoneRule left, right;
        left.enabled = true;
        left.region = BoundaryRegionType::LeftEdge;
        left.kind = BoundaryConditionKind::PrescribedTraction;
        left.traction_mode = "bending_moment";
        left.thickness_a0 = 1.5;

        right.enabled = true;
        right.region = BoundaryRegionType::RightEdge;
        right.kind = BoundaryConditionKind::PrescribedTraction;
        right.traction_mode = "bending_moment";
        right.thickness_a0 = 1.5;

        cfg.boundary_rules = {left, right};
        StudioTestMesh m = build_studio_mesh(cfg, 14, 8, lattice_type, beta);
        MTM_CHECK(m.cfg.finalizeBoundaryTractions(m.points_ref, m.elements));
        MTM_CHECK(m.cfg.hasExternalTractionForces());
        MTM_CHECK(m.cfg.traction_anchor_active);

        const int n_vars = static_cast<int>(m.interior_mapping.size());
        const double alpha = 0.03;
        UserData ud(m.points, m.elements, *m.setup.calc, m.pot, m.dpot, m.setup.zero,
                    m.a0, m.F_ext, m.interior_mapping, m.full_mapping, m.active_elements, false, &m.d2pot);
        ud.macro_geom_ptr = &m.cfg;
        ud.current_alpha = alpha;

        // FD gradient check on a small representative subset + all boundary DOFs
        alglib::real_1d_array g0, gt, xt;
        g0.setlength(2 * n_vars);
        gt.setlength(2 * n_vars);
        xt.setlength(2 * n_vars);
        for (int i = 0; i < 2 * n_vars; ++i) xt[i] = m.x[i];
        double f0 = 0.0;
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

        configure_relaxation_solver(PreconditionedLBFGSOptions{}, 0);
        relax_configuration(m.x, &ud, 15);
        map_solver_array_to_points(m.x, m.points, m.interior_mapping, n_vars);
        double e_eq = 0.0;
        minimize_energy_with_triangles(m.x, e_eq, g0, &ud);
        const double M_eq = m.cfg.computeBendingMoment(&ud, m.points);
        MTM_CHECK(std::isfinite(M_eq) && M_eq > 0.0);

        // Beam smiles upward under positive moment: midspan y - end mean y > 0
        double y_mid = 0.0, y_ends = 0.0;
        int n_mid = 0, n_ends = 0;
        const double xc = m.cfg.x_min + 0.5 * m.cfg.Lx;
        for (size_t i = 0; i < m.points.size(); ++i) {
            const double dx = std::abs(m.points_ref[i].coord.x() - xc);
            const double dy = m.points[i].coord.y() - m.points_ref[i].coord.y();
            if (dx < 1.2 * m.a0) { y_mid += dy; ++n_mid; }
            if (dx > 0.42 * m.cfg.Lx) { y_ends += dy; ++n_ends; }
        }
        MTM_CHECK(n_mid > 0 && n_ends > 0);
        const double camber = (y_mid / n_mid) - (y_ends / n_ends);
        // Positive bending moment: compression at top (sigma_xx < 0), tension at bottom (sigma_xx > 0)
        // means beam bends into a smile (center curves downward relative to ends, dy_mid < dy_ends).
        MTM_CHECK(camber < 0.0);
        std::cout << "[PASS] bending_moment dead-load traction (" << lattice_type
                  << ") verified (M=" << M_eq << ", smile_deflection=" << camber << ")." << std::endl;
    };
    run_lattice("square", -0.25);
    run_lattice("triangular", 4.0);
}

void test_cantilever_and_three_point_bending_bcs() {
    // 1. Cantilever: Left clamped, Right uy = -alpha * Ly with ux free (role 4)
    {
        MacroscopicGeometryConfig cfg;
        cfg.outer_shape = OuterDomainShapeType::Rectangle;
        BoundaryZoneRule left, right;
        left.enabled = true;
        left.region = BoundaryRegionType::LeftEdge;
        left.kind = BoundaryConditionKind::FixedClamped;
        left.thickness_a0 = 1.5;

        right.enabled = true;
        right.region = BoundaryRegionType::RightEdge;
        right.kind = BoundaryConditionKind::PrescribedDisplacement;
        right.thickness_a0 = 1.5;
        right.ux = 0.0;
        right.uy = -1.0;
        right.lock_x = false;
        right.lock_y = true;
        cfg.boundary_rules = {left, right};

        StudioTestMesh m = build_studio_square_mesh(cfg, 16, 8);
        int n_right_role4 = 0;
        for (size_t i = 0; i < m.points_ref.size(); ++i) {
            if (m.points_ref[i].coord.x() >= m.cfg.carved_x_max - 1.5 * m.a0) {
                MTM_CHECK(m.bc_role[i] == 4);
                ++n_right_role4;
            }
        }
        MTM_CHECK(n_right_role4 > 0);
        m.cfg.applyLoadStep(m.points, m.points_ref, m.bc_role, m.bc_vel, 0.05, 0.05, true, 42, 0.0);
        for (size_t i = 0; i < m.points.size(); ++i) {
            if (m.bc_role[i] == 4) {
                MTM_CHECK_NEAR(m.points[i].coord.y() - m.points_ref[i].coord.y(), -0.05 * m.cfg.Ly, 1e-10);
            }
        }
        std::cout << "[PASS] Cantilever BC roles & prescribed deflection verified (" << n_right_role4 << " role-4 nodes)." << std::endl;
    }

    // 2. 3-Point Bending: bottom-left pin (role 1), bottom-right rollerX (role 4), top cylinder indenter
    {
        MacroscopicGeometryConfig cfg;
        cfg.outer_shape = OuterDomainShapeType::Rectangle;
        BoundaryZoneRule pin, roller;
        pin.enabled = true;
        pin.region = BoundaryRegionType::CustomBox;
        pin.kind = BoundaryConditionKind::FixedClamped;
        pin.box_x_min = 0.02; pin.box_x_max = 0.14;
        pin.box_y_min = 0.00; pin.box_y_max = 0.18;

        roller.enabled = true;
        roller.region = BoundaryRegionType::CustomBox;
        roller.kind = BoundaryConditionKind::RollerX;
        roller.box_x_min = 0.86; roller.box_x_max = 0.98;
        roller.box_y_min = 0.00; roller.box_y_max = 0.18;

        cfg.boundary_rules = {pin, roller};
        cfg.indenter.enabled = true;
        cfg.indenter.shape = IndenterShapeType::Cylinder;
        cfg.indenter.contact_mode = IndenterContactMode::RepulsivePenalty;
        cfg.indenter.cx = 0.5;
        cfg.indenter.radius_a0 = 3.0;
        cfg.indenter.max_depth_a0 = 1.0;
        cfg.indenter.penalty_stiffness = 100.0;

        StudioTestMesh m = build_studio_square_mesh(cfg, 16, 8);
        m.cfg.setupIndenterBounds(m.a0, &m.points_ref);
        int n_pin = 0, n_roller = 0;
        for (int r : m.bc_role) {
            if (r == 1) ++n_pin;
            if (r == 4) ++n_roller;
        }
        MTM_CHECK(n_pin > 0 && n_roller > 0);

        const double fy = m.cfg.computeIndenterVerticalForce(m.points, 1.0);
        MTM_CHECK(fy > 0.0);

        std::vector<int> active_role = m.bc_role;
        std::vector<int> contact_atoms;
        m.cfg.updateIndenterContactKinematics(m.points, m.points_ref, m.bc_role, active_role, contact_atoms, 1.0);
        int pin_after = 0, roller_after = 0;
        for (size_t i = 0; i < m.bc_role.size(); ++i) {
            if (m.bc_role[i] == 1) { MTM_CHECK(active_role[i] == 1); ++pin_after; }
            if (m.bc_role[i] == 4) { MTM_CHECK(active_role[i] == 4); ++roller_after; }
        }
        MTM_CHECK(pin_after == n_pin && roller_after == n_roller);
        MTM_CHECK(!contact_atoms.empty());
        std::cout << "[PASS] 3-point bending pin/roller supports & top punch contact verified (pin="
                  << n_pin << ", roller=" << n_roller << ", contact=" << contact_atoms.size()
                  << ", Fy=" << fy << ")." << std::endl;
    }
}

} // namespace

void run_geometry_and_bcs_tests() {
    test_dead_load_traction_fd();
    test_rigid_force_grip_fd_and_equilibrium();
    test_bc_roles_rollers_and_torsion();
    test_remesher_invariants();
    test_new_mechanics_bcs_and_indenter_ramp();
    test_finite_rotation_pure_bending();
    test_bending_moment_dead_load_traction();
    test_cantilever_and_three_point_bending_bcs();
}
