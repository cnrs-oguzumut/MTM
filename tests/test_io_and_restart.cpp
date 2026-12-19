#ifdef NDEBUG
#undef NDEBUG
#endif

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <unistd.h>
#include <vector>

#include "test_macros.h"
#include "../include/defects/Defectanalysis.h"
#include "../include/geometry/DomainDimensions.h"
#include "../include/geometry/DomainInfo.h"
#include "../include/geometry/LatticeGenerator.h"
#include "../include/geometry/MacroscopicGeometry.h"
#include "../include/interatomic/inter_atomic.h"
#include "../include/lattice_energy/EnergyFunctions.h"
#include "../include/lattice_energy/ReferenceFrame.h"
#include "../include/mesh/ElementTriangle2D.h"
#include "../include/mesh/MeshGenerator.h"
#include "../include/mesh/Remesher.h"
#include "../include/optimization/LatticeOptimizer.h"
#include "../include/output/configuration_saver.h"
#include "../include/experiments/zanzotto_examples.h"
#include "../include/experiments/stiffness_shear_study.h"

namespace {

struct ScopedCwd {
    std::filesystem::path prev;
    explicit ScopedCwd(const std::filesystem::path& next)
        : prev(std::filesystem::current_path()) {
        std::filesystem::current_path(next);
    }
    ~ScopedCwd() {
        std::error_code ec;
        std::filesystem::current_path(prev, ec);
    }
};

void test_checkpoint_roundtrip_and_malformed_rejection() {
    energy_functions::set_parameters(-0.25, 5.0);
    set_reference_frame(ReferenceFrame::SquareZ2);
    const std::function<double(double)> pot = [](double) { return 0.0; };
    ReferenceSetup setup = make_reference_setup("square", 3, 1.0, 1.86602540378444, pot);

    const int nx = 4, ny = 4;
    std::vector<Point2D> pts = LatticeGenerator::generate_2d_lattice(nx, ny, 1.0, "square");
    const DomainInfo dom = compute_domain_size(pts);
    const DomainDimensions dims(dom.get_width(), dom.get_height());
    const std::array<double, 2> offsets = {1.0, 1.0};
    auto [orig_map, trans_map] = MeshGenerator::create_domain_maps(static_cast<int>(pts.size()), dims, offsets);
    auto [int_map, full_map] = create_dof_mapping_original(pts, 1e-5, true);

    alglib::real_1d_array x;
    x.setlength(2 * static_cast<int>(int_map.size()));
    map_points_to_solver_array(x, pts, int_map, static_cast<int>(int_map.size()));

    AdaptiveMesher mesher(Point2D(dims.size_x, dims.size_y), offsets, orig_map, trans_map, full_map, 1e-6, true);
    mesher.setUsePeriodicCopies(true);
    Eigen::Matrix2d F_ext;
    F_ext << 1.02, 0.08,
             0.00, 0.99;
    auto [elems, active] = mesher.createMesh(pts, x, F_ext, &setup.dndx);
    MTM_CHECK(!active.empty());

    // Populate plasticity & orientation metadata on an element
    Eigen::Matrix2d Fp_test;
    Fp_test << 1.0, 0.5,
               0.0, 1.0;
    elems[active[0]].setPlasticDeformationGradient(Fp_test);
    elems[active[0]].setCumulativePlasticSlip(0.42);
    elems[active[0]].setRemeshGeneration(3);
    Eigen::Matrix2d Q_test;
    Q_test << 0.0, -1.0,
              1.0,  0.0;
    elems[active[0]].setQOrient(Q_test);

    ConfigurationSaver::CheckpointData out;
    out.nx = nx;
    out.ny = ny;
    out.iteration = 17;
    out.current_alpha = 0.085;
    out.step_size = 0.005;
    out.alpha_end = 0.25;
    out.mode = "positive";
    out.seed = 99;
    out.enable_remeshing = true;
    out.F_ext = F_ext;
    out.F_stage1 << 1.01, -0.02, 0.0, 1.00;
    out.has_F_stage1 = true;
    out.has_gb_tangential_shift = true;
    out.gb_tangential_shift_a0 = 0.125;
    out.points = pts;
    out.elements = elems;
    out.active_elements = active;
    for (const auto& pt : pts) out.ref_points.push_back(pt.coord);

    const std::string pid_tag = std::to_string(static_cast<long long>(::getpid()));
    const std::filesystem::path tmp_root = std::filesystem::temp_directory_path();
    const std::string valid_path = (tmp_root / ("mtm_test_phase3_" + pid_tag + "_valid.chk")).string();
    ConfigurationSaver::saveCheckpoint(valid_path, out);

    ConfigurationSaver::CheckpointData in;
    MTM_CHECK(ConfigurationSaver::loadCheckpoint(valid_path, in, setup.dndx));
    MTM_CHECK(in.nx == out.nx && in.ny == out.ny);
    MTM_CHECK(in.iteration == out.iteration);
    MTM_CHECK_NEAR(in.current_alpha, out.current_alpha, 1e-12);
    MTM_CHECK((in.F_ext - out.F_ext).norm() < 1e-12);
    MTM_CHECK(in.has_F_stage1 && (in.F_stage1 - out.F_stage1).norm() < 1e-12);
    MTM_CHECK(in.has_gb_tangential_shift);
    MTM_CHECK_NEAR(in.gb_tangential_shift_a0, out.gb_tangential_shift_a0, 1e-12);
    MTM_CHECK(in.points.size() == out.points.size());
    MTM_CHECK(in.active_elements.size() == out.active_elements.size());
    MTM_CHECK(in.ref_points.size() == out.ref_points.size());
    MTM_CHECK(in.elements[active[0]].hasQOrient());
    MTM_CHECK((in.elements[active[0]].getPlasticDeformationGradient() - Fp_test).norm() < 1e-12);
    MTM_CHECK_NEAR(in.elements[active[0]].getCumulativePlasticSlip(), 0.42, 1e-12);

    // Malformed / corrupt checkpoints must be rejected cleanly (return false, no crash/OOM)
    const std::string bad_empty = (tmp_root / ("mtm_test_phase3_" + pid_tag + "_empty.chk")).string();
    const std::string bad_fext = (tmp_root / ("mtm_test_phase3_" + pid_tag + "_badfext.chk")).string();
    const std::string bad_elem = (tmp_root / ("mtm_test_phase3_" + pid_tag + "_badelem.chk")).string();
    const std::string bad_neg_nodes = (tmp_root / ("mtm_test_phase3_" + pid_tag + "_badnegnodes.chk")).string();
    const std::string bad_sparse_elem = (tmp_root / ("mtm_test_phase3_" + pid_tag + "_badsparseelem.chk")).string();
    { std::ofstream f(bad_empty); }
    {
        std::ofstream f(bad_fext);
        f << "nx 4\nny 4\nF_ext 1.0 0.0\n";
    }
    {
        std::ofstream f(bad_elem);
        f << "nx 4\nny 4\nreference_frame square\n"
          << "NODES 1\n0 0.0 0.0 0 0 0 1 0 0 1 1 0 0 1\n"
          << "ELEMENTS 1\n0 0 999999 0 0 0 0 0 0 0 0.5\n";
    }
    {
        std::ofstream f(bad_neg_nodes);
        f << "nx 4\nny 4\nreference_frame square\n"
          << "NODES -1\n";
    }
    {
        std::ofstream f(bad_sparse_elem);
        f << "nx 4\nny 4\nreference_frame square\n"
          << "NODES 3\n"
          << "0 0.0 0.0 0 0 0 1 0 0 1 1 0 0 1\n"
          << "1 1.0 0.0 0 0 0 1 0 0 1 1 0 0 1\n"
          << "2 0.0 1.0 0 0 0 1 0 0 1 1 0 0 1\n"
          << "ELEMENTS 1\n1500000 0 1 2 0 0 0 0 0 0 0.5\n";
    }

    ConfigurationSaver::CheckpointData bad_out;
    MTM_CHECK(!ConfigurationSaver::loadCheckpoint(bad_empty, bad_out, setup.dndx));
    MTM_CHECK(!ConfigurationSaver::loadCheckpoint(bad_fext, bad_out, setup.dndx));
    MTM_CHECK(!ConfigurationSaver::loadCheckpoint(bad_elem, bad_out, setup.dndx));
    MTM_CHECK(!ConfigurationSaver::loadCheckpoint(bad_neg_nodes, bad_out, setup.dndx));
    MTM_CHECK(!ConfigurationSaver::loadCheckpoint(bad_sparse_elem, bad_out, setup.dndx));

    std::error_code ec;
    std::filesystem::remove(valid_path, ec);
    std::filesystem::remove(bad_empty, ec);
    std::filesystem::remove(bad_fext, ec);
    std::filesystem::remove(bad_elem, ec);
    std::filesystem::remove(bad_neg_nodes, ec);
    std::filesystem::remove(bad_sparse_elem, ec);

    std::cout << "[PASS] Checkpoint round-trip parity & malformed checkpoint rejection verified." << std::endl;
}

void test_binary_vtk_structure_and_burgers_branch_cut() {
    MacroscopicGeometryConfig cfg;
    cfg.enabled = true;
    cfg.outer_shape = OuterDomainShapeType::Disk;
    cfg.disk_radius = 0.45;
    cfg.microstructure.mode = MicrostructureMode::Bicrystal;
    cfg.microstructure.gb_cx = 0.5;
    cfg.microstructure.gb_cy = 0.5;
    cfg.microstructure.gb_angle_deg = 0.0;
    // Straddle the +/-45 deg 4-fold symmetry branch cut!
    cfg.microstructure.theta1_deg = -44.9;
    cfg.microstructure.theta2_deg = +44.9;
    cfg.microstructure.min_seam_distance_a0 = 0.55;
    cfg.microstructure.seam_resolution = SeamOverlapResolution::MergeMidpoint;
    cfg.microstructure.max_gb_edge_a0 = 2.6;

    BoundaryZoneRule rim;
    rim.enabled = true;
    rim.region = BoundaryRegionType::OuterPerimeter;
    rim.kind = BoundaryConditionKind::AffineDeformation;
    rim.thickness_a0 = 2.0;
    cfg.boundary_rules = {rim};

    const double a0 = 1.0;
    auto [raw_pts, domain] = cfg.generateMicrostructureLattice("square", 24, 24, a0, 0.0, 3);
    cfg.setPhysicalBoundsFromPoints(raw_pts, a0);
    std::vector<Point2D> pts = cfg.carveLatticePoints(raw_pts, a0);
    MTM_CHECK(!pts.empty());

    std::vector<std::pair<int, int>> interior_map, full_map;
    std::vector<int> bc_role;
    std::vector<Eigen::Vector2d> bc_vel;
    cfg.buildBoundaryDOFs(pts, interior_map, full_map, bc_role, bc_vel);

    const std::array<double, 2> offsets = {a0, a0};
    auto [orig_map, trans_map] = MeshGenerator::create_domain_maps(pts.size(), domain, offsets);
    Point2D dims_pt(domain.size_x, domain.size_y);
    AdaptiveMesher mesher(dims_pt, offsets, orig_map, trans_map, full_map, 1e-6 * a0 * a0, false);
    mesher.setUsePeriodicCopies(false);
    AdaptiveMesher::setGlobalGeometryFilter(&cfg, &pts);

    alglib::real_1d_array x;
    const int n_vars = static_cast<int>(interior_map.size());
    x.setlength(2 * n_vars);
    map_points_to_solver_array(x, pts, interior_map, n_vars);

    std::function<double(double)> pot = square_energy;
    std::function<double(double)> dpot = square_energy_der;
    ReferenceSetup setup = make_reference_setup("square", 3, a0, 2.5, pot);
    auto [elems, active] = mesher.createMesh(pts, x, Eigen::Matrix2d::Identity(), &setup.dndx);
    AdaptiveMesher::setGlobalGeometryFilter(nullptr, nullptr);
    MTM_CHECK(!elems.empty());

    for (auto& el : elems) {
        el.set_dof_mapping(full_map);
        el.set_reference_mesh(pts);
        el.setExternalDeformation(Eigen::Matrix2d::Identity());
    }

    const Eigen::Matrix2d F_id = Eigen::Matrix2d::Identity();
    UserData ud(pts, elems, *setup.calc, pot, dpot, setup.zero, a0,
                F_id, interior_map, full_map, active, false);
    ud.macro_geom_ptr = &cfg;

    // 1. Verify no false Burgers defects across +/-44.9 deg branch cut inside either grain
    const DefectAnalysis::BurgersCircuitResult burgers = DefectAnalysis::computeBurgersCircuits(&ud);
    const double seam_x = cfg.x_min + 0.5 * cfg.Lx;
    size_t clean_checked = 0;
    for (size_t e = 0; e < elems.size(); ++e) {
        if (!elems[e].isInitialized()) continue;
        const int n0 = elems[e].getNodeIndex(0), n1 = elems[e].getNodeIndex(1), n2 = elems[e].getNodeIndex(2);
        if (pts[n0].grain_id == pts[n1].grain_id && pts[n1].grain_id == pts[n2].grain_id) {
            const double cx = (pts[n0].coord.x() + pts[n1].coord.x() + pts[n2].coord.x()) / 3.0;
            if (std::abs(cx - seam_x) > 3.0) {
                MTM_CHECK(burgers.element_burgers_mag[e] == 0.0);
                clean_checked++;
            }
        }
    }
    MTM_CHECK(clean_checked > 30);

    // 2. Write binary VTK + DefectAnalysis VTK in a clean PID-scoped temporary folder and verify structure
    const std::filesystem::path tmp_dir =
        std::filesystem::temp_directory_path() / ("mtm_test_phase3_" + std::to_string(static_cast<long long>(::getpid())) + "_vtk");
    std::error_code ec;
    std::filesystem::remove_all(tmp_dir, ec);
    std::filesystem::create_directories(tmp_dir / "vtk_defects");

    {
        ScopedCwd cwd(tmp_dir);
        const std::string vtk_main = "config_00000.vtk";
        ConfigurationSaver::writeToVTKFile(vtk_main, pts, elems, &ud, true, {}, 0.0);
        ConfigurationSaver::writeToVTK_DefectAnalysis(pts, elems, &ud, 0);

        auto verify_vtk = [](const std::filesystem::path& p) {
            MTM_CHECK(std::filesystem::exists(p));
            MTM_CHECK(std::filesystem::file_size(p) > 256);
            std::ifstream f(p, std::ios::binary);
            std::string bytes((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
            MTM_CHECK(bytes.find("# vtk DataFile") != std::string::npos);
            MTM_CHECK(bytes.find("UNSTRUCTURED_GRID") != std::string::npos);
            MTM_CHECK(bytes.find("CELLS ") != std::string::npos);
            MTM_CHECK(bytes.find("CELL_DATA ") != std::string::npos);
            MTM_CHECK(bytes.find("POINT_DATA ") != std::string::npos);
            MTM_CHECK(bytes.find("ElementBurgersMagnitude") != std::string::npos);
            MTM_CHECK(bytes.find("ElementBurgersVector") != std::string::npos);
            MTM_CHECK(bytes.find("SCALARS BurgersMagnitude float 1") != std::string::npos);
            MTM_CHECK(bytes.find("VECTORS BurgersVector float") != std::string::npos);
        };
        verify_vtk(tmp_dir / vtk_main);
        verify_vtk(tmp_dir / "vtk_defects" / "defects_00000.vtk");
    }

    std::filesystem::remove_all(tmp_dir, ec);
    std::cout << "[PASS] Binary VTK structure & +/-44.9 deg branch-cut Burgers invariance ("
              << clean_checked << " clean interior tris) verified." << std::endl;
}

void test_multistage_handoff_recarve_and_checkpoint_stiffness() {
    const std::filesystem::path base_tmp =
        std::filesystem::temp_directory_path() / ("mtm_test_workflow_" + std::to_string(static_cast<long long>(::getpid())));
    std::error_code ec;
    std::filesystem::remove_all(base_tmp, ec);
    const auto s1_dir = base_tmp / "stage1_pbc_shear";
    const auto s2_dir = base_tmp / "stage2_reverse";
    const auto s3_dir = base_tmp / "stage3_recarve";
    const auto s4_dir = base_tmp / "stage4_stiffness";
    std::filesystem::create_directories(s1_dir);
    std::filesystem::create_directories(s2_dir);
    std::filesystem::create_directories(s3_dir);
    std::filesystem::create_directories(s4_dir);

    set_reference_frame(ReferenceFrame::SquareZ2);
    energy_functions::set_parameters(-0.25, 5.0);

    // Stage 1: 6x6 square PBC shear 0 -> 0.04, guarantees checkpoints/final.chk
    {
        ScopedCwd cwd(s1_dir);
        ZanzottoLoadingConfig cfg;
        cfg.nx = 6; cfg.ny = 6;
        cfg.alpha_min = 0.0; cfg.alpha_max = 0.04; cfg.step_size = 0.02;
        cfg.seed = 42; cfg.enable_remeshing = false;
        cfg.checkpoint_interval = 0; cfg.save_final_checkpoint = true;
        cfg.compact_output = true; cfg.noise_level = 0.0;
        example_1_conti_zanzotto_loading(cfg);
    }
    const auto s1_chk = s1_dir / "checkpoints" / "final.chk";
    MTM_CHECK(std::filesystem::exists(s1_chk));

    // Stage 2: Chained handoff continuing cumulative alpha 0.04 -> 0.0 (reverse unload)
    {
        ScopedCwd cwd(s2_dir);
        ZanzottoLoadingConfig cfg;
        cfg.nx = 6; cfg.ny = 6;
        cfg.alpha_min = 0.04; cfg.alpha_max = 0.0; cfg.step_size = -0.02;
        cfg.seed = 42; cfg.enable_remeshing = false;
        cfg.init_checkpoint_path = s1_chk.string();
        cfg.reanchor_reference = false;
        cfg.checkpoint_interval = 0; cfg.save_final_checkpoint = true;
        cfg.compact_output = true; cfg.noise_level = 0.0;
        example_1_conti_zanzotto_loading(cfg);
    }
    const auto s2_chk = s2_dir / "checkpoints" / "final.chk";
    MTM_CHECK(std::filesystem::exists(s2_chk));

    // Stage 3: Mid-pipeline recarving a circular hole out of Stage 1 state with fixed bottom & shear top
    const auto geom_path = s3_dir / "recarve_geom.json";
    {
        std::ofstream gf(geom_path);
        gf << R"({"enabled":true,"preset_name":"recarve_hole","outer_shape":"rectangle",)"
           << R"("cutouts":[{"id":"c1","type":"circle","enabled":true,"cx":0.5,"cy":0.5,"rx":0.18,"ry":0.18}],)"
           << R"("boundary_rules":[)"
           << R"({"id":"b1","region":"bottom","kind":"fixed","enabled":true,"thickness_a0":1.2},)"
           << R"({"id":"b2","region":"top","kind":"affine","affine_mode":"simple_shear_x","enabled":true,"thickness_a0":1.2}],)"
           << R"("microstructure":{"mode":"single_crystal","pre_relax_gb":false,"relax_only":false}})";
    }
    {
        ScopedCwd cwd(s3_dir);
        ZanzottoLoadingConfig cfg;
        cfg.nx = 6; cfg.ny = 6;
        cfg.alpha_min = 0.0; cfg.alpha_max = 0.02; cfg.step_size = 0.02;
        cfg.bc = "fixed"; cfg.geometry_json = geom_path.string();
        cfg.init_checkpoint_path = s1_chk.string();
        cfg.reanchor_reference = true; cfg.recarve_geometry = true;
        cfg.enable_remeshing = false; cfg.checkpoint_interval = 0;
        cfg.save_final_checkpoint = true; cfg.compact_output = true; cfg.noise_level = 0.0;
        example_1_conti_zanzotto_loading(cfg);
    }
    const auto s3_chk = s3_dir / "checkpoints" / "final.chk";
    MTM_CHECK(std::filesystem::exists(s3_chk));
    {
        auto setup = make_reference_setup("square", 3, 1.0, 2.5, square_energy);
        ConfigurationSaver::CheckpointData c1, c3;
        MTM_CHECK(ConfigurationSaver::loadCheckpoint(s1_chk.string(), c1, setup.dndx));
        MTM_CHECK(ConfigurationSaver::loadCheckpoint(s3_chk.string(), c3, setup.dndx));
        MTM_CHECK(c3.points.size() < c1.points.size());
        MTM_CHECK(!c3.active_elements.empty());
    }

    // Stage 4: Tangent stiffness eigenmodes directly from Stage 2 checkpoint
    {
        ScopedCwd cwd(s4_dir);
        StiffnessShearConfig sc;
        sc.nx = 6; sc.ny = 6; sc.lattice_type = "square"; sc.potential_mode = 3;
        sc.bc = "periodic"; sc.beta = -0.25; sc.K = 5.0;
        sc.init_checkpoint_path = s2_chk.string();
        sc.single_alpha_only = true; sc.single_alpha = 0.0;
        sc.csv_output = "stiffness_chk.csv"; sc.json_output = "stiffness_chk.json";
        sc.fullscale_json_output = ""; sc.initial_mesh_json = "";
        StiffnessShearResults sr = runStiffnessShearStudy(sc);
        MTM_CHECK(!sr.points.empty());
        MTM_CHECK(std::isfinite(sr.points[0].lambda_min));
        MTM_CHECK(std::filesystem::exists(s4_dir / "stiffness_chk.json"));
    }

    // Verify FIXED_NODES mask round-trip through saveCheckpoint / loadCheckpoint
    {
        auto setup = make_reference_setup("square", 3, 1.0, 2.5, square_energy);
        ConfigurationSaver::CheckpointData src, dst;
        MTM_CHECK(ConfigurationSaver::loadCheckpoint(s1_chk.string(), src, setup.dndx));
        src.node_fixed_mask.assign(src.points.size(), 0);
        src.node_fixed_mask[0] = 1;
        src.node_fixed_mask[src.points.size() - 1] = 1;
        const auto mask_chk = base_tmp / "fixed_mask_roundtrip.chk";
        ConfigurationSaver::saveCheckpoint(mask_chk.string(), src);
        MTM_CHECK(ConfigurationSaver::loadCheckpoint(mask_chk.string(), dst, setup.dndx));
        MTM_CHECK(dst.node_fixed_mask.size() == src.points.size());
        MTM_CHECK(dst.node_fixed_mask[0] == 1 && dst.node_fixed_mask[src.points.size() - 1] == 1);
        MTM_CHECK(dst.node_fixed_mask[src.points.size() / 2] == 0);
    }

    // Verify compact_output suppresses VTK and intermediate checkpoints in Stage 1
    MTM_CHECK(!std::filesystem::exists(s1_dir / "vtk_output"));
    MTM_CHECK(!std::filesystem::exists(s1_dir / "checkpoints" / "checkpoint_00000.chk"));

    // Verify sheared PBC handoff with remeshing enabled keeps undeformed box & does not crash
    {
        const auto rem_dir = base_tmp / "stage2_pbc_remesh";
        std::filesystem::create_directories(rem_dir);
        ScopedCwd cwd(rem_dir);
        ZanzottoLoadingConfig cfg;
        cfg.nx = 6; cfg.ny = 6;
        cfg.alpha_min = 0.04; cfg.alpha_max = -0.04; cfg.step_size = -0.02;
        cfg.seed = 42; cfg.enable_remeshing = true;
        cfg.init_checkpoint_path = s1_chk.string();
        cfg.reanchor_reference = false;
        cfg.checkpoint_interval = 0; cfg.save_final_checkpoint = true;
        cfg.compact_output = true; cfg.noise_level = 0.0;
        example_1_conti_zanzotto_loading(cfg);
        MTM_CHECK(std::filesystem::exists(rem_dir / "checkpoints" / "final.chk"));
        MTM_CHECK(!std::filesystem::exists(rem_dir / "vtk_output"));
    }

    // Verify non-compact 3-step run with save_vtk_every=0 writes both step-0 and final-step VTKs
    {
        const auto vtk_dir = base_tmp / "noncompact_final_vtk";
        std::filesystem::create_directories(vtk_dir);
        ScopedCwd cwd(vtk_dir);
        ZanzottoLoadingConfig cfg;
        cfg.nx = 6; cfg.ny = 6;
        cfg.alpha_min = 0.0; cfg.alpha_max = 0.02; cfg.step_size = 0.01;
        cfg.seed = 42; cfg.enable_remeshing = false;
        cfg.save_vtk_every = 0;
        cfg.checkpoint_interval = 0; cfg.save_final_checkpoint = false;
        cfg.compact_output = false; cfg.noise_level = 0.0;
        example_1_conti_zanzotto_loading(cfg);
        MTM_CHECK(std::filesystem::exists(vtk_dir / "vtk_output" / "configuration_00000.vtk"));
        MTM_CHECK(std::filesystem::exists(vtk_dir / "vtk_output" / "configuration_00001.vtk"));
    }

    std::filesystem::remove_all(base_tmp, ec);
    std::cout << "[PASS] Multi-stage checkpoint handoff, recarving, and checkpoint stiffness eigenmodes verified." << std::endl;
}

} // namespace

void run_io_and_restart_tests() {
    test_checkpoint_roundtrip_and_malformed_rejection();
    test_binary_vtk_structure_and_burgers_branch_cut();
    test_multistage_handoff_recarve_and_checkpoint_stiffness();
}
