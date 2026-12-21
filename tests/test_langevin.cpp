#ifdef NDEBUG
#undef NDEBUG
#endif

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "test_macros.h"
#include "../include/defects/Defectanalysis.h"
#include "../include/experiments/common_simulation_helpers.h"
#include "../include/geometry/DomainDimensions.h"
#include "../include/geometry/DomainInfo.h"
#include "../include/geometry/LatticeGenerator.h"
#include "../include/geometry/MacroscopicGeometry.h"
#include "../include/interatomic/inter_atomic.h"
#include "../include/lattice_energy/EnergyFunctions.h"
#include "../include/lattice_energy/ReferenceFrame.h"
#include "../include/mesh/MeshGenerator.h"
#include "../include/mesh/Remesher.h"
#include "../include/optimization/LangevinIntegrator.h"
#include "../include/optimization/LatticeOptimizer.h"
#include "../include/optimization/PreconditionedLBFGS.h"

namespace {

struct LangTestSystem {
  ReferenceSetup setup;
  std::vector<Point2D> points;
  std::vector<ElementTriangle2D> elements;
  std::vector<size_t> active_elements;
  std::vector<std::pair<int, int>> interior_mapping;
  std::vector<std::pair<int, int>> full_mapping;
  std::vector<int> original_domain_map;
  std::vector<std::tuple<double, double>> translation_map;
  DomainDimensions domain_dims{0.0, 0.0};
  std::array<double, 2> offsets{0.0, 0.0};
  std::unique_ptr<AdaptiveMesher> mesher;
  alglib::real_1d_array x;
  Eigen::Matrix2d F_ext = Eigen::Matrix2d::Identity();
  double a0 = 1.0;
  std::function<double(double)> pot = [](double) { return 0.0; };
  std::function<double(double)> dpot = [](double) { return 0.0; };
  std::function<double(double)> d2pot = [](double) { return 0.0; };
};

LangTestSystem build_tri_pbc(int nx, int ny, const Eigen::Matrix2d& F_ext = Eigen::Matrix2d::Identity()) {
  LangTestSystem s;
  set_reference_frame(ReferenceFrame::SquareZ2);
  s.pot = lennard_jones_energy_v2;
  s.dpot = lennard_jones_energy_der_v2;
  s.d2pot = lennard_jones_energy_sder_v2;
  const double r_cut = 2.5;
  s.a0 = find_optimal_lattice_parameter(s.pot, "triangular", r_cut, s.dpot, s.d2pot);
  s.F_ext = F_ext;
  s.setup = make_reference_setup("triangular", 1, s.a0, r_cut, s.pot);
  s.points = LatticeGenerator::generate_2d_lattice(nx, ny, s.a0, "triangular");
  for (auto& pt : s.points) pt.coord = F_ext * pt.coord;
  const DomainInfo dom = compute_domain_size(s.points);
  s.domain_dims = DomainDimensions(dom.get_width(), dom.get_height());
  // Undo F_ext on domain_dims if deformed so domain_dims stays in reference coordinates
  if ((F_ext - Eigen::Matrix2d::Identity()).norm() > 1e-12) {
    auto ref_pts = LatticeGenerator::generate_2d_lattice(nx, ny, s.a0, "triangular");
    const DomainInfo rdom = compute_domain_size(ref_pts);
    s.domain_dims = DomainDimensions(rdom.get_width(), rdom.get_height());
  }
  s.offsets = {0.5 * s.a0, 0.5 * std::sqrt(3.0) * s.a0};
  const Point2D dom_pt(s.domain_dims.size_x, s.domain_dims.size_y);

  std::tie(s.original_domain_map, s.translation_map) =
      MeshGenerator::create_domain_maps(static_cast<int>(s.points.size()), s.domain_dims, s.offsets);
  std::tie(s.interior_mapping, s.full_mapping) =
      create_dof_mapping_original(s.points, 0.25 * s.a0, true);

  s.mesher = std::make_unique<AdaptiveMesher>(
      dom_pt, s.offsets, s.original_domain_map, s.translation_map,
      s.full_mapping, 1e-6 * s.a0 * s.a0, true);
  s.mesher->setUsePeriodicCopies(true);

  const int n_vars = static_cast<int>(s.interior_mapping.size());
  s.x.setlength(2 * n_vars);
  map_points_to_solver_array(s.x, s.points, s.interior_mapping, n_vars);
  std::tie(s.elements, s.active_elements) = s.mesher->createMesh(s.points, s.x, F_ext, &s.setup.dndx);
  for (auto& el : s.elements) {
    el.set_reference_mesh(s.points);
    el.set_dof_mapping(s.full_mapping);
    el.setExternalDeformation(F_ext);
  }
  return s;
}

void test_harmonic_equipartition(bool preconditioned) {
  auto sys = build_tri_pbc(10, 10);
  const int n = static_cast<int>(sys.interior_mapping.size());
  UserData ud(sys.points, sys.elements, *sys.setup.calc, sys.pot, sys.dpot,
              sys.setup.zero, sys.a0, sys.F_ext, sys.interior_mapping,
              sys.full_mapping, sys.active_elements, true);
  ud.second_derivative_function = &sys.d2pot;

  // Baseline energy & COM
  double E0 = 0.0;
  alglib::real_1d_array g0;
  g0.setlength(2 * n);
  minimize_energy_with_triangles(sys.x, E0, g0, &ud);
  double com_x0 = 0.0, com_y0 = 0.0;
  for (int i = 0; i < n; ++i) {
    com_x0 += sys.x[i];
    com_y0 += sys.x[n + i];
  }
  com_x0 /= n;
  com_y0 /= n;

  LangevinOptions opts;
  opts.kBT = 1e-4;
  opts.dt = preconditioned ? 2.5e-4 : 5e-4;
  opts.preconditioned = preconditioned;
  opts.precond_shift_rel = 0.05;
  opts.use_mala = true;
  opts.remesh_check_every = 0; // harmonic test: keep fixed topology
  opts.full_remesh_every = 0;
  opts.seed = preconditioned ? 1234 : 5678;

  LangevinIntegrator integrator(opts);
  const int warmup = preconditioned ? 1000 : 2500;
  const int sample = 4000;
  double sum_dE = 0.0;
  int accepted = 0;
  int flips = 0;

  auto sum = integrator.run(sys.x, &ud, nullptr, warmup + sample,
                            [&](int s_idx, double, const LangevinStepStats& st) {
                              if (st.accepted) ++accepted;
                              flips += st.flips;
                              if (s_idx > warmup) {
                                sum_dE += (st.energy - E0);
                              }
                            });

  double com_x1 = 0.0, com_y1 = 0.0;
  for (int i = 0; i < n; ++i) {
    com_x1 += sys.x[i];
    com_y1 += sys.x[n + i];
  }
  com_x1 /= n;
  com_y1 /= n;

  const double com_drift = std::hypot(com_x1 - com_x0, com_y1 - com_y0);
  const double mean_dE = sum_dE / static_cast<double>(sample);
  const double ratio = mean_dE / ((n - 1) * opts.kBT);
  const double acc_rate = static_cast<double>(accepted) / (warmup + sample);

  std::cout << "  [FDT " << (preconditioned ? "Laplacian" : "Plain")
            << "] ratio=<dE>/((N-1)kBT)=" << ratio
            << ", acc=" << acc_rate
            << ", minDet=" << sum.min_det_F_seen
            << ", comDrift=" << com_drift << std::endl;

  MTM_CHECK(std::isfinite(ratio));
  MTM_CHECK(flips == 0);
  MTM_CHECK(sum.min_det_F_seen > 0.5);
  MTM_CHECK(acc_rate > 0.65);
  MTM_CHECK(com_drift < 1e-11);
  MTM_CHECK(ratio > 0.70 && ratio < 1.30);
}

void test_laplacian_elastic_speedup() {
  auto run_decay = [](bool preconditioned) {
    auto sys = build_tri_pbc(24, 24);
    const int n = static_cast<int>(sys.interior_mapping.size());
    const double Ly = sys.domain_dims.size_y + sys.offsets[1];
    for (int i = 0; i < n; ++i) {
      const double y = sys.x[n + i];
      sys.x[i] += 0.08 * sys.a0 * std::sin(2.0 * M_PI * y / Ly);
    }
    UserData ud(sys.points, sys.elements, *sys.setup.calc, sys.pot, sys.dpot,
                sys.setup.zero, sys.a0, sys.F_ext, sys.interior_mapping,
                sys.full_mapping, sys.active_elements, true);
    ud.second_derivative_function = &sys.d2pot;

    alglib::real_1d_array g;
    g.setlength(2 * n);
    double E_start = 0.0;
    minimize_energy_with_triangles(sys.x, E_start, g, &ud);

    LangevinOptions opts;
    opts.kBT = 0.0;
    opts.dt = 2e-4;
    opts.preconditioned = preconditioned;
    opts.precond_shift_rel = 0.05;
    opts.use_mala = false;
    opts.remesh_check_every = 0;
    opts.full_remesh_every = 0;
    LangevinIntegrator integrator(opts);
    auto summary = integrator.run(sys.x, &ud, nullptr, 80);
    return std::make_pair(E_start, summary.final_energy);
  };

  const auto [E0_plain, E1_plain] = run_decay(false);
  const auto [E0_lap, E1_lap] = run_decay(true);
  const double drop_plain = E0_plain - E1_plain;
  const double drop_lap = E0_lap - E1_lap;
  const double speedup = drop_lap / std::max(1e-12, drop_plain);

  std::cout << "  [Precond Speedup] drop_plain=" << drop_plain
            << ", drop_lap=" << drop_lap
            << ", ratio=" << speedup << "x" << std::endl;

  MTM_CHECK(drop_plain > 0.0);
  MTM_CHECK(drop_lap > 5.0 * drop_plain);
}

void test_periodic_lawson_edge_flips() {
  // Start from an identity triangular mesh, then apply a large shear (F12 = 0.70)
  // WITHOUT rebuilding CGAL so many quads violate Delaunay incircle!
  auto sys = build_tri_pbc(12, 12);
  const int n = static_cast<int>(sys.interior_mapping.size());
  Eigen::Matrix2d F_shear;
  F_shear << 1.0, 0.70,
             0.0, 1.0;

  for (int i = 0; i < n; ++i) {
    Eigen::Vector2d p(sys.x[i], sys.x[n + i]);
    p = F_shear * p;
    sys.x[i] = p.x();
    sys.x[n + i] = p.y();
  }
  map_solver_array_to_points(sys.x, sys.points, sys.interior_mapping, n);
  for (auto& el : sys.elements) {
    el.setExternalDeformation(F_shear);
    el.calculate_deformation_gradient(sys.x);
    el.calculateCurrentArea(sys.x);
  }

  const int flips1 = performLocalDelaunayFlips(
      sys.elements, sys.active_elements, sys.points, sys.x,
      F_shear, sys.setup.dndx, sys.domain_dims, sys.offsets, true, 0.05, 16);
  const int flips2 = performLocalDelaunayFlips(
      sys.elements, sys.active_elements, sys.points, sys.x,
      F_shear, sys.setup.dndx, sys.domain_dims, sys.offsets, true, 0.05, 8);

  UserData ud_flip(sys.points, sys.elements, *sys.setup.calc, sys.pot, sys.dpot,
                   sys.setup.zero, sys.a0, F_shear, sys.interior_mapping,
                   sys.full_mapping, sys.active_elements, true);
  ud_flip.second_derivative_function = &sys.d2pot;
  const double min_det_flip = computeMinActiveDetF(sys.x, ud_flip);
  double E_flip = 0.0;
  alglib::real_1d_array g_tmp;
  g_tmp.setlength(2 * n);
  minimize_energy_with_triangles(sys.x, E_flip, g_tmp, &ud_flip);

  // Compare against fresh CGAL rebuild on the exact same sheared coordinates
  auto [cgal_elems, cgal_active] = sys.mesher->createMesh(sys.points, sys.x, F_shear, &sys.setup.dndx);
  for (auto& el : cgal_elems) {
    el.set_reference_mesh(sys.points);
    el.set_dof_mapping(sys.full_mapping);
    el.setExternalDeformation(F_shear);
  }
  UserData ud_cgal(sys.points, cgal_elems, *sys.setup.calc, sys.pot, sys.dpot,
                   sys.setup.zero, sys.a0, F_shear, sys.interior_mapping,
                   sys.full_mapping, cgal_active, true);
  ud_cgal.second_derivative_function = &sys.d2pot;
  double E_cgal = 0.0;
  minimize_energy_with_triangles(sys.x, E_cgal, g_tmp, &ud_cgal);

  std::cout << "  [Lawson Flip] flips1=" << flips1
            << ", flips2=" << flips2
            << ", minDet=" << min_det_flip
            << ", E_flip=" << E_flip
            << ", E_cgal=" << E_cgal
            << ", diff=" << std::abs(E_flip - E_cgal) << std::endl;

  MTM_CHECK(flips1 > 0);
  MTM_CHECK(flips2 == 0);
  MTM_CHECK(min_det_flip > 0.05);
  MTM_CHECK_NEAR(E_flip, E_cgal, 1e-8);
}

void test_subgrain_network_generator(const std::string& lattice_type) {
  auto build_case = [&](bool with_hagb) {
    MacroscopicGeometryConfig geom;
    geom.enabled = true;
    geom.microstructure.mode = MicrostructureMode::SubgrainNetwork;
    geom.microstructure.subgrain_with_hagb = with_hagb;
    geom.microstructure.subgrain_hex_nx = 2;
    geom.microstructure.subgrain_hex_ny = 2;
    geom.microstructure.subgrain_misorientation_deg = 2.5;
    geom.microstructure.subgrain_interior_patches = 2;
    geom.microstructure.subgrain_patch_radius_a0 = 2.5;
    geom.microstructure.subgrain_patch_angle_deg = 2.5;
    geom.microstructure.random_seed = 42;
    MTM_CHECK(geom.isPeriodicMicrostructure());

    set_reference_frame(ReferenceFrame::SquareZ2);
    const bool is_tri = (lattice_type == "triangular");
    const int pmode = is_tri ? 1 : 3;
    const double r_cut = 2.5;
    std::function<double(double)> pot = [](double) { return 0.0; };
    std::function<double(double)> dpot = [](double) { return 0.0; };
    std::function<double(double)> d2pot = [](double) { return 0.0; };
    double a0 = 1.0;
    if (is_tri) {
      pot = lennard_jones_energy_v2;
      dpot = lennard_jones_energy_der_v2;
      d2pot = lennard_jones_energy_sder_v2;
      a0 = find_optimal_lattice_parameter(pot, lattice_type, r_cut, dpot, d2pot);
    } else {
      energy_functions::set_parameters(-0.25, 5.0);
    }
    auto setup = make_reference_setup(lattice_type, pmode, a0, r_cut, pot);

    auto [points, dims] = geom.generateMicrostructureLattice(lattice_type, 40, 40, a0, 0.0, pmode);
    const std::array<double, 2> offsets = (lattice_type == "triangular")
        ? std::array<double, 2>{0.5 * a0, 0.5 * std::sqrt(3.0) * a0}
        : std::array<double, 2>{a0, a0};
    const Point2D dom_pt(dims.size_x, dims.size_y);

    auto [omap, tmap] = MeshGenerator::create_domain_maps(static_cast<int>(points.size()), dims, offsets);
    auto [imap, fmap] = create_dof_mapping_original(points, 0.25 * a0, true);
    const int n_vars = static_cast<int>(imap.size());
    AdaptiveMesher mesher(dom_pt, offsets, omap, tmap, fmap, 1e-6 * a0 * a0, true);
    mesher.setUsePeriodicCopies(true);

    alglib::real_1d_array x;
    x.setlength(2 * n_vars);
    map_points_to_solver_array(x, points, imap, n_vars);
    const Eigen::Matrix2d I = Eigen::Matrix2d::Identity();
    auto [elements, active] = mesher.createMesh(points, x, I, &setup.dndx);
    for (auto& el : elements) {
      el.set_reference_mesh(points);
      el.set_dof_mapping(fmap);
      el.setExternalDeformation(I);
    }

    UserData ud(points, elements, *setup.calc, pot, dpot, setup.zero,
                a0, I, imap, fmap, active, true);
    ud.second_derivative_function = &d2pot;

    const double min_det = computeMinActiveDetF(x, ud);
    const auto burgers = DefectAnalysis::computeBurgersCircuits(&ud);
    double E0 = 0.0;
    alglib::real_1d_array g;
    g.setlength(2 * n_vars);
    minimize_energy_with_triangles(x, E0, g, &ud);

    return std::make_tuple(dims.size_x + offsets[0], dims.size_y + offsets[1],
                           points.size(), min_det, burgers.num_dislocations, E0);
  };

  const auto [lx_h, ly_h, n_h, md_h, d_h, e_h] = build_case(true);
  const auto [lx_n, ly_n, n_n, md_n, d_n, e_n] = build_case(false);

  std::cout << "  [Subgrain " << lattice_type << "] "
            << "HAGB(N=" << n_h << ", minDet=" << md_h << ", disloc=" << d_h << ", E=" << e_h << ") vs "
            << "noHAGB(N=" << n_n << ", minDet=" << md_n << ", disloc=" << d_n << ", E=" << e_n << ")"
            << std::endl;

  MTM_CHECK_NEAR(lx_h, lx_n, 1e-10);
  MTM_CHECK_NEAR(ly_h, ly_n, 1e-10);
  MTM_CHECK(md_h > 0.05 && md_n > 0.05);
  MTM_CHECK(e_h > e_n);
}

} // namespace

void run_langevin_tests() {
  std::cout << "Running Overdamped Langevin, Lawson flip, and SubgrainNetwork tests..." << std::endl;
  test_harmonic_equipartition(false);
  test_harmonic_equipartition(true);
  test_laplacian_elastic_speedup();
  test_periodic_lawson_edge_flips();
  test_subgrain_network_generator("triangular");
  test_subgrain_network_generator("square");
  std::cout << "[PASS] All Langevin / Lawson / SubgrainNetwork tests passed." << std::endl;
}
