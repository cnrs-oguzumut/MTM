#include "../../include/experiments/langevin_study.h"

#include "../../include/defects/Defectanalysis.h"
#include "../../include/experiments/common_simulation_helpers.h"
#include "../../include/geometry/DomainDimensions.h"
#include "../../include/geometry/DomainInfo.h"
#include "../../include/geometry/LatticeGenerator.h"
#include "../../include/geometry/MacroscopicGeometry.h"
#include "../../include/interatomic/inter_atomic.h"
#include "../../include/lattice_energy/EnergyFunctions.h"
#include "../../include/lattice_energy/ReferenceFrame.h"
#include "../../include/mesh/MeshGenerator.h"
#include "../../include/mesh/Remesher.h"
#include "../../include/optimization/LatticeOptimizer.h"
#include "../../include/optimization/PreconditionedLBFGS.h"
#include "../../include/output/configuration_saver.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

namespace {

struct SnapshotMetrics {
  double energy = 0.0;
  int num_dislocations = 0;
  double mean_abs_misorient_deg = 0.0;
  double std_orient_deg = 0.0;
  double disorder_frac = 0.0;
};

SnapshotMetrics evaluateSnapshotMetrics(const UserData& ud, double ref_theta_deg) {
  SnapshotMetrics m;
  double total_area = 0.0;
  double disorder_area = 0.0;
  double sum_abs_w = 0.0;
  double sum_phi = 0.0;
  double sum_phi2 = 0.0;
  double ok_area = 0.0;
  const double sym = ConfigurationSaver::latticeSymmetryDeg();

  for (size_t e_idx : ud.active_elements) {
    const auto& el = ud.elements[e_idx];
    if (!el.isInitialized()) continue;
    const auto smp = ConfigurationSaver::measureLatticeOrientation(el, ud.points);
    if (!smp.valid) continue;
    total_area += smp.area;
    if (smp.distortion > 0.15) {
      disorder_area += smp.area;
    }
    if (smp.recognized) {
      const double rel = ConfigurationSaver::wrapToSymmetry(smp.phi_deg - ref_theta_deg, sym);
      sum_abs_w += smp.area * std::abs(rel);
      sum_phi += smp.area * rel;
      sum_phi2 += smp.area * rel * rel;
      ok_area += smp.area;
    }
  }
  if (total_area > 1e-12) {
    m.disorder_frac = disorder_area / total_area;
  }
  if (ok_area > 1e-12) {
    const double mean = sum_phi / ok_area;
    const double var = std::max(0.0, sum_phi2 / ok_area - mean * mean);
    m.mean_abs_misorient_deg = sum_abs_w / ok_area;
    m.std_orient_deg = std::sqrt(var);
  }
  const auto burgers = DefectAnalysis::computeBurgersCircuits(&ud);
  m.num_dislocations = burgers.num_dislocations;
  return m;
}

} // namespace

void run_langevin_annealing_study(const LangevinStudyConfig& cfg) {
  int nx = cfg.nx;
  int ny = cfg.ny;
  const std::string& lattice_type = cfg.lattice_type;
  const int potential_mode = cfg.potential_mode;

  if (nx <= 0 || ny <= 0) {
    std::cerr << "[Langevin] Error: nx and ny must be positive." << std::endl;
    std::exit(EXIT_FAILURE);
  }
  if (lattice_type == "triangular" && (ny % 2 != 0)) {
    ++ny;
    std::cout << "[Langevin] Adjusted ny to even value " << ny << " for periodic triangular lattice.\n";
  }

  // Potential setup (matches zanzotto_examples.cpp)
  std::function<double(double)> potential_func;
  std::function<double(double)> potential_func_der;
  std::function<double(double)> potential_func_sder;
  double a0 = 1.0;
  double r_cutoff = 2.5;

  if (potential_mode == 3) {
    energy_functions::set_parameters(cfg.beta, cfg.bulk_K);
    a0 = (lattice_type == "triangular") ? std::pow(4.0 / 3.0, 0.25) : 1.0;
    potential_func = square_energy;
    potential_func_der = square_energy_der;
    potential_func_sder = square_energy_der;
  } else if (potential_mode == 1) {
    potential_func = lennard_jones_energy_v2;
    potential_func_der = lennard_jones_energy_der_v2;
    potential_func_sder = lennard_jones_energy_sder_v2;
    r_cutoff = 2.5;
    a0 = find_optimal_lattice_parameter(potential_func, lattice_type, r_cutoff, potential_func_der, potential_func_sder);
  } else if (potential_mode == 2) {
    potential_func = lennard_jones_energy_v3;
    potential_func_der = lennard_jones_energy_der_v3;
    potential_func_sder = lennard_jones_energy_sder_v3;
    r_cutoff = 1.86602540378444;
    a0 = find_optimal_lattice_parameter(potential_func, lattice_type, r_cutoff, potential_func_der, potential_func_sder);
  } else if (potential_mode == 4) {
    potential_func = square_energy;
    potential_func_der = square_energy_der;
    potential_func_sder = square_energy_sder;
    r_cutoff = 2.5;
    a0 = find_optimal_lattice_parameter(potential_func, lattice_type, r_cutoff, potential_func_der, potential_func_sder);
  } else {
    std::cerr << "[Langevin] Error: unknown potential_mode=" << potential_mode << std::endl;
    std::exit(EXIT_FAILURE);
  }

  ReferenceSetup ref_setup = make_reference_setup(lattice_type, potential_mode, a0, r_cutoff, potential_func);
  const Eigen::Matrix<double, 3, 2>& dndx = ref_setup.dndx;
  const double element_area = ElementTriangle2D::referenceElementArea(dndx);
  const double zero = ref_setup.zero;
  BaseLatticeCalculator& calculator = *ref_setup.calc;
  const std::array<double, 2> offsets = (lattice_type == "triangular")
      ? std::array<double, 2>{0.5 * a0, 0.5 * std::sqrt(3.0) * a0}
      : std::array<double, 2>{a0, a0};

  ConfigurationSaver::setReferenceRotationDeg(0.0);

  MacroscopicGeometryConfig macro_geom;
  bool has_custom_geom = false;
  if (!cfg.geometry_json.empty()) {
    if (MacroscopicGeometryConfig::loadFromJSON(cfg.geometry_json, macro_geom) && macro_geom.enabled) {
      has_custom_geom = true;
    } else {
      std::cerr << "[Langevin] Warning: failed to load geometry JSON '" << cfg.geometry_json << "'.\n";
    }
  }

  std::vector<Point2D> points;
  DomainDimensions domain_dims(0.0, 0.0);
  double ref_theta_deg = 0.0;
  Eigen::Matrix2d F_ext = Eigen::Matrix2d::Identity();
  ConfigurationSaver::CheckpointData init_chk;
  bool has_init_chk = false;

  if (!cfg.init_checkpoint_path.empty()) {
    if (!ConfigurationSaver::loadCheckpoint(cfg.init_checkpoint_path, init_chk, dndx)) {
      std::cerr << "[Langevin] Fatal: could not load checkpoint " << cfg.init_checkpoint_path << std::endl;
      std::exit(EXIT_FAILURE);
    }
    has_init_chk = true;
    points = init_chk.points;
    if (std::abs(init_chk.F_ext.determinant()) > 1e-8) {
      F_ext = init_chk.F_ext;
    }
    if (has_custom_geom && macro_geom.microstructure.mode == MicrostructureMode::SubgrainNetwork) {
      for (const auto& pt : points) {
        if (pt.grain_id == 1) {
          ref_theta_deg = pt.grain_theta_deg;
          break;
        }
      }
    }
    bool recovered_ref_dims = false;
    if (has_custom_geom && macro_geom.isPeriodicMicrostructure()) {
      auto [ref_pts, ref_dims] = macro_geom.generateMicrostructureLattice(
          lattice_type, nx, ny, a0, 0.0, potential_mode);
      if (ref_pts.size() == points.size()) {
        domain_dims = ref_dims;
        recovered_ref_dims = true;
      }
    }
    if (!recovered_ref_dims) {
      const int ref_nx = (init_chk.nx > 0) ? init_chk.nx : nx;
      const int ref_ny = (init_chk.ny > 0) ? init_chk.ny : ny;
      auto ref_pts = LatticeGenerator::generate_2d_lattice(ref_nx, ref_ny, a0, lattice_type);
      if (ref_pts.size() == points.size()) {
        DomainInfo ref_dom = compute_domain_size(ref_pts);
        domain_dims = DomainDimensions(ref_dom.get_width(), ref_dom.get_height());
        recovered_ref_dims = true;
      }
    }
    if (!recovered_ref_dims) {
      if (std::abs(F_ext.determinant()) > 1e-8) {
        const Eigen::Matrix2d F_inv = F_ext.inverse();
        std::vector<Point2D> undef_pts = points;
        for (auto& pt : undef_pts) pt.coord = F_inv * pt.coord;
        DomainInfo undef_dom = compute_domain_size(undef_pts);
        domain_dims = DomainDimensions(undef_dom.get_width(), undef_dom.get_height());
      } else {
        DomainInfo dom = compute_domain_size(points);
        domain_dims = DomainDimensions(dom.get_width(), dom.get_height());
      }
    }
  } else if (has_custom_geom && macro_geom.microstructure.mode != MicrostructureMode::SingleCrystal) {
    auto [pts, dims] = macro_geom.generateMicrostructureLattice(
        lattice_type, nx, ny, a0, 0.0, potential_mode);
    points = std::move(pts);
    domain_dims = dims;
    if (macro_geom.microstructure.mode == MicrostructureMode::SubgrainNetwork) {
      for (const auto& pt : points) {
        if (pt.grain_id == 1) {
          ref_theta_deg = pt.grain_theta_deg;
          break;
        }
      }
    }
  } else {
    points = LatticeGenerator::generate_2d_lattice(nx, ny, a0, lattice_type);
    DomainInfo dom = compute_domain_size(points);
    domain_dims = DomainDimensions(dom.get_width(), dom.get_height());
  }

  const bool pbc = true;
  const Point2D domain_dims_point(domain_dims.size_x, domain_dims.size_y);

  auto [original_domain_map, translation_map] =
      MeshGenerator::create_domain_maps(static_cast<int>(points.size()), domain_dims, offsets);
  auto [interior_mapping, full_mapping] =
      create_dof_mapping_original(points, 0.25 * a0, pbc);
  const int n_vars = static_cast<int>(interior_mapping.size());

  AdaptiveMesher mesher(domain_dims_point, offsets, original_domain_map,
                        translation_map, full_mapping, 1e-6 * a0 * a0, pbc);
  mesher.setUsePeriodicCopies(pbc);
  AdaptiveMesher::setGlobalGeometryFilter(nullptr, nullptr);

  alglib::real_1d_array x;
  x.setlength(2 * n_vars);
  map_points_to_solver_array(x, points, interior_mapping, n_vars);

  std::vector<ElementTriangle2D> elements;
  std::vector<size_t> active_elements;
  if (has_init_chk && !init_chk.active_elements.empty()) {
    for (size_t e : init_chk.active_elements) {
      if (e >= init_chk.elements.size()) continue;
      active_elements.push_back(elements.size());
      elements.push_back(init_chk.elements[e]);
    }
    for (auto& el : elements) {
      el.set_shape_derivatives(dndx);
      el.setReferenceArea(element_area);
      el.set_dof_mapping(full_mapping);
      el.set_reference_mesh(points);
      el.setExternalDeformation(F_ext);
    }
  } else {
    auto [mesh_elems, mesh_active] = mesher.createMesh(points, x, F_ext, &dndx);
    elements = std::move(mesh_elems);
    active_elements = std::move(mesh_active);
    for (auto& el : elements) {
      el.set_reference_mesh(points);
      el.set_dof_mapping(full_mapping);
      el.setExternalDeformation(F_ext);
    }
  }

  UserData userData(points, elements, calculator, potential_func, potential_func_der,
                    zero, a0, F_ext, interior_mapping, full_mapping, active_elements, true);
  userData.second_derivative_function = &potential_func_sder;

  // Stage-1 athermal pre-relaxation so the Langevin trajectory starts from mechanical equilibrium
  if (cfg.pre_relax_passes > 0) {
    PreconditionedLBFGSOptions pre_opts;
    pre_opts.type = LBFGSPreconditioner::Laplacian;
    pre_opts.grad_tol = 1e-5;
    pre_opts.maxits = 400;
    pre_opts.verbose = false;
    PreconditionedLBFGS pre_opt(pre_opts);
    pre_opt.optimize(x, &userData);
    map_solver_array_to_points(x, points, interior_mapping, n_vars);

    if (cfg.enable_remeshing) {
      int has_changes = 0;
      perform_remeshing_loop_reduction(
          x, &userData, {}, {}, F_ext, dndx, offsets, original_domain_map,
          translation_map, domain_dims_point, has_changes,
          cfg.pre_relax_passes, element_area, pbc, true);
      map_solver_array_to_points(x, points, interior_mapping, n_vars);
      for (auto& el : userData.elements) {
        el.set_reference_mesh(userData.points);
        el.set_dof_mapping(userData.full_mapping);
        el.setExternalDeformation(F_ext);
      }
    }
  }

  std::cout << "======================================================================\n"
            << "[Langevin Study] atoms=" << points.size()
            << " | lattice=" << lattice_type
            << " | potential_mode=" << potential_mode
            << " | a0=" << std::fixed << std::setprecision(6) << a0 << "\n"
            << "  box=" << (domain_dims.size_x + offsets[0]) << " x " << (domain_dims.size_y + offsets[1])
            << " | kBT=" << cfg.langevin.kBT
            << " | dt=" << cfg.langevin.dt
            << " | steps=" << cfg.langevin.num_steps
            << " | precond=" << (cfg.langevin.preconditioned ? "laplacian" : "none")
            << " | mala=" << (cfg.langevin.use_mala ? "on" : "off")
            << " | ref_theta=" << ref_theta_deg << " deg\n"
            << "======================================================================\n";

  std::filesystem::create_directories("vtk_output");
  std::filesystem::create_directories("checkpoints");
  std::ofstream log_file("langevin_log.csv");
  log_file << "Step,Tau,EnergyLive,EnergyQuenched,MinDetF,Accepted,Halvings,Flips,FullRemesh,"
              "Dislocations,MeanAbsMisorientDeg,StdOrientDeg,DisorderFrac,GradRMS\n";

  PeriodicMeshContext mesh_ctx;
  mesh_ctx.mesher = cfg.enable_remeshing ? &mesher : nullptr;
  mesh_ctx.dndx = dndx;
  mesh_ctx.domain_dims = domain_dims;
  mesh_ctx.offsets = offsets;
  mesh_ctx.F_ext = F_ext;
  mesh_ctx.pbc = pbc;

  PreconditionedLBFGSOptions q_opts;
  q_opts.type = LBFGSPreconditioner::Laplacian;
  q_opts.grad_tol = 1e-5;
  q_opts.maxits = 150;
  q_opts.verbose = false;

  int vtk_idx = 0;
  auto recordSnapshot = [&](int step, double tau, const LangevinStepStats& st, bool write_vtk) {
    alglib::real_1d_array grad_tmp;
    grad_tmp.setlength(2 * n_vars);
    double E_live = 0.0;
    minimize_energy_with_triangles(x, E_live, grad_tmp, &userData);

    SnapshotMetrics metrics;
    if (cfg.quench_snapshots) {
      std::vector<Point2D> pts_q = userData.points;
      map_solver_array_to_points(x, pts_q, interior_mapping, n_vars);
      std::vector<ElementTriangle2D> elems_q = userData.elements;
      std::vector<size_t> active_q = userData.active_elements;
      alglib::real_1d_array x_q;
      x_q.setlength(2 * n_vars);
      for (int i = 0; i < 2 * n_vars; ++i) x_q[i] = x[i];
      for (auto& el : elems_q) {
        el.set_reference_mesh(pts_q);
        el.set_dof_mapping(full_mapping);
        el.setExternalDeformation(F_ext);
      }
      UserData ud_q(pts_q, elems_q, calculator, potential_func, potential_func_der,
                    zero, a0, F_ext, interior_mapping, full_mapping, active_q, true);
      ud_q.second_derivative_function = &potential_func_sder;
      PreconditionedLBFGS q_opt(q_opts);
      const auto rep = q_opt.optimize(x_q, &ud_q);
      map_solver_array_to_points(x_q, pts_q, interior_mapping, n_vars);
      metrics = evaluateSnapshotMetrics(ud_q, ref_theta_deg);
      metrics.energy = rep.energy;

      if (write_vtk && !cfg.compact_output) {
        ConfigurationSaver::writeToVTK(pts_q, elems_q, &ud_q, vtk_idx++, true, {}, tau);
      }
    } else {
      map_solver_array_to_points(x, userData.points, interior_mapping, n_vars);
      metrics = evaluateSnapshotMetrics(userData, ref_theta_deg);
      metrics.energy = E_live;
      if (write_vtk && !cfg.compact_output) {
        ConfigurationSaver::writeToVTK(userData.points, userData.elements, &userData, vtk_idx++, true, {}, tau);
      }
    }

    log_file << step << ","
             << std::scientific << std::setprecision(6) << tau << ","
             << E_live << ","
             << metrics.energy << ","
             << std::fixed << std::setprecision(5) << st.min_det_F << ","
             << (st.accepted ? 1 : 0) << ","
             << st.halvings << ","
             << st.flips << ","
             << (st.full_remesh ? 1 : 0) << ","
             << metrics.num_dislocations << ","
             << metrics.mean_abs_misorient_deg << ","
             << metrics.std_orient_deg << ","
             << metrics.disorder_frac << ","
             << std::scientific << std::setprecision(4) << st.grad_rms << "\n";
    log_file.flush();

    std::cout << "[Langevin] step " << std::setw(6) << step << "/" << cfg.langevin.num_steps
              << " | tau=" << std::fixed << std::setprecision(3) << tau
              << " | E_live=" << std::scientific << std::setprecision(5) << E_live
              << " | E_q=" << metrics.energy
              << " | disloc=" << metrics.num_dislocations
              << " | |dtheta|=" << std::fixed << std::setprecision(3) << metrics.mean_abs_misorient_deg << "°"
              << " | disorder=" << std::setprecision(4) << metrics.disorder_frac
              << " | minDet=" << std::setprecision(3) << st.min_det_F
              << " | flips=" << st.flips << std::endl;
  };

  // Step 0 snapshot
  {
    LangevinStepStats s0;
    s0.min_det_F = computeMinActiveDetF(x, userData);
    recordSnapshot(0, 0.0, s0, true);
  }

  LangevinIntegrator integrator(cfg.langevin);
  int window_flips = 0;
  int window_halvings = 0;
  bool window_full_remesh = false;

  const auto summary = integrator.run(
      x, &userData, &mesh_ctx, cfg.langevin.num_steps,
      [&](int step, double tau, const LangevinStepStats& st) {
        window_flips += st.flips;
        window_halvings += st.halvings;
        window_full_remesh = window_full_remesh || st.full_remesh;
        const bool do_log = (cfg.log_every > 0 && (step % cfg.log_every) == 0) ||
                            (step == cfg.langevin.num_steps);
        const bool do_vtk = (cfg.save_vtk_every > 0 && (step % cfg.save_vtk_every) == 0) ||
                            (step == cfg.langevin.num_steps);
        if (do_log || do_vtk) {
          LangevinStepStats agg = st;
          agg.flips = window_flips;
          agg.halvings = window_halvings;
          agg.full_remesh = window_full_remesh;
          recordSnapshot(step, tau, agg, do_vtk);
          window_flips = 0;
          window_halvings = 0;
          window_full_remesh = false;
        }
      });

  // Save final checkpoint
  if (cfg.save_final_checkpoint) {
    map_solver_array_to_points(x, userData.points, interior_mapping, n_vars);
    ConfigurationSaver::CheckpointData chk;
    chk.nx = nx;
    chk.ny = ny;
    chk.iteration = summary.steps_completed;
    chk.current_alpha = has_init_chk ? init_chk.current_alpha : summary.tau_elapsed;
    chk.step_size = cfg.langevin.dt;
    chk.alpha_end = has_init_chk ? init_chk.alpha_end : summary.tau_elapsed;
    chk.mode = "langevin";
    chk.seed = cfg.seed;
    chk.enable_remeshing = cfg.enable_remeshing;
    chk.F_ext = F_ext;
    chk.points = userData.points;
    chk.elements = userData.elements;
    chk.active_elements = userData.active_elements;
    chk.reference_frame_tag = (reference_frame() == ReferenceFrame::Triangular) ? "triangular" : "square";
    ConfigurationSaver::saveCheckpoint("checkpoints/final.chk", chk);
  }

  std::cout << "======================================================================\n"
            << "[Langevin Study Done] steps=" << summary.steps_completed
            << " | accepted=" << summary.accepted_steps
            << " | rejected=" << summary.rejected_steps
            << " | halvings=" << summary.total_halvings
            << " | flips=" << summary.total_flips
            << " | full_remeshes=" << summary.total_full_remeshes
            << " | min_det_F=" << std::fixed << std::setprecision(4) << summary.min_det_F_seen
            << " | wall=" << std::setprecision(2) << summary.wall_seconds << "s\n"
            << "======================================================================\n";
}
