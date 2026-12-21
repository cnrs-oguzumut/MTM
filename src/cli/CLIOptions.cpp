#include "../../include/cli/CLIOptions.h"

#include "../../include/experiments/pbc_stress_control.h"
#include "../../include/lattice_energy/ReferenceFrame.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>

bool parse_cli_options(int argc, char** argv, CLIOptions& opts, std::string& error_message) {
  opts = CLIOptions{};
  opts.relax_options.type = LBFGSPreconditioner::None;
  opts.relax_options.grad_tol = 1e-6;
  error_message.clear();

  try {
    for (int i = 1; i < argc; ++i) {
      std::string arg = argv[i];
      if (arg == "--acoustic-study" || arg == "--acoustic" || arg == "--parametric-acoustic") {
        opts.run_acoustic_study = true;
      } else if (arg == "--stiffness-study" || arg == "--stiffness-shear" || arg == "--stiffness") {
        opts.run_stiffness_study = true;
      } else if (arg.rfind("--bc=", 0) == 0) {
        opts.stiffness_bc = arg.substr(5);
      } else if (arg.rfind("--boundary=", 0) == 0) {
        opts.stiffness_bc = arg.substr(11);
      } else if (arg.rfind("--stiffness-csv=", 0) == 0) {
        opts.stiffness_csv_output = arg.substr(16);
      } else if (arg.rfind("--stiffness-json=", 0) == 0) {
        opts.stiffness_json_output = arg.substr(17);
      } else if (arg.rfind("--stiffness-fullscale-json=", 0) == 0) {
        opts.stiffness_fullscale_json = arg.substr(27);
      } else if (arg.rfind("--single-alpha=", 0) == 0) {
        opts.stiffness_single_alpha_only = true;
        opts.stiffness_single_alpha = std::stod(arg.substr(15));
        opts.run_stiffness_study = true;
      } else if (arg == "--unique-levels" || arg == "--unique-levels-only" || arg == "--unique-modes" || arg == "--no-doublets") {
        opts.stiffness_unique_levels = true;
      } else if (arg == "--initial-mesh-only" || arg == "--initial-mesh-preview" || arg == "--preview-initial-mesh") {
        opts.stiffness_initial_mesh_only = true;
        opts.run_stiffness_study = true;
      } else if (arg.rfind("--initial-mesh-json=", 0) == 0) {
        opts.stiffness_initial_mesh_json = arg.substr(20);
      } else if (arg.rfind("--geometry-json=", 0) == 0) {
        opts.geometry_json = arg.substr(16);
      } else if (arg.rfind("--geometry=", 0) == 0) {
        opts.geometry_json = arg.substr(11);
      } else if (arg == "--use-rotation" || arg == "--rotated") {
        opts.stiffness_use_rotation = true;
      } else if (arg.rfind("--rotation-angle=", 0) == 0) {
        opts.stiffness_rotation_angle = std::stod(arg.substr(17));
        opts.stiffness_use_rotation = true;
      } else if (arg.rfind("--rotation=", 0) == 0) {
        opts.stiffness_rotation_angle = std::stod(arg.substr(11));
        opts.stiffness_use_rotation = true;
      } else if (arg.rfind("--csl-m=", 0) == 0) {
        opts.stiffness_csl_m = std::stoi(arg.substr(8));
        opts.stiffness_use_rotation = true;
      } else if (arg.rfind("--csl-n=", 0) == 0) {
        opts.stiffness_csl_n = std::stoi(arg.substr(8));
        opts.stiffness_use_rotation = true;
      } else if (arg.rfind("--csl-kx=", 0) == 0) {
        opts.stiffness_csl_kx = std::stoi(arg.substr(9));
        opts.stiffness_use_rotation = true;
      } else if (arg.rfind("--csl-ky=", 0) == 0) {
        opts.stiffness_csl_ky = std::stoi(arg.substr(9));
        opts.stiffness_use_rotation = true;
      } else if (arg.rfind("--nx=", 0) == 0) {
        opts.nx = std::stoi(arg.substr(5));
      } else if (arg.rfind("--ny=", 0) == 0) {
        opts.ny = std::stoi(arg.substr(5));
      } else if (arg.rfind("--potential-mode=", 0) == 0) {
        std::string val = arg.substr(17);
        if (val == "mode1" || val == "1") opts.potential_mode = 1;
        else if (val == "mode2" || val == "2") opts.potential_mode = 2;
        else if (val == "mode3" || val == "3" || val == "zanzotto") opts.potential_mode = 3;
        else if (val == "mode4" || val == "4") opts.potential_mode = 4;
        else opts.potential_mode = std::stoi(val);
      } else if (arg.rfind("--potential=", 0) == 0) {
        std::string val = arg.substr(12);
        if (val == "mode1" || val == "1") opts.potential_mode = 1;
        else if (val == "mode2" || val == "2") opts.potential_mode = 2;
        else if (val == "mode3" || val == "3" || val == "zanzotto") opts.potential_mode = 3;
        else if (val == "mode4" || val == "4") opts.potential_mode = 4;
        else opts.potential_mode = std::stoi(val);
      } else if (arg.rfind("--acoustic-mode=", 0) == 0) {
        std::string val = arg.substr(16);
        if (val == "mode1" || val == "1") opts.potential_mode = 1;
        else if (val == "mode2" || val == "2") opts.potential_mode = 2;
        else if (val == "mode3" || val == "3" || val == "zanzotto") opts.potential_mode = 3;
        else if (val == "mode4" || val == "4") opts.potential_mode = 4;
        else opts.potential_mode = std::stoi(val);
      } else if (arg.rfind("--t-max=", 0) == 0) {
        opts.acoustic_t_max = std::stod(arg.substr(8));
      } else if (arg.rfind("--dt=", 0) == 0) {
        opts.acoustic_dt = std::stod(arg.substr(5));
      } else if (arg.rfind("--dp=", 0) == 0) {
        opts.acoustic_dp = std::stod(arg.substr(5));
      } else if (arg.rfind("--shear-alpha-min=", 0) == 0) {
        opts.acoustic_alpha_min = std::stod(arg.substr(18));
        opts.stiffness_alpha_min = opts.acoustic_alpha_min;
      } else if (arg.rfind("--shear-alpha-max=", 0) == 0) {
        opts.acoustic_alpha_max = std::stod(arg.substr(18));
        opts.stiffness_alpha_max = opts.acoustic_alpha_max;
      } else if (arg.rfind("--shear-dalpha=", 0) == 0) {
        opts.acoustic_dalpha = std::stod(arg.substr(15));
        opts.stiffness_dalpha = opts.acoustic_dalpha;
      } else if (arg.rfind("--alpha-min=", 0) == 0) {
        opts.acoustic_alpha_min = std::stod(arg.substr(12));
        opts.stiffness_alpha_min = opts.acoustic_alpha_min;
        opts.alpha_start = opts.acoustic_alpha_min;
        opts.alpha_start_given = true;
      } else if (arg.rfind("--alpha-max=", 0) == 0) {
        opts.acoustic_alpha_max = std::stod(arg.substr(12));
        opts.stiffness_alpha_max = opts.acoustic_alpha_max;
        opts.alpha_end = opts.acoustic_alpha_max;
      } else if (arg.rfind("--dalpha=", 0) == 0) {
        opts.acoustic_dalpha = std::stod(arg.substr(9));
        opts.stiffness_dalpha = opts.acoustic_dalpha;
      } else if (arg.rfind("--shear-path-type=", 0) == 0) {
        opts.acoustic_path_type = arg.substr(18);
      } else if (arg.rfind("--shear-path=", 0) == 0) {
        opts.acoustic_path_type = arg.substr(13);
      } else if (arg.rfind("--path-type=", 0) == 0) {
        opts.acoustic_path_type = arg.substr(12);
      } else if (arg.rfind("--shear-theta=", 0) == 0) {
        opts.acoustic_shear_theta = std::stod(arg.substr(14));
      } else if (arg.rfind("--shear-angle=", 0) == 0) {
        opts.acoustic_shear_theta = std::stod(arg.substr(14));
      } else if (arg.rfind("--csv-output=", 0) == 0) {
        opts.acoustic_csv_output = arg.substr(13);
      } else if (arg.rfind("--dat-output=", 0) == 0) {
        opts.acoustic_dat_output = arg.substr(13);
      } else if (arg.rfind("--json-output=", 0) == 0) {
        opts.acoustic_json_output = arg.substr(14);
      } else if (arg == "--print-elastic-constants" || arg == "--elastic-constants") {
        opts.run_acoustic_study = true;
        opts.only_elastic_constants = true;
      } else if (arg == "--no-remesh" || arg == "--noremesh" || arg == "--without-remesh" || arg == "-nr") {
        opts.enable_remeshing = false;
      } else if (arg == "--remesh" || arg == "-r") {
        opts.enable_remeshing = true;
      } else if (arg.rfind("--restart=", 0) == 0) {
        opts.restart_checkpoint = arg.substr(10);
      } else if (arg == "--restart" && i + 1 < argc) {
        opts.restart_checkpoint = argv[++i];
      } else if (arg.rfind("--init-from-checkpoint=", 0) == 0) {
        opts.init_from_checkpoint = arg.substr(23);
      } else if (arg.rfind("--reanchor-reference=", 0) == 0) {
        opts.reanchor_reference = std::stoi(arg.substr(21)) != 0;
      } else if (arg.rfind("--reset-plastic-memory=", 0) == 0) {
        opts.reset_plastic_memory = std::stoi(arg.substr(23)) != 0;
      } else if (arg.rfind("--recarve-geometry=", 0) == 0) {
        opts.recarve_geometry = std::stoi(arg.substr(19)) != 0;
      } else if (arg.rfind("--save-final-checkpoint=", 0) == 0) {
        opts.save_final_checkpoint = std::stoi(arg.substr(24)) != 0;
      } else if (arg.rfind("--compact-output=", 0) == 0) {
        opts.compact_output = std::stoi(arg.substr(17)) != 0;
      } else if (arg == "--compact-output") {
        opts.compact_output = true;
      } else if (arg.rfind("--stiffness-from-checkpoint=", 0) == 0) {
        opts.stiffness_from_checkpoint = arg.substr(28);
        opts.run_stiffness_study = true;
      } else if (arg.rfind("--beta=", 0) == 0) {
        opts.beta = std::stod(arg.substr(7));
      } else if (arg.rfind("--K=", 0) == 0) {
        opts.bulk_K = std::stod(arg.substr(4));
      } else if (arg.rfind("--bulk-K=", 0) == 0) {
        opts.bulk_K = std::stod(arg.substr(9));
      } else if (arg.rfind("--lattice=", 0) == 0) {
        opts.lattice_type = arg.substr(10);
      } else if (arg.rfind("--symmetry=", 0) == 0) {
        opts.lattice_type = arg.substr(11);
      } else if (arg.rfind("--lattice-symmetry=", 0) == 0) {
        opts.lattice_type = arg.substr(15);
      } else if (arg == "--triangular") {
        opts.lattice_type = "triangular";
      } else if (arg == "--square") {
        opts.lattice_type = "square";
      } else if (arg.rfind("--precond=", 0) == 0) {
        opts.relax_options.type = parse_lbfgs_preconditioner(arg.substr(10));
      } else if (arg.rfind("--precond-tol=", 0) == 0) {
        opts.relax_options.grad_tol = std::stod(arg.substr(14));
      } else if (arg.rfind("--precond-refresh=", 0) == 0) {
        opts.relax_options.refresh_every = std::stoi(arg.substr(18));
      } else if (arg.rfind("--precond-from-step=", 0) == 0) {
        opts.precond_from_step = std::stoi(arg.substr(20));
      } else if (arg.rfind("--eig-solver=", 0) == 0) {
        opts.eig_solver = parse_stiffness_eigen_solver(arg.substr(13));
      } else if (arg.rfind("--eig-every=", 0) == 0) {
        opts.stability_options.every = std::stoi(arg.substr(12));
      } else if (arg.rfind("--eig-at-avalanche=", 0) == 0) {
        opts.stability_options.at_avalanche = std::stoi(arg.substr(19)) != 0;
      } else if (arg.rfind("--eig-modes=", 0) == 0) {
        opts.stability_options.modes = std::stoi(arg.substr(12));
      } else if (arg.rfind("--eig-vectors=", 0) == 0) {
        opts.stability_options.vectors = std::stoi(arg.substr(14));
      } else if (arg.rfind("--eig-refine=", 0) == 0) {
        opts.stability_options.refine = std::stod(arg.substr(13));
      } else if (arg.rfind("--eig-refine-ahead=", 0) == 0) {
        opts.stability_options.refine_ahead = std::stod(arg.substr(19));
      } else if (arg.rfind("--eig-retro=", 0) == 0) {
        opts.stability_options.retro = std::stoi(arg.substr(12));
      } else if (arg == "--shift" || arg == "--staircase") {
        opts.mode = "shift";
      } else if (arg.rfind("--r-free=", 0) == 0) {
        opts.r_free = std::stod(arg.substr(9));
        opts.use_cylinder = true;
      } else if (arg == "--cylinder" || arg == "--cylinder=1") {
        opts.use_cylinder = true;
      } else if (arg == "--volterra" || arg == "--dislocation") {
        opts.mode = "volterra";
      } else if (arg.rfind("--cyl-load=", 0) == 0) {
        opts.cylinder_load.mode = arg.substr(11);
      } else if (arg.rfind("--cyl-avg-stress=", 0) == 0) {
        opts.cylinder_load.average_stress = std::stoi(arg.substr(17)) != 0;
      } else if (arg.rfind("--cyl-cycle=", 0) == 0) {
        opts.cylinder_load.cycle_b = std::stod(arg.substr(12));
      } else if (arg.rfind("--cyl-sxx=", 0) == 0) {
        opts.cylinder_load.sigma_xx = std::stod(arg.substr(10));
      } else if (arg.rfind("--cyl-syy=", 0) == 0) {
        opts.cylinder_load.sigma_yy = std::stod(arg.substr(10));
      } else if (arg.rfind("--cyl-step-remesh=", 0) == 0) {
        opts.cylinder_load.step_remesh = std::stoi(arg.substr(18)) != 0;
      } else if (arg.rfind("--cyl-core-shift=", 0) == 0) {
        opts.cylinder_load.core_shift_b = std::stod(arg.substr(17));
      } else if (arg.rfind("--dipole-dx=", 0) == 0) {
        opts.cylinder_load.dipole_dx = std::stoi(arg.substr(12));
      } else if (arg.rfind("--dipole-dy=", 0) == 0) {
        opts.cylinder_load.dipole_dy = std::stoi(arg.substr(12));
      } else if (arg == "--full-mesh" || arg == "--all-elements") {
        opts.export_full_mesh = true;
      } else if (arg == "--circle" || arg == "--circle-only" || arg == "--active-only") {
        opts.export_full_mesh = false;
      } else if (arg == "--relax-stress" || arg == "--relax-stress=1" ||
                 arg == "--relax-macro-stress" || arg == "--relax-macro-stress=1") {
        opts.relax_macro_stress = true;
      } else if (arg == "--relax-stress=0" || arg == "--relax-macro-stress=0") {
        opts.relax_macro_stress = false;
      } else if (arg == "--triangular-reference" || arg == "--triangular-reference=1") {
        opts.triangular_reference = true;
      } else if (arg == "--triangular-reference=0") {
        opts.triangular_reference = false;
      } else if (arg.rfind("--stress-control=", 0) == 0) {
        opts.stress_control_preset = arg.substr(17);
        if (opts.stress_control_preset == "none" || opts.stress_control_preset == "off") {
          opts.stress_control_preset.clear();
        }
        if (!opts.stress_control_preset.empty() &&
            !PBCStressControl::isKnownPreset(opts.stress_control_preset)) {
          error_message = "Unknown --stress-control preset '" + opts.stress_control_preset +
                          "' (shear | uniaxial_y | uniaxial_x | cauchy_shear | cauchy_uniaxial_y"
                          " | cauchy_uniaxial_x | relax_normal | none)";
          return false;
        }
      } else if (arg.rfind("--relax-strain=", 0) == 0) {
        opts.stress_relax_strain = std::stod(arg.substr(15));
      } else if (arg == "--legacy-stress-servo" || arg == "--legacy-stress-servo=1") {
        opts.legacy_stress_servo = true;
      } else if (arg.rfind("--stress-tol=", 0) == 0) {
        opts.stress_tol = std::stod(arg.substr(13));
      } else if (arg.rfind("--max-macro-iters=", 0) == 0) {
        opts.max_macro_iters = std::stoi(arg.substr(18));
      } else if (arg.rfind("--max-stress-iters=", 0) == 0) {
        opts.max_macro_iters = std::stoi(arg.substr(15));
      } else if (arg == "--trace-avalanche" || arg == "--trace-avalanche=1" || arg == "--trace=1") {
        opts.trace_avalanche = true;
      } else if (arg == "--trace-avalanche=0" || arg == "--trace=0") {
        opts.trace_avalanche = false;
      } else if (arg == "--save-surgery-vtk" || arg == "--save-surgery-vtk=1" ||
                 arg == "--surgery-vtk" || arg == "--surgery-vtk=1" ||
                 arg == "--save-remesh-vtk" || arg == "--save-remesh-vtk=1") {
        opts.save_surgery_vtk = true;
      } else if (arg == "--save-surgery-vtk=0" || arg == "--surgery-vtk=0" || arg == "--no-surgery-vtk") {
        opts.save_surgery_vtk = false;
      } else if (arg.rfind("--alpha-end=", 0) == 0) {
        opts.alpha_end = std::stod(arg.substr(12));
      } else if (arg.rfind("--alpha-start=", 0) == 0) {
        opts.alpha_start = std::stod(arg.substr(14));
        opts.alpha_start_given = true;
      } else if (arg.rfind("--step-size=", 0) == 0) {
        opts.step_size = std::stod(arg.substr(12));
      } else if (arg.rfind("--checkpoint-interval=", 0) == 0) {
        opts.checkpoint_interval = std::stoi(arg.substr(22));
      } else if (arg.rfind("--chk-interval=", 0) == 0) {
        opts.checkpoint_interval = std::stoi(arg.substr(15));
      } else if (arg.rfind("--save-vtk-every=", 0) == 0) {
        opts.save_vtk_every = std::stoi(arg.substr(17));
      } else if (arg.rfind("--vtk-interval=", 0) == 0) {
        opts.save_vtk_every = std::stoi(arg.substr(15));
      } else if (arg.rfind("--stress-drop-threshold=", 0) == 0) {
        opts.stress_drop_threshold = std::stod(arg.substr(24));
      } else if (arg.rfind("--stress-drop=", 0) == 0) {
        opts.stress_drop_threshold = std::stod(arg.substr(14));
      } else if (arg == "--save-triangle-data" || arg == "--triangle-data" ||
                 arg == "--save-triangle-data=1" || arg == "--triangle-data=1") {
        opts.save_triangle_data = true;
      } else if (arg == "--no-triangle-data" || arg == "--save-triangle-data=0" || arg == "--triangle-data=0") {
        opts.save_triangle_data = false;
      } else if (arg.rfind("--max-avalanches=", 0) == 0) {
        opts.max_avalanches = std::stoi(arg.substr(17));
      } else if (arg.rfind("--avalanches=", 0) == 0) {
        opts.max_avalanches = std::stoi(arg.substr(13));
      } else if (arg == "--no-perturbation" || arg == "--no-perturb") {
        opts.triangulation_perturbation = 0.0;
        opts.shift_perturb = false;
      } else if (arg.rfind("--perturbation=", 0) == 0) {
        opts.triangulation_perturbation = std::stod(arg.substr(15));
        opts.shift_perturb = (std::abs(opts.triangulation_perturbation) > 0.0);
      } else if (arg.rfind("--shift-amplitude=", 0) == 0) {
        opts.shift_amplitude = std::stod(arg.substr(18));
      } else if (arg.rfind("--shift-stage-amplitude=", 0) == 0) {
        opts.shift_stage_amplitude = std::stod(arg.substr(24));
      } else if (arg.rfind("--shift-step-size=", 0) == 0) {
        opts.shift_step_size = std::stod(arg.substr(18));
      } else if (arg.rfind("--shift-h-steps=", 0) == 0) {
        opts.shift_h_steps = std::stoi(arg.substr(16));
      } else if (arg.rfind("--shift-v-steps=", 0) == 0) {
        opts.shift_v_steps = std::stoi(arg.substr(16));
      } else if (arg == "--shift-perturb" || arg == "--shift-perturb=1") {
        opts.shift_perturb = true;
      } else if (arg == "--shift-perturb=0") {
        opts.shift_perturb = false;
      } else if (arg.rfind("--noise-level=", 0) == 0) {
        opts.noise_level = std::stod(arg.substr(14));
      } else if (arg.rfind("--noise=", 0) == 0) {
        opts.noise_level = std::stod(arg.substr(8));
      } else if (arg.rfind("--mode=", 0) == 0) {
        opts.mode = arg.substr(7);
      } else if (arg == "--langevin" || arg == "--anneal") {
        opts.mode = "langevin";
      } else if (arg.rfind("--kbt=", 0) == 0) {
        opts.langevin_options.kBT = std::stod(arg.substr(6));
      } else if (arg.rfind("--langevin-dt=", 0) == 0) {
        opts.langevin_options.dt = std::stod(arg.substr(14));
      } else if (arg.rfind("--langevin-steps=", 0) == 0) {
        opts.langevin_options.num_steps = std::stoi(arg.substr(17));
      } else if (arg.rfind("--langevin-precond=", 0) == 0) {
        std::string p = arg.substr(19);
        if (p == "laplacian" || p == "lap") opts.langevin_options.preconditioned = true;
        else if (p == "none" || p == "plain" || p == "off") opts.langevin_options.preconditioned = false;
        else {
          error_message = "Unknown --langevin-precond='" + p + "' (use none|laplacian).";
          return false;
        }
      } else if (arg.rfind("--langevin-shift=", 0) == 0) {
        opts.langevin_options.precond_shift_rel = std::stod(arg.substr(17));
      } else if (arg == "--langevin-mala" || arg == "--langevin-mala=1") {
        opts.langevin_options.use_mala = true;
      } else if (arg == "--langevin-mala=0") {
        opts.langevin_options.use_mala = false;
      } else if (arg.rfind("--langevin-remesh-every=", 0) == 0) {
        opts.langevin_options.remesh_check_every = std::stoi(arg.substr(24));
      } else if (arg.rfind("--langevin-full-remesh-every=", 0) == 0) {
        opts.langevin_options.full_remesh_every = std::stoi(arg.substr(29));
      } else if (arg.rfind("--langevin-log-every=", 0) == 0) {
        opts.langevin_log_every = std::stoi(arg.substr(21));
      } else if (arg.rfind("--langevin-vtk-every=", 0) == 0) {
        opts.langevin_vtk_every = std::stoi(arg.substr(21));
      } else if (arg.rfind("--seed=", 0) == 0) {
        opts.seed = static_cast<unsigned int>(std::stoul(arg.substr(7)));
      } else if (arg.rfind("--langevin-quench-vtk=", 0) == 0) {
        opts.langevin_quench_vtk = std::stoi(arg.substr(22)) != 0;
      } else if (arg.rfind("--langevin-pre-relax=", 0) == 0) {
        opts.langevin_pre_relax_passes = std::stoi(arg.substr(21));
      } else if (arg.rfind("--langevin-steps-per-load=", 0) == 0) {
        opts.langevin_steps_per_load = std::stoi(arg.substr(26));
      }
    }
  } catch (const std::exception& ex) {
    error_message = "Error: Invalid numeric CLI argument (" + std::string(ex.what()) + ").";
    return false;
  }

  if (!std::isfinite(opts.beta) || !std::isfinite(opts.bulk_K) || !std::isfinite(opts.alpha_start) ||
      !std::isfinite(opts.alpha_end) || !std::isfinite(opts.step_size) || !std::isfinite(opts.noise_level) ||
      !std::isfinite(opts.langevin_options.kBT) || !std::isfinite(opts.langevin_options.dt)) {
    error_message = "Error: Numeric simulation parameters must be finite.";
    return false;
  }
  if (opts.langevin_options.kBT < 0.0 || opts.langevin_options.dt <= 0.0 || opts.langevin_options.num_steps < 0) {
    error_message = "Error: Langevin parameters require kBT >= 0, dt > 0, steps >= 0.";
    return false;
  }
  if (opts.step_size == 0.0) {
    error_message = "Error: --step-size must be non-zero.";
    return false;
  }

  if (opts.triangular_reference) {
    if (opts.lattice_type != "triangular") {
      error_message = "Error: --triangular-reference is only supported for --lattice=triangular (got '" +
                      opts.lattice_type + "').";
      return false;
    }
    if (opts.potential_mode == 3) {
      error_message = "Error: --triangular-reference is not supported with Zanzotto potential (--potential-mode=3).";
      return false;
    }
  }

  if (opts.compact_output) {
    opts.save_triangle_data = false;
  }

  if (opts.restart_checkpoint.empty()) {
    if (argc >= 3 && argv[1][0] != '-') {
      opts.nx = std::atoi(argv[1]);
      opts.ny = std::atoi(argv[2]);
    }
    if (argc >= 4 && argv[3][0] != '-' && opts.mode != "volterra" && opts.mode != "shift" &&
        opts.mode != "langevin" && opts.mode != "anneal") {
      opts.mode = argv[3];
    }
    if (argc >= 5 && argv[4][0] != '-') {
      opts.seed = static_cast<unsigned int>(std::atoi(argv[4]));
    }
    if (argc >= 6) {
      std::string remesh_arg = argv[5];
      if (remesh_arg == "0" || remesh_arg == "false" || remesh_arg == "False" ||
          remesh_arg == "no" || remesh_arg == "no-remesh" || remesh_arg == "noremesh" ||
          remesh_arg == "without-remesh" || remesh_arg == "without-remeshing" ||
          remesh_arg == "off") {
        opts.enable_remeshing = false;
      } else if (remesh_arg == "1" || remesh_arg == "true" || remesh_arg == "True" ||
                 remesh_arg == "yes" || remesh_arg == "remesh" || remesh_arg == "on") {
        opts.enable_remeshing = true;
      }
    }
  }

  return true;
}

void print_cli_summary(const CLIOptions& opts) {
  std::cout << "System size: nx=" << opts.nx << ", ny=" << opts.ny
            << " | lattice=" << opts.lattice_type
            << " | reference_frame=" << (reference_frame() == ReferenceFrame::Triangular ? "triangular" : "square")
            << " | beta=" << opts.beta << " | K=" << opts.bulk_K
            << " | mode=" << opts.mode << " | seed=" << opts.seed
            << " | noise=" << opts.noise_level
            << " | remeshing=" << (opts.enable_remeshing ? "enabled" : "disabled")
            << " | alpha_start=" << opts.alpha_start << " | alpha_end=" << opts.alpha_end
            << " | step_size=" << opts.step_size
            << " | trace=" << (opts.trace_avalanche ? "enabled" : "disabled")
            << " | surgery_vtk=" << (opts.save_surgery_vtk ? "enabled" : "disabled");
  if (opts.max_avalanches > 0)
    std::cout << " | max_avalanches=" << opts.max_avalanches;
  std::cout << " | precond=" << to_string(opts.relax_options.type);
  if (opts.relax_options.type != LBFGSPreconditioner::None)
    std::cout << " (grad_tol=" << opts.relax_options.grad_tol
              << ", refresh=" << opts.relax_options.refresh_every
              << ", from step " << opts.precond_from_step << ")";
  std::cout << std::endl;
  std::cout << "Saving controls: chk_interval=";
  if (opts.checkpoint_interval > 0) std::cout << opts.checkpoint_interval << " steps";
  else std::cout << "disabled (avalanches only)";
  std::cout << " | stress_drop_threshold=" << (opts.stress_drop_threshold * 100.0) << "%"
            << " | triangle_data=" << (opts.save_triangle_data ? "enabled" : "disabled")
            << " | save_vtk_every=" << (opts.save_vtk_every > 0 ? std::to_string(opts.save_vtk_every) + " steps" : "avalanches only")
            << std::endl;
  if (opts.stability_options.enabled()) {
    std::cout << "Stability monitor: every " << opts.stability_options.every << " steps"
              << ", at avalanches " << (opts.stability_options.at_avalanche ? "on" : "off")
              << ", modes=" << opts.stability_options.modes
              << ", vectors=" << opts.stability_options.vectors
              << ", refine=" << opts.stability_options.refine
              << ", refine-ahead=" << opts.stability_options.refine_ahead
              << ", retro=" << opts.stability_options.retro << std::endl;
  }
}
