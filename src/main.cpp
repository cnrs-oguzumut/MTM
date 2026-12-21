#include <iostream>
#include <string>

#include "../include/cli/CLIOptions.h"
#include "../include/experiments/acoustic_studies.h"
#include "../include/experiments/common_simulation_helpers.h"
#include "../include/experiments/dislocation_study.h"
#include "../include/experiments/langevin_study.h"
#include "../include/experiments/pbc_stress_control.h"
#include "../include/experiments/shift_vertical_horizontal.h"
#include "../include/experiments/shifted_dislocation_study.h"
#include "../include/experiments/stiffness_shear_study.h"
#include "../include/experiments/stress_controlled_examples.h"
#include "../include/experiments/zanzotto_examples.h"
#include "../include/lattice_energy/EnergyFunctions.h"
#include "../include/lattice_energy/ReferenceFrame.h"
#include "../include/output/AvalancheRecorder.h"

int main(int argc, char** argv) {
  CLIOptions opts;
  std::string cli_error;
  if (!parse_cli_options(argc, argv, opts, cli_error)) {
    std::cerr << cli_error << std::endl;
    return 1;
  }

  set_reference_frame(opts.triangular_reference ? ReferenceFrame::Triangular : ReferenceFrame::SquareZ2);
  energy_functions::set_parameters(opts.beta, opts.bulk_K);
  AvalancheRecorder::instance().setEnabled(opts.trace_avalanche);
  AvalancheRecorder::instance().setSaveSurgeryVTK(opts.save_surgery_vtk);
  configure_relaxation_solver(opts.relax_options, opts.precond_from_step);
  configure_stability_monitor(opts.stability_options);
  set_pbc_stress_control_options(opts.stress_control_preset,
                                 opts.relax_macro_stress && opts.mode != "volterra",
                                 opts.stress_relax_strain);

  if (!opts.restart_checkpoint.empty()) {
    ZanzottoRestartConfig rcfg;
    rcfg.checkpoint_path = opts.restart_checkpoint;
    rcfg.checkpoint_interval = opts.checkpoint_interval;
    rcfg.stress_drop_threshold = opts.stress_drop_threshold;
    rcfg.save_triangle_data = opts.save_triangle_data;
    rcfg.max_avalanches = opts.max_avalanches;
    rcfg.lattice_type = opts.lattice_type;
    rcfg.potential_mode = opts.potential_mode;
    rcfg.noise_level = opts.noise_level;
    rcfg.use_rotation = opts.stiffness_use_rotation;
    rcfg.csl_m = opts.stiffness_csl_m;
    rcfg.csl_n = opts.stiffness_csl_n;
    rcfg.csl_kx = opts.stiffness_csl_kx;
    rcfg.csl_ky = opts.stiffness_csl_ky;
    rcfg.rotation_angle = opts.stiffness_rotation_angle;
    rcfg.bc = opts.stiffness_bc;
    rcfg.geometry_json = opts.geometry_json;
    rcfg.save_vtk_every = opts.save_vtk_every;
    restart_zanzotto_simulation(rcfg);
    return 0;
  }

  print_cli_summary(opts);

  if (opts.mode == "shift" || opts.mode == "staircase") {
    std::cout << "\n>>> Running staircase shifting simulation with nx=" << opts.nx
              << ", ny=" << opts.ny
              << ", amplitude=" << opts.shift_amplitude;
    if (opts.shift_step_size > 0.0) {
      std::cout << ", step_size=" << opts.shift_step_size << " a0";
    } else {
      std::cout << ", stage_amplitude=" << opts.shift_stage_amplitude
                << ", h_steps=" << opts.shift_h_steps
                << ", v_steps=" << opts.shift_v_steps;
    }
    std::cout << ", remesh=" << (opts.enable_remeshing ? "enabled" : "disabled")
              << ", perturb=" << (opts.shift_perturb ? "enabled" : "disabled")
              << ", lattice=" << opts.lattice_type
              << ", potential_mode=" << opts.potential_mode
              << ", rotated=" << (opts.stiffness_use_rotation ? "yes" : "no")
              << " (" << opts.stiffness_rotation_angle << " deg) <<<\n" << std::endl;
    run_shift_staircase_simulation(
        0, opts.nx, opts.ny, opts.shift_h_steps, opts.shift_v_steps, opts.shift_amplitude,
        opts.enable_remeshing, opts.shift_perturb, opts.lattice_type, opts.potential_mode,
        opts.stiffness_use_rotation, opts.stiffness_rotation_angle, opts.save_triangle_data,
        opts.shift_stage_amplitude, opts.save_vtk_every, opts.shift_step_size);
    return 0;
  }

  if (opts.mode == "final_shift") {
    std::cout << "\n>>> Running 4-configuration staircase shifting batch with nx=" << opts.nx
              << ", ny=" << opts.ny << " <<<\n" << std::endl;
    run_final_shift_tests(
        opts.nx, opts.ny, opts.shift_h_steps, opts.shift_v_steps, opts.lattice_type, opts.potential_mode,
        opts.stiffness_use_rotation, opts.stiffness_rotation_angle, opts.save_triangle_data);
    return 0;
  }

  if (opts.mode == "volterra" || opts.mode == "cylinder" || opts.mode == "dislocation") {
    std::cout << "\n>>> Running single dislocation cylinder relaxation with nx=" << opts.nx
              << ", ny=" << opts.ny << ", R_free=" << opts.r_free
              << ", mesh=" << (opts.export_full_mesh ? "full" : "circle")
              << ", lattice=" << opts.lattice_type << ", potential_mode=" << opts.potential_mode
              << ", relax_macro_stress=" << (opts.relax_macro_stress ? "true" : "false") << " <<<\n" << std::endl;
    opts.cylinder_load.alpha_start = opts.alpha_start_given ? opts.alpha_start : 0.0;
    opts.cylinder_load.alpha_end = opts.alpha_end;
    opts.cylinder_load.step = opts.step_size;
    opts.cylinder_load.save_vtk_every = opts.save_vtk_every > 0 ? opts.save_vtk_every : 50;
    single_dislocation_cylinder_relaxation(
        0, opts.nx, opts.ny, opts.r_free, opts.enable_remeshing, opts.export_full_mesh,
        opts.lattice_type, opts.potential_mode, opts.beta, opts.bulk_K,
        opts.relax_macro_stress, opts.stress_tol, opts.max_macro_iters,
        opts.stability_options, opts.cylinder_load);
    return 0;
  }

  if (opts.mode == "shifted_dislocation" || opts.mode == "shift_dislocation" || opts.mode == "shifts") {
    run_shifted_dislocation_study(0, opts.nx, opts.ny, {0, 1, 2, 3, 4, 5}, opts.use_cylinder, opts.r_free);
    return 0;
  }

  if (opts.run_acoustic_study || opts.mode == "acoustic" || opts.mode == "acoustic_study" || opts.mode == "parametric_acoustic") {
    set_reference_frame(ReferenceFrame::SquareZ2);
    AcousticStudyConfig acoustic_cfg;
    acoustic_cfg.mode = opts.potential_mode;
    acoustic_cfg.lattice_type = opts.lattice_type;
    acoustic_cfg.beta = opts.beta;
    acoustic_cfg.K = opts.bulk_K;
    acoustic_cfg.t_max = opts.acoustic_t_max;
    acoustic_cfg.dt = opts.acoustic_dt;
    acoustic_cfg.dp = opts.acoustic_dp;
    acoustic_cfg.dat_output = opts.acoustic_dat_output;
    acoustic_cfg.json_output = opts.acoustic_json_output;
    acoustic_cfg.only_elastic_constants = opts.only_elastic_constants;
    acoustic_cfg.path_type = opts.acoustic_path_type;
    acoustic_cfg.shear_theta_deg = opts.acoustic_shear_theta;
    acoustic_cfg.csv_output = opts.acoustic_csv_output;
    acoustic_cfg.alpha_min = opts.acoustic_alpha_min;
    acoustic_cfg.alpha_max = opts.acoustic_alpha_max;
    acoustic_cfg.dalpha = opts.acoustic_dalpha;

    runParametricAcousticStudy(acoustic_cfg);
    return 0;
  }

  if (opts.run_stiffness_study || opts.mode == "stiffness" || opts.mode == "stiffness_study" || opts.mode == "stiffness_shear") {
    StiffnessShearConfig stiff_cfg;
    stiff_cfg.nx = opts.nx;
    stiff_cfg.ny = opts.ny;
    stiff_cfg.lattice_type = opts.lattice_type;
    stiff_cfg.potential_mode = opts.potential_mode;
    stiff_cfg.bc = opts.stiffness_bc;
    stiff_cfg.alpha_min = opts.stiffness_alpha_min;
    stiff_cfg.alpha_max = opts.stiffness_alpha_max;
    stiff_cfg.dalpha = opts.stiffness_dalpha;
    stiff_cfg.beta = opts.beta;
    stiff_cfg.K = opts.bulk_K;
    stiff_cfg.csv_output = opts.stiffness_csv_output;
    stiff_cfg.json_output = opts.stiffness_json_output;
    stiff_cfg.fullscale_json_output = opts.stiffness_fullscale_json;
    stiff_cfg.single_alpha_only = opts.stiffness_single_alpha_only;
    stiff_cfg.single_alpha = opts.stiffness_single_alpha;
    stiff_cfg.unique_levels_only = opts.stiffness_unique_levels;
    stiff_cfg.use_rotation = opts.stiffness_use_rotation;
    stiff_cfg.rotation_angle = opts.stiffness_rotation_angle;
    stiff_cfg.csl_m = opts.stiffness_csl_m;
    stiff_cfg.csl_n = opts.stiffness_csl_n;
    stiff_cfg.csl_kx = opts.stiffness_csl_kx;
    stiff_cfg.csl_ky = opts.stiffness_csl_ky;
    stiff_cfg.initial_mesh_only = opts.stiffness_initial_mesh_only;
    stiff_cfg.initial_mesh_json = opts.stiffness_initial_mesh_json;
    stiff_cfg.geometry_json = opts.geometry_json;
    stiff_cfg.init_checkpoint_path = opts.stiffness_from_checkpoint;

    runStiffnessShearStudy(stiff_cfg);
    return 0;
  }

  if (opts.mode == "langevin" || opts.mode == "anneal") {
    LangevinStudyConfig lsc;
    lsc.nx = opts.nx;
    lsc.ny = opts.ny;
    lsc.seed = opts.seed;
    lsc.lattice_type = opts.lattice_type;
    lsc.potential_mode = opts.potential_mode;
    lsc.beta = opts.beta;
    lsc.bulk_K = opts.bulk_K;
    lsc.geometry_json = opts.geometry_json;
    lsc.init_checkpoint_path = opts.init_from_checkpoint;
    lsc.enable_remeshing = opts.enable_remeshing;
    lsc.pre_relax_passes = opts.langevin_pre_relax_passes;
    lsc.log_every = opts.langevin_log_every;
    lsc.save_vtk_every = (opts.langevin_vtk_every >= 0)
        ? opts.langevin_vtk_every
        : (opts.save_vtk_every > 0 ? opts.save_vtk_every : 500);
    lsc.quench_snapshots = opts.langevin_quench_vtk;
    lsc.compact_output = opts.compact_output;
    lsc.save_final_checkpoint = opts.save_final_checkpoint;
    lsc.langevin = opts.langevin_options;
    lsc.langevin.seed = opts.seed;
    run_langevin_annealing_study(lsc);
    return 0;
  }

  if (opts.legacy_stress_servo) {
    example_3_stress_controlled_final_clean(0, opts.nx, opts.ny);
    return 0;
  }

  ZanzottoLoadingConfig lcfg;
  lcfg.caller_id = 0;
  lcfg.nx = opts.nx;
  lcfg.ny = opts.ny;
  lcfg.seed = opts.seed;
  lcfg.enable_remeshing = opts.enable_remeshing;
  lcfg.restart_chk = nullptr;
  lcfg.checkpoint_interval = opts.checkpoint_interval;
  lcfg.stress_drop_threshold = opts.stress_drop_threshold;
  lcfg.save_triangle_data = opts.save_triangle_data;
  lcfg.max_avalanches = opts.max_avalanches;
  lcfg.lattice_type = opts.lattice_type;
  lcfg.noise_level = opts.noise_level;
  lcfg.use_rotation = opts.stiffness_use_rotation;
  lcfg.csl_m = opts.stiffness_csl_m;
  lcfg.csl_n = opts.stiffness_csl_n;
  lcfg.csl_kx = opts.stiffness_csl_kx;
  lcfg.csl_ky = opts.stiffness_csl_ky;
  lcfg.rotation_angle = opts.stiffness_rotation_angle;
  lcfg.bc = opts.stiffness_bc;
  lcfg.potential_mode = opts.potential_mode;
  lcfg.geometry_json = opts.geometry_json;
  lcfg.save_vtk_every = opts.save_vtk_every;
  lcfg.init_checkpoint_path = opts.init_from_checkpoint;
  lcfg.reanchor_reference = opts.reanchor_reference;
  lcfg.reset_plastic_memory = opts.reset_plastic_memory;
  lcfg.recarve_geometry = opts.recarve_geometry;
  lcfg.save_final_checkpoint = opts.save_final_checkpoint;
  lcfg.compact_output = opts.compact_output;
  lcfg.langevin_steps_per_load = opts.langevin_steps_per_load;
  lcfg.langevin_options = opts.langevin_options;
  lcfg.langevin_options.seed = opts.seed;
  if (opts.mode == "positive") {
    lcfg.alpha_min = opts.alpha_start;
    lcfg.alpha_max = opts.alpha_end;
    lcfg.step_size = opts.step_size;
    lcfg.triangulation_perturbation = 0.0;
  } else {
    lcfg.alpha_min = -opts.alpha_start;
    lcfg.alpha_max = -opts.alpha_end;
    lcfg.step_size = -opts.step_size;
    lcfg.triangulation_perturbation = opts.triangulation_perturbation;
  }
  example_1_conti_zanzotto_loading(lcfg);
  return 0;
}
