#pragma once

#include <string>

#include "../experiments/common_simulation_helpers.h"
#include "../experiments/data_analysis.h"
#include "../experiments/dislocation_study.h"
#include "../experiments/stability_monitor.h"
#include "../optimization/LangevinIntegrator.h"
#include "../optimization/PreconditionedLBFGS.h"

struct CLIOptions {
  // System size & core protocol
  int nx = 150;
  int ny = 150;
  std::string mode = "negative"; // "positive" or "negative"
  unsigned int seed = 42;
  bool enable_remeshing = true;
  double r_free = 20.0;
  bool use_cylinder = false;
  bool export_full_mesh = true;
  bool relax_macro_stress = false;
  bool triangular_reference = false;
  std::string stress_control_preset;
  double stress_relax_strain = 0.0;
  bool legacy_stress_servo = false;
  double stress_tol = 1e-5;
  int max_macro_iters = 30;
  double alpha_start = 0.14;
  bool alpha_start_given = false;
  CylinderLoadOptions cylinder_load;
  double alpha_end = 1.0;
  double step_size = 6e-5;
  double noise_level = 0.04;

  // Relaxation preconditioner & eigen / stability monitoring
  PreconditionedLBFGSOptions relax_options{};
  int precond_from_step = 0;
  StiffnessEigenSolver eig_solver = StiffnessEigenSolver::Fast;
  StabilityMonitorOptions stability_options;
  std::string restart_checkpoint;
  std::string init_from_checkpoint;
  bool reanchor_reference = true;
  bool reset_plastic_memory = false;
  bool recarve_geometry = false;
  bool save_final_checkpoint = true;
  bool compact_output = false;
  std::string stiffness_from_checkpoint;

  // Output & checkpointing
  int checkpoint_interval = 500;
  double stress_drop_threshold = 0.10;
  bool save_triangle_data = false;
  int max_avalanches = 0;
  int save_vtk_every = 0;
  bool trace_avalanche = false;
  bool save_surgery_vtk = false;
  double triangulation_perturbation = -1e-7;
  double beta = -0.25;
  double bulk_K = 5.0;
  std::string lattice_type = "square";
  int potential_mode = 3;

  // Acoustic study flags
  bool run_acoustic_study = false;
  double acoustic_t_max = 1.0;
  double acoustic_dt = 0.02;
  double acoustic_dp = 0.05;
  double acoustic_alpha_min = -1.5;
  double acoustic_alpha_max = 1.5;
  double acoustic_dalpha = 0.005;
  std::string acoustic_path_type = "simple_shear";
  double acoustic_shear_theta = 0.0;
  std::string acoustic_dat_output = "acoustic_study_results.dat";
  std::string acoustic_json_output = "acoustic_study_results.json";
  std::string acoustic_csv_output = "energy_path.csv";
  bool only_elastic_constants = false;

  // Stiffness study flags
  bool run_stiffness_study = false;
  std::string stiffness_bc = "periodic";
  std::string stiffness_csv_output = "stiffness_shear_study.csv";
  std::string stiffness_json_output = "stiffness_shear_study.json";
  std::string stiffness_fullscale_json = "scratch/stiffness_fullscale.json";
  bool stiffness_single_alpha_only = false;
  double stiffness_single_alpha = 0.0;
  bool stiffness_unique_levels = false;
  double stiffness_alpha_min = -0.3;
  double stiffness_alpha_max = 0.3;
  double stiffness_dalpha = 0.005;
  bool stiffness_use_rotation = false;
  double stiffness_rotation_angle = 0.0;
  int stiffness_csl_m = 1;
  int stiffness_csl_n = 0;
  int stiffness_csl_kx = 1;
  int stiffness_csl_ky = 1;
  bool stiffness_initial_mesh_only = false;
  std::string stiffness_initial_mesh_json = "scratch/initial_lattice.json";
  std::string geometry_json = "";

  // Shift / staircase flags
  double shift_amplitude = 2.0;
  double shift_stage_amplitude = 1.0;
  double shift_step_size = 0.0;
  int shift_h_steps = 20;
  int shift_v_steps = 20;
  bool shift_perturb = false;

  // Overdamped Langevin annealing / operator-split flags
  LangevinOptions langevin_options{};
  int langevin_log_every = 50;
  int langevin_vtk_every = -1;
  bool langevin_quench_vtk = true;
  int langevin_pre_relax_passes = 5;
  int langevin_steps_per_load = 0;
};

bool parse_cli_options(int argc, char** argv, CLIOptions& opts, std::string& error_message);
void print_cli_summary(const CLIOptions& opts);
