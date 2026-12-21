#pragma once
#ifndef LANGEVIN_STUDY_H
#define LANGEVIN_STUDY_H

#include <string>

#include "../optimization/LangevinIntegrator.h"

struct LangevinStudyConfig {
  int nx = 40;
  int ny = 40;
  unsigned int seed = 42;
  std::string lattice_type = "triangular";
  int potential_mode = 3;
  double beta = -0.25;
  double bulk_K = 5.0;
  std::string geometry_json = "";
  std::string init_checkpoint_path = "";
  bool enable_remeshing = true;
  int pre_relax_passes = 5;
  int log_every = 50;
  int save_vtk_every = 500;
  bool quench_snapshots = true;
  bool compact_output = false;
  bool save_final_checkpoint = true;
  LangevinOptions langevin{};
};

void run_langevin_annealing_study(const LangevinStudyConfig& cfg);

#endif // LANGEVIN_STUDY_H
