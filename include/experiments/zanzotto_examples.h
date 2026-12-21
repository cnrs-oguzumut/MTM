#pragma once

#include <string>

#include "../optimization/LangevinIntegrator.h"
#include "../output/configuration_saver.h"

struct ZanzottoLoadingConfig {
    int caller_id = 0;
    int nx = 150;
    int ny = 150;
    double alpha_min = 0.14;
    double alpha_max = 1.0;
    double step_size = 6e-5;
    double triangulation_perturbation = 0.0;
    unsigned int seed = 42;
    bool enable_remeshing = true;
    const ConfigurationSaver::CheckpointData* restart_chk = nullptr;
    int checkpoint_interval = 500;
    double stress_drop_threshold = 0.10;
    bool save_triangle_data = false;
    int max_avalanches = 0;
    std::string lattice_type = "square";
    double noise_level = 0.04;
    bool use_rotation = false;
    int csl_m = 1;
    int csl_n = 0;
    int csl_kx = 1;
    int csl_ky = 1;
    double rotation_angle = 0.0;
    std::string bc = "periodic";
    int potential_mode = 3;
    std::string geometry_json = "";
    int save_vtk_every = 0;
    std::string init_checkpoint_path = "";
    bool reanchor_reference = true;
    bool reset_plastic_memory = false;
    bool recarve_geometry = false;
    bool save_final_checkpoint = true;
    bool compact_output = false;
    int langevin_steps_per_load = 0;
    LangevinOptions langevin_options{};
};

struct ZanzottoRestartConfig {
    std::string checkpoint_path;
    int checkpoint_interval = 500;
    double stress_drop_threshold = 0.10;
    bool save_triangle_data = false;
    int max_avalanches = 0;
    std::string lattice_type = "square";
    int potential_mode = 3;
    // Run settings that are not stored in the checkpoint: pass the original run's flags
    double noise_level = 0.04;
    bool use_rotation = false;
    int csl_m = 1;
    int csl_n = 0;
    int csl_kx = 1;
    int csl_ky = 1;
    double rotation_angle = 0.0;
    std::string bc = "periodic";
    std::string geometry_json = "";
    int save_vtk_every = 0;
};

void memory(int caller_id, int nx, int ny, int restart_iteration);
void example_1_conti_zanzotto(int caller_id, int nx, int ny);
void example_1_conti_zanzotto_loading(const ZanzottoLoadingConfig& cfg);
void example_1_conti_zanzotto_loading(
    int caller_id, int nx, int ny,
    double alpha_min = 0.14,
    double alpha_max = 1.0,
    double step_size = 6e-5,
    double triangulation_perturbation = 0.0,
    unsigned int seed = 42,
    bool enable_remeshing = true,
    const ConfigurationSaver::CheckpointData* restart_chk = nullptr,
    int checkpoint_interval = 500,
    double stress_drop_threshold = 0.10,
    bool save_triangle_data = false,
    int max_avalanches = 0,
    const std::string& lattice_type = "square",
    double noise_level = 0.04,
    bool use_rotation = false,
    int csl_m = 1,
    int csl_n = 0,
    int csl_kx = 1,
    int csl_ky = 1,
    double rotation_angle = 0.0,
    const std::string& bc = "periodic",
    int potential_mode = 3,
    const std::string& geometry_json = "",
    int save_vtk_every = 0);
void example_1_conti_zanzotto_negative_loading(
    int caller_id, int nx, int ny,
    double alpha_min = -0.14,
    double alpha_max = -1.0,
    double step_size = -6e-5,
    unsigned int seed = 42,
    bool enable_remeshing = true,
    const ConfigurationSaver::CheckpointData* restart_chk = nullptr,
    int checkpoint_interval = 500,
    double stress_drop_threshold = 0.10,
    bool save_triangle_data = false,
    int max_avalanches = 0,
    const std::string& lattice_type = "square",
    double noise_level = 0.04,
    bool use_rotation = false,
    int csl_m = 1,
    int csl_n = 0,
    int csl_kx = 1,
    int csl_ky = 1,
    double rotation_angle = 0.0,
    const std::string& bc = "periodic",
    int potential_mode = 3,
    const std::string& geometry_json = "",
    int save_vtk_every = 0);
void example_2_conti_zanzotto_triangular();
void restart_zanzotto_simulation(const ZanzottoRestartConfig& cfg);
void restart_zanzotto_simulation(
    const std::string& checkpoint_path,
    int checkpoint_interval = 500,
    double stress_drop_threshold = 0.10,
    bool save_triangle_data = false,
    int max_avalanches = 0,
    const std::string& lattice_type = "square",
    int potential_mode = 3,
    // Run settings that are not stored in the checkpoint: pass the original run's flags
    double noise_level = 0.04,
    bool use_rotation = false,
    int csl_m = 1,
    int csl_n = 0,
    int csl_kx = 1,
    int csl_ky = 1,
    double rotation_angle = 0.0,
    const std::string& bc = "periodic",
    const std::string& geometry_json = "",
    int save_vtk_every = 0);

