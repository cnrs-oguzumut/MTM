#pragma once
#ifndef LANGEVIN_INTEGRATOR_H
#define LANGEVIN_INTEGRATOR_H

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <array>
#include <functional>
#include <memory>
#include <random>
#include <vector>

#include "../geometry/DomainDimensions.h"
#include "../geometry/Point2D.h"
#include "../mesh/ElementTriangle2D.h"
#include "../mesh/Remesher.h"
#include "LatticeOptimizer.h"
#include "PreconditionedLBFGS.h"
#include "SparseCholesky.h"

struct LangevinOptions {
  double kBT = 0.01;
  double dt = 1e-3;
  int num_steps = 5000;
  bool preconditioned = false; // false = plain M=I; true = Laplacian M = d_bar * (L + lambda*I)^{-1}
  double precond_shift_rel = 0.05;
  int precond_refresh_every = 200;
  bool use_mala = false;       // Metropolis-Adjusted Langevin acceptance using M^{-1} norm
  double min_det_F = 0.05;     // Hard inversion guard before calling energy evaluation
  double max_disp_a0 = 0.25;   // Single-step nodal displacement cap before step-halving
  int remesh_check_every = 5;
  double det_remesh_trigger = 0.25;
  int full_remesh_every = 500;
  bool zero_com_drift = true;
  unsigned int seed = 42;
};

struct PeriodicMeshContext {
  AdaptiveMesher* mesher = nullptr;
  Eigen::Matrix<double, 3, 2> dndx = Eigen::Matrix<double, 3, 2>::Zero();
  DomainDimensions domain_dims{0.0, 0.0};
  std::array<double, 2> offsets{0.0, 0.0};
  Eigen::Matrix2d F_ext = Eigen::Matrix2d::Identity();
  bool pbc = true;
};

struct LangevinStepStats {
  bool accepted = true;
  int halvings = 0;
  int flips = 0;
  bool full_remesh = false;
  double energy = 0.0;
  double grad_rms = 0.0;
  double min_det_F = 1.0;
};

struct LangevinSummary {
  int steps_completed = 0;
  int accepted_steps = 0;
  int rejected_steps = 0;
  int total_halvings = 0;
  int total_flips = 0;
  int total_full_remeshes = 0;
  double tau_elapsed = 0.0;
  double final_energy = 0.0;
  double min_det_F_seen = 1.0;
  double wall_seconds = 0.0;
};

// Fast OpenMP lower-bound check on element Jacobian determinants det(F_e) using
// raw solver array x without evaluating the pair/Zanzotto energy.
double computeMinActiveDetF(const alglib::real_1d_array& x, const UserData& userData);

// Wrap node coordinates into the deformed fundamental cell F_ext([0, Lx) x [0, Ly))
// immediately prior to a periodic CGAL remesh (never call between remeshes while
// element trans[] vectors are fixed).
void wrapPeriodicPointsToFundamentalCell(std::vector<Point2D>& points,
                                         const DomainDimensions& domain_dims,
                                         const std::array<double, 2>& offsets,
                                         const Eigen::Matrix2d& F_ext);

// In-place periodic/finite Lawson edge-flipper. Reconnects strictly convex quads
// that violate the Delaunay incircle criterion while guaranteeing det(F) > min_det_F
// on both flipped triangles.
int performLocalDelaunayFlips(std::vector<ElementTriangle2D>& elements,
                              const std::vector<size_t>& active_elements,
                              const std::vector<Point2D>& points,
                              const alglib::real_1d_array& x,
                              const Eigen::Matrix2d& F_ext,
                              const Eigen::Matrix<double, 3, 2>& dndx,
                              const DomainDimensions& domain_dims,
                              const std::array<double, 2>& offsets,
                              bool pbc,
                              double min_det_F,
                              int max_passes = 8);

class LangevinIntegrator {
public:
  explicit LangevinIntegrator(const LangevinOptions& opts = LangevinOptions{});

  const LangevinOptions& options() const { return opts_; }
  void setOptions(const LangevinOptions& opts) { opts_ = opts; }
  void invalidatePreconditioner();

  LangevinStepStats step(alglib::real_1d_array& x,
                         UserData* userData,
                         PeriodicMeshContext* mesh_ctx,
                         int step_index);

  LangevinSummary run(alglib::real_1d_array& x,
                      UserData* userData,
                      PeriodicMeshContext* mesh_ctx,
                      int num_steps,
                      const std::function<void(int step, double tau, const LangevinStepStats&)>& callback = nullptr);

private:
  bool ensureLaplacianFactor(UserData* userData);
  void applyMobility(const std::vector<double>& gx,
                     const std::vector<double>& gy,
                     std::vector<double>& vx,
                     std::vector<double>& vy);
  void sampleNoise(std::vector<double>& wx, std::vector<double>& wy);
  double inverseMobilityNormSq(const std::vector<double>& ux,
                               const std::vector<double>& uy) const;
  void projectStepConstraints(std::vector<double>& vx,
                              std::vector<double>& vy,
                              const UserData* userData,
                              bool pbc) const;
  void syncPeriodicMeshWithCGAL(alglib::real_1d_array& x,
                                UserData* userData,
                                PeriodicMeshContext* mesh_ctx);

  LangevinOptions opts_;
  std::mt19937_64 rng_;
  std::normal_distribution<double> normal_{0.0, 1.0};
  std::uniform_real_distribution<double> uniform_{0.0, 1.0};

  FastStiffnessAssembler assembler_;
  std::unique_ptr<SparseCholeskyBackend> chol_x_;
  std::unique_ptr<SparseCholeskyBackend> chol_y_;
  Eigen::SparseMatrix<double> L_cached_;
  bool precond_valid_ = false;
  bool precond_analyzed_ = false;
  int precond_n_ = -1;
  double d_bar_ = 1.0;
  double shift_ = 0.0;
  int steps_since_precond_ = 0;
  bool topology_dirty_ = true;

  // Reusable work buffers
  alglib::real_1d_array grad_;
  alglib::real_1d_array grad_trial_;
  alglib::real_1d_array x_trial_;
  std::vector<double> gx_, gy_, vx_, vy_, wx_, wy_;
  std::vector<double> gtx_, gty_, vtx_, vty_;
  std::vector<double> z_tmp_x_, z_tmp_y_;
  std::vector<double> diff_fwd_x_, diff_fwd_y_, diff_rev_x_, diff_rev_y_;
  bool have_cached_eval_ = false;
  double cached_energy_ = 0.0;
};

#endif // LANGEVIN_INTEGRATOR_H
