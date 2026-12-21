#include "../include/optimization/LangevinIntegrator.h"

#include "../include/geometry/MacroscopicGeometry.h"
#include "../include/output/configuration_saver.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <omp.h>
#include <unordered_map>

namespace {

struct EdgeKey {
  int u = 0;
  int v = 0;
  int sx = 0;
  int sy = 0;

  bool operator==(const EdgeKey& o) const {
    return u == o.u && v == o.v && sx == o.sx && sy == o.sy;
  }
};

struct EdgeKeyHash {
  size_t operator()(const EdgeKey& k) const {
    std::uint64_t h = static_cast<std::uint64_t>(k.u);
    h = h * 1315423911ULL + static_cast<std::uint64_t>(k.v) + 0x9e3779b97f4a7c15ULL;
    h = h * 1315423911ULL + static_cast<std::uint64_t>(k.sx + 1024);
    h = h * 1315423911ULL + static_cast<std::uint64_t>(k.sy + 1024);
    return static_cast<size_t>(h);
  }
};

struct EdgeIncidence {
  size_t elem[2] = {0, 0};
  int local_u[2] = {-1, -1};
  int local_v[2] = {-1, -1};
  int count = 0;
};

inline EdgeKey makeCanonicalEdgeKey(int na, const Eigen::Vector2d& Ta,
                                    int nb, const Eigen::Vector2d& Tb,
                                    double per_x, double per_y, bool pbc) {
  int sx = (pbc && per_x > 1e-12) ? static_cast<int>(std::llround((Tb.x() - Ta.x()) / per_x)) : 0;
  int sy = (pbc && per_y > 1e-12) ? static_cast<int>(std::llround((Tb.y() - Ta.y()) / per_y)) : 0;
  int u = na;
  int v = nb;
  if (u > v || (u == v && (sx < 0 || (sx == 0 && sy < 0)))) {
    std::swap(u, v);
    sx = -sx;
    sy = -sy;
  }
  return EdgeKey{u, v, sx, sy};
}

inline Eigen::Vector2d getLiveNodePos(int node_idx,
                                      const std::vector<Point2D>& points,
                                      const alglib::real_1d_array& x,
                                      const std::vector<std::pair<int, int>>& full_mapping,
                                      int n_free) {
  const auto& [orig_idx, solver_idx] = full_mapping[node_idx];
  if (solver_idx == -1) {
    return points[orig_idx].coord;
  }
  return Eigen::Vector2d(x[solver_idx], x[n_free + solver_idx]);
}

inline double cross2d(const Eigen::Vector2d& a, const Eigen::Vector2d& b) {
  return a.x() * b.y() - a.y() * b.x();
}

// Strict incircle test: returns > 0 when p_d lies strictly inside the circumcircle
// of CCW triangle (p_a, p_b, p_c).
inline double incircleDet(const Eigen::Vector2d& p_a,
                          const Eigen::Vector2d& p_b,
                          const Eigen::Vector2d& p_c,
                          const Eigen::Vector2d& p_d) {
  const double adx = p_a.x() - p_d.x();
  const double ady = p_a.y() - p_d.y();
  const double bdx = p_b.x() - p_d.x();
  const double bdy = p_b.y() - p_d.y();
  const double cdx = p_c.x() - p_d.x();
  const double cdy = p_c.y() - p_d.y();

  const double ad2 = adx * adx + ady * ady;
  const double bd2 = bdx * bdx + bdy * bdy;
  const double cd2 = cdx * cdx + cdy * cdy;

  return adx * (bdy * cd2 - bd2 * cdy)
       - ady * (bdx * cd2 - bd2 * cdx)
       + ad2 * (bdx * cdy - bdy * cdx);
}

// Exact same maximum-angle + acute-isosceles-apex ordering rule as MeshGenerator.cpp,
// returning a permutation of {0, 1, 2} with guaranteed CCW winding.
inline std::array<int, 3> reorderTriangleCCW(const std::array<Eigen::Vector2d, 3>& p) {
  double max_angle = -1.0;
  std::array<int, 3> best = {0, 1, 2};
  int isosceles_apex = -1;
  double best_iso_diff = 1.0;

  for (int o = 0; o < 3; ++o) {
    const int o1 = (o + 1) % 3;
    const int o2 = (o + 2) % 3;
    const Eigen::Vector2d v1 = p[o1] - p[o];
    const Eigen::Vector2d v2 = p[o2] - p[o];
    const double m1 = v1.norm();
    const double m2 = v2.norm();
    const double m3 = (p[o1] - p[o2]).norm();
    if (m1 > 1e-12 && m2 > 1e-12) {
      const double cos_a = std::clamp(v1.dot(v2) / (m1 * m2), -1.0, 1.0);
      const double angle = std::acos(cos_a);
      if (angle > max_angle) {
        max_angle = angle;
        best = {o, o1, o2};
      }
      const double leg_diff = std::abs(m1 - m2) / std::max(m1, m2);
      const double base_diff = std::abs(m3 - 0.5 * (m1 + m2)) / std::max(m1, m2);
      if (leg_diff < 0.01 && base_diff > 0.03 && leg_diff < best_iso_diff) {
        best_iso_diff = leg_diff;
        isosceles_apex = o;
      }
    }
  }
  if (max_angle < (75.0 * M_PI / 180.0) && isosceles_apex >= 0) {
    best = {isosceles_apex, (isosceles_apex + 1) % 3, (isosceles_apex + 2) % 3};
  }
  if (cross2d(p[best[1]] - p[best[0]], p[best[2]] - p[best[0]]) <= 0.0) {
    std::swap(best[1], best[2]);
  }
  return best;
}

inline double computeCandidateDetF(const std::array<Eigen::Vector2d, 3>& p_ord,
                                   const Eigen::Matrix<double, 3, 2>& dndx) {
  Eigen::Matrix<double, 2, 3> xe;
  xe.col(0) = p_ord[0];
  xe.col(1) = p_ord[1];
  xe.col(2) = p_ord[2];
  const Eigen::Matrix2d F = xe * dndx;
  return F.determinant();
}

} // namespace

double computeMinActiveDetF(const alglib::real_1d_array& x, const UserData& userData) {
  const auto& elements = userData.elements;
  const auto& active = userData.active_elements;
  const auto& points = userData.points;
  const auto& full_mapping = userData.full_mapping;
  const int n_free = static_cast<int>(x.length()) / 2;
  if (active.empty()) return 1.0;

  double min_det = std::numeric_limits<double>::max();
#pragma omp parallel for reduction(min : min_det) schedule(static)
  for (size_t idx = 0; idx < active.size(); ++idx) {
    const ElementTriangle2D& el = elements[active[idx]];
    Eigen::Matrix<double, 2, 3> xe;
    for (int a = 0; a < 3; ++a) {
      const int gidx = el.getNodeIndex(a);
      const Eigen::Vector2d pos = getLiveNodePos(gidx, points, x, full_mapping, n_free);
      xe.col(a) = pos + el.getEffectiveTranslation(a);
    }
    const Eigen::Matrix2d F = xe * el.getDNdX();
    const double d = F.determinant();
    if (!std::isfinite(d)) {
      min_det = -1.0;
    } else if (d < min_det) {
      min_det = d;
    }
  }
  return min_det;
}

void wrapPeriodicPointsToFundamentalCell(std::vector<Point2D>& points,
                                         const DomainDimensions& domain_dims,
                                         const std::array<double, 2>& offsets,
                                         const Eigen::Matrix2d& F_ext) {
  const double per_x = domain_dims.size_x + offsets[0];
  const double per_y = domain_dims.size_y + offsets[1];
  if (per_x <= 1e-12 || per_y <= 1e-12) return;
  const double detF = F_ext.determinant();
  if (std::abs(detF) <= 1e-12) return;
  const Eigen::Matrix2d F_inv = F_ext.inverse();

  for (auto& pt : points) {
    Eigen::Vector2d X = F_inv * pt.coord;
    X.x() -= per_x * std::floor(X.x() / per_x);
    X.y() -= per_y * std::floor(X.y() / per_y);
    if (X.x() >= per_x) X.x() -= per_x;
    if (X.y() >= per_y) X.y() -= per_y;
    pt.coord = F_ext * X;
  }
}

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
                              int max_passes) {
  if (elements.empty() || active_elements.empty()) return 0;
  const double per_x = domain_dims.size_x + offsets[0];
  const double per_y = domain_dims.size_y + offsets[1];
  const double ref_area = ElementTriangle2D::referenceElementArea(dndx);
  const int n_free = static_cast<int>(x.length()) / 2;
  if (elements[active_elements[0]].isInitialized() == false) return 0;

  // Recover full_mapping pointer once? Elements hold dof_mapping privately;
  // build a local node position lookup straight from x + points (safe when full_mapping
  // is not exposed). In periodic/full-free runs, node index == solver index; for general
  // meshes we match the active element positions directly from x when interior_mapping is
  // contiguous, or fall back by reading el.getNodeIndex(a) against points after caller syncs.
  // Better: we compute deformed positions using ElementTriangle2D's cached coords? No,
  // calculate_deformation_gradient uses x! Let's read points directly if x matches points,
  // or sync via caller. Here caller ALWAYS keeps points and x in sync OR passes points synced
  // right before calling performLocalDelaunayFlips. Wait: let's guarantee exact positions by
  // reading x inside LangevinIntegrator (where we have full_mapping) — wait, what about unit
  // test calling performLocalDelaunayFlips directly? Let's use x directly ONLY if n_free == points.size()
  // (all PBC nodes free), otherwise use points[node].coord (caller syncs before calling)!
  const bool all_free_direct = (static_cast<size_t>(n_free) == points.size());
  auto nodePos = [&](int node_idx) -> Eigen::Vector2d {
    if (all_free_direct) {
      return Eigen::Vector2d(x[node_idx], x[n_free + node_idx]);
    }
    return points[node_idx].coord;
  };

  // Approximate box tolerance
  const double shift_tol = 1e-5 * std::max({1.0, per_x, per_y});
  int total_flips = 0;

  std::unordered_map<EdgeKey, EdgeIncidence, EdgeKeyHash> edge_map;
  edge_map.reserve(active_elements.size() * 2);

  std::vector<uint8_t> tri_touched(elements.size(), 0);

  for (int pass = 0; pass < max_passes; ++pass) {
    edge_map.clear();
    for (size_t e_idx : active_elements) {
      const ElementTriangle2D& el = elements[e_idx];
      if (!el.isInitialized()) continue;
      for (int k = 0; k < 3; ++k) {
        const int a = k;
        const int b = (k + 1) % 3;
        const int na = el.getNodeIndex(a);
        const int nb = el.getNodeIndex(b);
        const Eigen::Vector2d Ta = el.getTranslation(a);
        const Eigen::Vector2d Tb = el.getTranslation(b);
        const EdgeKey key = makeCanonicalEdgeKey(na, Ta, nb, Tb, per_x, per_y, pbc);
        EdgeIncidence& inc = edge_map[key];
        if (inc.count < 2) {
          inc.elem[inc.count] = e_idx;
          inc.local_u[inc.count] = a;
          inc.local_v[inc.count] = b;
        }
        inc.count++;
      }
    }

    std::fill(tri_touched.begin(), tri_touched.end(), 0);
    int pass_flips = 0;

    for (const auto& [ekey, inc] : edge_map) {
      if (inc.count != 2) continue;
      const size_t e1_idx = inc.elem[0];
      const size_t e2_idx = inc.elem[1];
      if (e1_idx == e2_idx) continue;
      if (tri_touched[e1_idx] || tri_touched[e2_idx]) continue;

      ElementTriangle2D& e1 = elements[e1_idx];
      ElementTriangle2D& e2 = elements[e2_idx];

      // Determine CCW local indices of e1: (u, v, a)
      int i_u1 = inc.local_u[0];
      int i_v1 = inc.local_v[0];
      int i_a1 = 3 - i_u1 - i_v1;
      Eigen::Vector2d p_u1 = nodePos(e1.getNodeIndex(i_u1)) + F_ext * e1.getTranslation(i_u1);
      Eigen::Vector2d p_v1 = nodePos(e1.getNodeIndex(i_v1)) + F_ext * e1.getTranslation(i_v1);
      Eigen::Vector2d p_a1 = nodePos(e1.getNodeIndex(i_a1)) + F_ext * e1.getTranslation(i_a1);
      if (cross2d(p_v1 - p_u1, p_a1 - p_u1) <= 0.0) {
        std::swap(i_u1, i_v1);
        std::swap(p_u1, p_v1);
      }

      const int nu = e1.getNodeIndex(i_u1);
      const int nv = e1.getNodeIndex(i_v1);
      const int na = e1.getNodeIndex(i_a1);
      const Eigen::Vector2d Tu = e1.getTranslation(i_u1);
      const Eigen::Vector2d Tv = e1.getTranslation(i_v1);
      const Eigen::Vector2d Ta = e1.getTranslation(i_a1);

      // Skip degenerate self-edge (tiny torus)
      if (nu == nv) continue;

      // Match shared vertices (u, v) in e2
      int i_u2 = -1, i_v2 = -1;
      for (int k = 0; k < 3; ++k) {
        if (e2.getNodeIndex(k) == nu && i_u2 == -1) i_u2 = k;
        else if (e2.getNodeIndex(k) == nv && i_v2 == -1) i_v2 = k;
      }
      if (i_u2 < 0 || i_v2 < 0 || i_u2 == i_v2) continue;
      const int i_b2 = 3 - i_u2 - i_v2;
      const int nb = e2.getNodeIndex(i_b2);

      // Unfold e2 into e1's coordinate frame
      const Eigen::Vector2d S = Tu - e2.getTranslation(i_u2);
      const Eigen::Vector2d Tv2_shifted = e2.getTranslation(i_v2) + S;
      if ((Tv2_shifted - Tv).norm() > shift_tol) continue;

      const Eigen::Vector2d Tb = e2.getTranslation(i_b2) + S;
      // Guard against folding onto the same periodic atom
      if (na == nb && (Ta - Tb).norm() < shift_tol) continue;
      if (na == nu || na == nv || nb == nu || nb == nv) continue;

      // Skip if the new diagonal (a, b) already exists in the triangulation
      const EdgeKey new_key = makeCanonicalEdgeKey(na, Ta, nb, Tb, per_x, per_y, pbc);
      if (edge_map.find(new_key) != edge_map.end()) continue;

      const Eigen::Vector2d p_b = nodePos(nb) + F_ext * Tb;

      // Verify e2 is oriented (v, u, b) CCW (b lies on the opposite side of u->v from a)
      if (cross2d(p_u1 - p_v1, p_b - p_v1) <= 0.0) continue;

      // Strict quad convexity for CCW cycle (u -> b -> v -> a)
      const double c0 = cross2d(p_b - p_u1, p_v1 - p_b);
      const double c1 = cross2d(p_v1 - p_b, p_a1 - p_v1);
      const double c2 = cross2d(p_a1 - p_v1, p_u1 - p_a1);
      const double c3 = cross2d(p_u1 - p_a1, p_b - p_u1);
      if (c0 <= 0.0 || c1 <= 0.0 || c2 <= 0.0 || c3 <= 0.0) continue;

      // Delaunay incircle test: flip iff p_b is strictly inside circumcircle of (u, v, a)
      const double l_ref = ((p_v1 - p_u1).norm() + (p_a1 - p_v1).norm() + (p_u1 - p_a1).norm()) / 3.0;
      const double tol = 1e-7 * std::pow(std::max(1e-6, l_ref), 4);
      const double inc_det = incircleDet(p_u1, p_v1, p_a1, p_b);
      if (!(inc_det > tol)) continue;

      // Construct candidate flipped triangles: t1 = (u, b, a), t2 = (v, a, b)
      std::array<int, 3> raw_n1 = {nu, nb, na};
      std::array<Eigen::Vector2d, 3> raw_T1 = {Tu, Tb, Ta};
      std::array<Eigen::Vector2d, 3> raw_p1 = {p_u1, p_b, p_a1};
      const auto ord1 = reorderTriangleCCW(raw_p1);

      std::array<int, 3> raw_n2 = {nv, na, nb};
      std::array<Eigen::Vector2d, 3> raw_T2 = {Tv, Ta, Tb};
      std::array<Eigen::Vector2d, 3> raw_p2 = {p_v1, p_a1, p_b};
      const auto ord2 = reorderTriangleCCW(raw_p2);

      // Normalize translations so vertex 0 has trans = (0, 0)
      const Eigen::Vector2d base_T1 = raw_T1[ord1[0]];
      const Eigen::Vector2d base_T2 = raw_T2[ord2[0]];
      const Eigen::Vector2d shift_phys1 = F_ext * base_T1;
      const Eigen::Vector2d shift_phys2 = F_ext * base_T2;

      std::array<Eigen::Vector2d, 3> p1_norm = {
          raw_p1[ord1[0]] - shift_phys1,
          raw_p1[ord1[1]] - shift_phys1,
          raw_p1[ord1[2]] - shift_phys1};
      std::array<Eigen::Vector2d, 3> p2_norm = {
          raw_p2[ord2[0]] - shift_phys2,
          raw_p2[ord2[1]] - shift_phys2,
          raw_p2[ord2[2]] - shift_phys2};

      const double det1 = computeCandidateDetF(p1_norm, dndx);
      const double det2 = computeCandidateDetF(p2_norm, dndx);
      if (!(det1 > min_det_F && det2 > min_det_F)) continue;

      // Commit both triangles in place
      auto writeTri = [&](ElementTriangle2D& el,
                          const std::array<int, 3>& rn,
                          const std::array<Eigen::Vector2d, 3>& rT,
                          const std::array<int, 3>& ord,
                          const Eigen::Vector2d& base_T) {
        for (int k = 0; k < 3; ++k) {
          el.setNodeIndex(k, rn[ord[k]]);
          Eigen::Vector2d T_norm = rT[ord[k]] - base_T;
          if (std::abs(T_norm.x()) < 1e-12) T_norm.x() = 0.0;
          if (std::abs(T_norm.y()) < 1e-12) T_norm.y() = 0.0;
          el.setTranslation(k, T_norm);
        }
        el.set_shape_derivatives(dndx);
        el.setExternalDeformation(F_ext);
        el.setReferenceArea(ref_area);
        if (all_free_direct) {
          el.calculate_deformation_gradient(x);
          el.calculateCurrentArea(x);
        } else {
          el.calculate_deformation_gradient(points);
          el.calculateCurrentArea(points);
        }
        double elem_theta_rad = 0.0;
        ConfigurationSaver::computeElementGrainAlignedElasticF(el, points, nullptr, &elem_theta_rad);
        el.setQOrient(ConfigurationSaver::computeAlignmentMatrix(el.getDeformationGradient(), elem_theta_rad));
        el.setRemeshGeneration(el.getRemeshGeneration() + 1);
      };

      writeTri(e1, raw_n1, raw_T1, ord1, base_T1);
      writeTri(e2, raw_n2, raw_T2, ord2, base_T2);

      tri_touched[e1_idx] = 1;
      tri_touched[e2_idx] = 1;
      ++pass_flips;
      ++total_flips;
    }

    if (pass_flips == 0) break;
  }

  return total_flips;
}

// ============================================================================
// LangevinIntegrator
// ============================================================================

LangevinIntegrator::LangevinIntegrator(const LangevinOptions& opts)
    : opts_(opts), rng_(opts.seed) {}

void LangevinIntegrator::invalidatePreconditioner() {
  precond_valid_ = false;
  precond_analyzed_ = false;
  precond_n_ = -1;
  steps_since_precond_ = 0;
  topology_dirty_ = true;
  have_cached_eval_ = false;
}

bool LangevinIntegrator::ensureLaplacianFactor(UserData* userData) {
  if (!opts_.preconditioned) {
    precond_valid_ = false;
    d_bar_ = 1.0;
    return false;
  }

  const int n = static_cast<int>(userData->interior_mapping.size());
  if (n <= 0) {
    precond_valid_ = false;
    return false;
  }

  const bool need_rebuild =
      !precond_valid_ ||
      precond_n_ != n ||
      (topology_dirty_ && steps_since_precond_ >= opts_.precond_refresh_every);

  if (!need_rebuild) return true;

  const Eigen::SparseMatrix<double>& L = assembler_.assembleLaplacian(userData);
  L_cached_ = L;
  const double diag_mean = std::max(1e-12, L_cached_.diagonal().cwiseAbs().mean());
  d_bar_ = diag_mean;
  double shift = std::max(1e-10, opts_.precond_shift_rel * d_bar_);

  if (!chol_x_ || !chol_y_ || !precond_analyzed_ || precond_n_ != n) {
    chol_x_ = make_sparse_cholesky();
    chol_y_ = make_sparse_cholesky();
    chol_x_->analyze(L_cached_);
    chol_y_->analyze(L_cached_);
    precond_analyzed_ = true;
    precond_n_ = n;
  }

  for (int attempt = 0; attempt < 5; ++attempt) {
    bool ok_x = chol_x_->factorize(L_cached_, shift);
    bool ok_y = ok_x ? chol_y_->factorize(L_cached_, shift) : false;
    if (ok_x && ok_y) {
      shift_ = shift;
      precond_valid_ = true;
      topology_dirty_ = false;
      steps_since_precond_ = 0;
      return true;
    }
    shift *= 10.0;
  }

  std::cerr << "[LangevinIntegrator] WARNING: Laplacian Cholesky failed; falling back to plain M = I.\n";
  precond_valid_ = false;
  d_bar_ = 1.0;
  return false;
}

void LangevinIntegrator::applyMobility(const std::vector<double>& gx,
                                       const std::vector<double>& gy,
                                       std::vector<double>& vx,
                                       std::vector<double>& vy) {
  const int n = static_cast<int>(gx.size());
  vx.resize(n);
  vy.resize(n);
  if (opts_.preconditioned && precond_valid_) {
#pragma omp parallel for num_threads(2) schedule(static)
    for (int block = 0; block < 2; ++block) {
      if (block == 0) {
        chol_x_->solve(gx.data(), vx.data());
      } else {
        chol_y_->solve(gy.data(), vy.data());
      }
    }
#pragma omp parallel for simd if (n >= 4096)
    for (int i = 0; i < n; ++i) {
      vx[i] = -d_bar_ * vx[i];
      vy[i] = -d_bar_ * vy[i];
    }
  } else {
#pragma omp parallel for simd if (n >= 4096)
    for (int i = 0; i < n; ++i) {
      vx[i] = -gx[i];
      vy[i] = -gy[i];
    }
  }
}

void LangevinIntegrator::sampleNoise(std::vector<double>& wx, std::vector<double>& wy) {
  const int n = static_cast<int>(wx.size());
  if (opts_.preconditioned && precond_valid_) {
    z_tmp_x_.resize(n);
    z_tmp_y_.resize(n);
    for (int i = 0; i < n; ++i) {
      z_tmp_x_[i] = normal_(rng_);
      z_tmp_y_[i] = normal_(rng_);
    }
#pragma omp parallel for num_threads(2) schedule(static)
    for (int block = 0; block < 2; ++block) {
      if (block == 0) {
        chol_x_->apply_inverse_transpose(z_tmp_x_.data(), wx.data());
      } else {
        chol_y_->apply_inverse_transpose(z_tmp_y_.data(), wy.data());
      }
    }
    const double s = std::sqrt(d_bar_);
#pragma omp parallel for simd if (n >= 4096)
    for (int i = 0; i < n; ++i) {
      wx[i] *= s;
      wy[i] *= s;
    }
  } else {
    for (int i = 0; i < n; ++i) {
      wx[i] = normal_(rng_);
      wy[i] = normal_(rng_);
    }
  }
}

double LangevinIntegrator::inverseMobilityNormSq(const std::vector<double>& ux,
                                                 const std::vector<double>& uy) const {
  const int n = static_cast<int>(ux.size());
  if (opts_.preconditioned && precond_valid_) {
    Eigen::Map<const Eigen::VectorXd> ex(ux.data(), n);
    Eigen::Map<const Eigen::VectorXd> ey(uy.data(), n);
    const double qx = ex.dot(L_cached_ * ex) + shift_ * ex.squaredNorm();
    const double qy = ey.dot(L_cached_ * ey) + shift_ * ey.squaredNorm();
    return (qx + qy) / d_bar_;
  }
  double sum = 0.0;
#pragma omp parallel for reduction(+ : sum) if (n >= 4096)
  for (int i = 0; i < n; ++i) {
    sum += ux[i] * ux[i] + uy[i] * uy[i];
  }
  return sum;
}

void LangevinIntegrator::projectStepConstraints(std::vector<double>& vx,
                                                std::vector<double>& vy,
                                                const UserData* userData,
                                                bool pbc) const {
  const int n = static_cast<int>(vx.size());
  if (pbc && opts_.zero_com_drift && n > 1) {
    double mx = 0.0, my = 0.0;
    for (int i = 0; i < n; ++i) {
      mx += vx[i];
      my += vy[i];
    }
    mx /= static_cast<double>(n);
    my /= static_cast<double>(n);
    for (int i = 0; i < n; ++i) {
      vx[i] -= mx;
      vy[i] -= my;
    }
  }
  if (userData->macro_geom_ptr != nullptr &&
      userData->macro_geom_ptr->hasPartialDOFConstraints()) {
    for (const auto& [p_idx, d_idx] : userData->interior_mapping) {
      if (d_idx < 0 || d_idx >= n) continue;
      if (userData->macro_geom_ptr->isNodeXConstrained(p_idx)) vx[d_idx] = 0.0;
      if (userData->macro_geom_ptr->isNodeYConstrained(p_idx)) vy[d_idx] = 0.0;
    }
  }
}

void LangevinIntegrator::syncPeriodicMeshWithCGAL(alglib::real_1d_array& x,
                                                  UserData* userData,
                                                  PeriodicMeshContext* mesh_ctx) {
  if (!mesh_ctx || !mesh_ctx->mesher) return;
  const int n_vars = static_cast<int>(userData->interior_mapping.size());
  map_solver_array_to_points(x, userData->points, userData->interior_mapping, n_vars);
  if (mesh_ctx->pbc) {
    wrapPeriodicPointsToFundamentalCell(userData->points, mesh_ctx->domain_dims,
                                        mesh_ctx->offsets, mesh_ctx->F_ext);
    map_points_to_solver_array(x, userData->points, userData->interior_mapping, n_vars);
  }
  auto [new_elems, new_active] =
      mesh_ctx->mesher->createMesh(userData->points, x, mesh_ctx->F_ext, &mesh_ctx->dndx);
  userData->elements = std::move(new_elems);
  userData->active_elements = std::move(new_active);
  for (auto& el : userData->elements) {
    el.set_reference_mesh(userData->points);
    el.set_dof_mapping(userData->full_mapping);
    el.setExternalDeformation(mesh_ctx->F_ext);
  }
  invalidatePreconditioner();
}

LangevinStepStats LangevinIntegrator::step(alglib::real_1d_array& x,
                                           UserData* userData,
                                           PeriodicMeshContext* mesh_ctx,
                                           int step_index) {
  LangevinStepStats stats;
  const int n = static_cast<int>(userData->interior_mapping.size());
  if (n <= 0) return stats;

  const bool pbc = (mesh_ctx != nullptr) ? mesh_ctx->pbc : true;
  const double a0 = std::max(1e-6, userData->ideal_lattice_parameter);
  const double dt = opts_.dt;
  const double kBT = std::max(0.0, opts_.kBT);

  // Resize work arrays once
  if (grad_.length() != 2 * n) {
    grad_.setlength(2 * n);
    grad_trial_.setlength(2 * n);
    x_trial_.setlength(2 * n);
    gx_.resize(n); gy_.resize(n);
    vx_.resize(n); vy_.resize(n);
    wx_.resize(n); wy_.resize(n);
    gtx_.resize(n); gty_.resize(n);
    vtx_.resize(n); vty_.resize(n);
    diff_fwd_x_.resize(n); diff_fwd_y_.resize(n);
    diff_rev_x_.resize(n); diff_rev_y_.resize(n);
  }

  // Optional periodic full CGAL sync before step
  if (mesh_ctx && mesh_ctx->mesher && opts_.full_remesh_every > 0 &&
      step_index > 0 && (step_index % opts_.full_remesh_every) == 0) {
    syncPeriodicMeshWithCGAL(x, userData, mesh_ctx);
    stats.full_remesh = true;
  }

  // Evaluate current energy & gradient (reuse cache from previous accepted MALA step)
  double E_cur = 0.0;
  if (have_cached_eval_) {
    E_cur = cached_energy_;
  } else {
    const double cur_det = computeMinActiveDetF(x, *userData);
    if (cur_det < opts_.min_det_F && mesh_ctx && mesh_ctx->mesher) {
      syncPeriodicMeshWithCGAL(x, userData, mesh_ctx);
      stats.full_remesh = true;
    }
    minimize_energy_with_triangles(x, E_cur, grad_, userData);
    cached_energy_ = E_cur;
    have_cached_eval_ = true;
  }

  double g_sq = 0.0;
  for (int i = 0; i < n; ++i) {
    gx_[i] = grad_[i];
    gy_[i] = grad_[n + i];
    g_sq += gx_[i] * gx_[i] + gy_[i] * gy_[i];
  }
  stats.grad_rms = std::sqrt(g_sq / static_cast<double>(2 * n));

  ensureLaplacianFactor(userData);
  ++steps_since_precond_;

  // Compute mobility-preconditioned drift v = -M grad E and noise w = M^{1/2} xi
  applyMobility(gx_, gy_, vx_, vy_);
  projectStepConstraints(vx_, vy_, userData, pbc);

  if (kBT > 0.0) {
    sampleNoise(wx_, wy_);
    projectStepConstraints(wx_, wy_, userData, pbc);
  } else {
    std::fill(wx_.begin(), wx_.end(), 0.0);
    std::fill(wy_.begin(), wy_.end(), 0.0);
  }

  const double max_disp_lim = opts_.max_disp_a0 * a0;
  double eta = 1.0;
  bool trial_valid = false;
  double trial_min_det = -1.0;

  if (opts_.use_mala && kBT > 0.0) {
    const double noise_amp = std::sqrt(2.0 * kBT * dt);
    double max_d = 0.0;
    for (int i = 0; i < n; ++i) {
      const double dx = dt * vx_[i] + noise_amp * wx_[i];
      const double dy = dt * vy_[i] + noise_amp * wy_[i];
      max_d = std::max(max_d, std::hypot(dx, dy));
      x_trial_[i] = x[i] + dx;
      x_trial_[n + i] = x[n + i] + dy;
    }
    trial_min_det = computeMinActiveDetF(x_trial_, *userData);
    if (std::isfinite(max_d) && max_d <= max_disp_lim && trial_min_det >= opts_.min_det_F) {
      double E_trial = 0.0;
      minimize_energy_with_triangles(x_trial_, E_trial, grad_trial_, userData);
      if (std::isfinite(E_trial)) {
        for (int i = 0; i < n; ++i) {
          gtx_[i] = grad_trial_[i];
          gty_[i] = grad_trial_[n + i];
        }
        applyMobility(gtx_, gty_, vtx_, vty_);
        projectStepConstraints(vtx_, vty_, userData, pbc);

        for (int i = 0; i < n; ++i) {
          const double dpx = x_trial_[i] - x[i];
          const double dpy = x_trial_[n + i] - x[n + i];
          diff_fwd_x_[i] = dpx - dt * vx_[i];
          diff_fwd_y_[i] = dpy - dt * vy_[i];
          diff_rev_x_[i] = -dpx - dt * vtx_[i];
          diff_rev_y_[i] = -dpy - dt * vty_[i];
        }
        const double q_fwd = inverseMobilityNormSq(diff_fwd_x_, diff_fwd_y_);
        const double q_rev = inverseMobilityNormSq(diff_rev_x_, diff_rev_y_);
        const double log_alpha =
            -(E_trial - E_cur) / kBT - (q_rev - q_fwd) / (4.0 * kBT * dt);

        if (std::isfinite(log_alpha) && (log_alpha >= 0.0 || std::log(std::max(1e-300, uniform_(rng_))) < log_alpha)) {
          for (int i = 0; i < 2 * n; ++i) {
            x[i] = x_trial_[i];
            grad_[i] = grad_trial_[i];
          }
          cached_energy_ = E_trial;
          have_cached_eval_ = true;
          stats.accepted = true;
          stats.energy = E_trial;
          stats.min_det_F = trial_min_det;
        } else {
          stats.accepted = false;
          stats.energy = E_cur;
          stats.min_det_F = computeMinActiveDetF(x, *userData);
        }
      } else {
        stats.accepted = false;
        stats.energy = E_cur;
        stats.min_det_F = computeMinActiveDetF(x, *userData);
      }
    } else {
      stats.accepted = false;
      stats.energy = E_cur;
      stats.min_det_F = computeMinActiveDetF(x, *userData);
    }
  } else {
    // Unadjusted overdamped step with inversion guard + matched Brownian step-halving
    for (int h = 0; h <= 6; ++h) {
      const double eff_dt = eta * dt;
      const double noise_amp = std::sqrt(2.0 * kBT * eff_dt);
      double max_d = 0.0;
      for (int i = 0; i < n; ++i) {
        const double dx = eff_dt * vx_[i] + noise_amp * wx_[i];
        const double dy = eff_dt * vy_[i] + noise_amp * wy_[i];
        max_d = std::max(max_d, std::hypot(dx, dy));
        x_trial_[i] = x[i] + dx;
        x_trial_[n + i] = x[n + i] + dy;
      }
      trial_min_det = computeMinActiveDetF(x_trial_, *userData);
      if (std::isfinite(max_d) && max_d <= max_disp_lim && trial_min_det >= opts_.min_det_F) {
        trial_valid = true;
        stats.halvings = h;
        break;
      }
      eta *= 0.5;
    }

    if (trial_valid) {
      for (int i = 0; i < 2 * n; ++i) x[i] = x_trial_[i];
      have_cached_eval_ = false;
      stats.accepted = true;
      stats.min_det_F = trial_min_det;
      stats.energy = E_cur; // refreshed on next step or below if callback needs exact
    } else {
      stats.accepted = false;
      stats.halvings = 7;
      stats.energy = E_cur;
      stats.min_det_F = computeMinActiveDetF(x, *userData);
    }
  }

  // Trigger in-place periodic Lawson edge flips periodically or when near inversion
  const bool need_flip_check =
      mesh_ctx != nullptr &&
      ((opts_.remesh_check_every > 0 && ((step_index + 1) % opts_.remesh_check_every) == 0) ||
       !stats.accepted ||
       stats.min_det_F < opts_.det_remesh_trigger);

  if (need_flip_check && mesh_ctx != nullptr) {
    map_solver_array_to_points(x, userData->points, userData->interior_mapping, n);
    const int flips = performLocalDelaunayFlips(
        userData->elements, userData->active_elements, userData->points, x,
        mesh_ctx->F_ext, mesh_ctx->dndx, mesh_ctx->domain_dims, mesh_ctx->offsets,
        mesh_ctx->pbc, opts_.min_det_F, 8);
    stats.flips = flips;
    if (flips > 0) {
      topology_dirty_ = true;
      have_cached_eval_ = false;
      stats.min_det_F = computeMinActiveDetF(x, *userData);
    }
    // Fallback to full CGAL rebuild if any element remains dangerously compressed
    if (mesh_ctx->mesher && stats.min_det_F < opts_.det_remesh_trigger * 0.6) {
      syncPeriodicMeshWithCGAL(x, userData, mesh_ctx);
      stats.full_remesh = true;
      stats.min_det_F = computeMinActiveDetF(x, *userData);
    }
  }

  return stats;
}

LangevinSummary LangevinIntegrator::run(
    alglib::real_1d_array& x,
    UserData* userData,
    PeriodicMeshContext* mesh_ctx,
    int num_steps,
    const std::function<void(int step, double tau, const LangevinStepStats&)>& callback) {
  const auto t0 = std::chrono::steady_clock::now();
  LangevinSummary summary;
  if (num_steps <= 0) {
    if (!have_cached_eval_) {
      double E0 = 0.0;
      const int n = static_cast<int>(userData->interior_mapping.size());
      if (grad_.length() != 2 * n) grad_.setlength(2 * n);
      minimize_energy_with_triangles(x, E0, grad_, userData);
      cached_energy_ = E0;
      have_cached_eval_ = true;
    }
    summary.final_energy = cached_energy_;
    summary.min_det_F_seen = computeMinActiveDetF(x, *userData);
    return summary;
  }

  for (int s = 0; s < num_steps; ++s) {
    LangevinStepStats st = step(x, userData, mesh_ctx, s);
    summary.steps_completed = s + 1;
    if (st.accepted) summary.accepted_steps++;
    else summary.rejected_steps++;
    summary.total_halvings += st.halvings;
    summary.total_flips += st.flips;
    if (st.full_remesh) summary.total_full_remeshes++;
    summary.min_det_F_seen = std::min(summary.min_det_F_seen, st.min_det_F);
    summary.tau_elapsed = (s + 1) * opts_.dt;
    summary.final_energy = st.energy;
    if (callback) {
      callback(s + 1, summary.tau_elapsed, st);
    }
  }

  // Ensure final energy is exact at returned x
  const int n = static_cast<int>(userData->interior_mapping.size());
  if (grad_.length() != 2 * n) grad_.setlength(2 * n);
  if (!have_cached_eval_) {
    double E_fin = 0.0;
    minimize_energy_with_triangles(x, E_fin, grad_, userData);
    cached_energy_ = E_fin;
    have_cached_eval_ = true;
  }
  summary.final_energy = cached_energy_;
  map_solver_array_to_points(x, userData->points, userData->interior_mapping, n);
  summary.wall_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return summary;
}
