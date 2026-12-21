#include "MacroscopicGeometryInternal.h"
#include "../../include/lattice_energy/ReferenceFrame.h"
#include "../../include/geometry/DomainInfo.h"
#include "../../include/geometry/LatticeGenerator.h"
#include "../../include/optimization/LatticeOptimizer.h"
#include "../../include/mesh/ElementTriangle2D.h"
#include "../../include/utils/dislocation_utils.h"
#include <unordered_set>
#include <unordered_map>
#include <limits>
#include <fstream>
#include <sstream>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <random>
#include <cctype>

// ==================== VORONOI SEED HELPERS (mirrored in LatticeLauncher MacroscopicGeometryModels.swift) ====================
// NOTE: this file is compiled with -ffast-math (finite-math-only), so never compare against infinity() here:
// the comparisons may be folded away. Use numeric_limits<double>::max() as the "no value yet" sentinel.
namespace {
struct VoronoiLCG {
    uint64_t state;
    explicit VoronoiLCG(int seed)
        : state(static_cast<uint64_t>(static_cast<int64_t>(seed == 0 ? 42 : seed))) {}
    double next() {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>((state >> 11) & 0x1FFFFFULL) / static_cast<double>(0x1FFFFFULL);
    }
};

inline double wrapUnit(double v) {
    v -= std::floor(v);
    return (v >= 1.0) ? 0.0 : v;
}

inline double minImage(double d, double L) {
    return d - L * std::round(d / L);
}
} // namespace

double latticeMisorientationDeg(double theta_a_deg, double theta_b_deg, double symmetry_deg) {
    const double sym = (symmetry_deg > 1e-9) ? symmetry_deg : 90.0;
    double d = std::fmod(std::abs(theta_a_deg - theta_b_deg), sym);
    return std::min(d, sym - d);
}

std::vector<std::pair<int, int>> voronoiNeighbourPairs(const std::vector<VoronoiGrainSeed>& seeds,
                                                       double aspect, bool periodic, int samples) {
    const int ng = static_cast<int>(seeds.size());
    std::vector<std::pair<int, int>> pairs;
    if (ng < 2) return pairs;
    const int n = std::max(16, samples);
    const double asp = (aspect > 1e-9) ? aspect : 1.0;
    std::vector<int> owner(static_cast<size_t>(n * n), 0);
    for (int iy = 0; iy < n; ++iy) {
        const double y = (iy + 0.5) / n;
        for (int ix = 0; ix < n; ++ix) {
            const double x = (ix + 0.5) / n;
            int best = 0;
            double best_d2 = std::numeric_limits<double>::max();
            for (int k = 0; k < ng; ++k) {
                double dx = x - seeds[k].cx;
                double dy = y - seeds[k].cy;
                if (periodic) { dx = minImage(dx, 1.0); dy = minImage(dy, 1.0); }
                const double d2 = dx * dx * asp * asp + dy * dy;
                if (d2 < best_d2) { best_d2 = d2; best = k; }
            }
            owner[static_cast<size_t>(iy * n + ix)] = best;
        }
    }
    std::vector<char> adj(static_cast<size_t>(ng * ng), 0);
    auto mark = [&](int a, int b) {
        if (a == b) return;
        if (a > b) std::swap(a, b);
        adj[static_cast<size_t>(a * ng + b)] = 1;
    };
    for (int iy = 0; iy < n; ++iy) {
        for (int ix = 0; ix < n; ++ix) {
            const int o = owner[static_cast<size_t>(iy * n + ix)];
            if (ix + 1 < n) mark(o, owner[static_cast<size_t>(iy * n + ix + 1)]);
            else if (periodic) mark(o, owner[static_cast<size_t>(iy * n)]);
            if (iy + 1 < n) mark(o, owner[static_cast<size_t>((iy + 1) * n + ix)]);
            else if (periodic) mark(o, owner[static_cast<size_t>(ix)]);
        }
    }
    for (int a = 0; a < ng; ++a)
        for (int b = a + 1; b < ng; ++b)
            if (adj[static_cast<size_t>(a * ng + b)]) pairs.emplace_back(a, b);
    return pairs;
}

std::vector<VoronoiGrainSeed> generateVoronoiSeeds(const MicrostructureConfig& micro, double aspect, bool periodic,
                                                   double symmetry_deg) {
    const int ng = std::clamp(micro.num_grains, 2, 64);
    const int cols = std::max(1, static_cast<int>(std::ceil(std::sqrt(static_cast<double>(ng)))));
    const int rows = std::max(1, static_cast<int>(std::ceil(static_cast<double>(ng) / cols)));
    const double t_min = std::min(micro.theta_min_deg, micro.theta_max_deg);
    const double t_max = std::max(micro.theta_min_deg, micro.theta_max_deg);
    VoronoiLCG rng(micro.random_seed);

    std::vector<VoronoiGrainSeed> seeds;
    seeds.reserve(static_cast<size_t>(ng));
    for (int k = 0; k < ng; ++k) {
        const int r = k / cols;
        const int c = k % cols;
        const double jx = 0.20 + 0.60 * rng.next();
        const double jy = 0.20 + 0.60 * rng.next();
        const double cx = std::min(0.94, std::max(0.06, (c + jx) / cols));
        const double cy = std::min(0.94, std::max(0.06, (r + jy) / rows));
        const double th = t_min + (t_max - t_min) * rng.next();
        VoronoiGrainSeed s;
        s.id = k;
        s.cx = std::round(cx * 1000.0) / 1000.0;
        s.cy = std::round(cy * 1000.0) / 1000.0;
        s.theta_deg = std::round(th * 10.0) / 10.0;
        seeds.push_back(s);
    }

    // Optional neighbour misorientation floor: redraw theta_k (bounded retries, best candidate kept)
    // against already-assigned Voronoi neighbours j < k
    if (micro.min_misorientation_deg > 1e-9) {
        std::vector<std::vector<int>> nbrs(static_cast<size_t>(ng));
        for (const auto& [a, b] : voronoiNeighbourPairs(seeds, aspect, periodic)) {
            nbrs[static_cast<size_t>(b)].push_back(a); // only lower-index neighbours constrain grain b
        }
        for (int k = 0; k < ng; ++k) {
            auto worst = [&](double th) {
                double w = std::numeric_limits<double>::max();
                for (int j : nbrs[static_cast<size_t>(k)]) {
                    w = std::min(w, latticeMisorientationDeg(th, seeds[static_cast<size_t>(j)].theta_deg, symmetry_deg));
                }
                return w;
            };
            double best = seeds[static_cast<size_t>(k)].theta_deg;
            double best_score = worst(best);
            if (best_score >= micro.min_misorientation_deg) continue;
            for (int attempt = 0; attempt < 64; ++attempt) {
                const double th = std::round((t_min + (t_max - t_min) * rng.next()) * 10.0) / 10.0;
                const double sc = worst(th);
                if (sc > best_score) { best = th; best_score = sc; }
                if (sc >= micro.min_misorientation_deg) break;
            }
            seeds[static_cast<size_t>(k)].theta_deg = best;
        }
    }
    return seeds;
}

int findSelfContactingVoronoiCell(const std::vector<VoronoiGrainSeed>& seeds, double size_x, double size_y,
                                  double min_gap) {
    const int ng = static_cast<int>(seeds.size());
    if (ng < 2) return 0;
    // A cell touches its own periodic image iff some point on the boundary of its seed-centred
    // half-period box [-Lx/2, Lx/2] x [-Ly/2, Ly/2] is still owned by it (that point is equidistant
    // from the seed and its image). Require every such point to be closer to another seed by min_gap.
    const double step = std::max(1e-6, 0.25 * std::max(min_gap, 1e-3 * std::min(size_x, size_y)));
    const int n_x = std::max(8, static_cast<int>(std::ceil(size_x / step)));
    const int n_y = std::max(8, static_cast<int>(std::ceil(size_y / step)));
    for (int k = 0; k < ng; ++k) {
        const double sx = seeds[k].cx * size_x;
        const double sy = seeds[k].cy * size_y;
        auto ownedByK = [&](double rx, double ry) {
            const double d_k = std::hypot(rx, ry);
            const double px = sx + rx, py = sy + ry;
            for (int j = 0; j < ng; ++j) {
                if (j == k) continue;
                const double dx = minImage(px - seeds[j].cx * size_x, size_x);
                const double dy = minImage(py - seeds[j].cy * size_y, size_y);
                if (std::hypot(dx, dy) < d_k - min_gap) return false;
            }
            return true;
        };
        for (int i = 0; i <= n_y; ++i) {
            const double ry = -0.5 * size_y + size_y * i / n_y;
            if (ownedByK(-0.5 * size_x, ry) || ownedByK(0.5 * size_x, ry)) return k;
        }
        for (int i = 0; i <= n_x; ++i) {
            const double rx = -0.5 * size_x + size_x * i / n_x;
            if (ownedByK(rx, -0.5 * size_y) || ownedByK(rx, 0.5 * size_y)) return k;
        }
    }
    return -1;
}

std::pair<std::vector<Point2D>, DomainDimensions>
MacroscopicGeometryConfig::generateMicrostructureLattice(
    const std::string& lattice_type,
    int nx, int ny,
    double lattice_a0,
    double fallback_theta_deg,
    int potential_mode) {

    if (microstructure.mode == MicrostructureMode::PeriodicDislocations) {
        return generatePeriodicDislocationLattice(lattice_type, nx, ny, lattice_a0, potential_mode);
    }

    const double a = (lattice_a0 > 0.0) ? lattice_a0 : 1.0;
    a0 = a;
    const double sqrt3 = std::sqrt(3.0);
    double size_x = nx * a;
    double size_y = (lattice_type == "triangular") ? (ny * a * sqrt3 * 0.5) : (ny * a);
    const double d_lat = (lattice_type == "triangular") ? (a * sqrt3 * 0.5) : a;
    const double r_box = std::hypot(size_x, size_y);
    const int n_span = static_cast<int>(std::ceil(r_box / d_lat)) + 4;
    const double tol = 1e-5 * a;

    std::vector<Point2D> raw_points;
    std::vector<bool> raw_is_overhang;

    auto appendGrainPoints = [&](int gid, double theta_deg, double origin_x, double origin_y,
                                 const std::function<bool(double, double)>& region_pred) {
        const double theta_rad = theta_deg * M_PI / 180.0;
        const double cos_th = std::cos(theta_rad);
        const double sin_th = std::sin(theta_rad);

        const double a1_x = a * cos_th;
        const double a1_y = a * sin_th;
        const double a2_x = (lattice_type == "triangular") ? a * (0.5 * cos_th - 0.5 * sqrt3 * sin_th) : (-a * sin_th);
        const double a2_y = (lattice_type == "triangular") ? a * (0.5 * sin_th + 0.5 * sqrt3 * cos_th) : (a * cos_th);

        for (int i = -n_span; i <= n_span; ++i) {
            for (int j = -n_span; j <= n_span; ++j) {
                double rx = origin_x + i * a1_x + j * a2_x;
                double ry = origin_y + i * a1_y + j * a2_y;
                if (rx >= -tol && rx <= size_x + tol && ry >= -tol && ry <= size_y + tol) {
                    if (region_pred(rx, ry)) {
                        raw_points.emplace_back(rx, ry, gid, theta_deg);
                    }
                }
            }
        }
    };

    if (microstructure.mode == MicrostructureMode::Bicrystal) {
        const double p_gb_x = std::clamp(microstructure.gb_cx, 0.0, 1.0) * size_x;
        const double p_gb_y = std::clamp(microstructure.gb_cy, 0.0, 1.0) * size_y;
        const double phi_rad = microstructure.gb_angle_deg * M_PI / 180.0;
        // Normal vector to the GB plane: phi = 0 deg -> vertical boundary (normal = +x),
        // phi = 90 deg -> horizontal boundary (normal = +y)
        const double nx_gb = std::cos(phi_rad);
        const double ny_gb = std::sin(phi_rad);

        // General (m, n) CSL Rationalizer (gb_code / aimsgb):
        // Snap near-CSL angles (within 0.025 deg of exact CSL angles for coprime m <= 18)
        // relative to the GB plane so that UI-rounded values produce exact CSL periodicity
        // along the entire boundary without drift between the two halves.
        int matched_csl_m = 0;
        int matched_csl_n = 0;
        bool matched_csl_tri = false;
        auto snapNearCSLAngle = [&](double theta_in_deg) -> double {
            const double rel_deg = theta_in_deg - microstructure.gb_angle_deg;
            double best_diff = 0.025;
            double best_target_rel = rel_deg;
            if (lattice_type == "triangular") {
                for (int m = 1; m <= 18; ++m) {
                    for (int n = 0; n <= m; ++n) {
                        if (n == 0 && m > 1) continue;
                        if (n == m && m > 1) continue;
                        if (n > 0 && std::gcd(m, n) != 1) continue;
                        const double exact_abs =
                            std::atan2(sqrt3 * static_cast<double>(n), static_cast<double>(2 * m + n)) * 180.0 / M_PI;
                        for (double sgn : {-1.0, 1.0}) {
                            const double target_rel = sgn * exact_abs;
                            const double diff = std::abs(rel_deg - target_rel);
                            if (diff < best_diff) {
                                best_diff = diff;
                                best_target_rel = target_rel;
                                matched_csl_m = m;
                                matched_csl_n = n;
                                matched_csl_tri = true;
                            }
                        }
                    }
                }
            } else if (lattice_type == "square") {
                for (int m = 1; m <= 18; ++m) {
                    for (int n = 1; n <= m; ++n) {
                        if (std::gcd(m, n) != 1) continue;
                        const double exact_abs = std::atan2(static_cast<double>(n), static_cast<double>(m)) * 180.0 / M_PI;
                        for (double sgn : {-1.0, 1.0}) {
                            const double target_rel = sgn * exact_abs;
                            const double diff = std::abs(rel_deg - target_rel);
                            if (diff < best_diff) {
                                best_diff = diff;
                                best_target_rel = target_rel;
                                matched_csl_m = m;
                                matched_csl_n = n;
                                matched_csl_tri = false;
                            }
                        }
                    }
                }
            } else {
                return theta_in_deg;
            }
            if (best_diff < 0.025) {
                return microstructure.gb_angle_deg + best_target_rel;
            }
            return theta_in_deg;
        };

        const double th1_exact = snapNearCSLAngle(microstructure.theta1_deg);
        const double th2_exact = snapNearCSLAngle(microstructure.theta2_deg);

        // Include a small coincidence capture band (±0.02 * a) on the GB plane for both grains,
        // plus an extended half-seam overhang capture band (0.5 * d_min) in MergeMidpoint mode so
        // symmetric/low-angle twin pairs straddling the plane (0.02a < |dist| <= 0.5*d_min) can merge
        // back onto the boundary rather than leaving monovacancy gaps. Unmerged overhangs are discarded.
        const double gb_coincidence_band = 0.02 * a;
        const double d_min_prelim = std::clamp(microstructure.min_seam_distance_a0, 0.15, 0.98) * a;
        const double gb_capture_band = (microstructure.seam_resolution == SeamOverlapResolution::MergeMidpoint)
            ? std::max(gb_coincidence_band, 0.5 * d_min_prelim)
            : gb_coincidence_band;
        const double tx_gb = -ny_gb;
        const double ty_gb = nx_gb;
        const double delta_par = microstructure.gb_tangential_shift_a0 * a;

        // Grain 0: left/lower half-space (dist <= +gb_capture_band)
        appendGrainPoints(0, th1_exact,
                          p_gb_x - 0.5 * delta_par * tx_gb,
                          p_gb_y - 0.5 * delta_par * ty_gb,
                          [&](double x, double y) {
                              double dist = (x - p_gb_x) * nx_gb + (y - p_gb_y) * ny_gb;
                              return dist <= gb_capture_band;
                          });

        // Grain 1: right/upper half-space (dist >= -gb_capture_band)
        appendGrainPoints(1, th2_exact,
                          p_gb_x + 0.5 * delta_par * tx_gb,
                          p_gb_y + 0.5 * delta_par * ty_gb,
                          [&](double x, double y) {
                              double dist = (x - p_gb_x) * nx_gb + (y - p_gb_y) * ny_gb;
                              return dist >= -gb_capture_band;
                          });

        raw_is_overhang.resize(raw_points.size(), false);
        for (size_t idx = 0; idx < raw_points.size(); ++idx) {
            const double dist = (raw_points[idx].coord.x() - p_gb_x) * nx_gb +
                                (raw_points[idx].coord.y() - p_gb_y) * ny_gb;
            raw_is_overhang[idx] = (raw_points[idx].grain_id == 0)
                ? (dist > gb_coincidence_band)
                : (dist < -gb_coincidence_band);
        }

        std::cout << "[Microstructure] Generated Bicrystal: GB center=(" << microstructure.gb_cx << ", "
                  << microstructure.gb_cy << "), phi_GB=" << microstructure.gb_angle_deg
                  << "°, theta_1=" << th1_exact << "°, theta_2=" << th2_exact
                  << "°, gap_perp=" << microstructure.gb_normal_gap_a0
                  << " a0, shift_par=" << microstructure.gb_tangential_shift_a0
                  << " a0 (raw points before seam filter: " << raw_points.size() << ")\n";
        if (matched_csl_m > 0 && (matched_csl_n > 0 || matched_csl_tri)) {
            if (matched_csl_tri) {
                const int s_val = matched_csl_m * matched_csl_m + matched_csl_m * matched_csl_n + matched_csl_n * matched_csl_n;
                const int sigma = s_val / std::gcd(s_val, 3);
                const double l_csl = (s_val % 3 == 0)
                    ? std::sqrt(static_cast<double>(sigma))
                    : std::sqrt(3.0 * static_cast<double>(sigma));
                std::cout << "[Microstructure] CSL Rationalizer (Triangular): Σ" << sigma << " (" << matched_csl_m
                          << " " << matched_csl_n << " 0), L_CSL = " << l_csl << " a0\n";
            } else {
                const int sum_sq = matched_csl_m * matched_csl_m + matched_csl_n * matched_csl_n;
                const int sigma = sum_sq / std::gcd(sum_sq, 2);
                const double l_csl = std::sqrt(static_cast<double>(sum_sq));
                const double d_mn = 1.0 / l_csl;
                std::cout << "[Microstructure] CSL Rationalizer: Σ" << sigma << " (" << matched_csl_m
                          << " " << matched_csl_n << " 0), L_CSL = " << l_csl
                          << " a0, d_(mn) = " << d_mn << " a0\n";
            }
        }

    } else if (microstructure.mode == MicrostructureMode::VoronoiPolycrystal) {
        // Ensure physical bounds are initialized before checking solid containment of Voronoi seeds
        x_min = 0.0;
        y_min = 0.0;
        Lx = size_x;
        Ly = size_y;
        a0 = a;

        const bool periodic_voronoi = microstructure.voronoi_periodic;
        const double symmetry_deg = (lattice_type == "triangular") ? 60.0 : 90.0;
        std::vector<VoronoiGrainSeed> seeds = microstructure.seeds;
        if (seeds.empty()) {
            seeds = generateVoronoiSeeds(microstructure, size_x / size_y, periodic_voronoi, symmetry_deg);
            std::cout << "[Microstructure] No explicit Voronoi seeds in JSON: generated " << seeds.size()
                      << " seeds from random_seed = " << microstructure.random_seed
                      << " (min misorientation " << microstructure.min_misorientation_deg << " deg)\n";
            if (std::getenv("MTM_VERBOSE_LOG") != nullptr) {
                for (const auto& sd : seeds) {
                    std::cout << "    seed G" << sd.id << ": (" << sd.cx << ", " << sd.cy << ") theta = " << sd.theta_deg << "\n";
                }
            }
        }

        // Guarantee every Voronoi seed lies strictly inside the carved solid domain
        // (e.g., never in the empty carved waist of a Dogbone, outside a Disk, or inside a Hole)
        int num_relocated_seeds = 0;
        for (auto& s : seeds) {
            if (periodic_voronoi) {
                // Torus: no outer shape or cutouts; fold seeds into the unit cell
                s.cx = wrapUnit(s.cx);
                s.cy = wrapUnit(s.cy);
                continue;
            }
            if (!isPointInsideSolid(s.cx * size_x, s.cy * size_y)) {
                ++num_relocated_seeds;
                bool relocated = false;
                // First try pulling horizontally toward x_hat = 0.5 at the seed's y_hat (ideal for Dogbone waist)
                for (int step = 1; step <= 20; ++step) {
                    double t = static_cast<double>(step) / 20.0;
                    double cand_x = s.cx + t * (0.5 - s.cx);
                    double cand_y = s.cy;
                    if (isPointInsideSolid(cand_x * size_x, cand_y * size_y)) {
                        // Step slightly further inward from the boundary rim
                        double inward_t = std::min(1.0, t + 0.12);
                        double inner_x = s.cx + inward_t * (0.5 - s.cx);
                        if (isPointInsideSolid(inner_x * size_x, cand_y * size_y)) {
                            cand_x = inner_x;
                        }
                        s.cx = cand_x;
                        s.cy = cand_y;
                        relocated = true;
                        break;
                    }
                }
                // Next try pulling radially toward (0.5, 0.5) (ideal for Disk or Polygon)
                if (!relocated) {
                    for (int step = 1; step <= 25; ++step) {
                        double t = static_cast<double>(step) / 25.0;
                        double cand_x = s.cx + t * (0.5 - s.cx);
                        double cand_y = s.cy + t * (0.5 - s.cy);
                        if (isPointInsideSolid(cand_x * size_x, cand_y * size_y)) {
                            double inward_t = std::min(1.0, t + 0.10);
                            double inner_x = s.cx + inward_t * (0.5 - s.cx);
                            double inner_y = s.cy + inward_t * (0.5 - s.cy);
                            if (isPointInsideSolid(inner_x * size_x, inner_y * size_y)) {
                                cand_x = inner_x;
                                cand_y = inner_y;
                            }
                            s.cx = cand_x;
                            s.cy = cand_y;
                            relocated = true;
                            break;
                        }
                    }
                }
                // Last resort (e.g. seed inside a central hole): nearest solid point on growing rings
                for (int ring = 1; !relocated && ring <= 40; ++ring) {
                    const double rad = 0.0125 * ring;
                    for (int k = 0; k < 32; ++k) {
                        const double ang = 2.0 * M_PI * k / 32.0;
                        const double tx = s.cx + rad * std::cos(ang);
                        const double ty = s.cy + rad * std::sin(ang);
                        if (isPointInsideSolid(tx * size_x, ty * size_y) &&
                            !isPointNearCutout(tx * size_x, ty * size_y, 1.5 * a)) {
                            s.cx = tx;
                            s.cy = ty;
                            relocated = true;
                            break;
                        }
                    }
                }
                if (!relocated) {
                    --num_relocated_seeds;
                    std::cerr << "[Microstructure] WARNING: Voronoi seed " << s.id
                              << " lies outside the carved solid and could not be relocated\n";
                }
            }
        }
        microstructure.seeds = seeds;
        if (num_relocated_seeds > 0) {
            std::cout << "[Microstructure] Relocated " << num_relocated_seeds
                      << " Voronoi seed(s) from outside the carved solid into the specimen interior\n";
        }

        const int ng = static_cast<int>(seeds.size());
        std::vector<Eigen::Vector2d> seed_phys(ng);
        for (int k = 0; k < ng; ++k) {
            seed_phys[k] = Eigen::Vector2d(seeds[k].cx * size_x, seeds[k].cy * size_y);
        }

        if (periodic_voronoi) {
            const int self_contact = findSelfContactingVoronoiCell(seeds, size_x, size_y, 1.0 * a);
            if (self_contact >= 0) {
                std::cerr << "[Microstructure] Fatal: periodic Voronoi grain G" << self_contact
                          << " reaches its own periodic image (or is separated from it by a grain thinner than 1 a0). "
                             "A grain cannot border itself: its two rotated copies would not line up. Use more grains "
                             "(4 or more) or move the seeds so that every grain is enclosed by other grains."
                          << std::endl;
                std::exit(EXIT_FAILURE);
            }
            // Each grain is one continuous lattice anchored at its seed, built over the seed-centred half-period
            // box (half-open, so every torus point is visited once) and folded into [0, Lx) x [0, Ly).
            // The box edges never cut a grain, so the only seams are true grain boundaries.
            const double voronoi_tie_eps = 1e-10 * a * a;
            const double half_x = 0.5 * size_x, half_y = 0.5 * size_y;
            const int n_span_p = static_cast<int>(std::ceil(std::hypot(half_x, half_y) / d_lat)) + 4;
            for (int k = 0; k < ng; ++k) {
                const double theta_rad = seeds[k].theta_deg * M_PI / 180.0;
                const double cos_th = std::cos(theta_rad), sin_th = std::sin(theta_rad);
                const double a1_x = a * cos_th, a1_y = a * sin_th;
                const double a2_x = (lattice_type == "triangular") ? a * (0.5 * cos_th - 0.5 * sqrt3 * sin_th) : (-a * sin_th);
                const double a2_y = (lattice_type == "triangular") ? a * (0.5 * sin_th + 0.5 * sqrt3 * cos_th) : (a * cos_th);
                for (int i = -n_span_p; i <= n_span_p; ++i) {
                    for (int j = -n_span_p; j <= n_span_p; ++j) {
                        const double rx = i * a1_x + j * a2_x;
                        const double ry = i * a1_y + j * a2_y;
                        if (rx < -half_x || rx >= half_x || ry < -half_y || ry >= half_y) continue;
                        double px = seed_phys[k].x() + rx;
                        double py = seed_phys[k].y() + ry;
                        const double d_k = rx * rx + ry * ry;
                        bool own = true;
                        for (int q = 0; q < ng && own; ++q) {
                            if (q == k) continue;
                            const double dx = minImage(px - seed_phys[q].x(), size_x);
                            const double dy = minImage(py - seed_phys[q].y(), size_y);
                            const double d_q = dx * dx + dy * dy;
                            if (d_q < d_k - voronoi_tie_eps) own = false;
                            else if (std::abs(d_q - d_k) <= voronoi_tie_eps && q < k) own = false;
                        }
                        if (!own) continue;
                        px -= size_x * std::floor(px / size_x);
                        py -= size_y * std::floor(py / size_y);
                        if (px >= size_x) px -= size_x;
                        if (py >= size_y) py -= size_y;
                        raw_points.emplace_back(px, py, k, seeds[k].theta_deg);
                    }
                }
            }
        }

        const double voronoi_tie_eps_np = 1e-10 * a * a;
        for (int k = 0; k < ng && !periodic_voronoi; ++k) {
            appendGrainPoints(k, seeds[k].theta_deg, seed_phys[k].x(), seed_phys[k].y(),
                              [&](double x, double y) {
                                  Eigen::Vector2d p(x, y);
                                  double d_k = (p - seed_phys[k]).squaredNorm();
                                  for (int j = 0; j < ng; ++j) {
                                      if (j == k) continue;
                                      double d_j = (p - seed_phys[j]).squaredNorm();
                                      if (d_j < d_k - voronoi_tie_eps_np) return false;
                                      if (std::abs(d_j - d_k) <= voronoi_tie_eps_np && j < k) return false;
                                  }
                                  return true;
                              });
        }

        std::cout << "[Microstructure] Generated " << (periodic_voronoi ? "periodic (T^2) " : "")
                  << "2D Voronoi Polycrystal with " << ng
                  << " grains (raw points before seam filter: " << raw_points.size() << ")\n";
    } else if (microstructure.mode == MicrostructureMode::SubgrainNetwork) {
        // Hallberg et al. (Acta Materialia 2026) Fig. 1a/1b periodic CSL subgrain network
        const bool is_tri = (lattice_type == "triangular");
        int m = microstructure.subgrain_csl_m;
        int n = microstructure.subgrain_csl_n;
        if (m <= 0) {
            if (is_tri) { m = 3; n = 1; } // Sigma 13, 2*theta = 27.80 deg ([111] analog)
            else        { m = 5; n = 1; } // Sigma 13, 2*theta = 22.62 deg ([001] analog)
        }
        auto unit_csl = LatticeGenerator::generate_csl_lattice(lattice_type, m, n, 1, 1, a);
        const int kx = std::max(2, static_cast<int>(std::round(size_x / std::max(1e-6, unit_csl.Lx))));
        const int ky = std::max(2, static_cast<int>(std::round(size_y / std::max(1e-6, unit_csl.Ly))));
        auto csl = LatticeGenerator::generate_csl_lattice(lattice_type, m, n, kx, ky, a);

        size_x = csl.Lx;
        size_y = csl.Ly;
        x_min = 0.0;
        y_min = 0.0;
        Lx = size_x;
        Ly = size_y;
        a0 = a;

        // generate_csl_lattice produces angle -theta_deg; mirror y -> Ly - y produces +theta_deg
        const double theta_csl = csl.theta_deg;
        const double theta2_deg = +theta_csl;
        const double theta1_deg = microstructure.subgrain_with_hagb ? -theta_csl : +theta_csl;

        const double fx = std::clamp(microstructure.subgrain_frame_frac_x, 0.06, 0.45);
        const double fy = std::clamp(microstructure.subgrain_frame_frac_y, 0.06, 0.45);
        const double x0 = 0.5 * fx * size_x;
        const double x1 = (1.0 - 0.5 * fx) * size_x;
        const double y0 = 0.5 * fy * size_y;
        const double y1 = (1.0 - 0.5 * fy) * size_y;

        auto inGrain1Band = [&](double x, double /*y*/) { return (x < x0 || x >= x1); };
        auto inGrain2Band = [&](double x, double y) { return !inGrain1Band(x, y) && (y < y0 || y >= y1); };
        auto inSubgrainWindow = [&](double x, double y) { return x >= x0 && x < x1 && y >= y0 && y < y1; };

        auto wrapCoord = [](double v, double L) {
            v -= L * std::floor(v / L);
            if (v >= L) v -= L;
            if (v < 0.0) v += L;
            return v;
        };

        // Grain 1 (vertical framing band, wraps across x = 0 / Lx)
        for (const auto& pt : csl.points) {
            const double px = wrapCoord(pt.coord.x(), size_x);
            const double py = microstructure.subgrain_with_hagb
                ? wrapCoord(pt.coord.y(), size_y)
                : wrapCoord(size_y - pt.coord.y(), size_y);
            if (inGrain1Band(px, py)) {
                raw_points.emplace_back(px, py, 0, theta1_deg);
            }
        }
        // Grain 2 (horizontal framing band, wraps across y = 0 / Ly)
        for (const auto& pt : csl.points) {
            const double px = wrapCoord(pt.coord.x(), size_x);
            const double py = wrapCoord(size_y - pt.coord.y(), size_y);
            if (inGrain2Band(px, py)) {
                raw_points.emplace_back(px, py, 1, theta2_deg);
            }
        }

        // Staggered hexagonal subgrain centers inside [x0, x1] x [y0, y1]
        const int nx_hex = std::max(1, microstructure.subgrain_hex_nx);
        const int ny_hex = std::max(1, microstructure.subgrain_hex_ny);
        const int n_sub = nx_hex * ny_hex;
        const double win_w = x1 - x0;
        const double win_h = y1 - y0;
        const double dx_cell = win_w / static_cast<double>(nx_hex);
        const double dy_cell = win_h / static_cast<double>(ny_hex);

        std::vector<Eigen::Vector2d> sub_centers;
        std::vector<double> sub_thetas;
        sub_centers.reserve(n_sub);
        sub_thetas.reserve(n_sub);

        std::mt19937 rng(static_cast<unsigned int>(microstructure.random_seed));
        const double misori = std::max(0.0, microstructure.subgrain_misorientation_deg);
        std::uniform_real_distribution<double> ang_dist(-misori, misori);

        for (int r = 0; r < ny_hex; ++r) {
            const double cy = y0 + (static_cast<double>(r) + 0.5) * dy_cell;
            const double x_stagger = (ny_hex > 1 && nx_hex > 1) ? ((r % 2 == 1) ? 0.20 * dx_cell : -0.20 * dx_cell) : 0.0;
            for (int c = 0; c < nx_hex; ++c) {
                const double cx = x0 + (static_cast<double>(c) + 0.5) * dx_cell + x_stagger;
                sub_centers.emplace_back(cx, cy);
                sub_thetas.push_back(theta2_deg + ang_dist(rng));
            }
        }

        auto ownerSubgrain = [&](double x, double y) -> int {
            int best = 0;
            double best_d2 = std::numeric_limits<double>::max();
            for (int s = 0; s < n_sub; ++s) {
                const double dx = x - sub_centers[s].x();
                const double dy = y - sub_centers[s].y();
                const double d2 = dx * dx + dy * dy;
                if (d2 < best_d2) {
                    best_d2 = d2;
                    best = s;
                }
            }
            return best;
        };

        // Deterministic interior rotated patches (identical for HAGB & no-HAGB runs)
        struct InteriorPatch {
            int sub_id = 0;
            double px = 0.0;
            double py = 0.0;
            double r2 = 0.0;
            double dtheta_deg = 0.0;
        };
        const int n_patches_per_sub = std::max(0, microstructure.subgrain_interior_patches);
        const double patch_r = std::max(0.5, microstructure.subgrain_patch_radius_a0) * a;
        const double patch_r2 = patch_r * patch_r;
        const double patch_ang = std::abs(microstructure.subgrain_patch_angle_deg);
        std::uniform_real_distribution<double> u01(0.0, 1.0);
        std::vector<std::vector<InteriorPatch>> sub_patches(n_sub);

        if (n_patches_per_sub > 0 && patch_ang > 1e-6) {
            for (int s = 0; s < n_sub; ++s) {
                for (int p = 0; p < n_patches_per_sub; ++p) {
                    double px = sub_centers[s].x();
                    double py = sub_centers[s].y();
                    bool found = false;
                    for (int attempt = 0; attempt < 50; ++attempt) {
                        const double cand_x = sub_centers[s].x() + (u01(rng) - 0.5) * 0.85 * dx_cell;
                        const double cand_y = sub_centers[s].y() + (u01(rng) - 0.5) * 0.85 * dy_cell;
                        if (inSubgrainWindow(cand_x, cand_y) && ownerSubgrain(cand_x, cand_y) == s &&
                            cand_x - x0 > 0.6 * patch_r && x1 - cand_x > 0.6 * patch_r &&
                            cand_y - y0 > 0.6 * patch_r && y1 - cand_y > 0.6 * patch_r) {
                            px = cand_x;
                            py = cand_y;
                            found = true;
                            break;
                        }
                    }
                    const double sgn = (u01(rng) < 0.5) ? -1.0 : +1.0;
                    if (found || n_patches_per_sub <= 2) {
                        sub_patches[s].push_back(InteriorPatch{s, px, py, patch_r2, sgn * patch_ang});
                    }
                }
            }
        }

        // Populate each subgrain (and its interior patches)
        for (int s = 0; s < n_sub; ++s) {
            const double th_s = sub_thetas[s];
            const auto& patches = sub_patches[s];

            // Base subgrain lattice excluding interior patch disks
            appendGrainPoints(2 + s, th_s, sub_centers[s].x(), sub_centers[s].y(),
                              [&](double x, double y) {
                                  if (!inSubgrainWindow(x, y)) return false;
                                  if (ownerSubgrain(x, y) != s) return false;
                                  for (const auto& ptc : patches) {
                                      const double dx = x - ptc.px;
                                      const double dy = y - ptc.py;
                                      if (dx * dx + dy * dy < ptc.r2) return false;
                                  }
                                  return true;
                              });

            // Interior patch disks (earlier patch wins on overlap; grain_theta_deg stores host subgrain th_s)
            for (size_t pidx = 0; pidx < patches.size(); ++pidx) {
                const auto& ptc = patches[pidx];
                const double theta_rad = (th_s + ptc.dtheta_deg) * M_PI / 180.0;
                const double cos_t = std::cos(theta_rad);
                const double sin_t = std::sin(theta_rad);
                const double a1x = a * cos_t, a1y = a * sin_t;
                const double a2x = is_tri ? a * (0.5 * cos_t - 0.5 * sqrt3 * sin_t) : (-a * sin_t);
                const double a2y = is_tri ? a * (0.5 * sin_t + 0.5 * sqrt3 * cos_t) : (a * cos_t);
                const int span = static_cast<int>(std::ceil(patch_r / d_lat)) + 2;
                for (int i = -span; i <= span; ++i) {
                    for (int j = -span; j <= span; ++j) {
                        const double x = ptc.px + i * a1x + j * a2x;
                        const double y = ptc.py + i * a1y + j * a2y;
                        const double dx = x - ptc.px;
                        const double dy = y - ptc.py;
                        if (dx * dx + dy * dy >= ptc.r2) continue;
                        if (!inSubgrainWindow(x, y) || ownerSubgrain(x, y) != s) continue;
                        bool shadowed = false;
                        for (size_t prev = 0; prev < pidx; ++prev) {
                            const double pdx = x - patches[prev].px;
                            const double pdy = y - patches[prev].py;
                            if (pdx * pdx + pdy * pdy < patches[prev].r2) {
                                shadowed = true;
                                break;
                            }
                        }
                        if (!shadowed) {
                            raw_points.emplace_back(x, y, 2 + s, th_s);
                        }
                    }
                }
            }
        }

        std::cout << "[Microstructure] Generated periodic SubgrainNetwork ("
                  << (microstructure.subgrain_with_hagb ? "WITH HAGB frame" : "LAGB-only frame")
                  << ", CSL m=" << m << " n=" << n << " Σ=" << csl.sigma
                  << " θ_frame=±" << theta_csl << "°, " << nx_hex << "x" << ny_hex
                  << " subgrains, box=" << size_x << "x" << size_y
                  << ", raw points before seam filter: " << raw_points.size() << ")\n";
    } else {
        // Fallback SingleCrystal
        appendGrainPoints(0, fallback_theta_deg, 0.5 * size_x, 0.5 * size_y,
                          [](double, double) { return true; });
        return {raw_points, DomainDimensions(size_x, size_y)};
    }

    raw_is_overhang.resize(raw_points.size(), false);

    // ==================== SEAM OVERLAP FILTER (r_ij < d_min * a0) ====================
    // Multi-pass, distance-sorted overlap resolution for Bicrystals and 2D Voronoi Polycrystals
    // (guarantees zero overlapping nodes at grain boundaries and triple junctions).
    // Periodic Voronoi: the hash grid wraps and all separations use the nearest periodic image,
    // so seams that cross the box edge are resolved exactly like interior ones.
    const bool periodic_seams = ((microstructure.mode == MicrostructureMode::VoronoiPolycrystal) &&
                                 microstructure.voronoi_periodic) ||
                                (microstructure.mode == MicrostructureMode::SubgrainNetwork);
    const double d_min = std::clamp(microstructure.min_seam_distance_a0, 0.15, 0.98) * a;
    const double d_min_sq = d_min * d_min;
    const double d_same_safe = std::min(d_min, 0.68 * a);
    const double d_same_safe_sq = d_same_safe * d_same_safe;
    const size_t N = raw_points.size();
    std::vector<bool> removed(N, false);
    std::vector<bool> is_merged_seam(N, false);
    int merged_or_removed_count = 0;

    // Spatial hash grid with cell size >= d_min
    const double cell_h = std::max(1e-4, d_min);
    const int grid_nx = periodic_seams ? std::max(1, static_cast<int>(std::floor(size_x / cell_h)))
                                       : std::max(1, static_cast<int>(std::ceil(size_x / cell_h)) + 4);
    const int grid_ny = periodic_seams ? std::max(1, static_cast<int>(std::floor(size_y / cell_h)))
                                       : std::max(1, static_cast<int>(std::ceil(size_y / cell_h)) + 4);
    const double inv_cell_x = periodic_seams ? (grid_nx / size_x) : (1.0 / cell_h);
    const double inv_cell_y = periodic_seams ? (grid_ny / size_y) : (1.0 / cell_h);
    std::vector<std::vector<size_t>> buckets(static_cast<size_t>(grid_nx * grid_ny));

    auto cellIndex = [&](double x, double y) -> std::pair<int, int> {
        if (periodic_seams) {
            int ix = static_cast<int>(std::floor(x * inv_cell_x)) % grid_nx;
            int iy = static_cast<int>(std::floor(y * inv_cell_y)) % grid_ny;
            if (ix < 0) ix += grid_nx;
            if (iy < 0) iy += grid_ny;
            return {ix, iy};
        }
        int ix = std::clamp(static_cast<int>(std::floor(x * inv_cell_x)) + 1, 0, grid_nx - 1);
        int iy = std::clamp(static_cast<int>(std::floor(y * inv_cell_y)) + 1, 0, grid_ny - 1);
        return {ix, iy};
    };

    // Distinct neighbouring buckets of (ix, iy) (wrapped when periodic; de-duplicated for tiny grids)
    auto neighbourBuckets = [&](int ix, int iy) {
        std::vector<int> out;
        out.reserve(9);
        for (int dy = -1; dy <= 1; ++dy) {
            int cy = iy + dy;
            if (periodic_seams) cy = (cy + grid_ny) % grid_ny;
            else if (cy < 0 || cy >= grid_ny) continue;
            for (int dx = -1; dx <= 1; ++dx) {
                int cx = ix + dx;
                if (periodic_seams) cx = (cx + grid_nx) % grid_nx;
                else if (cx < 0 || cx >= grid_nx) continue;
                const int b = cy * grid_nx + cx;
                if (std::find(out.begin(), out.end(), b) == out.end()) out.push_back(b);
            }
        }
        return out;
    };

    // Separation vector p_j - p_i (nearest periodic image when periodic)
    auto separation = [&](const Eigen::Vector2d& pi, const Eigen::Vector2d& pj) -> Eigen::Vector2d {
        Eigen::Vector2d d = pj - pi;
        if (periodic_seams) {
            d.x() = minImage(d.x(), size_x);
            d.y() = minImage(d.y(), size_y);
        }
        return d;
    };

    auto rebuildBuckets = [&]() {
        for (auto& b : buckets) b.clear();
        for (size_t i = 0; i < N; ++i) {
            if (removed[i]) continue;
            auto [ix, iy] = cellIndex(raw_points[i].coord.x(), raw_points[i].coord.y());
            buckets[static_cast<size_t>(iy * grid_nx + ix)].push_back(i);
        }
    };

    rebuildBuckets();

    // Collect cross-grain candidate pairs within d_min, split into primary seam pairs
    // and overhang-overhang dead-zone twin pairs, sorted by distance (closest first).
    struct OverlapPair {
        size_t i;
        size_t j;
        double d2;
    };
    std::vector<OverlapPair> primary_pairs;
    std::vector<OverlapPair> deadzone_pairs;
    for (size_t i = 0; i < N; ++i) {
        auto [ix, iy] = cellIndex(raw_points[i].coord.x(), raw_points[i].coord.y());
        for (int b : neighbourBuckets(ix, iy)) {
            for (size_t j : buckets[static_cast<size_t>(b)]) {
                if (j <= i) continue;
                if (raw_points[i].grain_id == raw_points[j].grain_id) continue;
                double d2 = separation(raw_points[i].coord, raw_points[j].coord).squaredNorm();
                if (d2 < d_min_sq) {
                    if (!raw_is_overhang[i] && !raw_is_overhang[j]) {
                        primary_pairs.push_back({i, j, d2});
                    } else if (raw_is_overhang[i] && raw_is_overhang[j]) {
                        deadzone_pairs.push_back({i, j, d2});
                    }
                }
            }
        }
    }
    auto pairDistLess = [](const OverlapPair& a, const OverlapPair& b) { return a.d2 < b.d2; };
    std::sort(primary_pairs.begin(), primary_pairs.end(), pairDistLess);
    std::sort(deadzone_pairs.begin(), deadzone_pairs.end(), pairDistLess);

    auto isPositionCrowded = [&](const Eigen::Vector2d& pos, size_t ignore_a, size_t ignore_b, int keep_gid) -> bool {
        auto [ix, iy] = cellIndex(pos.x(), pos.y());
        for (int b : neighbourBuckets(ix, iy)) {
            for (size_t k : buckets[static_cast<size_t>(b)]) {
                if (removed[k] || k == ignore_a || k == ignore_b) continue;
                // Unmerged overhang ghosts must not block real or dead-zone midpoint merges
                if (raw_is_overhang[k] && !is_merged_seam[k]) continue;
                double d2 = separation(pos, raw_points[k].coord).squaredNorm();
                double tol2 = (raw_points[k].grain_id == keep_gid || is_merged_seam[k]) ? d_same_safe_sq : d_min_sq;
                if (d2 < tol2) return true;
            }
        }
        return false;
    };

    auto resolvePairList = [&](const std::vector<OverlapPair>& pairs, bool is_deadzone_pass) {
        for (const auto& pair : pairs) {
            size_t i = pair.i;
            size_t j = pair.j;
            if (removed[i] || removed[j]) continue;
            if (is_deadzone_pass && (is_merged_seam[i] || is_merged_seam[j])) continue;
            const Eigen::Vector2d sep = separation(raw_points[i].coord, raw_points[j].coord);
            if (sep.squaredNorm() >= d_min_sq) continue;

            if (microstructure.seam_resolution == SeamOverlapResolution::MergeMidpoint) {
                Eigen::Vector2d mid = raw_points[i].coord + 0.5 * sep;
                if (periodic_seams) {
                    mid.x() -= size_x * std::floor(mid.x() / size_x);
                    mid.y() -= size_y * std::floor(mid.y() / size_y);
                    if (mid.x() >= size_x) mid.x() -= size_x;
                    if (mid.y() >= size_y) mid.y() -= size_y;
                }
                const bool crowded = isPositionCrowded(mid, i, j, raw_points[i].grain_id);
                if (is_deadzone_pass && crowded) {
                    continue;
                }
                // Only shift i to midpoint if it doesn't crowd another existing node;
                // otherwise keep i at its lattice position and delete j.
                if (!crowded) {
                    raw_points[i].coord = mid;
                    raw_is_overhang[i] = false;
                    is_merged_seam[i] = true;
                    auto [nix, niy] = cellIndex(mid.x(), mid.y());
                    buckets[static_cast<size_t>(niy * grid_nx + nix)].push_back(i);
                }
            } else if (is_deadzone_pass) {
                continue;
            }
            removed[j] = true;
            ++merged_or_removed_count;
        }
    };

    // Pass 1a: Resolve sorted primary cross-grain overlaps (closest pairs first)
    resolvePairList(primary_pairs, /*is_deadzone_pass=*/false);
    // Pass 1b: Rescue dead-zone twin pairs straddling the GB plane where uncrowded
    if (microstructure.seam_resolution == SeamOverlapResolution::MergeMidpoint && !deadzone_pairs.empty()) {
        resolvePairList(deadzone_pairs, /*is_deadzone_pass=*/true);
    }
    // Discard any remaining unmerged overhang ghosts before exhaustive Pass 2 cleanup
    for (size_t k = 0; k < N; ++k) {
        if (raw_is_overhang[k] && !is_merged_seam[k]) {
            removed[k] = true;
        }
    }

    // Pass 2: Exhaustive cleanup sweep (guarantees zero remaining cross-grain or triple-junction overlaps)
    for (int pass = 0; pass < 3; ++pass) {
        rebuildBuckets();
        int pass_removed = 0;
        for (size_t i = 0; i < N; ++i) {
            if (removed[i]) continue;
            auto [ix, iy] = cellIndex(raw_points[i].coord.x(), raw_points[i].coord.y());
            for (int b : neighbourBuckets(ix, iy)) {
                for (size_t j : buckets[static_cast<size_t>(b)]) {
                    if (j <= i || removed[j]) continue;
                    double d2 = separation(raw_points[i].coord, raw_points[j].coord).squaredNorm();
                    double cutoff2 = (raw_points[i].grain_id != raw_points[j].grain_id && !is_merged_seam[i] && !is_merged_seam[j])
                                     ? d_min_sq
                                     : d_same_safe_sq;
                    if (d2 < cutoff2) {
                        removed[j] = true;
                        ++merged_or_removed_count;
                        ++pass_removed;
                    }
                }
            }
        }
        if (pass_removed == 0) break;
    }

    const double phi_gb_rad = microstructure.gb_angle_deg * M_PI / 180.0;
    const double nx_gb_sep = std::cos(phi_gb_rad);
    const double ny_gb_sep = std::sin(phi_gb_rad);
    const double delta_perp = (microstructure.mode == MicrostructureMode::Bicrystal)
        ? (microstructure.gb_normal_gap_a0 * a)
        : 0.0;

    size_t surviving_count = 0;
    for (size_t i = 0; i < N; ++i) {
        if (!removed[i]) ++surviving_count;
    }
    std::vector<Point2D> filtered_points;
    filtered_points.reserve(surviving_count);
    for (size_t i = 0; i < N; ++i) {
        if (!removed[i]) {
            Point2D pt = raw_points[i];
            if (std::abs(delta_perp) > 1e-12 && !is_merged_seam[i]) {
                double sgn = (pt.grain_id == 0) ? -0.5 : +0.5;
                pt.coord.x() += sgn * delta_perp * nx_gb_sep;
                pt.coord.y() += sgn * delta_perp * ny_gb_sep;
            }
            filtered_points.push_back(pt);
        }
    }

    std::cout << "[Microstructure] Seam filter (d_min = " << microstructure.min_seam_distance_a0
              << " a0, mode = "
              << (microstructure.seam_resolution == SeamOverlapResolution::MergeMidpoint ? "MERGE_MIDPOINT" : "DELETE_SECOND")
              << ", gap_perp = " << microstructure.gb_normal_gap_a0
              << " a0" << (periodic_seams ? ", periodic" : "") << "): resolved " << merged_or_removed_count
              << " overlapping seam nodes -> " << filtered_points.size() << " atoms retained.\n";

    if (periodic_seams) {
        // Periodic box convention shared with generatePeriodicDislocationLattice / create_domain_maps:
        // period = domain_dims + offsets, with offsets = (a, a) square or (a/2, sqrt(3)/2 a) triangular
        const double offset_x = (lattice_type == "triangular") ? (0.5 * a) : a;
        const double offset_y = d_lat;
        return {filtered_points, DomainDimensions(size_x - offset_x, size_y - offset_y)};
    }
    return {filtered_points, DomainDimensions(size_x + std::abs(delta_perp * nx_gb_sep),
                                              size_y + std::abs(delta_perp * ny_gb_sep))};
}

std::pair<std::vector<Point2D>, DomainDimensions>
MacroscopicGeometryConfig::generatePeriodicDislocationLattice(
    const std::string& lattice_type,
    int nx, int ny,
    double lattice_a0,
    int potential_mode) {

    const double a = (lattice_a0 > 0.0) ? lattice_a0 : 1.0;
    a0 = a;
    const bool is_triangular = (lattice_type == "triangular");
    const double sqrt3 = std::sqrt(3.0);
    const double h_y = is_triangular ? (a * sqrt3 * 0.5) : a;

    int effective_ny = ny;
    if (is_triangular && (effective_ny % 2 != 0)) {
        effective_ny++;
    }

    const double Lx = nx * a;
    const double Ly = effective_ny * h_y;

    int M = std::max(1, microstructure.dislocation_pair_count);
    std::vector<SeededDislocation> active_dislocs;

    if (!microstructure.dislocations.empty()) {
        for (const auto& d : microstructure.dislocations) {
            if (d.enabled && d.glide_plane_row >= 1 && d.glide_plane_row < effective_ny - 1) {
                active_dislocs.push_back(d);
            }
        }
    }

    int sum_b = 0;
    for (const auto& d : active_dislocs) sum_b += d.burgers_sign;

    if (active_dislocs.size() < 2 || active_dislocs.size() % 2 != 0 || sum_b != 0) {
        active_dislocs.clear();
        int total_planes = 2 * M;

        int min_row = 2;
        int max_row = std::max(min_row + total_planes, effective_ny - 3);

        std::vector<int> plane_rows;
        bool use_equispaced_rows = (
            microstructure.dislocation_layout == "alternating_staggered" ||
            microstructure.dislocation_layout == "alternating_random_x" ||
            microstructure.dislocation_layout == "equispaced_random_signs" ||
            microstructure.dislocation_layout == "grouped_dipole_band"
        );
        if (use_equispaced_rows) {
            for (int k = 0; k < total_planes; ++k) {
                double ideal_row = (static_cast<double>(k) + 0.5) * (static_cast<double>(effective_ny) / static_cast<double>(total_planes)) - 0.5;
                int r = std::clamp(static_cast<int>(std::round(ideal_row)), min_row, max_row);
                if (!plane_rows.empty() && r <= plane_rows.back()) {
                    r = plane_rows.back() + 1;
                }
                plane_rows.push_back(r);
            }
        } else {
            std::mt19937 rng(microstructure.random_seed);
            int min_space = std::max(2, microstructure.min_plane_spacing_rows);
            int attempts = 0;
            bool success = false;
            while (attempts++ < 1000 && !success) {
                std::vector<int> candidates;
                for (int r = min_row; r <= max_row; ++r) candidates.push_back(r);
                std::shuffle(candidates.begin(), candidates.end(), rng);
                plane_rows.clear();
                for (int r : candidates) {
                    bool ok = true;
                    for (int existing : plane_rows) {
                        int diff = std::abs(r - existing);
                        int p_diff = std::min(diff, effective_ny - diff);
                        if (p_diff < min_space) { ok = false; break; }
                    }
                    if (ok) {
                        plane_rows.push_back(r);
                        if (plane_rows.size() == static_cast<size_t>(total_planes)) break;
                    }
                }
                if (plane_rows.size() == static_cast<size_t>(total_planes)) {
                    std::sort(plane_rows.begin(), plane_rows.end());
                    success = true;
                }
            }
            if (!success) {
                plane_rows.clear();
                for (int k = 0; k < total_planes; ++k) {
                    double ideal_row = (static_cast<double>(k) + 0.5) * (static_cast<double>(effective_ny) / static_cast<double>(total_planes)) - 0.5;
                    int r = std::clamp(static_cast<int>(std::round(ideal_row)), min_row, max_row);
                    if (!plane_rows.empty() && r <= plane_rows.back()) r = plane_rows.back() + 1;
                    plane_rows.push_back(r);
                }
            }
        }

        std::mt19937 x_rng(microstructure.random_seed + 101);
        std::uniform_real_distribution<double> x_dist(0.18, 0.82);

        std::vector<int> signs(total_planes);
        if (microstructure.dislocation_layout == "grouped_dipole_band") {
            for (int k = 0; k < total_planes; ++k) signs[k] = (k < M) ? 1 : -1;
        } else if (microstructure.dislocation_layout == "random_planes_random_signs" ||
                   microstructure.dislocation_layout == "equispaced_random_signs") {
            for (int k = 0; k < total_planes; ++k) signs[k] = (k < M) ? 1 : -1;
            std::shuffle(signs.begin(), signs.end(), x_rng);
        } else {
            for (int k = 0; k < total_planes; ++k) signs[k] = (k % 2 == 0) ? 1 : -1;
        }

        for (int k = 0; k < total_planes; ++k) {
            SeededDislocation d;
            d.id = k;
            d.glide_plane_row = plane_rows[k];
            d.burgers_sign = signs[k];
            if (microstructure.dislocation_layout == "alternating_staggered") {
                d.x_frac = (k % 2 == 0) ? 0.35 : 0.65;
            } else {
                d.x_frac = x_dist(x_rng);
            }
            d.enabled = true;
            active_dislocs.push_back(d);
        }
    }

    std::sort(active_dislocs.begin(), active_dislocs.end(), [](const SeededDislocation& a, const SeededDislocation& b) {
        return a.glide_plane_row < b.glide_plane_row;
    });

    std::vector<int> n_strip(effective_ny, 0);
    for (int j = 0; j < effective_ny; ++j) {
        int sum_s = 0;
        for (const auto& d : active_dislocs) {
            if (d.glide_plane_row < j) {
                sum_s += d.burgers_sign;
            }
        }
        n_strip[j] = sum_s;
    }

    DislocationSolutionParams disloc_params =
        (potential_mode == 3)
            ? DislocationSolutionParams::fromCurrentZanzottoPotential(lattice_type)
            : DislocationSolutionParams::fromPotentialMode(potential_mode, lattice_type);

    const double core_r0 = std::clamp(microstructure.dislocation_core_radius_a0, 0.1, 5.0) * a;
    constexpr int Mx = 4;
    constexpr int My = 2;

    // Precompute reference vertical offsets u_ref(mx * Lx, 0; +a) once
    std::array<double, Mx + 1> u_ref_y_pos{};
    for (int mx = 1; mx <= Mx; ++mx) {
        u_ref_y_pos[mx] = NonSingularDisplacement::calculateEdgeDisplacement(
            Eigen::Vector2d(mx * Lx, 0.0), Eigen::Vector2d(a, 0.0), core_r0, disloc_params).y();
    }

    auto evalXPeriodicSinglePlane = [&](double xi, double eta, int b_sign) -> Eigen::Vector2d {
        const Eigen::Vector2d b_vec(b_sign * a, 0.0);
        const double b = b_vec.x();
        const double sgn_eta = (eta >= 0.0) ? 1.0 : -1.0;
        const double shift_x = sgn_eta * 0.25 * b;

        // Primary image (mx = 0)
        Eigen::Vector2d u0 = NonSingularDisplacement::calculateEdgeDisplacement(
            Eigen::Vector2d(xi, eta), b_vec, core_r0, disloc_params);
        double sum_ux = u0.x() - shift_x;
        double sum_uy = u0.y();

        // Symmetric periodic image pairs (+mx, -mx):
        // ux_centered is strictly odd in x; uy is strictly even in x.
        for (int mx = 1; mx <= Mx; ++mx) {
            Eigen::Vector2d u_pos = NonSingularDisplacement::calculateEdgeDisplacement(
                Eigen::Vector2d(xi + mx * Lx, eta), b_vec, core_r0, disloc_params);
            Eigen::Vector2d u_neg = NonSingularDisplacement::calculateEdgeDisplacement(
                Eigen::Vector2d(xi - mx * Lx, eta), b_vec, core_r0, disloc_params);

            sum_ux += (u_pos.x() - shift_x) + (u_neg.x() - shift_x);
            sum_uy += (u_pos.y() + u_neg.y() - 2.0 * b_sign * u_ref_y_pos[mx]);
        }

        // Exact telescoping boundary jump at xi = +Lx/2 vs xi = -Lx/2:
        // Since ux_centered is odd in x, delta_ux = 2 * ux_centered((Mx + 0.5) * Lx, eta), and delta_uy = 0.
        Eigen::Vector2d u_end = NonSingularDisplacement::calculateEdgeDisplacement(
            Eigen::Vector2d((Mx + 0.5) * Lx, eta), b_vec, core_r0, disloc_params);
        double delta_ux = 2.0 * (u_end.x() - shift_x);

        return Eigen::Vector2d(sum_ux - delta_ux * (xi / Lx), sum_uy);
    };

    std::vector<std::vector<Point2D>> row_points(effective_ny);

    #pragma omp parallel for schedule(dynamic)
    for (int j = 0; j < effective_ny; ++j) {
        const int Nj = std::max(4, nx + n_strip[j]);
        const double row_y = j * h_y;
        const double stagger_x = is_triangular ? (0.5 * (j % 2)) : 0.0;
        auto& r_pts = row_points[j];
        r_pts.reserve(Nj);

        for (int i = 0; i < Nj; ++i) {
            // Half-integer offset (i + 0.5) keeps edge atoms away from the x = 0 / Lx branch cut
            double bx = (static_cast<double>(i) + 0.5 + stagger_x) * (Lx / static_cast<double>(Nj));
            while (bx >= Lx) bx -= Lx;
            double by = row_y;

            Eigen::Vector2d total_u = Eigen::Vector2d::Zero();
            Eigen::Vector2d delta_v_y = Eigen::Vector2d::Zero();

            for (const auto& d : active_dislocs) {
                double disloc_x = d.x_frac * Lx;
                double disloc_y = (d.glide_plane_row + 0.5) * h_y;

                double dx_raw = bx - disloc_x;
                double xi = dx_raw - Lx * std::round(dx_raw / Lx);

                for (int my = -My; my <= My; ++my) {
                    double eta = by - (disloc_y + my * Ly);
                    total_u += evalXPeriodicSinglePlane(xi, eta, d.burgers_sign);
                }

                // Exact vertical telescoping residual between y = Ly and y = 0:
                Eigen::Vector2d v_top = evalXPeriodicSinglePlane(xi, (My + 1.0) * Ly - disloc_y, d.burgers_sign);
                Eigen::Vector2d v_bot = evalXPeriodicSinglePlane(xi, -My * Ly - disloc_y, d.burgers_sign);
                delta_v_y += (v_top - v_bot);
            }

            total_u -= delta_v_y * ((by - 0.5 * Ly) / Ly);

            double final_x = bx + total_u.x();
            double final_y = by + total_u.y();

            while (final_y < 0.0) final_y += Ly;
            while (final_y >= Ly) final_y -= Ly;

            r_pts.emplace_back(final_x, final_y, 0, 0.0);
        }
    }

    std::vector<Point2D> points;
    points.reserve(nx * effective_ny + 2 * M);
    for (int j = 0; j < effective_ny; ++j) {
        points.insert(points.end(), row_points[j].begin(), row_points[j].end());
    }

    // Exact periodic domain dimensions so that domain_dims + offsets == (Lx, Ly) to machine precision
    const double offset_x = is_triangular ? (0.5 * a) : a;
    const double offset_y = h_y;
    DomainDimensions dims(Lx - offset_x, Ly - offset_y);

    std::cout << "[PeriodicDislocations] Generated " << points.size() << " atoms with "
              << active_dislocs.size() << " glide-plane dislocations (M = " << (active_dislocs.size() / 2)
              << " pairs, ∑b = 0, lattice = " << lattice_type
              << ", periodic box = " << Lx << " x " << Ly << ")\n";

    return {points, dims};
}

