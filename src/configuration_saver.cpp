#include "../include/output/configuration_saver.h"
#include "../include/defects/Defectanalysis.h"
#include "../include/lattice_energy/ReferenceFrame.h"
#include "../include/reductions/LagrangeReduction.h"
#include "../include/geometry/DomainDimensions.h"
#include "../include/geometry/MacroscopicGeometry.h"
#include "../include/experiments/pbc_stress_control.h"
#include <cstring>
#include <cstdint>

namespace {
    inline uint32_t vtk_swap32(uint32_t val) {
#if defined(__GNUC__) || defined(__clang__)
        return __builtin_bswap32(val);
#else
        return ((val >> 24) & 0xff) | ((val << 8) & 0xff0000) | ((val >> 8) & 0xff00) | ((val << 24) & 0xff000000);
#endif
    }

    inline float vtk_swap_float(float val) {
        uint32_t as_int;
        std::memcpy(&as_int, &val, sizeof(float));
        as_int = vtk_swap32(as_int);
        float res;
        std::memcpy(&res, &as_int, sizeof(float));
        return res;
    }

    inline int32_t vtk_swap_int(int32_t val) {
        return static_cast<int32_t>(vtk_swap32(static_cast<uint32_t>(val)));
    }

    static double g_reference_rotation_deg = 0.0;
    static double g_reference_rotation_rad = 0.0;

    inline Eigen::Matrix2d getReferenceRotationMatrix() {
        const double c = std::cos(g_reference_rotation_rad);
        const double s = std::sin(g_reference_rotation_rad);
        Eigen::Matrix2d R_theta;
        R_theta << c, -s,
                   s,  c;
        return R_theta;
    }

    inline Eigen::Matrix2d computeAlignmentMatrixInternal(
        const Eigen::Matrix2d& F,
        double theta_rad = g_reference_rotation_rad)
    {
        const double c = std::cos(theta_rad);
        const double s = std::sin(theta_rad);
        Eigen::Matrix2d R_theta;
        R_theta << c, -s,
                   s,  c;

        // In triangular-reference mode, elements are measured against one equilateral parent triangle,
        // so raw F differs across up/down triangles and cyclic CCW vertex orderings by 60-degree rotations
        // R(k * 60 deg), k in {0..5}. Choose k that minimises ||F * R(k * 60 deg)^T - R_theta||_F.
        if (reference_frame() == ReferenceFrame::Triangular) {
            Eigen::Matrix2d best_Q = Eigen::Matrix2d::Identity();
            double min_dist_sq = 0.0;
            bool has_best = false;
            for (int k = 0; k < 6; ++k) {
                const double ang = static_cast<double>(k) * (M_PI / 3.0);
                const double ck = std::cos(ang);
                const double sk = std::sin(ang);
                Eigen::Matrix2d Rk_T;
                Rk_T <<  ck, sk,
                        -sk, ck;
                const Eigen::Matrix2d F_cand = F * Rk_T;
                const double dist_sq = (F_cand - R_theta).squaredNorm();
                if (!has_best || dist_sq < min_dist_sq) {
                    has_best = true;
                    min_dist_sq = dist_sq;
                    best_Q = Rk_T;
                }
            }
            return best_Q;
        }

        // Target sits at the unstressed square crystal I (with a tiny 1e-6 tie-breaker
        // for the exact degenerate boundary F12 = +/- 0.5), matching the symmetric
        // Delaunay fundamental domain (-0.5, +0.5) under both positive and negative shear.
        Eigen::Matrix2d B_target;
        B_target << 1.0, 1e-6,
                    0.0, 1.0;
        const Eigen::Matrix2d F_target = R_theta * B_target;

        // 3 cyclic counterclockwise vertex permutations of a triangle in SL(2, Z)
        Eigen::Matrix2d M_perms[3];
        M_perms[0] <<  1.0,  0.0,
                       0.0,  1.0;
        M_perms[1] << -1.0, -1.0,
                       1.0,  0.0;
        M_perms[2] <<  0.0,  1.0,
                      -1.0, -1.0;

        // 4 discrete 90-degree reference rotations in SL(2, Z)
        Eigen::Matrix2d R_syms[4];
        R_syms[0] <<  1.0,  0.0,
                      0.0,  1.0;
        R_syms[1] <<  0.0, -1.0,
                      1.0,  0.0;
        R_syms[2] << -1.0,  0.0,
                      0.0, -1.0;
        R_syms[3] <<  0.0,  1.0,
                     -1.0,  0.0;

        Eigen::Matrix2d best_Q = Eigen::Matrix2d::Identity();
        double min_dist_sq = 0.0;
        bool has_best = false;

        for (int p = 0; p < 3; ++p) {
            const Eigen::Matrix2d F_perm = F * M_perms[p];
            for (int r = 0; r < 4; ++r) {
                const Eigen::Matrix2d Q_cand = M_perms[p] * R_syms[r].transpose();
                const Eigen::Matrix2d F_cand = F_perm * R_syms[r].transpose();
                const double dist_sq = (F_cand - F_target).squaredNorm();
                if (!has_best || dist_sq < min_dist_sq) {
                    has_best = true;
                    min_dist_sq = dist_sq;
                    best_Q = Q_cand;
                }
            }
        }
        return best_Q;
    }

    inline Eigen::Matrix2d computeAlignedDeformationGradient(
        const Eigen::Matrix2d& F,
        double theta_rad = g_reference_rotation_rad)
    {
        return F * computeAlignmentMatrixInternal(F, theta_rad);
    }
}

void ConfigurationSaver::setReferenceRotationDeg(double deg) {
    g_reference_rotation_deg = deg;
    g_reference_rotation_rad = deg * M_PI / 180.0;
}

double ConfigurationSaver::getReferenceRotationDeg() {
    return g_reference_rotation_deg;
}

Eigen::Matrix2d ConfigurationSaver::alignDeformationGradient(const Eigen::Matrix2d& F, double theta_rad) {
    return computeAlignedDeformationGradient(F, theta_rad);
}

Eigen::Matrix2d ConfigurationSaver::computeAlignmentMatrix(const Eigen::Matrix2d& F, double theta_rad) {
    return computeAlignmentMatrixInternal(F, theta_rad);
}

Eigen::Matrix2d ConfigurationSaver::computeElementGrainAlignedElasticF(
    const ElementTriangle2D& element,
    const std::vector<Point2D>& points,
    int* out_grain_id,
    double* out_theta_rad)
{
    const int n_pts = static_cast<int>(points.size());
    const int n0 = element.getNodeIndex(0);
    const int n1 = element.getNodeIndex(1);
    const int n2 = element.getNodeIndex(2);
    const int g0 = (n0 >= 0 && n0 < n_pts) ? points[n0].grain_id : 0;
    const int g1 = (n1 >= 0 && n1 < n_pts) ? points[n1].grain_id : 0;
    const int g2 = (n2 >= 0 && n2 < n_pts) ? points[n2].grain_id : 0;
    int elem_grain_id = g0;
    double elem_theta_deg = (n0 >= 0 && n0 < n_pts) ? points[n0].grain_theta_deg : g_reference_rotation_deg;
    if (g0 == g1 || g0 == g2) {
        elem_grain_id = g0;
        elem_theta_deg = (n0 >= 0 && n0 < n_pts) ? points[n0].grain_theta_deg : g_reference_rotation_deg;
    } else if (g1 == g2) {
        elem_grain_id = g1;
        elem_theta_deg = (n1 >= 0 && n1 < n_pts) ? points[n1].grain_theta_deg : g_reference_rotation_deg;
    }
    if (std::abs(elem_theta_deg) < 1e-12 && std::abs(g_reference_rotation_deg) > 1e-12 && elem_grain_id == 0) {
        elem_theta_deg = g_reference_rotation_deg;
    }
    const double elem_theta_rad = elem_theta_deg * M_PI / 180.0;
    if (out_grain_id != nullptr) *out_grain_id = elem_grain_id;
    if (out_theta_rad != nullptr) *out_theta_rad = elem_theta_rad;

    Eigen::Matrix2d R_grain;
    R_grain << std::cos(elem_theta_rad), -std::sin(elem_theta_rad),
               std::sin(elem_theta_rad),  std::cos(elem_theta_rad);

    const Eigen::Matrix2d Q =
        computeAlignmentMatrixInternal(element.getDeformationGradient(), elem_theta_rad);
    const Eigen::Matrix2d F_aligned = element.getDeformationGradient() * Q;
    return R_grain.transpose() * F_aligned;
}

// ==================== LATTICE ORIENTATION / ROTATION (measured from current coordinates) ====================
// NOTE: this file is compiled with -ffast-math; no infinity()/NaN comparisons in this block.
namespace {
// Unimodular basis changes with entries in {-1, 0, 1} (identity first, so ties keep the element's own edges)
const std::vector<Eigen::Matrix2d>& smallUnimodularCandidates() {
    static const std::vector<Eigen::Matrix2d> cands = [] {
        std::vector<Eigen::Matrix2d> out;
        out.push_back(Eigen::Matrix2d::Identity());
        for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b)
                for (int c = -1; c <= 1; ++c)
                    for (int d = -1; d <= 1; ++d) {
                        if (a * d - b * c != 1) continue;
                        if (a == 1 && b == 0 && c == 0 && d == 1) continue;
                        Eigen::Matrix2d M;
                        M << a, b, c, d;
                        out.push_back(M);
                    }
        return out;
    }();
    return cands;
}

// Majority grain and its reference angle (same rule as computeElementGrainAlignedElasticF)
void elementGrainAndTheta(const ElementTriangle2D& element, const std::vector<Point2D>& points,
                          int& grain_id, double& theta_deg, bool& boundary, bool& mixed) {
    const int n_pts = static_cast<int>(points.size());
    int n[3];
    int g[3];
    for (int k = 0; k < 3; ++k) {
        n[k] = element.getNodeIndex(k);
        g[k] = (n[k] >= 0 && n[k] < n_pts) ? points[n[k]].grain_id : 0;
    }
    int pick = 0;
    if (g[0] == g[1] || g[0] == g[2]) pick = 0;
    else if (g[1] == g[2]) pick = 1;
    grain_id = g[pick];
    theta_deg = (n[pick] >= 0 && n[pick] < n_pts) ? points[n[pick]].grain_theta_deg : g_reference_rotation_deg;
    if (std::abs(theta_deg) < 1e-12 && std::abs(g_reference_rotation_deg) > 1e-12 && grain_id == 0) {
        theta_deg = g_reference_rotation_deg;
    }
    boundary = !(g[0] == g[1] && g[1] == g[2]);
    mixed = (g[0] != g[1] && g[1] != g[2] && g[0] != g[2]);
}
} // namespace

double ConfigurationSaver::latticeSymmetryDeg() {
    return reference_lattice_is_triangular() ? 60.0 : 90.0;
}

double ConfigurationSaver::wrapToSymmetry(double angle_deg, double symmetry_deg) {
    const double sym = (symmetry_deg > 1e-9) ? symmetry_deg : 360.0;
    double r = std::fmod(angle_deg + 0.5 * sym, sym);
    if (r <= 0.0) r += sym;
    return r - 0.5 * sym;  // (-sym/2, sym/2]
}

ConfigurationSaver::LatticeOrientationSample ConfigurationSaver::measureLatticeOrientation(
    const ElementTriangle2D& element, const std::vector<Point2D>& points) {
    LatticeOrientationSample out;
    elementGrainAndTheta(element, points, out.grain_id, out.theta_deg, out.boundary_element, out.mixed_grain);

    // Current edge matrix E = [x1 - x0, x2 - x0] = F * E_ref, with E_ref^{-1} = rows (grad N1, grad N2)
    const Eigen::Matrix<double, 3, 2>& dN = element.getShapeDerivatives();
    Eigen::Matrix2d E_ref_inv;
    E_ref_inv << dN(1, 0), dN(1, 1),
                 dN(2, 0), dN(2, 1);
    const double det_ref_inv = E_ref_inv.determinant();
    const Eigen::Matrix2d& F = element.getDeformationGradient();
    if (std::abs(det_ref_inv) < 1e-300 || F.determinant() <= 0.0) {
        return out;  // degenerate or inverted element
    }
    Eigen::Matrix2d E = F * E_ref_inv.inverse();
    if (E.determinant() < 0.0) {
        E.col(0).swap(E.col(1));  // clockwise node order: same triangle, counter-clockwise edges
    }
    const double det_E = E.determinant();
    if (det_E <= 1e-14 * E.squaredNorm()) {
        return out;
    }

    // Ideal unit cell (unit bond length): equilateral for triangular lattices, square otherwise
    const bool tri = reference_lattice_is_triangular();
    Eigen::Matrix2d B_inv;
    if (tri) {
        Eigen::Matrix2d B;
        B << 1.0, 0.5,
             0.0, std::sqrt(3.0) / 2.0;
        B_inv = B.inverse();
    } else {
        B_inv.setIdentity();
    }

    // Least-distorted lattice cell spanned by the element (shape only: scale removed)
    double best_score = std::numeric_limits<double>::max();
    Eigen::Matrix2d best_G = Eigen::Matrix2d::Identity();
    for (const Eigen::Matrix2d& M : smallUnimodularCandidates()) {
        const Eigen::Matrix2d G = E * M * B_inv;
        const double dG = G.determinant();
        if (dG <= 0.0) continue;
        const Eigen::Matrix2d Gn = G / std::sqrt(dG);
        const double score = (Gn.transpose() * Gn - Eigen::Matrix2d::Identity()).squaredNorm();
        if (score < best_score - 1e-12) {
            best_score = score;
            best_G = G;
        }
    }
    // Rotation of the polar decomposition G = R U (closed form in 2D, det G > 0)
    const double phi = std::atan2(best_G(1, 0) - best_G(0, 1), best_G(0, 0) + best_G(1, 1)) * 180.0 / M_PI;
    const double sym = tri ? 60.0 : 90.0;
    // omega is folded to +-sym/2 around the grain's own starting angle, and phi = theta + omega: the fold
    // is centred on each grain, so a grain stays continuous unless it rotates more than sym/2 from its start
    // (a fixed +-sym/2 window splits grains that sit near it, e.g. theta = -26 deg rotating past -30 deg)
    out.omega_deg = wrapToSymmetry(phi - out.theta_deg, sym);
    out.phi_deg = out.theta_deg + out.omega_deg;
    out.area = 0.5 * det_E;
    out.distortion = std::sqrt(0.5 * best_score);  // ~ |shear| of the fitted cell for small distortions
    out.recognized = (out.distortion <= kLatticeRecognitionShear);
    out.valid = true;
    return out;
}

void ConfigurationSaver::logLatticeRotation(int iteration, double alpha, UserData* userData) {
    if (userData == nullptr) return;
    static std::ofstream log_file;
    static std::filesystem::path log_directory;
    static std::vector<double> grain_unwrapped;
    static std::vector<char> grain_has_prev;
    static double mean_unwrapped = 0.0;
    static bool mean_has_prev = false;
    static int header_grains = 0;

    std::vector<Point2D>& pts = userData->points;
    std::vector<ElementTriangle2D>& elems = userData->elements;
    int n_grains = 1;
    for (const auto& p : pts) n_grains = std::max(n_grains, p.grain_id + 1);

    const std::filesystem::path current_directory = std::filesystem::current_path();
    if (!log_file.is_open() || log_directory != current_directory) {
        if (log_file.is_open()) log_file.close();
        grain_unwrapped.assign(static_cast<size_t>(n_grains), 0.0);
        grain_has_prev.assign(static_cast<size_t>(n_grains), 0);
        mean_unwrapped = 0.0;
        mean_has_prev = false;
        const bool exists = std::filesystem::exists("lattice_rotation_log.csv") && (iteration > 0);
        if (exists) {
            log_file.open("lattice_rotation_log.csv", std::ios::app);
        } else {
            log_file.open("lattice_rotation_log.csv");
            // All angles in degrees, counter-clockwise positive. Rotation = lattice orientation minus the
            // grain's starting angle; Net = minus the rigid rotation of the applied macroscopic deformation.
            log_file << "Iteration,Alpha,AppliedRotationDeg,MeanRotationDeg,MeanRotationNetDeg,StdRotationDeg,"
                     << "MaxAbsRotationDeg,FracAbsRotationAbove2Deg,NumElements,NumBoundaryElements,"
                     << "NumUnrecognizedElements";
            for (int g = 0; g < n_grains; ++g) log_file << ",Grain" << g << "RotationDeg";
            // Current orientation of each grain: starting angle theta + its tracked rotation (not wrapped)
            for (int g = 0; g < n_grains; ++g) log_file << ",Grain" << g << "OrientationDeg";
            log_file << "\n";
        }
        log_file << std::setprecision(8);
        header_grains = n_grains;
        log_directory = current_directory;
    }
    if (static_cast<int>(grain_unwrapped.size()) < header_grains) {
        grain_unwrapped.resize(static_cast<size_t>(header_grains), 0.0);
        grain_has_prev.resize(static_cast<size_t>(header_grains), 0);
    }

    const double sym = latticeSymmetryDeg();
    const double kfold = 360.0 / sym;
    const double to_rad = M_PI / 180.0;

    // Rigid rotation of the applied macroscopic deformation (polar decomposition, closed form)
    const Eigen::Matrix2d F_macro = (userData->macro_geom_ptr != nullptr && userData->macro_geom_ptr->enabled)
        ? userData->macro_geom_ptr->computeMacroscopicF(alpha)
        : Eigen::Matrix2d(userData->F_external);
    const double applied_rot = std::atan2(F_macro(1, 0) - F_macro(0, 1), F_macro(0, 0) + F_macro(1, 1)) / to_rad;

    std::vector<LatticeOrientationSample> samples;
    samples.reserve(userData->active_elements.size());
    int n_boundary = 0;
    int n_unrecognized = 0;
    double W = 0.0, Sc = 0.0, Ss = 0.0;
    std::vector<double> gW(static_cast<size_t>(header_grains), 0.0);
    std::vector<double> gSc(static_cast<size_t>(header_grains), 0.0);
    std::vector<double> gSs(static_cast<size_t>(header_grains), 0.0);
    for (size_t elem_idx : userData->active_elements) {
        if (elem_idx >= elems.size()) continue;
        ElementTriangle2D& element = elems[elem_idx];
        if (!element.isInitialized()) continue;
        element.calculate_deformation_gradient(pts);
        const LatticeOrientationSample smp = measureLatticeOrientation(element, pts);
        if (!smp.valid) continue;
        if (smp.boundary_element) {
            ++n_boundary;
            continue;  // grain-boundary elements have no single lattice orientation
        }
        if (!smp.recognized) {
            ++n_unrecognized;
            continue;  // dislocation core / transformed cell: orientation not defined
        }
        const double w = smp.area;
        const double a = kfold * smp.omega_deg * to_rad;
        W += w; Sc += w * std::cos(a); Ss += w * std::sin(a);
        if (smp.grain_id >= 0 && smp.grain_id < header_grains) {
            gW[static_cast<size_t>(smp.grain_id)] += w;
            gSc[static_cast<size_t>(smp.grain_id)] += w * std::cos(a);
            gSs[static_cast<size_t>(smp.grain_id)] += w * std::sin(a);
        }
        samples.push_back(smp);
    }

    // Area-weighted circular mean (period = lattice symmetry), spread and extremes
    const double mean = (W > 0.0) ? std::atan2(Ss, Sc) / (kfold * to_rad) : 0.0;
    double var = 0.0, max_abs = 0.0, w_above = 0.0;
    for (const auto& smp : samples) {
        const double d = wrapToSymmetry(smp.omega_deg - mean, sym);
        var += smp.area * d * d;
        max_abs = std::max(max_abs, std::abs(smp.omega_deg));
        if (std::abs(smp.omega_deg) > 2.0) w_above += smp.area;
    }
    const double std_dev = (W > 0.0) ? std::sqrt(var / W) : 0.0;
    const double frac_above = (W > 0.0) ? (w_above / W) : 0.0;

    // Unwrap means across steps so cumulative rotations beyond sym/2 stay continuous
    mean_unwrapped = mean_has_prev ? (mean_unwrapped + wrapToSymmetry(mean - mean_unwrapped, sym)) : mean;
    mean_has_prev = (W > 0.0) || mean_has_prev;

    log_file << iteration << "," << alpha << "," << applied_rot << "," << mean_unwrapped << ","
             << (mean_unwrapped - applied_rot) << "," << std_dev << "," << max_abs << "," << frac_above << ","
             << samples.size() << "," << n_boundary << "," << n_unrecognized;
    // Starting angle of each grain (same fallback as elementGrainAndTheta for rotated single crystals)
    std::vector<double> grain_theta(static_cast<size_t>(header_grains), 0.0);
    std::vector<char> grain_theta_set(static_cast<size_t>(header_grains), 0);
    for (const auto& p : pts) {
        if (p.grain_id < 0 || p.grain_id >= header_grains || grain_theta_set[static_cast<size_t>(p.grain_id)]) continue;
        double th = p.grain_theta_deg;
        if (std::abs(th) < 1e-12 && std::abs(g_reference_rotation_deg) > 1e-12 && p.grain_id == 0) th = g_reference_rotation_deg;
        grain_theta[static_cast<size_t>(p.grain_id)] = th;
        grain_theta_set[static_cast<size_t>(p.grain_id)] = 1;
    }
    std::vector<char> grain_measured(static_cast<size_t>(header_grains), 0);
    for (int g = 0; g < header_grains; ++g) {
        const size_t gi = static_cast<size_t>(g);
        if (gW[gi] > 0.0) {
            grain_measured[gi] = 1;
            const double gm = std::atan2(gSs[gi], gSc[gi]) / (kfold * to_rad);
            grain_unwrapped[gi] = grain_has_prev[gi] ? (grain_unwrapped[gi] + wrapToSymmetry(gm - grain_unwrapped[gi], sym)) : gm;
            grain_has_prev[gi] = 1;
            log_file << "," << grain_unwrapped[gi];
        } else {
            log_file << ",";  // grain absent at this step (e.g. carved away): empty field
        }
    }
    for (int g = 0; g < header_grains; ++g) {
        const size_t gi = static_cast<size_t>(g);
        if (grain_measured[gi]) {
            log_file << "," << (grain_theta[gi] + grain_unwrapped[gi]);
        } else {
            log_file << ",";
        }
    }
    log_file << "\n";
    log_file.flush();
}

void ConfigurationSaver::ensureDirectoryExists(const std::string& directory) {
    std::filesystem::create_directory(directory);
}

// Function to save configuration with nodal stress and energy values to XYZ file for OVITO (2D version)
void ConfigurationSaver::saveConfigurationWithStressAndEnergy2D(
    UserData* userData,
    int iteration, 
    double& total_energy,
    double& total_stress,bool reduction) {
        
    // Perform null check
    if (!userData) {
        std::cerr << "Error: userData is null in saveConfigurationWithStressAndEnergy2D" << std::endl;
        return;
    }
    
    // Extract needed values from userData with non-const references
    std::vector<Point2D>& points = userData->points;
    std::vector<ElementTriangle2D>& elements = userData->elements;
    //TriangularLatticeCalculator& calculator = userData->calculator;
    BaseLatticeCalculator& calculator = userData->calculator;
    std::function<double(double)>& energy_function = userData->energy_function;
    std::function<double(double)>& derivative_function = userData->derivative_function;
    double zero_energy = userData->zero_energy;
    double ideal_lattice_parameter = userData->ideal_lattice_parameter;
    const Eigen::Matrix2d& F_ext = userData->F_external;
    const std::vector<std::pair<int, int>>& interior_mapping = userData->interior_mapping;
    const std::vector<std::pair<int, int>>& full_mapping = userData->full_mapping;
    const std::vector<size_t>& active_elements = userData->active_elements;
    
    // For square lattice in 2D - match the normalization from minimize_energy_with_triangles
    //double normalisation = pow(ideal_lattice_parameter, 2.0); 
    double normalisation = calculator.getUnitCellArea();
   
    
    // NOTE: Writing trajectory/configuration_full_2d_XXXXX.xyz is disabled to eliminate
    // redundant disk storage and I/O flushes (~72 MB per avalanche at 600x600).
    // All coordinate, stress, energy, and deformation gradient fields are preserved in vtk_output/ (binary VTK)
    // and checkpoints/ (IEEE-754 bitwise restart).
    /*
    std::filesystem::create_directory("trajectory");
    std::stringstream filename;
    filename << "trajectory/configuration_full_2d_" << std::setw(5) << std::setfill('0') << iteration << ".xyz";
    std::ofstream file(filename.str());
    if (!file) {
        std::cerr << "Error: Could not open file " << filename.str() << " for writing." << std::endl;
        return;
    }
    */
    
    // Calculate nodal stress and energy values
    std::vector<double> nodal_stress(points.size(), 0.0);
    std::vector<double> nodal_energy(points.size(), 0.0);
    std::vector<double> nodal_area(points.size(), 0.0);
    // Add vectors for Cauchy stress components
    std::vector<double> nodal_cauchy_xx(points.size(), 0.0);
    std::vector<double> nodal_cauchy_xy(points.size(), 0.0);
    std::vector<double> nodal_cauchy_yy(points.size(), 0.0);
    std::vector<int> node_count(points.size(), 0);
    
    // DEBUG: Print basic info
    // std::cout << "DEBUG: Number of points: " << points.size() << std::endl;
    // std::cout << "DEBUG: Number of elements: " << elements.size() << std::endl;
    // std::cout << "DEBUG: Number of active elements: " << active_elements.size() << std::endl;
    // std::cout << "DEBUG: Normalization value: " << normalisation << std::endl;
    // std::cout << "DEBUG: F_external matrix:\n" << F_ext << std::endl;
    
    int processed_elements = 0;
    double recalculated_total_energy = 0.0;
    double recalculated_total_stress = 0.0;
    
    // Loop through active elements to accumulate stress and energy at nodes
    for (size_t elem_idx : active_elements) {
        if (elem_idx >= elements.size()) {
            std::cerr << "Warning: Element index " << elem_idx << " out of range." << std::endl;
            continue;
        }
        
        auto& element = elements[elem_idx]; // Remove const to allow setting external deformation
        Eigen::Matrix2d P;
        lagrange::Result result;

        // Skip if the element isn't initialized
        if (!element.isInitialized()) {
            std::cout << "DEBUG: Element " << elem_idx << " is not initialized." << std::endl;
            continue;
        }
        
        // Set external deformation and recalculate deformation gradient - important!
        element.setExternalDeformation(F_ext);
        element.calculate_deformation_gradient(points);
        
        // Get the aligned deformation gradient and metric tensor
        const Eigen::Matrix2d F = computeAlignedDeformationGradient(
            element.getDeformationGradient());
        Eigen::Matrix2d C = F.transpose() * F;
        
        if(reduction==true) {
            // Apply Lagrange reduction
            result = reduce_metric(C);
            C = result.C_reduced;
        }
        

        //C = result.C_reduced;
        
        // Use reference area instead of current area
        double element_area = element.getReferenceArea();

        //std::cout<<elements[elem_idx].getArea()<<" "<<elements[elem_idx].getReferenceArea()<<std::endl;
        
        // Calculate element energy
        double element_energy = calculator.calculate_energy(C, energy_function, zero_energy)/normalisation;
        element_energy *= element_area;  // Use reference area
        recalculated_total_energy += element_energy;
        
        // Calculate first Piola-Kirchhoff stress tensor with Lagrange reduction
        Eigen::Matrix2d dE_dC = calculator.calculate_derivative(C, derivative_function)/normalisation;
        if(reduction==true) {
            P= 2.0 * F * result.m_matrix * dE_dC * result.m_matrix.transpose();
        }
        else {
            P = 2.0 * F * dE_dC;
        }

        // Calculate Cauchy stress tensor from PK1
        // σ = (1/det(F)) * P * F^T
        double detF = F.determinant();
        Eigen::Matrix2d cauchy_stress = (1.0 / detF) * P * F.transpose();
        
        // Calculate the stress = P:F_ext (double contraction of P and F_ext)
        Eigen::Matrix2d dF_d_alpha = Eigen::Matrix2d::Zero();
        dF_d_alpha(0, 1) = 1.0;
        double stress_value = P.cwiseProduct(dF_d_alpha).sum();
        
        // Accumulate total cauchy stress weighted by element area
        //recalculated_total_stress += stress_value * element.getArea();
        double current_area = element.calculateCurrentArea(points);
        recalculated_total_stress += cauchy_stress(0,1) * current_area;

        // Distribute to all nodes of this element
        for (int node_idx = 0; node_idx < 3; node_idx++) {
            int global_idx = element.getNodeIndex(node_idx);
            
            nodal_stress[global_idx] += stress_value;
            nodal_energy[global_idx] += element_energy / 3.0;  // Divide by 3 nodes for triangle
            nodal_area[global_idx] += element_area / 3.0;
            // Add Cauchy stress components
            nodal_cauchy_xx[global_idx] += cauchy_stress(0, 0);
            nodal_cauchy_xy[global_idx] += cauchy_stress(0, 1);
            nodal_cauchy_yy[global_idx] += cauchy_stress(1, 1);
            node_count[global_idx]++;
        }
        
        processed_elements++;
    }
    
    // Set the output values only when custom macroscopic geometry / indenter is not active,
    // so we never clobber indentation_load, sigma_yy, sigma_xx, or penalty energy.
    const bool has_custom_macro = (userData->macro_geom_ptr != nullptr && userData->macro_geom_ptr->enabled);
    if (!has_custom_macro) {
        total_energy = recalculated_total_energy;
        total_stress = recalculated_total_stress;
    }
    
    // Normalize total stress by total area if needed
    double total_area = 0.0;
    for (size_t elem_idx : active_elements) {
        if (elem_idx < elements.size()) {
            total_area += elements[elem_idx].calculateCurrentArea(points);
        }
    }
    if (!has_custom_macro && total_area > 0.0) {
        double avg_stress = recalculated_total_stress / total_area;
        total_stress = avg_stress;
        //std::cout << "DEBUG: Average stress (total/area): " << avg_stress << std::endl;
    }
    
    // DEBUG: Print number of elements that were actually processed
    // std::cout << "DEBUG: Processed " << processed_elements << " elements out of " 
    //           << active_elements.size() << " active elements." << std::endl;
    // std::cout << "DEBUG: Recalculated total energy: " << recalculated_total_energy << std::endl;
    // std::cout << "DEBUG: Recalculated total stress: " << recalculated_total_stress << std::endl;
    
    // Count nodes that received data
    int nodes_with_data = 0;
    for (size_t i = 0; i < points.size(); i++) {
        if (node_count[i] > 0) {
            nodes_with_data++;
        }
    }
    // std::cout << "DEBUG: " << nodes_with_data << " nodes out of " << points.size() 
    //           << " received stress/energy data." << std::endl;
    
    // Average stress values and normalize nodal energy by Voronoi area so it does not depend on valence
    double mean_cell_area = (points.size() > 0 && total_area > 0.0) ? (total_area / points.size()) : 1.0;
    for (size_t i = 0; i < points.size(); i++) {
        if (node_count[i] > 0) {
            nodal_stress[i] /= node_count[i];
            // Average Cauchy stress components
            nodal_cauchy_xx[i] /= node_count[i];
            nodal_cauchy_xy[i] /= node_count[i];
            nodal_cauchy_yy[i] /= node_count[i];
            // Normalize nodal energy by Voronoi area to scale as energy per atom
            if (nodal_area[i] > 1e-12) {
                nodal_energy[i] = (nodal_energy[i] / nodal_area[i]) * mean_cell_area;
            }
        }
    }
    
    // XYZ file writing disabled
    /*
    file << points.size() << std::endl;
    file << "Iteration " << iteration << " Total_Energy " << recalculated_total_energy 
         << " Total_Stress " << recalculated_total_stress << std::endl;
    
    // Write atom positions with stress and energy as custom properties
    double value = 0;
    for (size_t i = 0; i < points.size(); i++) {
        const auto& point = points[i];
        const auto& pair = full_mapping[i];
        value = 0;
        if(pair.second == -1) 
            value = -1; 
file << "A " << std::fixed << std::setprecision(16)
     << point.coord.x() << " "
     << point.coord.y() << " "
     << 0.0 << " "                // z-coordinate is zero for 2D
     << nodal_stress[i] << " "    // Stress value (4th column)
     << nodal_energy[i] << " "    // Energy value (5th column)
     << nodal_cauchy_xx[i] << " " // Cauchy xx component (6th column)
     << nodal_cauchy_xy[i] << " " // Cauchy xy component (7th column)
     << nodal_cauchy_yy[i] << " " // Cauchy yy component (8th column)
     << value << " "              // Boundary marker (9th column)
     << F_ext(0, 0) << " "        // F_ext_xx component (10th column)
     << F_ext(0, 1) << " "        // F_ext_xy component (11th column)
     << F_ext(1, 0) << " "        // F_ext_yx component (12th column)
     << F_ext(1, 1) << std::endl; // F_ext_yy component (13th column)
         }    
    file.close();
    std::cout << "Saved 2D configuration with stress and energy data to " << filename.str() << std::endl;
    */
    
    // Find min and max values for reporting
    double min_stress = *std::min_element(nodal_stress.begin(), nodal_stress.end());
    double max_stress = *std::max_element(nodal_stress.begin(), nodal_stress.end());
    
    double min_energy = *std::min_element(nodal_energy.begin(), nodal_energy.end());
    double max_energy = *std::max_element(nodal_energy.begin(), nodal_energy.end());
    
    if (std::getenv("MTM_VERBOSE_LOG") != nullptr) {
        std::cout << "Nodal stress range: [" << min_stress << ", " << max_stress << "]" << std::endl;
        std::cout << "Nodal energy range: [" << min_energy << ", " << max_energy << "]" << std::endl;
    }

    // NOTE: Writing profiles/row_*_iter_*.dat is disabled to eliminate redundant file clutter.
    // Line cuts across any defect plane or crystal direction can be computed directly from vtk_output/
    // using plot_dislocation_profiles.py.
    /*
    createFolder("./profiles");
    const double row_tolerance = ideal_lattice_parameter * 0.6;
    std::map<double, std::vector<size_t>> rows;
    for (size_t i = 0; i < points.size(); i++) {
        bool added = false;
        const auto& point = points[i];
        if (full_mapping[i].second == -1) continue;
        for (auto& row : rows) {
            if (std::abs(point.coord.y() - row.first) < row_tolerance) {
                row.second.push_back(i);
                added = true;
                break;
            }
        }
        if (!added) {
            rows[point.coord.y()] = {i};
        }
    }
    std::vector<std::pair<double, std::vector<size_t>>> sorted_rows;
    for (const auto& row : rows) {
        sorted_rows.push_back(row);
    }
    std::sort(sorted_rows.begin(), sorted_rows.end(), 
        [](const auto& a, const auto& b) { return a.first < b.first; });
    size_t middle_row_idx = sorted_rows.size() / 2;
    int rows_to_show = 3;
    for (int r = -rows_to_show; r <= rows_to_show; r++) {
        int row_idx = middle_row_idx + r;
        if (row_idx >= 0 && row_idx < sorted_rows.size()) {
            const auto& row = sorted_rows[row_idx];
            std::stringstream row_filename;
            row_filename << "profiles/row_" 
                         << std::setw(2) << std::setfill('0') << (r + rows_to_show) 
                         << "_iter_" << std::setw(5) << std::setfill('0') << iteration 
                         << ".dat";
            std::ofstream row_file(row_filename.str());
            if (!row_file) continue;
            row_file << "# Row profile for y = " << row.first << "\n";
            row_file << "# point_idx x_coord stress energy cauchy_xx cauchy_xy cauchy_yy\n";
            std::vector<size_t> sorted_points = row.second;
            std::sort(sorted_points.begin(), sorted_points.end(), 
                [&points](size_t a, size_t b) { return points[a].coord.x() < points[b].coord.x(); });
            for (size_t point_idx : sorted_points) {
                row_file << std::fixed << std::setprecision(8)
                    << point_idx << " "
                    << points[point_idx].coord.x() << " "
                    << nodal_stress[point_idx] << " "
                    << nodal_energy[point_idx] << " "
                    << nodal_cauchy_xx[point_idx] << " "
                    << nodal_cauchy_xy[point_idx] << " "
                    << nodal_cauchy_yy[point_idx] << "\n";
            }
            row_file.close();
        }
    }
    */
}

void ConfigurationSaver::saveTriangleData(
    UserData* userData,
    int iteration,
    const DomainDimensions& domain_dims,
    const std::array<double, 2>& offsets,
    const std::vector<std::pair<int, int> >& full_mapping) {
        
    // Perform null check
    if (!userData) {
        std::cerr << "Error: userData is null in saveTriangleData" << std::endl;
        return;
    }
    
    // Extract needed values from userData
    std::vector<Point2D>& points = userData->points;
    std::vector<ElementTriangle2D>& elements = userData->elements;
    const Eigen::Matrix2d& F_ext = userData->F_external;
    const std::vector<size_t>& active_elements = userData->active_elements;
    
    // NOTE: Generating triangle_data/triangles_*.dat is disabled to eliminate hundreds of GBs
    // of redundant data. Deformation gradients and metrics are recomputed in memory from points and elements.
    std::filesystem::create_directory("triangle_data");
    
    // SAVE POINT COORDINATES
    std::stringstream points_filename;
    points_filename << "triangle_data/points_" << std::setw(5) << std::setfill('0') << 10000+iteration << ".dat";
    
    std::ofstream points_file(points_filename.str());
    if (!points_file) {
        std::cerr << "Error: Could not open file " << points_filename.str() << " for writing." << std::endl;
        return;
    }
    
    // Write header with number of points
    points_file << "# Point coordinates for iteration " << iteration << std::endl;
    points_file << "# Number of points: " << points.size() << std::endl;
    points_file << "# Format: point_index x y" << std::endl;
    
    // Set maximum precision for points file
    points_file << std::scientific << std::setprecision(std::numeric_limits<double>::max_digits10);
    
    // Write each point
    for (size_t i = 0; i < points.size(); ++i) {
        points_file << i << " "
                    << points[i].coord.x() << " "
                    << points[i].coord.y() << " "
                    << full_mapping[i].second << " " // 1 = fixed, 0 = free
                    << F_ext(0,0) << " "                                  // F_ext(0,0)
                    << F_ext(0,1) << " "                                  // F_ext(0,1)
                    << F_ext(1,0) << " "                                  // F_ext(1,0)
                    << F_ext(1,1) << " "                                  // F_ext(1,1)
                    << std::endl;
    }
    points_file.close();
    
    std::cout << "Saved point coordinates to " << points_filename.str() << std::endl;
    std::cout << "Processed " << active_elements.size() << " triangles and " << points.size() << " points" << std::endl;
}



void ConfigurationSaver::calculateEnergyAndStress(UserData* userData, 
    double& total_energy, 
    Eigen::Matrix2d& total_stress, bool reduction) {

    // Check if userData is valid
    if (!userData) {
    std::cerr << "Error: userData is null in calculateEnergyAndStress" << std::endl;
    total_energy = 0.0;
    total_stress.setZero();
    return;
    }

    // Extract needed values from userData
    std::vector<Point2D>& points = userData->points;
    std::vector<ElementTriangle2D>& elements = userData->elements;
    //TriangularLatticeCalculator& calculator = userData->calculator;
    BaseLatticeCalculator& calculator = userData->calculator;
    std::function<double(double)>& energy_function = userData->energy_function;
    std::function<double(double)>& derivative_function = userData->derivative_function;
    double zero_energy = userData->zero_energy;
    double ideal_lattice_parameter = userData->ideal_lattice_parameter;
    const Eigen::Matrix2d& F_ext = userData->F_external;
    const std::vector<size_t>& active_elements = userData->active_elements;

    // For square lattice in 2D - match the normalization from minimize_energy_with_triangles
    double normalisation = calculator.getUnitCellArea();
    //std::cout << "DEBUG: Normalization value: " << normalisation << std::endl;
    //normalisation = sqrt(3.)/2.*pow(ideal_lattice_parameter, 2.0);

    // Initialize totals
    total_energy = 0.0;
    total_stress.setZero();
    double total_area = 0.0;

    // Loop through active elements to calculate energy and stress
    for (size_t elem_idx : active_elements) {
        if (elem_idx >= elements.size()) {
            std::cerr << "Warning: Element index " << elem_idx << " out of range." << std::endl;
            continue;
        }
        auto& element = elements[elem_idx];
        Eigen::Matrix2d P;
        lagrange::Result result;
        

        // Skip if the element isn't initialized
        if (!element.isInitialized()) {
            continue;
        }

        // Set external deformation and recalculate deformation gradient
        element.setExternalDeformation(F_ext);
        element.calculate_deformation_gradient(points);

        // Get the aligned deformation gradient and metric tensor
        const Eigen::Matrix2d F = computeAlignedDeformationGradient(
            element.getDeformationGradient());
        Eigen::Matrix2d C = F.transpose() * F;
        if(reduction==true) {
            // Apply Lagrange reduction
            result = reduce_metric(C);
            C = result.C_reduced;
        }


        // Use reference area instead of current area
        double element_area = element.getReferenceArea();

        // Calculate element energy
        double element_energy = calculator.calculate_energy(C, energy_function, zero_energy)/normalisation;
        element_energy *= element_area; // Use reference area
        total_energy += element_energy;

        // Calculate first Piola-Kirchhoff stress tensor
        Eigen::Matrix2d dE_dC = calculator.calculate_derivative(C, derivative_function)/normalisation;
        
        if(reduction==true) {
            P= 2.0 * F * result.m_matrix * dE_dC * result.m_matrix.transpose();
        }
        else {
            P = 2.0 * F * dE_dC;
        }


        // Calculate Cauchy stress tensor
        double detF = F.determinant();
        Eigen::Matrix2d cauchy_stress = (1.0 / detF) * P * F.transpose();

        // Accumulate total stress weighted by element area
        double current_area = element.calculateCurrentArea(points);
        total_stress += cauchy_stress*current_area;
        total_area += current_area;
        }

        // Normalize stress by total area
        if (total_area > 0.0) {
            total_stress /= total_area; // Normalize to get average stress
        }

        if (userData != nullptr && userData->macro_geom_ptr != nullptr &&
            userData->macro_geom_ptr->isIndenterActive()) {
            total_energy += userData->macro_geom_ptr->computeIndenterPenaltyEnergy(
                points, userData->current_alpha);
        }
        if (userData != nullptr && userData->macro_geom_ptr != nullptr &&
            userData->macro_geom_ptr->hasForceControl()) {
            // Total enthalpy Pi = E_el - W_ext, so remesh acceptance compares the dead-load potential
            total_energy += userData->macro_geom_ptr->computeExternalForcePotential(
                points, userData->current_alpha);
        }
        if (userData != nullptr && userData->stress_ctrl != nullptr) {
            // PBC nominal-stress control: H = E_el - A0 Pt : (F_bar - I)
            total_energy += userData->stress_ctrl->workTerm(F_ext);
        }
    }

void ConfigurationSaver::logEnergyAndStress(
    int iteration, 
    double alpha, 
    double pre_energy, 
    double pre_stress,
    double post_energy, 
    double post_stress,
    int plasticity_flag)  // Added plasticity flag parameter
{
    static bool first_call = true;
    static std::ofstream log_file;
    
    if (first_call) {
        log_file.open("energy_stress_log.csv");
        log_file << "Iteration,Alpha,PreEnergy,PreStress,PostEnergy,PostStress,EnergyChange,StressChange,Plasticity\n";
        first_call = false;
    }
    
    log_file << iteration << "," << alpha << "," 
             << pre_energy << "," << pre_stress << "," 
             << post_energy << "," << post_stress << "," 
             << -(post_energy - pre_energy) << "," << -(post_stress - pre_stress) << ","
             << plasticity_flag << "\n";  // Added plasticity flag to CSV
    log_file.flush();
}


void ConfigurationSaver::logEnergyAndStress_v2(
    int iteration, 
    double alpha, 
    double pre_energy, 
    double pre_stress,
    double post_energy, 
    double post_stress,
    double pre_area,
    double post_area,  
    bool shouldRemesh,
    UserData* postUserData,
    const std::vector<int>* contact_atoms,
    const std::vector<std::pair<std::string, double>>* extra_columns)
{
    static std::ofstream log_file;
    static std::filesystem::path log_directory;
    const std::filesystem::path current_directory = std::filesystem::current_path();
    
    if (!log_file.is_open() || log_directory != current_directory) {
        if (log_file.is_open()) {
            log_file.close();
        }
        bool exists = std::filesystem::exists("energy_stress_log.csv") && (iteration > 0);
        if (exists) {
            log_file.open("energy_stress_log.csv", std::ios::app);
        } else {
            log_file.open("energy_stress_log.csv");
            // Write header (columns 0..10 preserved, columns 11..22 added)
            log_file << "Iteration,Alpha,PreEnergy,PreStress,PostEnergy,PostStress,"
                     << "EnergyChange,StressChange,PreArea,PostArea,shouldRemesh,"
                     << "CauchyXX,CauchyXY,CauchyYY,HydrostaticPressure,"
                     << "Piola11,Piola12,Piola22,VonMisesAvg,VonMisesMax,"
                     << "IndenterLoad,MeanContactPressure,ContactAtoms";
            if (extra_columns != nullptr) {
                for (const auto& col : *extra_columns) log_file << "," << col.first;
            }
            log_file << "\n";
        }
        
        // Set maximum precision for all subsequent writes
        log_file << std::scientific 
                 << std::setprecision(std::numeric_limits<double>::max_digits10);
        
        log_directory = current_directory;
    }

    double cauchy_xx = 0.0;
    double cauchy_xy = post_stress;
    double cauchy_yy = 0.0;
    double hydro_pressure = 0.0;
    double piola_11 = 0.0;
    double piola_12 = 0.0;
    double piola_22 = 0.0;
    double vm_avg = 0.0;
    double vm_max = 0.0;
    double indenter_load = 0.0;
    double mean_contact_pressure = 0.0;
    int num_contact_atoms = 0;

    if (postUserData != nullptr) {
        std::vector<Point2D>& pts = postUserData->points;
        std::vector<ElementTriangle2D>& elems = postUserData->elements;
        BaseLatticeCalculator& calc = postUserData->calculator;
        const double norm_area = calc.getUnitCellArea();
        const Eigen::Matrix2d& F_ext = postUserData->F_external;
        const Eigen::Matrix2d R_theta_T = getReferenceRotationMatrix().transpose();

        double sum_curr_area = 0.0;
        double sum_ref_area = 0.0;
        Eigen::Matrix2d sum_cauchy = Eigen::Matrix2d::Zero();
        Eigen::Matrix2d sum_piola = Eigen::Matrix2d::Zero();
        double sum_vm = 0.0;

        for (size_t elem_idx : postUserData->active_elements) {
            if (elem_idx >= elems.size()) continue;
            auto& element = elems[elem_idx];
            if (!element.isInitialized()) continue;

            element.setExternalDeformation(F_ext);
            element.calculate_deformation_gradient(pts);

            const Eigen::Matrix2d F = computeAlignedDeformationGradient(
                element.getDeformationGradient());
            Eigen::Matrix2d C = F.transpose() * F;
            lagrange::Result res = reduce_metric(C);
            C = res.C_reduced;

            Eigen::Matrix2d dE_dC =
                calc.calculate_derivative(C, postUserData->derivative_function) / norm_area;
            Eigen::Matrix2d P =
                2.0 * F * res.m_matrix * dE_dC * res.m_matrix.transpose();

            double detF = F.determinant();
            Eigen::Matrix2d sigma = (1.0 / detF) * P * F.transpose();
            Eigen::Matrix2d P_lab = P * R_theta_T;

            const double sxx = sigma(0, 0);
            const double sxy = sigma(0, 1);
            const double syy = sigma(1, 1);
            const double vm = std::sqrt(
                std::max(0.0, sxx * sxx - sxx * syy + syy * syy + 3.0 * sxy * sxy));

            const double ref_a = element.getReferenceArea();
            const double cur_a = element.calculateCurrentArea(pts);

            sum_cauchy += sigma * cur_a;
            sum_piola += P_lab * ref_a;
            sum_vm += vm * cur_a;
            if (vm > vm_max) vm_max = vm;
            sum_curr_area += cur_a;
            sum_ref_area += ref_a;
        }

        if (sum_curr_area > 0.0) {
            sum_cauchy /= sum_curr_area;
            cauchy_xx = sum_cauchy(0, 0);
            cauchy_xy = sum_cauchy(0, 1);
            cauchy_yy = sum_cauchy(1, 1);
            hydro_pressure = -0.5 * (cauchy_xx + cauchy_yy);
            vm_avg = sum_vm / sum_curr_area;
        }
        if (sum_ref_area > 0.0) {
            sum_piola /= sum_ref_area;
            piola_11 = sum_piola(0, 0);
            piola_12 = sum_piola(0, 1);
            piola_22 = sum_piola(1, 1);
        }

        if (postUserData->macro_geom_ptr != nullptr &&
            postUserData->macro_geom_ptr->isIndenterActive()) {
            const auto* mg = postUserData->macro_geom_ptr;
            if (mg->indenter.contact_mode == IndenterContactMode::KinematicProjection && contact_atoms != nullptr) {
                indenter_load = mg->computeKinematicContactForce(postUserData, *contact_atoms);
                num_contact_atoms = static_cast<int>(contact_atoms->size());
                if (!contact_atoms->empty()) {
                    double x_min = pts[(*contact_atoms)[0]].coord.x();
                    double x_max = x_min;
                    for (int idx : *contact_atoms) {
                        if (idx >= 0 && idx < static_cast<int>(pts.size())) {
                            double x = pts[idx].coord.x();
                            x_min = std::min(x_min, x);
                            x_max = std::max(x_max, x);
                        }
                    }
                    double a_c = std::max(postUserData->ideal_lattice_parameter,
                                          (x_max - x_min) + postUserData->ideal_lattice_parameter);
                    mean_contact_pressure = indenter_load / a_c;
                }
            } else {
                indenter_load = mg->computeIndenterVerticalForce(pts, alpha);
                double x_min = 0.0, x_max = 0.0;
                bool first_c = true;
                for (const auto& pt : pts) {
                    auto c = mg->evaluateIndenterContact(pt.coord, alpha);
                    if (c.in_contact) {
                        num_contact_atoms++;
                        if (first_c) {
                            x_min = x_max = pt.coord.x();
                            first_c = false;
                        } else {
                            x_min = std::min(x_min, pt.coord.x());
                            x_max = std::max(x_max, pt.coord.x());
                        }
                    }
                }
                if (num_contact_atoms > 0) {
                    double a_c = std::max(postUserData->ideal_lattice_parameter,
                                          (x_max - x_min) + postUserData->ideal_lattice_parameter);
                    mean_contact_pressure = indenter_load / a_c;
                }
            }
        }
    }
    
    // Write data (precision is already set)
    log_file << iteration << "," 
             << alpha << "," 
             << pre_energy << "," 
             << pre_stress << "," 
             << post_energy << "," 
             << post_stress << "," 
             << -(post_energy - pre_energy) << "," 
             << -(post_stress * post_area - pre_stress * pre_area) << ","
             << pre_area << ","
             << post_area << ","
             << shouldRemesh << ","
             << cauchy_xx << ","
             << cauchy_xy << ","
             << cauchy_yy << ","
             << hydro_pressure << ","
             << piola_11 << ","
             << piola_12 << ","
             << piola_22 << ","
             << vm_avg << ","
             << vm_max << ","
             << indenter_load << ","
             << mean_contact_pressure << ","
             << num_contact_atoms;
    if (extra_columns != nullptr) {
        for (const auto& col : *extra_columns) log_file << "," << col.second;
    }
    log_file << "\n";
    
    log_file.flush();

    // Lattice rotation statistics for the same step (lattice_rotation_log.csv)
    logLatticeRotation(iteration, alpha, postUserData);
}

// Start of the modified function body
void ConfigurationSaver::writeToVTK(
    const std::vector<Point2D>& points,
    const std::vector<ElementTriangle2D>& elements,
    const UserData* userData,
    int iteration, 
    bool reduction,
    const std::vector<int>& coordination,
    double load_strength)  
{
    std::stringstream filename;
    filename << "vtk_output/configuration_" << std::setw(5) << std::setfill('0') << iteration << ".vtk";
    writeToVTKFile(filename.str(), points, elements, userData, reduction, coordination, load_strength);
}

void ConfigurationSaver::writeToVTKFile(
    const std::string& full_filepath,
    const std::vector<Point2D>& points,
    const std::vector<ElementTriangle2D>& elements,
    const UserData* userData,
    bool reduction,
    const std::vector<int>& coordination,
    double load_strength)
{
    std::filesystem::path p(full_filepath);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }
    
    // Get original domain points count
    int original_points_count = points.size();
    
    // Define a custom key for map to handle Eigen::Vector2d
    struct PairKey {
        int index;
        double tx, ty; // Translation components
        
        PairKey(int idx, const Eigen::Vector2d& trans) : 
            index(idx), tx(trans.x()), ty(trans.y()) {}
            
        bool operator<(const PairKey& other) const {
            if (index != other.index) return index < other.index;
            if (tx != other.tx) return tx < other.tx;
            return ty < other.ty;
        }
    };
    
    // Build a map of unique points including periodically translated ones
    std::map<PairKey, int> node_map;
    int extended_point_count = 0;
    
    // First pass: identify all unique points (original + translated)
    for (const auto& element : elements) {
        if (!element.isInitialized()) continue;
        
        for (int i = 0; i < 3; i++) {
            int node_idx = element.getNodeIndex(i);
            Eigen::Vector2d translation = element.getTranslation(i);
            PairKey node_key(node_idx, translation);
            if (node_map.find(node_key) == node_map.end()) {
                node_map[node_key] = extended_point_count++;
            }
        }
    }
    
    if (std::getenv("MTM_VERBOSE_LOG") != nullptr) {
        std::cout << "Original points: " << original_points_count 
                  << ", Extended points: " << extended_point_count << std::endl;
    }
    
    // Prepare arrays for extended point coordinates
    std::vector<Eigen::Vector2d> extended_points(extended_point_count);
    
    // Fill extended point coordinates
    for (const auto& entry : node_map) {
        int original_idx = entry.first.index;
        Eigen::Vector2d translation(entry.first.tx, entry.first.ty);
        int extended_idx = entry.second;
        
        // Apply translation to the original point
        if (original_idx < original_points_count) {
            // Apply external deformation to the translation vector
            Eigen::Vector2d deformed_translation = userData->F_external * translation;
            extended_points[extended_idx] = points[original_idx].coord + deformed_translation;
        } else {
            std::cerr << "Warning: Invalid point index " << original_idx << std::endl;
            extended_points[extended_idx] = Eigen::Vector2d::Zero();
        }
    }    
    
    // NEW: Map coordination from original points to extended points (if provided)
    std::vector<int> extended_coordination;
    bool has_coordination = !coordination.empty() && 
                           coordination.size() == static_cast<size_t>(original_points_count);
    
    if (has_coordination) {
        extended_coordination.resize(extended_point_count, 6);  // Default to 6
        for (const auto& entry : node_map) {
            int original_idx = entry.first.index;
            int extended_idx = entry.second;
            if (original_idx < static_cast<int>(coordination.size())) {
                extended_coordination[extended_idx] = coordination[original_idx];
            }
        }
    }
    
    // Prepare vectors to store element-wise data
    std::vector<double> element_energy_values;
    std::vector<Eigen::Matrix2d> element_cauchy_stress_tensors;
    std::vector<double> element_projected_stress_values;
    std::vector<double> element_von_mises_values;
    std::vector<double> element_hydrostatic_pressure_values;
    std::vector<int> element_grain_ids;
    std::vector<double> element_rotation_angle_deg;
    std::vector<double> element_lattice_orientation_deg;
    std::vector<double> element_lattice_distortion;
    std::vector<Eigen::Matrix2d> element_f_aligned_tensors;
    std::vector<Eigen::Matrix2d> element_f_total_tensors;
    std::vector<Eigen::Matrix2d> element_f_plastic_tensors;
    std::vector<double> element_plastic_slip_values;
    std::vector<double> element_plastic_strain_mag_values;
    
    // Initialize nodal value arrays
    std::vector<double> nodal_energy(extended_point_count, 0.0);
    std::vector<double> atom_energy(original_points_count, 0.0);
    std::vector<double> atom_area(original_points_count, 0.0);
    std::vector<double> atom_plastic_slip_weighted(original_points_count, 0.0);
    std::vector<double> atom_rot_cos(original_points_count, 0.0);  // area-weighted circular sums of omega
    std::vector<double> atom_rot_sin(original_points_count, 0.0);
    std::vector<double> nodal_projected_stress(extended_point_count, 0.0);
    std::vector<double> nodal_von_mises(extended_point_count, 0.0);
    std::vector<double> nodal_hydrostatic_pressure(extended_point_count, 0.0);
    std::vector<double> nodal_cauchy_xx(extended_point_count, 0.0);
    std::vector<double> nodal_cauchy_xy(extended_point_count, 0.0);
    std::vector<double> nodal_cauchy_yy(extended_point_count, 0.0);
    std::vector<int> node_count(extended_point_count, 0);

    // Determine whether to export all elements (for complete specimen visualization)
    // or only active elements (e.g. cylinder core subset in dislocation studies)
    const bool export_all_elements = (userData == nullptr || (userData->macro_geom_ptr != nullptr && userData->macro_geom_ptr->enabled));
    
    std::vector<size_t> element_indices;
    if (export_all_elements) {
        element_indices.resize(elements.size());
        std::iota(element_indices.begin(), element_indices.end(), 0);
    } else {
        element_indices = userData->active_elements;
    }

    // Loop over elements to calculate and store values
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size()) continue;
        
        const auto& element = elements[elem_idx];
        if (!element.isInitialized()) continue;

        // Determine majority grain ID and grain reference angle for this element
        int n0 = element.getNodeIndex(0);
        int n1 = element.getNodeIndex(1);
        int n2 = element.getNodeIndex(2);
        int g0 = (n0 >= 0 && n0 < original_points_count) ? points[n0].grain_id : 0;
        int g1 = (n1 >= 0 && n1 < original_points_count) ? points[n1].grain_id : 0;
        int g2 = (n2 >= 0 && n2 < original_points_count) ? points[n2].grain_id : 0;
        int elem_grain_id = g0;
        double elem_theta_deg = (n0 >= 0 && n0 < original_points_count) ? points[n0].grain_theta_deg : g_reference_rotation_deg;
        if (g0 == g1 || g0 == g2) {
            elem_grain_id = g0;
            elem_theta_deg = (n0 >= 0 && n0 < original_points_count) ? points[n0].grain_theta_deg : g_reference_rotation_deg;
        } else if (g1 == g2) {
            elem_grain_id = g1;
            elem_theta_deg = (n1 >= 0 && n1 < original_points_count) ? points[n1].grain_theta_deg : g_reference_rotation_deg;
        }
        if (std::abs(elem_theta_deg) < 1e-12 && std::abs(g_reference_rotation_deg) > 1e-12 && elem_grain_id == 0) {
            elem_theta_deg = g_reference_rotation_deg;
        }
        const double elem_theta_rad = elem_theta_deg * M_PI / 180.0;
        Eigen::Matrix2d R_grain;
        R_grain << std::cos(elem_theta_rad), -std::sin(elem_theta_rad),
                   std::sin(elem_theta_rad),  std::cos(elem_theta_rad);

        // Calculate element quantities from aligned elastic deformation gradient relative to this grain's reference angle
        const Eigen::Matrix2d F =
            computeAlignedDeformationGradient(element.getDeformationGradient(), elem_theta_rad);
        const Eigen::Matrix2d F_grain_rel = R_grain.transpose() * F;
        const Eigen::Matrix2d F_tot = element.hasQOrient()
            ? Eigen::Matrix2d(R_grain.transpose() * element.getDeformationGradient() * element.getQOrient())
            : Eigen::Matrix2d(F_grain_rel * element.getPlasticDeformationGradient());
        Eigen::Matrix2d F_p = element.getPlasticDeformationGradient();
        if (element.hasQOrient() && std::abs(F_grain_rel.determinant()) > 1e-12) {
            F_p = F_grain_rel.inverse() * F_tot;
        }
        const double elem_plastic_strain_mag = (F_p - Eigen::Matrix2d::Identity()).norm();
        const double elem_plastic_slip = std::max(element.getCumulativePlasticSlip(), elem_plastic_strain_mag);
        element_grain_ids.push_back(elem_grain_id);
        element_f_aligned_tensors.push_back(F_grain_rel);
        element_f_total_tensors.push_back(F_tot);
        element_f_plastic_tensors.push_back(F_p);
        element_plastic_slip_values.push_back(elem_plastic_slip);
        element_plastic_strain_mag_values.push_back(elem_plastic_strain_mag);

        // Lattice orientation from the element's current edges (frame- and remesh-independent):
        // phi = absolute lattice orientation, omega = rotation from the grain's starting angle
        const LatticeOrientationSample lat = measureLatticeOrientation(element, points);
        element_rotation_angle_deg.push_back(lat.valid ? lat.omega_deg : 0.0);
        element_lattice_orientation_deg.push_back(lat.valid ? lat.phi_deg : 0.0);
        element_lattice_distortion.push_back(lat.valid ? lat.distortion : 1.0);
        if (lat.valid && lat.recognized && !lat.boundary_element) {
            const double a_rot = (360.0 / latticeSymmetryDeg()) * lat.omega_deg * M_PI / 180.0;
            const double w_rot = lat.area / 3.0;
            for (int k = 0; k < 3; ++k) {
                const int idx = element.getNodeIndex(k);
                if (idx >= 0 && idx < original_points_count) {
                    atom_rot_cos[idx] += w_rot * std::cos(a_rot);
                    atom_rot_sin[idx] += w_rot * std::sin(a_rot);
                }
            }
        }

        Eigen::Matrix2d C = F.transpose() * F;
        lagrange::Result result;
        Eigen::Matrix2d P;
    
        // Apply Lagrange reduction 
        if(reduction==true) {
            result = reduce_metric(C);
            C = result.C_reduced;
        }
        
        // Calculate element energy
        double element_area = element.getReferenceArea();
        double element_energy = userData->calculator.calculate_energy(
            C, userData->energy_function, userData->zero_energy
        ) / userData->calculator.getUnitCellArea();
        element_energy *= element_area;
        element_energy_values.push_back(element_energy);
        
        // Calculate Cauchy stress
        Eigen::Matrix2d dE_dC = userData->calculator.calculate_derivative(
            C, userData->derivative_function
        ) / userData->calculator.getUnitCellArea();
        
        if(reduction==true) {
            P = 2.0 * F * result.m_matrix * dE_dC * result.m_matrix.transpose();
        } else {
            P = 2.0 * F * dE_dC;
        }

        double detF = F.determinant();
        Eigen::Matrix2d cauchy_stress = (1.0 / detF) * P * F.transpose();
        element_cauchy_stress_tensors.push_back(cauchy_stress);

        // Calculate 2D plane-stress Von Mises and Hydrostatic Pressure
        const double sxx = cauchy_stress(0, 0);
        const double sxy = cauchy_stress(0, 1);
        const double syy = cauchy_stress(1, 1);
        const double von_mises = std::sqrt(
            std::max(0.0, sxx * sxx - sxx * syy + syy * syy + 3.0 * sxy * sxy));
        const double hydro_pressure = -0.5 * (sxx + syy);
        element_von_mises_values.push_back(von_mises);
        element_hydrostatic_pressure_values.push_back(hydro_pressure);
        
        // Calculate projected stress in the grain/lab frame: P_lab = P * R_grain^T
        const Eigen::Matrix2d P_lab = P * R_grain.transpose();
        Eigen::Matrix2d dF_d_alpha = Eigen::Matrix2d::Zero();
        dF_d_alpha(0, 1) = 1.0;
        double stress_value = P_lab.cwiseProduct(dF_d_alpha).sum();
        element_projected_stress_values.push_back(stress_value);
        
        // Distribute to all 3 nodes of this triangle
        for (int i = 0; i < 3; i++) {
            int original_idx = element.getNodeIndex(i);
            Eigen::Vector2d translation = element.getTranslation(i);
            PairKey node_key(original_idx, translation);
            int extended_idx = node_map[node_key];
            
            if (original_idx >= 0 && original_idx < original_points_count) {
                atom_energy[original_idx] += element_energy / 3.0;  // Divide by 3 nodes across the physical atom
                atom_area[original_idx] += element_area / 3.0;      // Voronoi / dual area for this atom
                atom_plastic_slip_weighted[original_idx] += elem_plastic_slip * (element_area / 3.0);
            }
            nodal_projected_stress[extended_idx] += stress_value;
            nodal_von_mises[extended_idx] += von_mises;
            nodal_hydrostatic_pressure[extended_idx] += hydro_pressure;
            nodal_cauchy_xx[extended_idx] += cauchy_stress(0, 0);
            nodal_cauchy_xy[extended_idx] += cauchy_stress(0, 1);
            nodal_cauchy_yy[extended_idx] += cauchy_stress(1, 1);
            node_count[extended_idx]++;
        }
    }
    
    // Calculate reference unit cell area (mean area per atom)
    double total_ref_area = 0.0;
    for (size_t elem_idx : element_indices) {
        if (elem_idx < elements.size() && elements[elem_idx].isInitialized()) {
            total_ref_area += elements[elem_idx].getReferenceArea();
        }
    }
    double cell_area = (original_points_count > 0 && total_ref_area > 0.0)
                     ? (total_ref_area / original_points_count)
                     : 1.0;

    // Map normalized atomic energy to all extended points (including periodic images at boundaries)
    // Energy is normalized by Voronoi dual area so it reflects true local strain energy rather than node valence (5, 6, 7).
    std::vector<double> nodal_energy_density(extended_point_count, 0.0);
    for (const auto& entry : node_map) {
        int original_idx = entry.first.index;
        int extended_idx = entry.second;
        if (original_idx >= 0 && original_idx < original_points_count &&
            extended_idx >= 0 && extended_idx < extended_point_count) {
            double a_node = atom_area[original_idx];
            if (a_node > 1e-12) {
                nodal_energy[extended_idx] = (atom_energy[original_idx] / a_node) * cell_area;
                nodal_energy_density[extended_idx] = atom_energy[original_idx] / a_node;
            } else {
                nodal_energy[extended_idx] = atom_energy[original_idx];
                nodal_energy_density[extended_idx] = 0.0;
            }
        }
    }
    
    // Average the stress values where nodes were counted multiple times
    for (int i = 0; i < extended_point_count; i++) {
        if (node_count[i] > 0) {
            nodal_projected_stress[i] /= node_count[i];
            nodal_von_mises[i] /= node_count[i];
            nodal_hydrostatic_pressure[i] /= node_count[i];
            nodal_cauchy_xx[i] /= node_count[i];
            nodal_cauchy_xy[i] /= node_count[i];
            nodal_cauchy_yy[i] /= node_count[i];
        }
    }
    
    // Open file for binary writing
    std::ofstream file(full_filepath, std::ios::out | std::ios::binary);
    if (!file) {
        std::cerr << "Error: Could not open file " << full_filepath << " for writing." << std::endl;
        return;
    }
    
    // Write VTK header
    file << "# vtk DataFile Version 3.0\n";
    // "lattice <type>" tells viewers the symmetry period of the lattice angle fields (60 / 90 deg)
    file << "2D Unstructured Grid of Linear Triangles lattice "
         << (reference_lattice_is_triangular() ? "triangular" : "square") << "\n";
    file << "BINARY\n";
    file << "DATASET UNSTRUCTURED_GRID\n";
    
    // Write points (extended set) as binary big-endian 32-bit floats
    file << "POINTS " << extended_point_count << " float\n";
    std::vector<float> pt_buf;
    pt_buf.reserve(extended_point_count * 3);
    for (const auto& point : extended_points) {
        pt_buf.push_back(vtk_swap_float(static_cast<float>(point.x())));
        pt_buf.push_back(vtk_swap_float(static_cast<float>(point.y())));
        pt_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(pt_buf.data()), pt_buf.size() * sizeof(float));
    file << "\n";
    
    // Count valid elements
    int valid_elements = 0;
    for (size_t elem_idx : element_indices) {
        if (elem_idx < elements.size() && elements[elem_idx].isInitialized()) {
            valid_elements++;
        }
    }
    
    // Write cells (4 ints per triangle: 3, n0, n1, n2)
    file << "CELLS " << valid_elements << " " << (4 * valid_elements) << "\n";
    std::vector<int32_t> cell_buf;
    cell_buf.reserve(valid_elements * 4);
    int32_t three_swapped = vtk_swap_int(3);
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size() || !elements[elem_idx].isInitialized()) continue;
        const auto& element = elements[elem_idx];
        cell_buf.push_back(three_swapped);
        for (int i = 0; i < 3; i++) {
            int original_idx = element.getNodeIndex(i);
            Eigen::Vector2d translation = element.getTranslation(i);
            PairKey node_key(original_idx, translation);
            int extended_idx = node_map[node_key];
            cell_buf.push_back(vtk_swap_int(static_cast<int32_t>(extended_idx)));
        }
    }
    file.write(reinterpret_cast<const char*>(cell_buf.data()), cell_buf.size() * sizeof(int32_t));
    file << "\n";
    
    // Write cell types (5 = VTK_TRIANGLE)
    file << "CELL_TYPES " << valid_elements << "\n";
    std::vector<int32_t> type_buf(valid_elements, vtk_swap_int(5));
    file.write(reinterpret_cast<const char*>(type_buf.data()), type_buf.size() * sizeof(int32_t));
    file << "\n";

    // Write Field Data (Global load parameter)
    file << "\nFIELD FieldData 1\n";
    file << "LoadParameter 1 1 float\n";
    float lp_swapped = vtk_swap_float(static_cast<float>(load_strength));
    file.write(reinterpret_cast<const char*>(&lp_swapped), sizeof(float));
    file << "\n";

    // --- Write Cell Data (Per-Element Values) ---
    file << "\nCELL_DATA " << valid_elements << "\n";
    
    // Element Energy
    file << "SCALARS ElementEnergy float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_energy_buf;
    elem_energy_buf.reserve(element_energy_values.size());
    for (double val : element_energy_values) {
        elem_energy_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_energy_buf.data()), elem_energy_buf.size() * sizeof(float));
    file << "\n";
    
    // Element Projected Stress
    file << "SCALARS ElementProjectedStress float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_stress_buf;
    elem_stress_buf.reserve(element_projected_stress_values.size());
    for (double val : element_projected_stress_values) {
        elem_stress_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_stress_buf.data()), elem_stress_buf.size() * sizeof(float));
    file << "\n";

    // Element Von Mises Stress
    file << "SCALARS ElementVonMisesStress float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_vm_buf;
    elem_vm_buf.reserve(element_von_mises_values.size());
    for (double val : element_von_mises_values) {
        elem_vm_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_vm_buf.data()), elem_vm_buf.size() * sizeof(float));
    file << "\n";

    // Element Hydrostatic Pressure
    file << "SCALARS ElementHydrostaticPressure float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_hydro_buf;
    elem_hydro_buf.reserve(element_hydrostatic_pressure_values.size());
    for (double val : element_hydrostatic_pressure_values) {
        elem_hydro_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_hydro_buf.data()), elem_hydro_buf.size() * sizeof(float));
    file << "\n";
    
    // Element Cauchy Stress Tensor
    file << "TENSORS CauchyStress float\n";
    std::vector<float> elem_cauchy_buf;
    elem_cauchy_buf.reserve(element_cauchy_stress_tensors.size() * 9);
    for (const auto& stress : element_cauchy_stress_tensors) {
        elem_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(stress(0, 0))));
        elem_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(stress(0, 1))));
        elem_cauchy_buf.push_back(0.0f);
        elem_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(stress(1, 0))));
        elem_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(stress(1, 1))));
        elem_cauchy_buf.push_back(0.0f);
        elem_cauchy_buf.push_back(0.0f);
        elem_cauchy_buf.push_back(0.0f);
        elem_cauchy_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(elem_cauchy_buf.data()), elem_cauchy_buf.size() * sizeof(float));
    file << "\n";

    // Compute Method 2 Discrete Burgers Circuits on current mesh
    DefectAnalysis::BurgersCircuitResult burgers =
        DefectAnalysis::computeBurgersCircuits(userData);

    // Element Burgers Magnitude (in units of a0), aligned with element_indices
    file << "SCALARS ElementBurgersMagnitude float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_burgers_mag_buf;
    elem_burgers_mag_buf.reserve(valid_elements);
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size() || !elements[elem_idx].isInitialized()) continue;
        double val = (elem_idx < burgers.element_burgers_mag.size())
                         ? burgers.element_burgers_mag[elem_idx]
                         : 0.0;
        elem_burgers_mag_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_burgers_mag_buf.data()),
               elem_burgers_mag_buf.size() * sizeof(float));
    file << "\n";

    // Element Burgers Vector (bx, by, 0 in units of a0), aligned with element_indices
    file << "VECTORS ElementBurgersVector float\n";
    std::vector<float> elem_burgers_vec_buf;
    elem_burgers_vec_buf.reserve(valid_elements * 3);
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size() || !elements[elem_idx].isInitialized()) continue;
        Eigen::Vector2d bvec =
            (elem_idx < burgers.element_burgers_vec.size())
                ? burgers.element_burgers_vec[elem_idx]
                : Eigen::Vector2d::Zero();
        elem_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.x())));
        elem_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.y())));
        elem_burgers_vec_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(elem_burgers_vec_buf.data()),
               elem_burgers_vec_buf.size() * sizeof(float));
    file << "\n";

    // Element Grain ID
    file << "SCALARS ElementGrainID int 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<int32_t> elem_gid_buf;
    elem_gid_buf.reserve(element_grain_ids.size());
    for (int gid : element_grain_ids) {
        elem_gid_buf.push_back(vtk_swap_int(static_cast<int32_t>(gid)));
    }
    file.write(reinterpret_cast<const char*>(elem_gid_buf.data()), elem_gid_buf.size() * sizeof(int32_t));
    file << "\n";

    // Element lattice rotation (degrees): lattice orientation minus the element's grain starting angle,
    // measured from current coordinates and wrapped into +-30 (triangular) / +-45 (square)
    file << "SCALARS ElementRotationAngleDeg float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_rot_buf;
    elem_rot_buf.reserve(element_rotation_angle_deg.size());
    for (double val : element_rotation_angle_deg) {
        elem_rot_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_rot_buf.data()), elem_rot_buf.size() * sizeof(float));
    file << "\n";

    // Element absolute lattice orientation (degrees): grain starting angle + rotation, so each grain stays
    // continuous (folded by the lattice symmetry only around the grain's own starting angle)
    file << "SCALARS ElementLatticeOrientationDeg float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_phi_buf;
    elem_phi_buf.reserve(element_lattice_orientation_deg.size());
    for (double val : element_lattice_orientation_deg) {
        elem_phi_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_phi_buf.data()), elem_phi_buf.size() * sizeof(float));
    file << "\n";

    // Element lattice distortion: equivalent shear of the best-fitting cell away from a perfect cell.
    // Above 0.35 (dislocation cores, transformed regions) the rotation/orientation fields are not meaningful.
    file << "SCALARS ElementLatticeDistortion float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_dist_buf;
    elem_dist_buf.reserve(element_lattice_distortion.size());
    for (double val : element_lattice_distortion) {
        elem_dist_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_dist_buf.data()), elem_dist_buf.size() * sizeof(float));
    file << "\n";

    // Element Aligned Deformation Gradient Tensor (in grain reference frame)
    file << "TENSORS ElementF_Aligned float\n";
    std::vector<float> elem_f_buf;
    elem_f_buf.reserve(element_f_aligned_tensors.size() * 9);
    for (const auto& F_al : element_f_aligned_tensors) {
        elem_f_buf.push_back(vtk_swap_float(static_cast<float>(F_al(0, 0))));
        elem_f_buf.push_back(vtk_swap_float(static_cast<float>(F_al(0, 1))));
        elem_f_buf.push_back(0.0f);
        elem_f_buf.push_back(vtk_swap_float(static_cast<float>(F_al(1, 0))));
        elem_f_buf.push_back(vtk_swap_float(static_cast<float>(F_al(1, 1))));
        elem_f_buf.push_back(0.0f);
        elem_f_buf.push_back(0.0f);
        elem_f_buf.push_back(0.0f);
        elem_f_buf.push_back(vtk_swap_float(1.0f));
    }
    file.write(reinterpret_cast<const char*>(elem_f_buf.data()), elem_f_buf.size() * sizeof(float));
    file << "\n";

    // Element Total Deformation Gradient Tensor F_tot = F_m ... F_1 = F_e * F_p (in grain reference frame)
    file << "TENSORS ElementF_Total float\n";
    std::vector<float> elem_f_tot_buf;
    elem_f_tot_buf.reserve(element_f_total_tensors.size() * 9);
    for (const auto& F_tot : element_f_total_tensors) {
        elem_f_tot_buf.push_back(vtk_swap_float(static_cast<float>(F_tot(0, 0))));
        elem_f_tot_buf.push_back(vtk_swap_float(static_cast<float>(F_tot(0, 1))));
        elem_f_tot_buf.push_back(0.0f);
        elem_f_tot_buf.push_back(vtk_swap_float(static_cast<float>(F_tot(1, 0))));
        elem_f_tot_buf.push_back(vtk_swap_float(static_cast<float>(F_tot(1, 1))));
        elem_f_tot_buf.push_back(0.0f);
        elem_f_tot_buf.push_back(0.0f);
        elem_f_tot_buf.push_back(0.0f);
        elem_f_tot_buf.push_back(vtk_swap_float(1.0f));
    }
    file.write(reinterpret_cast<const char*>(elem_f_tot_buf.data()), elem_f_tot_buf.size() * sizeof(float));
    file << "\n";

    // Element Cumulative Plastic Deformation Gradient Tensor F_p (in grain reference frame)
    file << "TENSORS ElementF_Plastic float\n";
    std::vector<float> elem_f_p_buf;
    elem_f_p_buf.reserve(element_f_plastic_tensors.size() * 9);
    for (const auto& F_p : element_f_plastic_tensors) {
        elem_f_p_buf.push_back(vtk_swap_float(static_cast<float>(F_p(0, 0))));
        elem_f_p_buf.push_back(vtk_swap_float(static_cast<float>(F_p(0, 1))));
        elem_f_p_buf.push_back(0.0f);
        elem_f_p_buf.push_back(vtk_swap_float(static_cast<float>(F_p(1, 0))));
        elem_f_p_buf.push_back(vtk_swap_float(static_cast<float>(F_p(1, 1))));
        elem_f_p_buf.push_back(0.0f);
        elem_f_p_buf.push_back(0.0f);
        elem_f_p_buf.push_back(0.0f);
        elem_f_p_buf.push_back(vtk_swap_float(1.0f));
    }
    file.write(reinterpret_cast<const char*>(elem_f_p_buf.data()), elem_f_p_buf.size() * sizeof(float));
    file << "\n";

    // Element Cumulative Plastic Slip (monotonic path-dependent Frobenius slip norm)
    file << "SCALARS ElementPlasticSlip float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_pslip_buf;
    elem_pslip_buf.reserve(element_plastic_slip_values.size());
    for (double val : element_plastic_slip_values) {
        elem_pslip_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_pslip_buf.data()), elem_pslip_buf.size() * sizeof(float));
    file << "\n";

    // Element Net Plastic Strain Magnitude ||F_p - I||_F
    file << "SCALARS ElementPlasticStrainMag float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_pmag_buf;
    elem_pmag_buf.reserve(element_plastic_strain_mag_values.size());
    for (double val : element_plastic_strain_mag_values) {
        elem_pmag_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_pmag_buf.data()), elem_pmag_buf.size() * sizeof(float));
    file << "\n";
    
    // --- Write Point Data (Per-Node Values) ---
    file << "\nPOINT_DATA " << extended_point_count << "\n";

    // Nodal Cumulative Plastic Slip (Voronoi-area weighted; preserves Point2D backup on crack lips)
    {
        std::vector<float> nodal_pslip_buf(extended_point_count, vtk_swap_float(0.0f));
        for (const auto& entry : node_map) {
            int original_idx = entry.first.index;
            int extended_idx = entry.second;
            if (original_idx >= 0 && original_idx < original_points_count &&
                extended_idx >= 0 && extended_idx < extended_point_count) {
                double a_node = atom_area[original_idx];
                double slip_val = (a_node > 1e-12)
                    ? std::max(atom_plastic_slip_weighted[original_idx] / a_node,
                               points[original_idx].cumulative_plastic_slip)
                    : points[original_idx].cumulative_plastic_slip;
                nodal_pslip_buf[extended_idx] = vtk_swap_float(static_cast<float>(slip_val));
            }
        }
        file << "SCALARS NodalPlasticSlip float 1\n";
        file << "LOOKUP_TABLE default\n";
        file.write(reinterpret_cast<const char*>(nodal_pslip_buf.data()), nodal_pslip_buf.size() * sizeof(float));
        file << "\n";
    }

    // Nodal Grain ID & Reference Grain Angle
    {
        std::vector<int32_t> nodal_gid_buf(extended_point_count, vtk_swap_int(0));
        std::vector<float> nodal_gtheta_buf(extended_point_count, vtk_swap_float(0.0f));
        for (const auto& entry : node_map) {
            int original_idx = entry.first.index;
            int extended_idx = entry.second;
            if (original_idx >= 0 && original_idx < original_points_count &&
                extended_idx >= 0 && extended_idx < extended_point_count) {
                nodal_gid_buf[extended_idx] = vtk_swap_int(static_cast<int32_t>(points[original_idx].grain_id));
                nodal_gtheta_buf[extended_idx] = vtk_swap_float(static_cast<float>(points[original_idx].grain_theta_deg));
            }
        }
        file << "SCALARS NodalGrainID int 1\n";
        file << "LOOKUP_TABLE default\n";
        file.write(reinterpret_cast<const char*>(nodal_gid_buf.data()), nodal_gid_buf.size() * sizeof(int32_t));
        file << "\n";

        file << "SCALARS NodalGrainThetaDeg float 1\n";
        file << "LOOKUP_TABLE default\n";
        file.write(reinterpret_cast<const char*>(nodal_gtheta_buf.data()), nodal_gtheta_buf.size() * sizeof(float));
        file << "\n";
    }

    // Nodal lattice rotation: area-weighted circular mean of the adjacent elements' rotation
    {
        const double kfold = 360.0 / latticeSymmetryDeg();
        std::vector<float> nodal_rot_buf(extended_point_count, vtk_swap_float(0.0f));
        for (const auto& entry : node_map) {
            const int original_idx = entry.first.index;
            const int extended_idx = entry.second;
            if (original_idx >= 0 && original_idx < original_points_count &&
                extended_idx >= 0 && extended_idx < extended_point_count) {
                const double c = atom_rot_cos[original_idx], sn = atom_rot_sin[original_idx];
                const double val = (c * c + sn * sn > 0.0) ? std::atan2(sn, c) * 180.0 / M_PI / kfold : 0.0;
                nodal_rot_buf[extended_idx] = vtk_swap_float(static_cast<float>(val));
            }
        }
        file << "SCALARS NodalLatticeRotationDeg float 1\n";
        file << "LOOKUP_TABLE default\n";
        file.write(reinterpret_cast<const char*>(nodal_rot_buf.data()), nodal_rot_buf.size() * sizeof(float));
        file << "\n";
    }
    
    // Nodal Energy (normalized per atom by Voronoi dual area)
    file << "SCALARS NodalEnergy float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> nodal_energy_buf;
    nodal_energy_buf.reserve(nodal_energy.size());
    for (double val : nodal_energy) {
        nodal_energy_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(nodal_energy_buf.data()), nodal_energy_buf.size() * sizeof(float));
    file << "\n";

    // Nodal Energy Density (energy per unit reference area)
    file << "SCALARS NodalEnergyDensity float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> nodal_density_buf;
    nodal_density_buf.reserve(nodal_energy_density.size());
    for (double val : nodal_energy_density) {
        nodal_density_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(nodal_density_buf.data()), nodal_density_buf.size() * sizeof(float));
    file << "\n";

    // Nodal Projected Stress
    file << "SCALARS NodalProjectedStress float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> nodal_stress_buf;
    nodal_stress_buf.reserve(nodal_projected_stress.size());
    for (double val : nodal_projected_stress) {
        nodal_stress_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(nodal_stress_buf.data()), nodal_stress_buf.size() * sizeof(float));
    file << "\n";

    // Nodal Von Mises Stress
    file << "SCALARS NodalVonMisesStress float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> nodal_vm_buf;
    nodal_vm_buf.reserve(nodal_von_mises.size());
    for (double val : nodal_von_mises) {
        nodal_vm_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(nodal_vm_buf.data()), nodal_vm_buf.size() * sizeof(float));
    file << "\n";

    // Nodal Hydrostatic Pressure
    file << "SCALARS NodalHydrostaticPressure float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> nodal_hydro_buf;
    nodal_hydro_buf.reserve(nodal_hydrostatic_pressure.size());
    for (double val : nodal_hydrostatic_pressure) {
        nodal_hydro_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(nodal_hydro_buf.data()), nodal_hydro_buf.size() * sizeof(float));
    file << "\n";

    // Number of Elements per Node (Valence/Coordination) - from mesh
    file << "SCALARS NodeValence float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> valence_buf;
    valence_buf.reserve(node_count.size());
    for (int val : node_count) {
        valence_buf.push_back(vtk_swap_float(static_cast<float>(val < 5 ? 6 : val)));
    }
    file.write(reinterpret_cast<const char*>(valence_buf.data()), valence_buf.size() * sizeof(float));
    file << "\n";
    
    // Reference Coordination - from Method 2 Burgers-filtered defect analysis
    {
        if (!has_coordination) {
            extended_coordination.assign(extended_point_count, 6);
            for (const auto& entry : node_map) {
                int original_idx = entry.first.index;
                int extended_idx = entry.second;
                if (original_idx >= 0 &&
                    original_idx < static_cast<int>(burgers.filtered_coordination.size())) {
                    extended_coordination[extended_idx] =
                        burgers.filtered_coordination[original_idx];
                }
            }
        }
        file << "SCALARS ReferenceCoordination float 1\n";
        file << "LOOKUP_TABLE default\n";
        std::vector<float> coord_buf;
        coord_buf.reserve(extended_coordination.size());
        for (int val : extended_coordination) {
            coord_buf.push_back(vtk_swap_float(static_cast<float>(val < 5 ? 6 : val)));
        }
        file.write(reinterpret_cast<const char*>(coord_buf.data()), coord_buf.size() * sizeof(float));
        file << "\n";
    }

    // Nodal 1-Ring Burgers Magnitude (in units of a0)
    std::vector<double> extended_burgers_mag(extended_point_count, 0.0);
    std::vector<Eigen::Vector2d> extended_burgers_vec(extended_point_count,
                                                      Eigen::Vector2d::Zero());
    for (const auto& entry : node_map) {
        int original_idx = entry.first.index;
        int extended_idx = entry.second;
        if (original_idx >= 0 &&
            original_idx < static_cast<int>(burgers.nodal_burgers_mag.size()) &&
            extended_idx >= 0 && extended_idx < extended_point_count) {
            extended_burgers_mag[extended_idx] =
                burgers.nodal_burgers_mag[original_idx];
            extended_burgers_vec[extended_idx] =
                burgers.nodal_burgers_vec[original_idx];
        }
    }

    file << "SCALARS BurgersMagnitude float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> nodal_burgers_mag_buf;
    nodal_burgers_mag_buf.reserve(extended_point_count);
    for (double val : extended_burgers_mag) {
        nodal_burgers_mag_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(nodal_burgers_mag_buf.data()),
               nodal_burgers_mag_buf.size() * sizeof(float));
    file << "\n";

    file << "VECTORS BurgersVector float\n";
    std::vector<float> nodal_burgers_vec_buf;
    nodal_burgers_vec_buf.reserve(extended_point_count * 3);
    for (const auto& bvec : extended_burgers_vec) {
        nodal_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.x())));
        nodal_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.y())));
        nodal_burgers_vec_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(nodal_burgers_vec_buf.data()),
               nodal_burgers_vec_buf.size() * sizeof(float));
    file << "\n";

    // Nodal Cauchy Stress Tensor
    file << "TENSORS NodalCauchyStress float\n";
    std::vector<float> nodal_cauchy_buf;
    nodal_cauchy_buf.reserve(extended_point_count * 9);
    for (int i = 0; i < extended_point_count; i++) {
        nodal_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(nodal_cauchy_xx[i])));
        nodal_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(nodal_cauchy_xy[i])));
        nodal_cauchy_buf.push_back(0.0f);
        nodal_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(nodal_cauchy_xy[i])));
        nodal_cauchy_buf.push_back(vtk_swap_float(static_cast<float>(nodal_cauchy_yy[i])));
        nodal_cauchy_buf.push_back(0.0f);
        nodal_cauchy_buf.push_back(0.0f);
        nodal_cauchy_buf.push_back(0.0f);
        nodal_cauchy_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(nodal_cauchy_buf.data()), nodal_cauchy_buf.size() * sizeof(float));
    file << "\n";

    file.close();
    if (std::getenv("MTM_VERBOSE_LOG") != nullptr) {
        std::cout << "Saved VTK file (binary): " << full_filepath << std::endl;
    }
}



// Function to save configuration with nodal stress and energy values to XYZ file for OVITO (2D version)
// void ConfigurationSaver::saveConfigurationWithNeigborinformation(
//     UserData* userData,
//     int iteration, 
//     double& total_energy,
//     double& total_stress,bool reduction) {
        
//     // Perform null check
//     if (!userData) {
//         std::cerr << "Error: userData is null in saveConfigurationWithStressAndEnergy2D" << std::endl;
//         return;
//     }
    
//     // Extract needed values from userData with non-const references
//     std::vector<Point2D>& points = userData->points;
//     std::vector<ElementTriangle2D>& elements = userData->elements;
//     //TriangularLatticeCalculator& calculator = userData->calculator;
//     BaseLatticeCalculator& calculator = userData->calculator;
//     std::function<double(double)>& energy_function = userData->energy_function;
//     std::function<double(double)>& derivative_function = userData->derivative_function;
//     double zero_energy = userData->zero_energy;
//     double ideal_lattice_parameter = userData->ideal_lattice_parameter;
//     const Eigen::Matrix2d& F_ext = userData->F_external;
//     const std::vector<std::pair<int, int>>& interior_mapping = userData->interior_mapping;
//     const std::vector<std::pair<int, int>>& full_mapping = userData->full_mapping;
//     const std::vector<size_t>& active_elements = userData->active_elements;
    
//     // Transform nodal positions by inverse of F_ext to remove external load state
//     Eigen::Matrix2d F_ext_inv = F_ext.inverse();
//     for (auto& point : points) {
//         Eigen::Vector2d pos(point.x, point.y);
//         Eigen::Vector2d transformed_pos = F_ext_inv * pos;
//         point.x = transformed_pos(0);
//         point.y = transformed_pos(1);
//     }
    
//     // For square lattice in 2D - match the normalization from minimize_energy_with_triangles
//     //double normalisation = pow(ideal_lattice_parameter, 2.0); 
//     double normalisation = calculator.getUnitCellArea();
   
    
//     // Create directory if it doesn't exist
//     std::filesystem::create_directory("Inverse_F");
    
    
    
//     int processed_elements = 0;
//     double recalculated_total_energy = 0.0;
//     double recalculated_total_stress = 0.0;
    
//     // Loop through active elements to accumulate stress and energy at nodes
//     for (size_t elem_idx : active_elements) {
//         if (elem_idx >= elements.size()) {
//             std::cerr << "Warning: Element index " << elem_idx << " out of range." << std::endl;
//             continue;
//         }
//     }
// }



void ConfigurationSaver::writeToVTK_DefectAnalysis(
    const std::vector<Point2D>& points,
    const std::vector<ElementTriangle2D>& elements,
    const UserData* userData,
    int iteration)
{
    // Create directory if it doesn't exist
    std::filesystem::create_directory("vtk_defects");
    
    // Create filename with iteration number
    std::stringstream filename;
    filename << "vtk_defects/defects_" << std::setw(5) << std::setfill('0') << iteration << ".vtk";
    
    // Get original domain points count
    int original_points_count = points.size();
    
    // Define a custom key for map to handle Eigen::Vector2d
    struct PairKey {
        int index;
        double tx, ty; // Translation components
        
        PairKey(int idx, const Eigen::Vector2d& trans) : 
            index(idx), tx(trans.x()), ty(trans.y()) {}
            
        bool operator<(const PairKey& other) const {
            if (index != other.index) return index < other.index;
            if (tx != other.tx) return tx < other.tx;
            return ty < other.ty;
        }
    };
    
    // Build a map of unique points including periodically translated ones
    std::map<PairKey, int> node_map;
    int extended_point_count = 0;
    
    // First pass: identify all unique points (original + translated)
    for (const auto& element : elements) {
        if (!element.isInitialized()) continue;
        
        for (int i = 0; i < 3; i++) {
            int node_idx = element.getNodeIndex(i);
            Eigen::Vector2d translation = element.getTranslation(i);
            PairKey node_key(node_idx, translation);
            if (node_map.find(node_key) == node_map.end()) {
                node_map[node_key] = extended_point_count++;
            }
        }
    }
    
    if (std::getenv("MTM_VERBOSE_LOG") != nullptr) {
        std::cout << "Defect analysis - Original points: " << original_points_count 
                  << ", Extended points: " << extended_point_count << std::endl;
    }
    
    // Prepare arrays for extended point coordinates
    std::vector<Eigen::Vector2d> extended_points(extended_point_count);
    
    // Fill extended point coordinates
    for (const auto& entry : node_map) {
        int original_idx = entry.first.index;
        Eigen::Vector2d translation(entry.first.tx, entry.first.ty);
        int extended_idx = entry.second;
        
        // Apply translation to the original point
        if (original_idx < original_points_count) {
            // Apply external deformation to the translation vector
            Eigen::Vector2d deformed_translation = userData->F_external * translation;
            extended_points[extended_idx] = points[original_idx].coord + deformed_translation;
        } else {
            std::cerr << "Warning: Invalid point index " << original_idx << std::endl;
            extended_points[extended_idx] = Eigen::Vector2d::Zero();
        }
    }    
    
    // Initialize nodal coordination number array
    std::vector<int> node_count(extended_point_count, 0);

    const bool export_all_elements = (userData == nullptr || (userData->macro_geom_ptr != nullptr && userData->macro_geom_ptr->enabled));
    std::vector<size_t> element_indices;
    if (export_all_elements) {
        element_indices.resize(elements.size());
        std::iota(element_indices.begin(), element_indices.end(), 0);
    } else {
        element_indices = userData->active_elements;
    }

    // Loop over elements to count coordination numbers
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size()) continue;
        
        const auto& element = elements[elem_idx];
        if (!element.isInitialized()) continue;
        
        // Count coordination for each node of this triangle
        for (int i = 0; i < 3; i++) {
            int original_idx = element.getNodeIndex(i);
            Eigen::Vector2d translation = element.getTranslation(i);
            PairKey node_key(original_idx, translation);
            int extended_idx = node_map[node_key];
            
            node_count[extended_idx]++;
        }
    }
    
    // Fix valence for periodic copies - copy from original points
    for (const auto& entry : node_map) {
        int original_idx = entry.first.index;
        Eigen::Vector2d translation(entry.first.tx, entry.first.ty);
        int extended_idx = entry.second;
        
        // If this is a periodic copy (has non-zero translation)
        if (translation.norm() > 1e-10) {
            // Find the corresponding original point (same index, zero translation)
            PairKey original_key(original_idx, Eigen::Vector2d::Zero());
            auto it = node_map.find(original_key);
            if (it != node_map.end()) {
                int original_extended_idx = it->second;
                // Copy the valence from the original to the periodic copy
                node_count[extended_idx] = node_count[original_extended_idx];
            }
        }
    }
    
    // Open file for binary writing
    std::ofstream file(filename.str(), std::ios::out | std::ios::binary);
    if (!file) {
        std::cerr << "Error: Could not open file " << filename.str() << " for writing." << std::endl;
        return;
    }
    
    // Write VTK header
    file << "# vtk DataFile Version 3.0\n";
    file << "2D Defect Analysis - Coordination Numbers Only\n";
    file << "BINARY\n";
    file << "DATASET UNSTRUCTURED_GRID\n";
    
    // Write points (extended set) as binary big-endian 32-bit floats
    file << "POINTS " << extended_point_count << " float\n";
    std::vector<float> pt_buf;
    pt_buf.reserve(extended_point_count * 3);
    for (const auto& point : extended_points) {
        pt_buf.push_back(vtk_swap_float(static_cast<float>(point.x())));
        pt_buf.push_back(vtk_swap_float(static_cast<float>(point.y())));
        pt_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(pt_buf.data()), pt_buf.size() * sizeof(float));
    file << "\n";
    
    // Count valid elements
    int valid_elements = 0;
    for (size_t elem_idx : element_indices) {
        if (elem_idx < elements.size() && elements[elem_idx].isInitialized()) {
            valid_elements++;
        }
    }
    
    // Write cells (4 ints per triangle: 3, n0, n1, n2)
    file << "CELLS " << valid_elements << " " << (4 * valid_elements) << "\n";
    std::vector<int32_t> cell_buf;
    cell_buf.reserve(valid_elements * 4);
    int32_t three_swapped = vtk_swap_int(3);
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size() || !elements[elem_idx].isInitialized()) continue;
        const auto& element = elements[elem_idx];
        cell_buf.push_back(three_swapped);
        for (int i = 0; i < 3; i++) {
            int original_idx = element.getNodeIndex(i);
            Eigen::Vector2d translation = element.getTranslation(i);
            PairKey node_key(original_idx, translation);
            int extended_idx = node_map[node_key];
            cell_buf.push_back(vtk_swap_int(static_cast<int32_t>(extended_idx)));
        }
    }
    file.write(reinterpret_cast<const char*>(cell_buf.data()), cell_buf.size() * sizeof(int32_t));
    file << "\n";
    
    // Write cell types (5 = VTK_TRIANGLE)
    file << "CELL_TYPES " << valid_elements << "\n";
    std::vector<int32_t> type_buf(valid_elements, vtk_swap_int(5));
    file.write(reinterpret_cast<const char*>(type_buf.data()), type_buf.size() * sizeof(int32_t));
    file << "\n";

    // Compute Method 2 Discrete Burgers Circuits on reference mesh
    DefectAnalysis::BurgersCircuitResult burgers =
        DefectAnalysis::computeBurgersCircuits(userData);

    // --- Write Cell Data (Element Burgers Vectors, aligned with element_indices) ---
    file << "\nCELL_DATA " << valid_elements << "\n";
    file << "SCALARS ElementBurgersMagnitude float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> elem_burgers_mag_buf;
    elem_burgers_mag_buf.reserve(valid_elements);
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size() || !elements[elem_idx].isInitialized()) continue;
        double val = (elem_idx < burgers.element_burgers_mag.size())
                         ? burgers.element_burgers_mag[elem_idx]
                         : 0.0;
        elem_burgers_mag_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(elem_burgers_mag_buf.data()),
               elem_burgers_mag_buf.size() * sizeof(float));
    file << "\n";

    file << "VECTORS ElementBurgersVector float\n";
    std::vector<float> elem_burgers_vec_buf;
    elem_burgers_vec_buf.reserve(valid_elements * 3);
    for (size_t elem_idx : element_indices) {
        if (elem_idx >= elements.size() || !elements[elem_idx].isInitialized()) continue;
        Eigen::Vector2d bvec =
            (elem_idx < burgers.element_burgers_vec.size())
                ? burgers.element_burgers_vec[elem_idx]
                : Eigen::Vector2d::Zero();
        elem_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.x())));
        elem_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.y())));
        elem_burgers_vec_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(elem_burgers_vec_buf.data()),
               elem_burgers_vec_buf.size() * sizeof(float));
    file << "\n";
    
    // --- Write Point Data (Per-Node Values) ---
    file << "\nPOINT_DATA " << extended_point_count << "\n";
    
    // Number of Elements per Node (Raw Valence/Coordination)
    file << "SCALARS NodeValence float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> valence_buf;
    valence_buf.reserve(node_count.size());
    for (int val : node_count) {
        valence_buf.push_back(vtk_swap_float(static_cast<float>(val < 5 ? 6 : val)));
    }
    file.write(reinterpret_cast<const char*>(valence_buf.data()), valence_buf.size() * sizeof(float));
    file << "\n";

    // Burgers-Filtered Reference Coordination
    std::vector<int> extended_ref_coord(extended_point_count, 6);
    std::vector<double> extended_burgers_mag(extended_point_count, 0.0);
    std::vector<Eigen::Vector2d> extended_burgers_vec(extended_point_count,
                                                      Eigen::Vector2d::Zero());
    for (const auto& entry : node_map) {
        int original_idx = entry.first.index;
        int extended_idx = entry.second;
        if (original_idx >= 0 &&
            original_idx < static_cast<int>(burgers.filtered_coordination.size()) &&
            extended_idx >= 0 && extended_idx < extended_point_count) {
            extended_ref_coord[extended_idx] =
                burgers.filtered_coordination[original_idx];
            extended_burgers_mag[extended_idx] =
                burgers.nodal_burgers_mag[original_idx];
            extended_burgers_vec[extended_idx] =
                burgers.nodal_burgers_vec[original_idx];
        }
    }

    file << "SCALARS ReferenceCoordination float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> ref_coord_buf;
    ref_coord_buf.reserve(extended_point_count);
    for (int val : extended_ref_coord) {
        ref_coord_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(ref_coord_buf.data()),
               ref_coord_buf.size() * sizeof(float));
    file << "\n";

    file << "SCALARS BurgersMagnitude float 1\n";
    file << "LOOKUP_TABLE default\n";
    std::vector<float> nodal_burgers_mag_buf;
    nodal_burgers_mag_buf.reserve(extended_point_count);
    for (double val : extended_burgers_mag) {
        nodal_burgers_mag_buf.push_back(vtk_swap_float(static_cast<float>(val)));
    }
    file.write(reinterpret_cast<const char*>(nodal_burgers_mag_buf.data()),
               nodal_burgers_mag_buf.size() * sizeof(float));
    file << "\n";

    file << "VECTORS BurgersVector float\n";
    std::vector<float> nodal_burgers_vec_buf;
    nodal_burgers_vec_buf.reserve(extended_point_count * 3);
    for (const auto& bvec : extended_burgers_vec) {
        nodal_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.x())));
        nodal_burgers_vec_buf.push_back(vtk_swap_float(static_cast<float>(bvec.y())));
        nodal_burgers_vec_buf.push_back(0.0f);
    }
    file.write(reinterpret_cast<const char*>(nodal_burgers_vec_buf.data()),
               nodal_burgers_vec_buf.size() * sizeof(float));
    file << "\n";
    file.close();
    if (std::getenv("MTM_VERBOSE_LOG") != nullptr) {
        std::cout << "Saved defect analysis VTK file (binary): " << filename.str() << std::endl;
        
        // Print Burgers-filtered coordination statistics
        std::map<int, int> valence_histogram;
        for (int val : burgers.filtered_coordination) {
            valence_histogram[val]++;
        }
        
        std::cout << "Burgers-filtered coordination statistics:" << std::endl;
        for (const auto& pair : valence_histogram) {
            std::cout << "  Coord " << pair.first << ": " << pair.second << " nodes";
            if (pair.first == 5 || pair.first == 7) {
                std::cout << " ← Defect (B != 0)!";
            }
            std::cout << std::endl;
        }
    }
}

void ConfigurationSaver::logDislocationData(
    double alpha,
    int num_dislocations
) {
    std::ofstream file;
    const bool write_header = !std::filesystem::exists("dislocation_log.txt");
    
    file.open("dislocation_log.txt", std::ios::app);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open dislocation_log.txt" << std::endl;
        return;
    }

    if (write_header) {
        file << "# Alpha\tDislocations\n";
    }
    
    // Write data
    file << std::fixed << std::setprecision(8);
    file << alpha << "\t" << num_dislocations << "\n";
    
    file.close();
}


double ConfigurationSaver::calculateTotalArea2D(UserData* userData) {
    // Perform null check
    if (!userData) {
        std::cerr << "Error: userData is null in calculateTotalArea2D" << std::endl;
        return 0.0;
    }
    
    // Extract needed values from userData
    std::vector<Point2D>& points = userData->points;
    std::vector<ElementTriangle2D>& elements = userData->elements;
    const std::vector<size_t>& active_elements = userData->active_elements;
    
    // Calculate total area by summing current areas of all active elements
    double total_area = 0.0;
    for (size_t elem_idx : active_elements) {
        if (elem_idx < elements.size()) {
            total_area += elements[elem_idx].calculateCurrentArea(points);
        }
    }
    
    return total_area;
}

double ConfigurationSaver::calculateTotalReferenceArea2D(UserData* userData) {
    if (!userData) {
        std::cerr << "Error: userData is null in calculateTotalReferenceArea2D" << std::endl;
        return 0.0;
    }
    
    std::vector<ElementTriangle2D>& elements = userData->elements;
    const std::vector<size_t>& active_elements = userData->active_elements;
    
    double total_area = 0.0;
    for (size_t elem_idx : active_elements) {
        if (elem_idx < elements.size()) {
            total_area += elements[elem_idx].getReferenceArea();
        }
    }
    
    return total_area;
}


ConfigurationSaver::IterationData ConfigurationSaver::readIterationData(int iteration) {
    IterationData data;
    data.iteration = iteration;
    
    // Construct filename for points file
    std::stringstream points_filename;
    points_filename << "triangle_data/points_" << std::setw(5) << std::setfill('0') 
                    << 10000+iteration << ".dat";
    
    // Open points file
    std::ifstream points_file(points_filename.str());
    if (!points_file) {
        std::cerr << "Error: Could not open file " << points_filename.str() 
                  << " for reading." << std::endl;
        return data;
    }
    
    // ❌ REMOVE THIS - setprecision doesn't affect INPUT streams
    // points_file >> std::setprecision(16);
    
    // ✅ OPTIONAL: Set stream to handle scientific notation explicitly
    points_file >> std::scientific;
    
    std::string line;
    
    // Skip header lines (lines starting with #)
    while (std::getline(points_file, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        
        // Parse data line
        std::istringstream iss(line);
        int point_index, fixed_flag;
        double x, y;
        double F00, F01, F10, F11;
        
        if (iss >> point_index >> x >> y >> fixed_flag >> F00 >> F01 >> F10 >> F11) {
            // Store position
            data.positions.push_back(Eigen::Vector2d(x, y));
            
            // Store F_ext (same for all points, but we'll take the last one)
            data.F_ext << F00, F01,
                          F10, F11;
        } else {
            std::cerr << "Warning: Failed to parse line: " << line << std::endl;
        }
    }
    
    points_file.close();
    
    std::cout << "Read " << data.positions.size() << " points from iteration " 
              << iteration << std::endl;
    std::cout << "F_ext matrix:\n" << data.F_ext << std::endl;
    
    return data;
}
// Helper function to read multiple iterations
std::vector<ConfigurationSaver::IterationData> ConfigurationSaver::readIterationRange(int start_iter, int end_iter) {
    std::vector<IterationData> all_data;  // Inside the function, you can still use just IterationData
    
    for (int iter = start_iter; iter <= end_iter; ++iter) {
        all_data.push_back(readIterationData(iter));
    }
    
    return all_data;
}


void ConfigurationSaver::processIterationsInFolder(
    const std::string& folder_path,
    std::function<void(const IterationData&)> processFunction) {
    
    // Check if directory exists
    if (!std::filesystem::exists(folder_path)) {
        std::cerr << "Error: Directory " << folder_path << " does not exist." << std::endl;
        return;
    }
    
    // Map to store iteration number -> iteration for sorting
    std::map<int, int> iteration_list;
    
    // Scan directory to find all iterations
    for (const auto& entry : std::filesystem::directory_iterator(folder_path)) {
        if (entry.is_regular_file()) {
            std::string filename = entry.path().filename().string();
            
            // Check if it's a points file (points_XXXXX.dat)
            if (filename.find("points_") == 0 && filename.find(".dat") != std::string::npos) {
                // Extract iteration number
                std::string num_str = filename.substr(7, 5);
                int file_num = std::stoi(num_str);
                int iteration = file_num - 10000;
                
                iteration_list[iteration] = iteration;
            }
        }
    }
    
    // Process each iteration one at a time
    for (const auto& [iteration, _] : iteration_list) {
        std::cout << "Processing iteration " << iteration << std::endl;
        
        // Read this iteration's data
        IterationData data = readIterationData(iteration);
        
        // Process it with the provided function
        processFunction(data);
        
        // data goes out of scope here and memory is freed
    }
    
    std::cout << "Processed " << iteration_list.size() << " iterations total." << std::endl;
}



void ConfigurationSaver::saveElements(const std::vector<ElementTriangle2D>& elements, 
                                      const std::vector<size_t>& active_elements,
                                      int iteration) {
    std::stringstream filename;
    filename << "triangle_data/elements_" << std::setw(5) << std::setfill('0') 
             << 10000 + iteration << ".dat";
    
    std::ofstream elem_file(filename.str());
    if (!elem_file) {
        std::cerr << "Error: Could not open " << filename.str() << std::endl;
        return;
    }
    
    // Write header
    elem_file << "# Element data: elem_idx node0 node1 node2 trans0_x trans0_y trans1_x trans1_y trans2_x trans2_y ref_area\n";
    
    // Set maximum precision for double
    elem_file << std::scientific << std::setprecision(std::numeric_limits<double>::max_digits10);
    
    // Save number of active elements
    elem_file << "# Active elements: " << active_elements.size() << "\n";
    
    // Save only active elements
    for (int idx : active_elements) {
        const ElementTriangle2D& elem = elements[idx];
        
        // Node indices (integers don't need precision)
        elem_file << idx << " "
                  << elem.getNodeIndex(0) << " "
                  << elem.getNodeIndex(1) << " "
                  << elem.getNodeIndex(2) << " ";
        
        // Translations
        for (int i = 0; i < 3; i++) {
            Eigen::Vector2d trans = elem.getTranslation(i);
            elem_file << trans.x() << " " << trans.y() << " ";
        }
        
        // Reference area + plasticity memory (Fp11 Fp12 Fp21 Fp22 cumulative_plastic_slip)
        const Eigen::Matrix2d& Fp = elem.getPlasticDeformationGradient();
        elem_file << elem.getReferenceArea() << " "
                  << Fp(0, 0) << " " << Fp(0, 1) << " " << Fp(1, 0) << " " << Fp(1, 1) << " "
                  << elem.getCumulativePlasticSlip() << "\n";
    }
    
    elem_file.close();
    std::cout << "Saved " << active_elements.size() << " elements to " << filename.str() << std::endl;
}
std::pair<std::vector<ElementTriangle2D>, std::vector<size_t>>
ConfigurationSaver::loadElements(int iteration, 
                                 const Eigen::Matrix<double, 3, 2>& dndx,
                                 const std::vector<std::pair<int, int>>& full_mapping,
                                 const std::vector<Point2D>& reference_points) {
    
    std::stringstream filename;
    filename << "triangle_data/elements_" << std::setw(5) << std::setfill('0') 
             << 10000 + iteration << ".dat";
    
    std::ifstream elem_file(filename.str());
    if (!elem_file) {
        std::cerr << "Error: Could not open " << filename.str() << std::endl;
        return {{}, {}};
    }
    
    // ✅ ADD: Handle scientific notation explicitly
    elem_file >> std::scientific;
    
    std::vector<ElementTriangle2D> elements;
    std::vector<size_t> active_elements;
    
    std::string line;
    int num_active = 0;
    int line_number = 0;
    
    // Read file
    while (std::getline(elem_file, line)) {
        line_number++;
        
        if (line.empty() || line[0] == '#') {
            if (line.find("Active elements:") != std::string::npos) {
                std::istringstream iss(line);
                std::string dummy1, dummy2;
                iss >> dummy1 >> dummy1 >> dummy2 >> num_active;
                std::cout << "Expecting " << num_active << " active elements" << std::endl;
            }
            continue;
        }
        
        std::istringstream iss(line);
        size_t elem_idx;
        int n0, n1, n2;
        double tx0, ty0, tx1, ty1, tx2, ty2, ref_area;
        
        if (iss >> elem_idx >> n0 >> n1 >> n2 
                >> tx0 >> ty0 >> tx1 >> ty1 >> tx2 >> ty2 >> ref_area) {
            
            // ✅ ADD: Verify node indices are valid
            if (n0 >= reference_points.size() || n1 >= reference_points.size() || 
                n2 >= reference_points.size()) {
                std::cerr << "Warning: Invalid node indices at line " << line_number 
                          << " (n0=" << n0 << ", n1=" << n1 << ", n2=" << n2 
                          << ", max=" << reference_points.size() << ")" << std::endl;
                continue;
            }
            
            ElementTriangle2D elem;
            elem.setNodeIndex(0, n0);
            elem.setNodeIndex(1, n1);
            elem.setNodeIndex(2, n2);
            
            elem.setTranslation(0, Eigen::Vector2d(tx0, ty0));
            elem.setTranslation(1, Eigen::Vector2d(tx1, ty1));
            elem.setTranslation(2, Eigen::Vector2d(tx2, ty2));
            
            elem.set_shape_derivatives(dndx);
            elem.set_reference_mesh(reference_points);
            elem.setReferenceArea(ref_area);

            double fp00 = 1.0, fp01 = 0.0, fp10 = 0.0, fp11 = 1.0, pslip = 0.0;
            if (iss >> fp00 >> fp01 >> fp10 >> fp11) {
                Eigen::Matrix2d Fp;
                Fp << fp00, fp01, fp10, fp11;
                elem.setPlasticDeformationGradient(Fp);
                if (iss >> pslip) {
                    elem.setCumulativePlasticSlip(pslip);
                }
            }
            
            // Ensure elements vector is large enough
            while (elements.size() <= elem_idx) {
                elements.push_back(ElementTriangle2D());
            }
            
            elements[elem_idx] = elem;
            active_elements.push_back(elem_idx);
            
        } else {
            std::cerr << "Warning: Failed to parse line " << line_number 
                      << ": " << line << std::endl;
        }
    }
    
    // Set DOF mapping for all elements
    for (auto &element : elements) {
        element.set_dof_mapping(full_mapping);
    }
    
    elem_file.close();
    
    std::cout << "Loaded " << active_elements.size() << " elements from " 
              << filename.str() << std::endl;
    
    // ✅ ADD: Verify we got expected number
    if (num_active > 0 && active_elements.size() != static_cast<size_t>(num_active)) {
        std::cerr << "Warning: Expected " << num_active << " elements but loaded " 
                  << active_elements.size() << std::endl;
    }
    
    // ✅ ADD: Print some statistics for verification
    if (!active_elements.empty()) {
        std::cout << "  First element index: " << active_elements[0] << std::endl;
        std::cout << "  Last element index: " << active_elements.back() << std::endl;
        std::cout << "  Reference area (first): " << std::scientific 
                  << std::setprecision(std::numeric_limits<double>::max_digits10)
                  << elements[active_elements[0]].getReferenceArea() << std::endl;
    }
    
    return {elements, active_elements};
}

void ConfigurationSaver::saveCheckpoint(const std::string& filename, const CheckpointData& data) {
    std::filesystem::path p(filename);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }

    std::ofstream file(filename);
    if (!file) {
        std::cerr << "Error: Could not open checkpoint file " << filename << " for writing." << std::endl;
        return;
    }

    file << "# SIMULATION_CHECKPOINT_V1\n";
    file << "nx " << data.nx << "\n";
    file << "ny " << data.ny << "\n";
    file << "iteration " << data.iteration << "\n";
    file << std::hexfloat;
    file << "current_alpha " << data.current_alpha << "\n";
    file << "step_size " << data.step_size << "\n";
    file << "alpha_end " << data.alpha_end << "\n";
    file << "mode " << data.mode << "\n";
    file << "seed " << data.seed << "\n";
    file << "enable_remeshing " << (data.enable_remeshing ? 1 : 0) << "\n";
    file << "F_ext " << data.F_ext(0,0) << " " << data.F_ext(0,1) << " " 
                     << data.F_ext(1,0) << " " << data.F_ext(1,1) << "\n";
    if (data.has_F_stage1) {
        file << "F_stage1 " << data.F_stage1(0,0) << " " << data.F_stage1(0,1) << " "
             << data.F_stage1(1,0) << " " << data.F_stage1(1,1) << "\n";
    }
    if (data.relaxation_step) file << "relaxation_step 1\n";
    if (data.has_gb_tangential_shift) {
        file << "gb_tangential_shift_a0 " << data.gb_tangential_shift_a0 << "\n";
    }
    file << "reference_frame "
         << (reference_frame() == ReferenceFrame::Triangular ? "triangular" : "square") << "\n";

    file << "NODES " << data.points.size() << "\n";
    for (size_t i = 0; i < data.points.size(); ++i) {
        const auto& pt = data.points[i];
        file << i << " " << pt.coord.x() << " " << pt.coord.y()
             << " " << pt.grain_id << " " << pt.grain_theta_deg
             << " " << pt.cumulative_plastic_slip
             << " " << pt.F_plastic_node(0, 0) << " " << pt.F_plastic_node(0, 1)
             << " " << pt.F_plastic_node(1, 0) << " " << pt.F_plastic_node(1, 1)
             << " " << pt.F_total_node(0, 0) << " " << pt.F_total_node(0, 1)
             << " " << pt.F_total_node(1, 0) << " " << pt.F_total_node(1, 1) << "\n";
    }

    file << "ELEMENTS " << data.active_elements.size() << "\n";
    for (size_t elem_idx : data.active_elements) {
        if (elem_idx >= data.elements.size()) continue;
        const auto& elem = data.elements[elem_idx];
        Eigen::Vector2d t0 = elem.getTranslation(0);
        Eigen::Vector2d t1 = elem.getTranslation(1);
        Eigen::Vector2d t2 = elem.getTranslation(2);
        const Eigen::Matrix2d& Fp = elem.getPlasticDeformationGradient();
        const Eigen::Matrix2d& Q = elem.getQOrient();
        file << elem_idx << " "
             << elem.getNodeIndex(0) << " "
             << elem.getNodeIndex(1) << " "
             << elem.getNodeIndex(2) << " "
             << t0.x() << " " << t0.y() << " "
             << t1.x() << " " << t1.y() << " "
             << t2.x() << " " << t2.y() << " "
             << elem.getReferenceArea() << " "
             << Fp(0, 0) << " " << Fp(0, 1) << " " << Fp(1, 0) << " " << Fp(1, 1) << " "
             << elem.getCumulativePlasticSlip() << " "
             << elem.getRemeshGeneration() << " "
             << Q(0, 0) << " " << Q(0, 1) << " " << Q(1, 0) << " " << Q(1, 1) << " "
             << (elem.hasQOrient() ? 1 : 0) << "\n";
    }

    if (!data.ref_points.empty()) {
        file << "REF_NODES " << data.ref_points.size() << "\n";
        for (size_t i = 0; i < data.ref_points.size(); ++i) {
            file << i << " " << data.ref_points[i].x() << " " << data.ref_points[i].y() << "\n";
        }
    }

    file.close();
    if (std::getenv("MTM_VERBOSE_LOG") != nullptr) {
        std::cout << "[CHECKPOINT] Saved checkpoint to " << filename
                  << " (" << data.points.size() << " nodes, "
                  << data.active_elements.size() << " elements)" << std::endl;
    }
}

bool ConfigurationSaver::loadCheckpoint(const std::string& filename, CheckpointData& data,
                                       const Eigen::Matrix<double, 3, 2>& dndx) {
    std::ifstream file(filename);
    if (!file) {
        std::cerr << "Error: Could not open checkpoint file " << filename << " for reading." << std::endl;
        return false;
    }

    std::string line;
    bool reading_nodes = false;
    bool reading_elements = false;
    bool reading_ref_nodes = false;
    size_t expected_nodes = 0;
    size_t expected_elements = 0;

    data.points.clear();
    data.elements.clear();
    data.active_elements.clear();
    data.ref_points.clear();
    data.reference_frame_tag = "square";
    data.gb_tangential_shift_a0 = 0.0;
    data.has_gb_tangential_shift = false;

    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;

        std::istringstream iss(line);
        if (!reading_nodes && !reading_elements && !reading_ref_nodes) {
            std::string key;
            if (!(iss >> key)) continue;

            if (key == "nx") iss >> data.nx;
            else if (key == "ny") iss >> data.ny;
            else if (key == "iteration") iss >> data.iteration;
            else if (key == "current_alpha") iss >> data.current_alpha;
            else if (key == "step_size") iss >> data.step_size;
            else if (key == "alpha_end") iss >> data.alpha_end;
            else if (key == "mode") iss >> data.mode;
            else if (key == "seed") iss >> data.seed;
            else if (key == "enable_remeshing") {
                int r = 1;
                iss >> r;
                data.enable_remeshing = (r != 0);
            }
            else if (key == "F_ext") {
                double f00 = 0.0, f01 = 0.0, f10 = 0.0, f11 = 0.0;
                if (!(iss >> f00 >> f01 >> f10 >> f11)) {
                    std::cerr << "Error: Malformed F_ext in checkpoint '" << filename << "'." << std::endl;
                    return false;
                }
                data.F_ext << f00, f01, f10, f11;
            }
            else if (key == "F_stage1") {
                double f00, f01, f10, f11;
                if (iss >> f00 >> f01 >> f10 >> f11) {
                    data.F_stage1 << f00, f01, f10, f11;
                    data.has_F_stage1 = true;
                }
            }
            else if (key == "relaxation_step") {
                int r = 0;
                iss >> r;
                data.relaxation_step = (r != 0);
            }
            else if (key == "gb_tangential_shift_a0") {
                double sh = 0.0;
                if (iss >> sh) {
                    data.gb_tangential_shift_a0 = sh;
                    data.has_gb_tangential_shift = true;
                }
            }
            else if (key == "reference_frame") {
                std::string rf;
                if (iss >> rf) {
                    data.reference_frame_tag = rf;
                }
            }
            else if (key == "NODES") {
                const std::string active_tag =
                    (reference_frame() == ReferenceFrame::Triangular) ? "triangular" : "square";
                if (data.reference_frame_tag != active_tag) {
                    std::cerr << "Error: Checkpoint '" << filename << "' has reference_frame '"
                              << data.reference_frame_tag << "', which does not match active reference_frame '"
                              << active_tag << "'." << std::endl;
                    return false;
                }
                long long node_count = -1;
                if (!(iss >> node_count) || node_count < 0 || node_count > 10000000LL) {
                    std::cerr << "Error: Malformed NODES count in checkpoint '" << filename << "'." << std::endl;
                    return false;
                }
                expected_nodes = static_cast<size_t>(node_count);
                data.points.reserve(expected_nodes);
                reading_nodes = true;
            }
        } else if (reading_nodes) {
            if (line.rfind("ELEMENTS", 0) == 0) {
                std::istringstream eiss(line);
                std::string dummy;
                long long elem_count = -1;
                if (!(eiss >> dummy >> elem_count) || elem_count < 0 || elem_count > 10000000LL) {
                    std::cerr << "Error: Malformed ELEMENTS count in checkpoint '" << filename << "'." << std::endl;
                    return false;
                }
                expected_elements = static_cast<size_t>(elem_count);
                reading_nodes = false;
                reading_elements = true;
                data.active_elements.reserve(expected_elements);
                continue;
            }
            size_t idx;
            double x, y;
            if (iss >> idx >> x >> y) {
                int gid = 0;
                double gtheta = 0.0;
                if (!(iss >> gid >> gtheta)) {
                    gid = 0;
                    gtheta = 0.0;
                }
                Point2D pt(x, y, gid, gtheta);
                double pslip = 0.0;
                if (iss >> pslip) {
                    pt.cumulative_plastic_slip = pslip;
                    double fp00 = 1.0, fp01 = 0.0, fp10 = 0.0, fp11 = 1.0;
                    if (iss >> fp00 >> fp01 >> fp10 >> fp11) {
                        pt.F_plastic_node << fp00, fp01, fp10, fp11;
                        double ft00 = 1.0, ft01 = 0.0, ft10 = 0.0, ft11 = 1.0;
                        if (iss >> ft00 >> ft01 >> ft10 >> ft11) {
                            pt.F_total_node << ft00, ft01, ft10, ft11;
                        }
                    }
                }
                data.points.push_back(pt);
            }
        } else if (reading_ref_nodes) {
            size_t idx;
            double x, y;
            if (iss >> idx >> x >> y) data.ref_points.emplace_back(x, y);
        } else if (reading_elements) {
            if (line.rfind("REF_NODES", 0) == 0) {
                reading_elements = false;
                reading_ref_nodes = true;
                continue;
            }
            size_t elem_idx;
            int n0, n1, n2;
            double tx0, ty0, tx1, ty1, tx2, ty2, ref_area;
            if (iss >> elem_idx >> n0 >> n1 >> n2 >> tx0 >> ty0 >> tx1 >> ty1 >> tx2 >> ty2 >> ref_area) {
                const int n_pts = static_cast<int>(data.points.size());
                const size_t max_elem_idx = std::min<size_t>(
                    10000000ULL, std::max<size_t>(expected_elements * 2 + 1024, 1000000ULL));
                if (elem_idx >= max_elem_idx ||
                    n0 < 0 || n0 >= n_pts || n1 < 0 || n1 >= n_pts || n2 < 0 || n2 >= n_pts) {
                    std::cerr << "Error: Corrupt element index or out-of-range node in checkpoint '"
                              << filename << "'." << std::endl;
                    return false;
                }
                ElementTriangle2D elem;
                elem.setNodeIndex(0, n0);
                elem.setNodeIndex(1, n1);
                elem.setNodeIndex(2, n2);
                elem.setTranslation(0, Eigen::Vector2d(tx0, ty0));
                elem.setTranslation(1, Eigen::Vector2d(tx1, ty1));
                elem.setTranslation(2, Eigen::Vector2d(tx2, ty2));
                elem.set_shape_derivatives(dndx);
                elem.setReferenceArea(ref_area);

                double fp00 = 1.0, fp01 = 0.0, fp10 = 0.0, fp11 = 1.0, pslip = 0.0;
                int rgen = 0;
                if (iss >> fp00 >> fp01 >> fp10 >> fp11) {
                    Eigen::Matrix2d Fp;
                    Fp << fp00, fp01, fp10, fp11;
                    elem.setPlasticDeformationGradient(Fp);
                    if (iss >> pslip) {
                        elem.setCumulativePlasticSlip(pslip);
                        if (iss >> rgen) {
                            elem.setRemeshGeneration(rgen);
                            double q00 = 1.0, q01 = 0.0, q10 = 0.0, q11 = 1.0;
                            int has_q = 0;
                            if (iss >> q00 >> q01 >> q10 >> q11 >> has_q) {
                                if (has_q != 0) {
                                    Eigen::Matrix2d Q;
                                    Q << q00, q01, q10, q11;
                                    elem.setQOrient(Q);
                                }
                            }
                        }
                    }
                }

                while (data.elements.size() <= elem_idx) {
                    data.elements.push_back(ElementTriangle2D());
                }
                data.elements[elem_idx] = elem;
                data.active_elements.push_back(elem_idx);
            }
        }
    }

    file.close();

    if (data.points.empty() || data.active_elements.empty()) {
        std::cerr << "Error: Checkpoint '" << filename << "' is missing NODES or ELEMENTS data." << std::endl;
        return false;
    }

    std::cout << "[CHECKPOINT] Loaded " << filename << ":\n"
              << "  - nx=" << data.nx << ", ny=" << data.ny << ", mode=" << data.mode
              << ", seed=" << data.seed << "\n"
              << "  - iteration=" << data.iteration << ", current_alpha=" << data.current_alpha
              << ", step_size=" << data.step_size << ", alpha_end=" << data.alpha_end << "\n"
              << "  - " << data.points.size() << " nodes, "
              << data.active_elements.size() << " active elements" << std::endl;
    return true;
}

