#include "configuration_saver_internal.h"
#include "../../include/defects/Defectanalysis.h"
#include "../../include/lattice_energy/ReferenceFrame.h"
#include "../../include/reductions/LagrangeReduction.h"
#include "../../include/geometry/DomainDimensions.h"
#include "../../include/geometry/MacroscopicGeometry.h"
#include "../../include/experiments/pbc_stress_control.h"
#include <cstdint>
#include <cstring>

using config_saver_detail::vtk_swap_float;
using config_saver_detail::vtk_swap_int;
using config_saver_detail::getReferenceRotationMatrix;
using config_saver_detail::computeAlignmentMatrixInternal;
using config_saver_detail::computeAlignedDeformationGradient;

namespace config_saver_detail {
double& reference_rotation_deg_storage() {
    static double val = 0.0;
    return val;
}
double& reference_rotation_rad_storage() {
    static double val = 0.0;
    return val;
}
} // namespace config_saver_detail

void ConfigurationSaver::setReferenceRotationDeg(double deg) {
    config_saver_detail::reference_rotation_deg_storage() = deg;
    config_saver_detail::reference_rotation_rad_storage() = deg * M_PI / 180.0;
}

double ConfigurationSaver::getReferenceRotationDeg() {
    return config_saver_detail::reference_rotation_deg_storage();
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
    double elem_theta_deg = (n0 >= 0 && n0 < n_pts) ? points[n0].grain_theta_deg : config_saver_detail::reference_rotation_deg_storage();
    if (g0 == g1 || g0 == g2) {
        elem_grain_id = g0;
        elem_theta_deg = (n0 >= 0 && n0 < n_pts) ? points[n0].grain_theta_deg : config_saver_detail::reference_rotation_deg_storage();
    } else if (g1 == g2) {
        elem_grain_id = g1;
        elem_theta_deg = (n1 >= 0 && n1 < n_pts) ? points[n1].grain_theta_deg : config_saver_detail::reference_rotation_deg_storage();
    }
    if (std::abs(elem_theta_deg) < 1e-12 && std::abs(config_saver_detail::reference_rotation_deg_storage()) > 1e-12 && elem_grain_id == 0) {
        elem_theta_deg = config_saver_detail::reference_rotation_deg_storage();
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
    theta_deg = (n[pick] >= 0 && n[pick] < n_pts) ? points[n[pick]].grain_theta_deg : config_saver_detail::reference_rotation_deg_storage();
    if (std::abs(theta_deg) < 1e-12 && std::abs(config_saver_detail::reference_rotation_deg_storage()) > 1e-12 && grain_id == 0) {
        theta_deg = config_saver_detail::reference_rotation_deg_storage();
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
        if (std::abs(th) < 1e-12 && std::abs(config_saver_detail::reference_rotation_deg_storage()) > 1e-12 && p.grain_id == 0) th = config_saver_detail::reference_rotation_deg_storage();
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

