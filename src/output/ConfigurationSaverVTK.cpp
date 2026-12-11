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
        double elem_theta_deg = (n0 >= 0 && n0 < original_points_count) ? points[n0].grain_theta_deg : config_saver_detail::reference_rotation_deg_storage();
        if (g0 == g1 || g0 == g2) {
            elem_grain_id = g0;
            elem_theta_deg = (n0 >= 0 && n0 < original_points_count) ? points[n0].grain_theta_deg : config_saver_detail::reference_rotation_deg_storage();
        } else if (g1 == g2) {
            elem_grain_id = g1;
            elem_theta_deg = (n1 >= 0 && n1 < original_points_count) ? points[n1].grain_theta_deg : config_saver_detail::reference_rotation_deg_storage();
        }
        if (std::abs(elem_theta_deg) < 1e-12 && std::abs(config_saver_detail::reference_rotation_deg_storage()) > 1e-12 && elem_grain_id == 0) {
            elem_theta_deg = config_saver_detail::reference_rotation_deg_storage();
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

