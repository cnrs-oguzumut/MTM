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

