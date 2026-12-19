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

    if (!data.node_fixed_mask.empty()) {
        std::vector<size_t> fixed_indices;
        for (size_t i = 0; i < data.node_fixed_mask.size(); ++i) {
            if (data.node_fixed_mask[i] != 0) fixed_indices.push_back(i);
        }
        file << "FIXED_NODES " << fixed_indices.size() << "\n";
        for (size_t idx : fixed_indices) {
            file << idx << "\n";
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
    bool reading_fixed_nodes = false;
    size_t expected_nodes = 0;
    size_t expected_elements = 0;

    data.points.clear();
    data.elements.clear();
    data.active_elements.clear();
    data.ref_points.clear();
    data.node_fixed_mask.clear();
    data.reference_frame_tag = "square";
    data.gb_tangential_shift_a0 = 0.0;
    data.has_gb_tangential_shift = false;

    while (std::getline(file, line)) {
        if (line.empty() || line[0] == '#') continue;

        std::istringstream iss(line);
        if (!reading_nodes && !reading_elements && !reading_ref_nodes && !reading_fixed_nodes) {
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
            if (line.rfind("FIXED_NODES", 0) == 0) {
                reading_ref_nodes = false;
                reading_fixed_nodes = true;
                data.node_fixed_mask.assign(data.points.size(), 0);
                continue;
            }
            size_t idx;
            double x, y;
            if (iss >> idx >> x >> y) data.ref_points.emplace_back(x, y);
        } else if (reading_fixed_nodes) {
            size_t idx;
            if (iss >> idx && idx < data.node_fixed_mask.size()) {
                data.node_fixed_mask[idx] = 1;
            }
        } else if (reading_elements) {
            if (line.rfind("REF_NODES", 0) == 0) {
                reading_elements = false;
                reading_ref_nodes = true;
                continue;
            }
            if (line.rfind("FIXED_NODES", 0) == 0) {
                reading_elements = false;
                reading_fixed_nodes = true;
                data.node_fixed_mask.assign(data.points.size(), 0);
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

