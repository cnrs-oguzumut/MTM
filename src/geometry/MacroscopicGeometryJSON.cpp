#include "MacroscopicGeometryInternal.h"
#include "../../include/lattice_energy/ReferenceFrame.h"
#include "../../include/geometry/DomainInfo.h"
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

namespace {
// Minimal, dependency-free JSON token/object parser helpers for geometry_config.json
std::string trim(const std::string& s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::string extractRawValue(const std::string& json, const std::string& key) {
    std::string pattern = "\"" + key + "\"";
    size_t pos = json.find(pattern);
    if (pos == std::string::npos) return "";
    size_t colon = json.find(':', pos + pattern.size());
    if (colon == std::string::npos) return "";
    size_t i = colon + 1;
    while (i < json.size() && std::isspace(static_cast<unsigned char>(json[i]))) ++i;
    if (i >= json.size()) return "";

    if (json[i] == '"') {
        size_t end = i + 1;
        while (end < json.size()) {
            if (json[end] == '"' && json[end - 1] != '\\') break;
            ++end;
        }
        return json.substr(i + 1, end - (i + 1));
    } else if (json[i] == '[' || json[i] == '{') {
        char open_c = json[i];
        char close_c = (open_c == '[') ? ']' : '}';
        int depth = 0;
        size_t end = i;
        bool in_str = false;
        while (end < json.size()) {
            char c = json[end];
            if (c == '"' && (end == 0 || json[end - 1] != '\\')) in_str = !in_str;
            if (!in_str) {
                if (c == open_c) ++depth;
                else if (c == close_c) {
                    --depth;
                    if (depth == 0) {
                        ++end;
                        break;
                    }
                }
            }
            ++end;
        }
        return json.substr(i, end - i);
    } else {
        size_t end = i;
        while (end < json.size() && json[end] != ',' && json[end] != '}' && json[end] != ']' &&
               !std::isspace(static_cast<unsigned char>(json[end]))) {
            ++end;
        }
        return json.substr(i, end - i);
    }
}

bool extractBool(const std::string& json, const std::string& key, bool default_val) {
    std::string raw = extractRawValue(json, key);
    if (raw.empty()) return default_val;
    if (raw == "true" || raw == "1") return true;
    if (raw == "false" || raw == "0") return false;
    return default_val;
}

double extractDouble(const std::string& json, const std::string& key, double default_val) {
    std::string raw = extractRawValue(json, key);
    if (raw.empty()) return default_val;
    try {
        return std::stod(raw);
    } catch (...) {
        return default_val;
    }
}

std::string extractString(const std::string& json, const std::string& key, const std::string& default_val) {
    std::string raw = extractRawValue(json, key);
    if (raw.empty()) return default_val;
    return raw;
}

// Split a JSON array of objects "[ {...}, {...} ]" into individual "{...}" strings
std::vector<std::string> splitJSONObjectArray(const std::string& array_str) {
    std::vector<std::string> items;
    int depth = 0;
    size_t start = std::string::npos;
    bool in_str = false;
    for (size_t i = 0; i < array_str.size(); ++i) {
        char c = array_str[i];
        if (c == '"' && (i == 0 || array_str[i - 1] != '\\')) in_str = !in_str;
        if (in_str) continue;
        if (c == '{') {
            if (depth == 0) start = i;
            ++depth;
        } else if (c == '}') {
            --depth;
            if (depth == 0 && start != std::string::npos) {
                items.push_back(array_str.substr(start, i - start + 1));
                start = std::string::npos;
            }
        }
    }
    return items;
}

// Parse polygon vertices array: either [[x, y], ...] or [{"x": ..., "y": ...}, ...]
std::vector<std::pair<double, double>> parseVerticesArray(const std::string& arr_str) {
    std::vector<std::pair<double, double>> pts;
    if (arr_str.empty()) return pts;

    auto obj_items = splitJSONObjectArray(arr_str);
    if (!obj_items.empty()) {
        for (const auto& item : obj_items) {
            double vx = extractDouble(item, "x", 0.0);
            double vy = extractDouble(item, "y", 0.0);
            pts.emplace_back(vx, vy);
        }
        return pts;
    }

    // Fallback: parse pairs of numbers inside nested brackets [[x,y], [x,y]]
    std::vector<double> nums;
    std::string cur;
    for (char c : arr_str) {
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E') {
            cur.push_back(c);
        } else if (!cur.empty()) {
            try { nums.push_back(std::stod(cur)); } catch (...) {}
            cur.clear();
        }
    }
    if (!cur.empty()) {
        try { nums.push_back(std::stod(cur)); } catch (...) {}
    }
    for (size_t i = 0; i + 1 < nums.size(); i += 2) {
        pts.emplace_back(nums[i], nums[i + 1]);
    }
    return pts;
}

} // namespace

bool MacroscopicGeometryConfig::loadFromJSON(const std::string& filepath,
                                             MacroscopicGeometryConfig& out_config) {
    std::ifstream in(filepath);
    if (!in.is_open()) {
        std::cerr << "[MacroscopicGeometry] Error: Could not open JSON file: " << filepath << "\n";
        return false;
    }
    std::stringstream buffer;
    buffer << in.rdbuf();
    std::string json = buffer.str();

    out_config = MacroscopicGeometryConfig();
    out_config.enabled = extractBool(json, "enabled", true);
    out_config.preset_name = extractString(json, "preset_name", "custom");
    out_config.primary_stress_component = extractString(json, "primary_stress_component", "auto");

    std::string outer_str = extractString(json, "outer_shape", "rectangle");
    if (outer_str == "dogbone" || outer_str == "Dogbone") {
        out_config.outer_shape = OuterDomainShapeType::Dogbone;
    } else if (outer_str == "disk" || outer_str == "Disk" || outer_str == "circle") {
        out_config.outer_shape = OuterDomainShapeType::Disk;
    } else if (outer_str == "polygon" || outer_str == "Polygon") {
        out_config.outer_shape = OuterDomainShapeType::Polygon;
    } else {
        out_config.outer_shape = OuterDomainShapeType::Rectangle;
    }

    out_config.dogbone_gauge_width = extractDouble(json, "dogbone_gauge_width", 0.50);
    out_config.dogbone_gauge_length = extractDouble(json, "dogbone_gauge_length", 0.44);
    out_config.dogbone_fillet_radius = extractDouble(json, "dogbone_fillet_radius", 0.12);
    out_config.disk_radius = extractDouble(json, "disk_radius", 0.48);

    std::string outer_poly_raw = extractRawValue(json, "outer_polygon");
    if (!outer_poly_raw.empty()) {
        out_config.outer_polygon = parseVerticesArray(outer_poly_raw);
    }

    // Parse cutouts array
    std::string cutouts_raw = extractRawValue(json, "cutouts");
    for (const auto& item_json : splitJSONObjectArray(cutouts_raw)) {
        GeometryCutout c;
        c.id = extractString(item_json, "id", "cutout");
        c.enabled = extractBool(item_json, "enabled", true);
        std::string type_str = extractString(item_json, "type", "circle");
        if (type_str == "ellipse" || type_str == "Ellipse") c.type = CutoutShapeType::Ellipse;
        else if (type_str == "rectangle" || type_str == "slot" || type_str == "Rectangle") c.type = CutoutShapeType::Rectangle;
        else if (type_str == "edge_notch" || type_str == "edgeNotch" || type_str == "notch") c.type = CutoutShapeType::EdgeNotch;
        else if (type_str == "pre_crack" || type_str == "preCrack" || type_str == "crack") c.type = CutoutShapeType::PreCrack;
        else if (type_str == "polygon" || type_str == "Polygon") c.type = CutoutShapeType::Polygon;
        else c.type = CutoutShapeType::Circle;

        c.cx = extractDouble(item_json, "cx", 0.5);
        c.cy = extractDouble(item_json, "cy", 0.5);
        c.rx = extractDouble(item_json, "rx", 0.15);
        c.ry = extractDouble(item_json, "ry", c.rx);
        c.rotation_deg = extractDouble(item_json, "rotation_deg", 0.0);
        c.notch_edge = extractString(item_json, "notch_edge", "left");
        c.notch_profile = extractString(item_json, "notch_profile", "v_notch");
        c.x1 = extractDouble(item_json, "x1", 0.0);
        c.y1 = extractDouble(item_json, "y1", 0.5);
        c.x2 = extractDouble(item_json, "x2", 0.35);
        c.y2 = extractDouble(item_json, "y2", 0.5);
        c.thickness = extractDouble(item_json, "thickness", 0.015);
        std::string verts_raw = extractRawValue(item_json, "vertices");
        if (!verts_raw.empty()) {
            c.vertices = parseVerticesArray(verts_raw);
        }
        out_config.cutouts.push_back(c);
    }

    auto parseRulesList = [](const std::string& raw_arr) -> std::vector<BoundaryZoneRule> {
        std::vector<BoundaryZoneRule> parsed;
        for (const auto& item_json : splitJSONObjectArray(raw_arr)) {
            BoundaryZoneRule r;
            r.id = extractString(item_json, "id", "bc");
            r.enabled = extractBool(item_json, "enabled", true);
            std::string reg_str = extractString(item_json, "region", "top");
            if (reg_str == "bottom" || reg_str == "bottomEdge" || reg_str == "bottom_edge") r.region = BoundaryRegionType::BottomEdge;
            else if (reg_str == "left" || reg_str == "leftEdge" || reg_str == "left_edge") r.region = BoundaryRegionType::LeftEdge;
            else if (reg_str == "right" || reg_str == "rightEdge" || reg_str == "right_edge") r.region = BoundaryRegionType::RightEdge;
            else if (reg_str == "outer" || reg_str == "outer_perimeter" || reg_str == "outerPerimeter") r.region = BoundaryRegionType::OuterPerimeter;
            else if (reg_str == "hole" || reg_str == "hole_surfaces" || reg_str == "holeSurfaces") r.region = BoundaryRegionType::HoleSurfaces;
            else if (reg_str == "custom_box" || reg_str == "customBox" || reg_str == "box") r.region = BoundaryRegionType::CustomBox;
            else r.region = BoundaryRegionType::TopEdge;

            std::string kind_str = extractString(item_json, "kind", "free");
            if (kind_str == "fixed" || kind_str == "fixedClamped" || kind_str == "fixed_clamped") r.kind = BoundaryConditionKind::FixedClamped;
            else if (kind_str == "prescribed" || kind_str == "prescribedDisplacement" || kind_str == "prescribed_displacement" || kind_str == "driven") r.kind = BoundaryConditionKind::PrescribedDisplacement;
            else if (kind_str == "affine" || kind_str == "affineDeformation" || kind_str == "affine_deformation" || kind_str == "affine_detachment") r.kind = BoundaryConditionKind::AffineDeformation;
            else if (kind_str == "roller_x" || kind_str == "rollerX") r.kind = BoundaryConditionKind::RollerX;
            else if (kind_str == "roller_y" || kind_str == "rollerY") r.kind = BoundaryConditionKind::RollerY;
            else if (kind_str == "traction" || kind_str == "prescribedTraction" || kind_str == "prescribed_traction") r.kind = BoundaryConditionKind::PrescribedTraction;
            else if (kind_str == "force_grip" || kind_str == "forceGrip" || kind_str == "rigid_force_grip" || kind_str == "rigidForceGrip") r.kind = BoundaryConditionKind::RigidForceGrip;
            else r.kind = BoundaryConditionKind::FreeSurface;

            r.thickness_a0 = extractDouble(item_json, "thickness_a0", 2.0);
            r.box_x_min = extractDouble(item_json, "box_x_min", 0.0);
            r.box_y_min = extractDouble(item_json, "box_y_min", 0.0);
            r.box_x_max = extractDouble(item_json, "box_x_max", 1.0);
            r.box_y_max = extractDouble(item_json, "box_y_max", 0.1);
            r.ux = extractDouble(item_json, "ux", 0.0);
            r.uy = extractDouble(item_json, "uy", 0.0);
            r.lock_x = extractBool(item_json, "lock_x", true);
            r.lock_y = extractBool(item_json, "lock_y", true);
            if (r.kind == BoundaryConditionKind::RollerX) {
                r.lock_x = false;
                r.lock_y = true;
            } else if (r.kind == BoundaryConditionKind::RollerY) {
                r.lock_x = true;
                r.lock_y = false;
            }
            r.affine_mode = extractString(item_json, "affine_mode", "simple_shear_x");
            r.normal_ratio = extractDouble(item_json, "normal_ratio", 0.0);
            r.traction_mode = extractString(item_json, "traction_mode", "cartesian");
            r.tx = extractDouble(item_json, "tx", 0.0);
            r.ty = extractDouble(item_json, "ty", 0.0);
            parsed.push_back(r);
        }
        return parsed;
    };

    // Parse boundary_rules (Stage 2) and stage1_boundary_rules (Stage 1) arrays
    out_config.boundary_rules = parseRulesList(extractRawValue(json, "boundary_rules"));
    out_config.stage1_boundary_rules = parseRulesList(extractRawValue(json, "stage1_boundary_rules"));

    // Parse indenter object if present
    std::string indenter_raw = extractRawValue(json, "indenter");
    if (!indenter_raw.empty()) {
        out_config.indenter.enabled = extractBool(indenter_raw, "enabled", false);
        std::string shape_str = extractString(indenter_raw, "shape", "cylinder");
        if (shape_str == "flat_punch" || shape_str == "flatPunch") {
            out_config.indenter.shape = IndenterShapeType::FlatPunch;
        } else if (shape_str == "wedge" || shape_str == "Wedge") {
            out_config.indenter.shape = IndenterShapeType::Wedge;
        } else {
            out_config.indenter.shape = IndenterShapeType::Cylinder;
        }

        std::string mode_str = extractString(indenter_raw, "contact_mode", "kinematic");
        if (mode_str == "penalty" || mode_str == "repulsive_penalty" || mode_str == "RepulsivePenalty") {
            out_config.indenter.contact_mode = IndenterContactMode::RepulsivePenalty;
        } else {
            out_config.indenter.contact_mode = IndenterContactMode::KinematicProjection;
        }

        out_config.indenter.cx = extractDouble(indenter_raw, "cx", 0.50);
        out_config.indenter.radius_a0 = extractDouble(indenter_raw, "radius_a0", 25.0);
        out_config.indenter.max_depth_a0 = extractDouble(indenter_raw, "max_depth_a0", 5.0);
        out_config.indenter.cushion_subsurface = extractBool(indenter_raw, "cushion_subsurface", true);
        out_config.indenter.cushion_offset_a0 = extractDouble(indenter_raw, "cushion_offset_a0", 0.20);
        out_config.indenter.penalty_stiffness = extractDouble(indenter_raw, "penalty_stiffness", 100.0);
        out_config.indenter.wedge_half_angle_deg = extractDouble(indenter_raw, "wedge_half_angle_deg", 70.3);
        out_config.indenter.use_depth_ramp = extractBool(indenter_raw, "use_depth_ramp", false);
        out_config.indenter.start_depth_a0 = extractDouble(indenter_raw, "start_depth_a0", 0.0);
        out_config.indenter.lateral_stroke_a0 = extractDouble(indenter_raw, "lateral_stroke_a0", 0.0);
    }

    // Parse microstructure object if present
    std::string micro_raw = extractRawValue(json, "microstructure");
    if (!micro_raw.empty()) {
        std::string mode_str = extractString(micro_raw, "mode", "single_crystal");
        if (mode_str == "bicrystal" || mode_str == "Bicrystal") {
            out_config.microstructure.mode = MicrostructureMode::Bicrystal;
        } else if (mode_str == "voronoi" || mode_str == "voronoi_polycrystal" || mode_str == "VoronoiPolycrystal") {
            out_config.microstructure.mode = MicrostructureMode::VoronoiPolycrystal;
        } else if (mode_str == "periodic_dislocations" || mode_str == "PeriodicDislocations" || mode_str == "dislocations") {
            out_config.microstructure.mode = MicrostructureMode::PeriodicDislocations;
        } else if (mode_str == "subgrain_network" || mode_str == "SubgrainNetwork" || mode_str == "subgrain") {
            out_config.microstructure.mode = MicrostructureMode::SubgrainNetwork;
        } else {
            out_config.microstructure.mode = MicrostructureMode::SingleCrystal;
        }

        std::string seam_str = extractString(micro_raw, "seam_resolution", "merge_midpoint");
        if (seam_str == "delete_second" || seam_str == "deleteSecond") {
            out_config.microstructure.seam_resolution = SeamOverlapResolution::DeleteSecond;
        } else {
            out_config.microstructure.seam_resolution = SeamOverlapResolution::MergeMidpoint;
        }

        out_config.microstructure.min_seam_distance_a0 = extractDouble(micro_raw, "min_seam_distance_a0", 0.55);
        out_config.microstructure.max_gb_edge_a0 = std::clamp(extractDouble(micro_raw, "max_gb_edge_a0", 2.60), 1.40, 5.00);
        out_config.microstructure.pre_relax_gb = extractBool(micro_raw, "pre_relax_gb", true);
        out_config.microstructure.relax_only = extractBool(micro_raw, "relax_only", false);
        out_config.microstructure.reanchor_ref_after_relax = extractBool(micro_raw, "reanchor_ref_after_relax", true);
        out_config.microstructure.max_relax_remesh_passes = std::clamp(static_cast<int>(extractDouble(micro_raw, "max_relax_remesh_passes", 5.0)), 1, 25);
        out_config.microstructure.loading_bc_preset = extractString(micro_raw, "loading_bc_preset", "keep_studio");
        out_config.microstructure.stage2_load_type = extractString(micro_raw, "stage2_load_type", "shear_parallel_gb");
        out_config.microstructure.gb_cx = extractDouble(micro_raw, "gb_cx", 0.50);
        out_config.microstructure.gb_cy = extractDouble(micro_raw, "gb_cy", 0.50);
        out_config.microstructure.gb_angle_deg = extractDouble(micro_raw, "gb_angle_deg", 0.0);
        out_config.microstructure.theta1_deg = extractDouble(micro_raw, "theta1_deg", -15.0);
        out_config.microstructure.theta2_deg = extractDouble(micro_raw, "theta2_deg", +15.0);
        out_config.microstructure.gb_normal_gap_a0 = std::clamp(extractDouble(micro_raw, "gb_normal_gap_a0", 0.0), -0.50, 1.50);
        out_config.microstructure.gb_tangential_shift_a0 = std::clamp(extractDouble(micro_raw, "gb_tangential_shift_a0", 0.0), -5.00, 5.00);
        out_config.microstructure.auto_scan_gb_shift = extractBool(micro_raw, "auto_scan_gb_shift", false);
        out_config.microstructure.gb_shift_scan_steps = std::clamp(static_cast<int>(extractDouble(micro_raw, "gb_shift_scan_steps", 9.0)), 2, 25);

        out_config.microstructure.num_grains = static_cast<int>(extractDouble(micro_raw, "num_grains", 6.0));
        out_config.microstructure.random_seed = static_cast<int>(extractDouble(micro_raw, "random_seed", 42.0));
        out_config.microstructure.theta_min_deg = extractDouble(micro_raw, "theta_min_deg", -30.0);
        out_config.microstructure.theta_max_deg = extractDouble(micro_raw, "theta_max_deg", +30.0);
        out_config.microstructure.min_misorientation_deg = std::clamp(extractDouble(micro_raw, "min_misorientation_deg", 0.0), 0.0, 45.0);
        out_config.microstructure.voronoi_periodic = extractBool(micro_raw, "voronoi_periodic", false);

        // Multi-Plane Single-Dislocation Periodic Setup parameters
        out_config.microstructure.dislocation_pair_count = std::clamp(static_cast<int>(extractDouble(micro_raw, "dislocation_pair_count", 2.0)), 1, 16);
        out_config.microstructure.dislocation_layout = extractString(micro_raw, "dislocation_layout", "alternating_random_x");
        out_config.microstructure.min_plane_spacing_rows = std::clamp(static_cast<int>(extractDouble(micro_raw, "min_plane_spacing_rows", 6.0)), 2, 40);
        out_config.microstructure.dislocation_core_radius_a0 = std::clamp(extractDouble(micro_raw, "dislocation_core_radius_a0", 0.80), 0.1, 5.0);
        out_config.microstructure.bound_strip_excess = extractBool(micro_raw, "bound_strip_excess", true);
        out_config.microstructure.enforce_periodic_bc = extractBool(micro_raw, "enforce_periodic_bc", true);

        out_config.microstructure.dislocations.clear();
        std::string dislocs_raw = extractRawValue(micro_raw, "dislocations");
        int disloc_idx = 0;
        for (const auto& d_json : splitJSONObjectArray(dislocs_raw)) {
            SeededDislocation d;
            d.id = static_cast<int>(extractDouble(d_json, "id", disloc_idx));
            d.glide_plane_row = static_cast<int>(extractDouble(d_json, "glide_plane_row", 20.0));
            d.x_frac = std::clamp(extractDouble(d_json, "x_frac", 0.50), 0.01, 0.99);
            d.burgers_sign = (extractDouble(d_json, "burgers_sign", 1.0) < 0) ? -1 : 1;
            d.enabled = extractBool(d_json, "enabled", true);
            out_config.microstructure.dislocations.push_back(d);
            ++disloc_idx;
        }

        out_config.microstructure.seeds.clear();
        std::string seeds_raw = extractRawValue(micro_raw, "seeds");
        int seed_idx = 0;
        for (const auto& s_json : splitJSONObjectArray(seeds_raw)) {
            VoronoiGrainSeed s;
            s.id = static_cast<int>(extractDouble(s_json, "id", seed_idx));
            s.cx = extractDouble(s_json, "cx", 0.5);
            s.cy = extractDouble(s_json, "cy", 0.5);
            s.theta_deg = extractDouble(s_json, "theta_deg", 0.0);
            out_config.microstructure.seeds.push_back(s);
            ++seed_idx;
        }

        // Hallberg et al. (2026) Subgrain Network parameters
        out_config.microstructure.subgrain_with_hagb = extractBool(micro_raw, "subgrain_with_hagb", true);
        out_config.microstructure.subgrain_csl_m = static_cast<int>(extractDouble(micro_raw, "subgrain_csl_m", 0.0));
        out_config.microstructure.subgrain_csl_n = static_cast<int>(extractDouble(micro_raw, "subgrain_csl_n", 0.0));
        out_config.microstructure.subgrain_frame_frac_x = std::clamp(extractDouble(micro_raw, "subgrain_frame_frac_x", 0.14), 0.06, 0.45);
        out_config.microstructure.subgrain_frame_frac_y = std::clamp(extractDouble(micro_raw, "subgrain_frame_frac_y", 0.14), 0.06, 0.45);
        out_config.microstructure.subgrain_hex_nx = std::clamp(static_cast<int>(extractDouble(micro_raw, "subgrain_hex_nx", 3.0)), 1, 12);
        out_config.microstructure.subgrain_hex_ny = std::clamp(static_cast<int>(extractDouble(micro_raw, "subgrain_hex_ny", 3.0)), 1, 12);
        out_config.microstructure.subgrain_misorientation_deg = std::clamp(extractDouble(micro_raw, "subgrain_misorientation_deg", 2.5), 0.0, 15.0);
        out_config.microstructure.subgrain_interior_patches = std::clamp(static_cast<int>(extractDouble(micro_raw, "subgrain_interior_patches", 6.0)), 0, 40);
        out_config.microstructure.subgrain_patch_radius_a0 = std::clamp(extractDouble(micro_raw, "subgrain_patch_radius_a0", 3.0), 0.5, 15.0);
        out_config.microstructure.subgrain_patch_angle_deg = std::clamp(extractDouble(micro_raw, "subgrain_patch_angle_deg", 2.5), 0.0, 15.0);
    }

    std::string micro_label = "SINGLE";
    if (out_config.microstructure.mode == MicrostructureMode::Bicrystal) micro_label = "BICRYSTAL";
    else if (out_config.microstructure.mode == MicrostructureMode::VoronoiPolycrystal)
        micro_label = out_config.microstructure.voronoi_periodic ? "VORONOI_PERIODIC" : "VORONOI";
    else if (out_config.microstructure.mode == MicrostructureMode::PeriodicDislocations) micro_label = "PERIODIC_DISLOCATIONS";
    else if (out_config.microstructure.mode == MicrostructureMode::SubgrainNetwork) micro_label = "SUBGRAIN_NETWORK";

    std::cout << "[MacroscopicGeometry] Loaded '" << out_config.preset_name << "' from " << filepath
              << " (" << out_config.cutouts.size() << " cutouts, "
              << out_config.boundary_rules.size() << " boundary rules, microstructure: " << micro_label
              << ", indenter: "
              << (out_config.indenter.enabled ? (out_config.indenter.contact_mode == IndenterContactMode::RepulsivePenalty ? "PENALTY" : "KINEMATIC") : "OFF")
              << ")\n";
    return true;
}

