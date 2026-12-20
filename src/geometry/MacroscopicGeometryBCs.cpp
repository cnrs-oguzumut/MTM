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

using macro_geom_detail::affineRuleUsesCenterOrigin;
using macro_geom_detail::isPointInPolygon;
using macro_geom_detail::pointToSegmentDistance;
using macro_geom_detail::segmentsIntersect;
using macro_geom_detail::distanceToPolygonEdges;
using macro_geom_detail::segmentIntersectsPolygonEdges;

void MacroscopicGeometryConfig::buildBoundaryDOFs(
    const std::vector<Point2D>& carved_points,
    std::vector<std::pair<int, int>>& interior_mapping,
    std::vector<std::pair<int, int>>& full_mapping,
    std::vector<int>& node_bc_role,
    std::vector<Eigen::Vector2d>& node_bc_velocity) const {

    const size_t n_pts = carved_points.size();
    interior_mapping.clear();
    full_mapping.clear();
    node_bc_role.assign(n_pts, 0);
    node_bc_velocity.assign(n_pts, Eigen::Vector2d::Zero());
    cached_node_rotation_driven.assign(n_pts, 0);
    cached_node_rotation_pivot.assign(n_pts, Eigen::Vector2d::Zero());
    cached_node_bending_finite.assign(n_pts, 0);
    cached_traction_rule_index.clear();
    cached_traction_membership.clear();
    cached_node_ext_force_unit.assign(n_pts, Eigen::Vector2d::Zero());
    cached_node_ext_force_ref.clear();
    has_external_tractions = false;
    traction_anchor_active = false;
    cached_force_grips.clear();
    cached_node_grip.assign(n_pts, -1);
    for (size_t k = 0; k < boundary_rules.size(); ++k) {
        const auto& rk = boundary_rules[k];
        if (rk.enabled && rk.kind == BoundaryConditionKind::RigidForceGrip) {
            ForceGrip g;
            g.rule_index = static_cast<int>(k);
            // A loaded component (t != 0) is always solved for; an unloaded one is held by its lock
            // (no lateral slip) or slides freely at zero force when unlocked
            g.free_x = !rk.lock_x || std::abs(rk.tx) > 0.0;
            g.free_y = !rk.lock_y || std::abs(rk.ty) > 0.0;
            cached_force_grips.push_back(g);
        }
    }
    for (size_t k = 0; k < boundary_rules.size(); ++k) {
        if (boundary_rules[k].enabled && boundary_rules[k].kind == BoundaryConditionKind::PrescribedTraction) {
            cached_traction_rule_index.push_back(static_cast<int>(k));
            cached_traction_membership.emplace_back(n_pts, 0);
        }
    }

    if (n_pts == 0) return;

    // Use carved solid bounds for Top/Bottom/Left/Right edge grips so inset Custom Polygons
    // and Disks properly match their extreme edges
    double eff_x_min = carved_points[0].coord.x();
    double eff_x_max = carved_points[0].coord.x();
    double eff_y_min = carved_points[0].coord.y();
    double eff_y_max = carved_points[0].coord.y();
    for (const auto& pt : carved_points) {
        eff_x_min = std::min(eff_x_min, pt.coord.x());
        eff_x_max = std::max(eff_x_max, pt.coord.x());
        eff_y_min = std::min(eff_y_min, pt.coord.y());
        eff_y_max = std::max(eff_y_max, pt.coord.y());
    }
    const Eigen::Vector2d center(x_min + 0.5 * Lx, y_min + 0.5 * Ly);

    // Evaluate boundary rules for each node, accumulating independent X/Y locks so
    // intersecting roller edges (e.g. RollerY on Left + RollerX on Bottom) compose at corners.
    for (size_t i = 0; i < n_pts; ++i) {
        const double x = carved_points[i].coord.x();
        const double y = carved_points[i].coord.y();
        const double x_hat = (x - x_min) / Lx;
        const double y_hat = (y - y_min) / Ly;

        bool locked_x = false;
        bool locked_y = false;
        bool driven_x = false;
        bool driven_y = false;
        bool rotation_driven = false;
        bool bending_finite = false;
        Eigen::Vector2d rotation_pivot = Eigen::Vector2d::Zero();
        Eigen::Vector2d vel = Eigen::Vector2d::Zero();
        int grip_of_node = -1;

        for (const auto& rule : boundary_rules) {
            if (!rule.enabled) continue;
            const double strip = std::max(0.35, rule.thickness_a0) * a0;
            bool matches = false;

            const double disk_cap_strip = (outer_shape == OuterDomainShapeType::Disk)
                ? std::max(strip, 0.075 * disk_radius * std::min(Lx, Ly))
                : strip;

            switch (rule.region) {
            case BoundaryRegionType::TopEdge:
                // When the Nanoindenter is active, keep the top surface free for contact
                if (isIndenterActive() && rule.kind != BoundaryConditionKind::FreeSurface) {
                    matches = false;
                } else {
                    matches = (y >= eff_y_max - disk_cap_strip);
                }
                break;
            case BoundaryRegionType::BottomEdge:
                matches = (y <= eff_y_min + disk_cap_strip);
                break;
            case BoundaryRegionType::LeftEdge:
                matches = (x <= eff_x_min + disk_cap_strip);
                break;
            case BoundaryRegionType::RightEdge:
                matches = (x >= eff_x_max - disk_cap_strip);
                break;
            case BoundaryRegionType::OuterPerimeter:
                if (outer_shape == OuterDomainShapeType::Disk) {
                    double r_phys = disk_radius * std::min(Lx, Ly);
                    double dist = (carved_points[i].coord - center).norm();
                    matches = (dist >= r_phys - strip);
                } else if (outer_shape == OuterDomainShapeType::Polygon && outer_polygon.size() >= 3) {
                    double dist = distanceToPolygonEdges(x, y, x_min, y_min, Lx, Ly, outer_polygon);
                    matches = (dist <= strip);
                } else if (outer_shape == OuterDomainShapeType::Dogbone) {
                    double half_gauge_w = 0.5 * std::clamp(dogbone_gauge_width, 0.15, 0.98);
                    double half_gauge_l = 0.5 * std::clamp(dogbone_gauge_length, 0.10, 0.90);
                    double r_f = std::max(0.02, dogbone_fillet_radius);
                    double dy = std::abs(y_hat - 0.5);
                    double half_w_allowed = 0.5;
                    if (dy <= half_gauge_l) {
                        half_w_allowed = half_gauge_w;
                    } else if (dy <= half_gauge_l + r_f) {
                        double u = dy - half_gauge_l;
                        double fillet_dx = r_f - std::sqrt(std::max(0.0, r_f * r_f - u * u));
                        half_w_allowed = std::min(0.5, half_gauge_w + fillet_dx * ((0.5 - half_gauge_w) / r_f));
                    }
                    double x_edge_dist = (half_w_allowed - std::abs(x_hat - 0.5)) * Lx;
                    matches = (x_edge_dist <= strip || y <= eff_y_min + strip || y >= eff_y_max - strip);
                } else {
                    matches = (x <= eff_x_min + strip || x >= eff_x_max - strip ||
                               y <= eff_y_min + strip || y >= eff_y_max - strip);
                }
                break;
            case BoundaryRegionType::HoleSurfaces:
                matches = isPointNearCutout(x, y, strip);
                break;
            case BoundaryRegionType::CustomBox:
                matches = (x_hat >= rule.box_x_min && x_hat <= rule.box_x_max &&
                           y_hat >= rule.box_y_min && y_hat <= rule.box_y_max);
                break;
            }

            if (!matches) continue;

            // Any later constraining rule replaces an earlier torsion or finite-bending trajectory on this node.
            // Tractions are loads, not kinematic constraints, so they leave it untouched.
            if (rule.kind != BoundaryConditionKind::FreeSurface &&
                rule.kind != BoundaryConditionKind::PrescribedTraction) {
                rotation_driven = false;
                bending_finite = false;
            }
            // Likewise a later kinematic rule takes the node out of a force grip
            if (rule.kind != BoundaryConditionKind::FreeSurface &&
                rule.kind != BoundaryConditionKind::PrescribedTraction &&
                rule.kind != BoundaryConditionKind::RigidForceGrip) grip_of_node = -1;

            if (rule.kind == BoundaryConditionKind::RigidForceGrip) {
                // Rigid grip: both DOFs follow the shared grip displacement U (not solver DOFs)
                const int rule_k = static_cast<int>(&rule - boundary_rules.data());
                for (size_t g = 0; g < cached_force_grips.size(); ++g) {
                    if (cached_force_grips[g].rule_index == rule_k) grip_of_node = static_cast<int>(g);
                }
                locked_x = true; locked_y = true;
                driven_x = true; driven_y = true;
                vel = Eigen::Vector2d::Zero();
            } else if (rule.kind == BoundaryConditionKind::PrescribedTraction) {
                // Dead load: the node stays a free DOF; finalizeBoundaryTractions assigns its force
                const int rule_k = static_cast<int>(&rule - boundary_rules.data());
                for (size_t m = 0; m < cached_traction_rule_index.size(); ++m) {
                    if (cached_traction_rule_index[m] == rule_k) cached_traction_membership[m][i] = 1;
                }
            } else if (rule.kind == BoundaryConditionKind::FreeSurface) {
                // FreeSurface (Neumann natural BC) marks a traction-free boundary.
                // It MUST NEVER overwrite an already-constrained Dirichlet condition!
            } else if (rule.kind == BoundaryConditionKind::RollerX) {
                // Roller X: Free ux, Fix uy = 0
                locked_y = true;
                driven_y = false;
                vel.y() = 0.0;
            } else if (rule.kind == BoundaryConditionKind::RollerY) {
                // Roller Y: Fix ux = 0, Free uy
                locked_x = true;
                driven_x = false;
                vel.x() = 0.0;
            } else if (rule.kind == BoundaryConditionKind::FixedClamped) {
                if (rule.lock_x) {
                    locked_x = true;
                    driven_x = false;
                    vel.x() = 0.0;
                }
                if (rule.lock_y) {
                    locked_y = true;
                    driven_y = false;
                    vel.y() = 0.0;
                }
            } else if (rule.kind == BoundaryConditionKind::PrescribedDisplacement) {
                // ux, uy are normalized by Ly so alpha = 0.01 means 1% engineering strain
                if (rule.lock_x) {
                    locked_x = true;
                    driven_x = true;
                    vel.x() = rule.ux * Ly;
                }
                if (rule.lock_y) {
                    locked_y = true;
                    driven_y = true;
                    vel.y() = rule.uy * Ly;
                }
            } else if (rule.kind == BoundaryConditionKind::AffineDeformation) {
                locked_x = true;
                locked_y = true;
                driven_x = true;
                driven_y = true;
                Eigen::Vector2d rel_corner(x - x_min, y - y_min);
                // Symmetric modes are centred only on closed contours around the specimen
                // (outer rim, hole rims); edge / custom-box rules keep the bottom-left corner origin.
                // Hole rims pivot about their own hole's centre; the outer rim about the specimen centre.
                Eigen::Vector2d pivot(x_min, y_min);
                if (affineRuleUsesCenterOrigin(rule)) {
                    pivot = (rule.region == BoundaryRegionType::HoleSurfaces)
                        ? cutoutPivot(findCutoutNear(x, y, strip))
                        : center;
                }
                Eigen::Vector2d rel_pivot(x - pivot.x(), y - pivot.y());
                if (rule.affine_mode == "simple_shear_y") {
                    vel = Eigen::Vector2d(0.0, rel_corner.x());
                } else if (rule.affine_mode == "uniaxial_y") {
                    vel = Eigen::Vector2d(0.0, rel_corner.y());
                } else if (rule.affine_mode == "uniaxial_x") {
                    vel = Eigen::Vector2d(rel_corner.x(), 0.0);
                } else if (rule.affine_mode == "pure_shear") {
                    vel = Eigen::Vector2d(rel_pivot.x(), -rel_pivot.y());
                } else if (rule.affine_mode == "biaxial" || rule.affine_mode == "radial_outward") {
                    vel = Eigen::Vector2d(rel_pivot.x(), rel_pivot.y());
                } else if (rule.affine_mode == "radial_inward" || rule.affine_mode == "biaxial_compression") {
                    vel = Eigen::Vector2d(-rel_pivot.x(), -rel_pivot.y());
                } else if (rule.affine_mode == "circumferential_shear" || rule.affine_mode == "torsion") {
                    vel = Eigen::Vector2d(-rel_pivot.y(), rel_pivot.x());
                    rotation_driven = true;
                    rotation_pivot = pivot;
                } else if (rule.affine_mode == "bending") {
                    // Pure bending curvature field centered at specimen center:
                    // u_x = -alpha * kappa_1 * (x - xc)*(y - yc)
                    // u_y =  alpha * 0.5 * kappa_1 * ((x - xc)^2 + nu*(y - yc)^2)
                    const double kappa_1 = 2.0 / std::max(Ly, 1.0);
                    const double nu_eff = (std::abs(rule.normal_ratio) > 1e-12) ? rule.normal_ratio : 0.30;
                    const double rx = x - center.x();
                    const double ry = y - center.y();
                    vel = Eigen::Vector2d(-kappa_1 * rx * ry,
                                          0.5 * kappa_1 * (rx * rx + nu_eff * ry * ry));
                } else if (rule.affine_mode == "bending_finite") {
                    const double kappa_1 = 2.0 / std::max(Ly, 1.0);
                    const double rx = x - center.x();
                    const double ry = y - center.y();
                    vel = Eigen::Vector2d(-kappa_1 * rx * ry, 0.5 * kappa_1 * rx * rx);
                    bending_finite = true;
                } else if (rule.affine_mode == "k_field_mode1" || rule.affine_mode == "k_field_mode2") {
                    // Asymptotic 2D Williams K-field centered at first active PreCrack or EdgeNotch tip
                    Eigen::Vector2d tip = center;
                    for (const auto& c : cutouts) {
                        if (!c.enabled) continue;
                        if (c.type == CutoutShapeType::PreCrack) {
                            tip = Eigen::Vector2d(x_min + c.x2 * Lx, y_min + c.y2 * Ly);
                            break;
                        } else if (c.type == CutoutShapeType::EdgeNotch) {
                            if (c.notch_edge == "right") {
                                tip = Eigen::Vector2d(x_min + (1.0 - c.rx) * Lx, y_min + c.cy * Ly);
                            } else if (c.notch_edge == "top") {
                                tip = Eigen::Vector2d(x_min + c.cx * Lx, y_min + (1.0 - c.rx) * Ly);
                            } else if (c.notch_edge == "bottom") {
                                tip = Eigen::Vector2d(x_min + c.cx * Lx, y_min + c.rx * Ly);
                            } else {
                                tip = Eigen::Vector2d(x_min + c.rx * Lx, y_min + c.cy * Ly);
                            }
                            break;
                        }
                    }
                    const double rx = x - tip.x();
                    const double ry = y - tip.y();
                    const double r = std::hypot(rx, ry);
                    const double th = std::atan2(ry, rx);
                    const double nu_eff = (std::abs(rule.normal_ratio) > 1e-12) ? rule.normal_ratio : 0.30;
                    const double kappa_k = 3.0 - 4.0 * nu_eff;
                    const double scale_k = std::sqrt(std::max(1.0, std::max(Lx, Ly))) * std::sqrt(std::max(r, 1e-6 * a0));
                    const double half = 0.5 * th;
                    const double c_h = std::cos(half), s_h = std::sin(half);
                    if (rule.affine_mode == "k_field_mode1") {
                        const double f = kappa_k - std::cos(th);
                        vel = Eigen::Vector2d(scale_k * c_h * f / std::max(1.0, kappa_k),
                                              scale_k * s_h * f / std::max(1.0, kappa_k));
                    } else {
                        vel = Eigen::Vector2d(scale_k * s_h * (kappa_k + 2.0 + std::cos(th)) / std::max(1.0, kappa_k),
                                              -scale_k * c_h * (kappa_k - 2.0 + std::cos(th)) / std::max(1.0, kappa_k));
                    }
                } else if (rule.affine_mode == "combined_shear_normal") {
                    vel = Eigen::Vector2d(rel_corner.y(), rule.normal_ratio * rel_corner.y());
                } else {
                    // default: simple_shear_x -> u_x = alpha * (y - y_min)
                    vel = Eigen::Vector2d(rel_corner.y(), 0.0);
                }
            }
        }

        node_bc_velocity[i] = vel;
        if (grip_of_node >= 0) {
            cached_node_grip[i] = grip_of_node;
            cached_force_grips[grip_of_node].nodes.push_back(static_cast<int>(i));
        }
        if (rotation_driven) {
            cached_node_rotation_driven[i] = 1;
            cached_node_rotation_pivot[i] = rotation_pivot;
        }
        if (bending_finite) {
            cached_node_bending_finite[i] = 1;
        }
        if (locked_x && locked_y) {
            node_bc_role[i] = (driven_x || driven_y) ? 2 : 1;
        } else if (locked_x && !locked_y) {
            node_bc_role[i] = 3; // X-Constrained, Y-Free (Roller Y or partial X lock)
        } else if (!locked_x && locked_y) {
            node_bc_role[i] = 4; // Y-Constrained, X-Free (Roller X or partial Y lock)
        } else {
            node_bc_role[i] = 0; // Free in both X and Y
        }
    }

    // Dead loads with no kinematic constraint at all: pin a minimal isostatic anchor (3 DOFs) so the
    // rigid-body modes are removed. Decided here, before the mesh exists, so the DOF mappings are final.
    if (!cached_traction_rule_index.empty() && cached_force_grips.empty() &&
        std::all_of(node_bc_role.begin(), node_bc_role.end(), [](int r) { return r == 0; })) {
        Eigen::Vector2d centroid = Eigen::Vector2d::Zero();
        for (const auto& pt : carved_points) centroid += pt.coord;
        centroid /= static_cast<double>(n_pts);
        size_t anchor_a = 0;
        double best = std::numeric_limits<double>::max();
        for (size_t i = 0; i < n_pts; ++i) {
            const double d = (carved_points[i].coord - centroid).squaredNorm();
            if (d < best) { best = d; anchor_a = i; }
        }
        // Second atom on the same row, as far as possible horizontally: locking its u_y removes rotation
        size_t anchor_b = anchor_a;
        double best_dx = 0.0;
        const Eigen::Vector2d pa = carved_points[anchor_a].coord;
        for (size_t i = 0; i < n_pts; ++i) {
            const Eigen::Vector2d d = carved_points[i].coord - pa;
            if (std::abs(d.y()) < 0.5 * a0 && std::abs(d.x()) > best_dx) { best_dx = std::abs(d.x()); anchor_b = i; }
        }
        node_bc_role[anchor_a] = 1;
        if (anchor_b != anchor_a) node_bc_role[anchor_b] = 4;
        traction_anchor_active = true;
        std::cout << "[MacroscopicGeometry] Traction-only loading: isostatic anchor at node " << anchor_a
                  << " (ux = uy = 0) and node " << anchor_b << " (uy = 0, dx = " << best_dx << ")\n";
    }

    // Build interior_mapping and full_mapping (nodes with at least 1 free DOF are included)
    cached_node_bc_role = node_bc_role;
    has_partial_dof_constraints = false;
    interior_mapping.reserve(n_pts);
    full_mapping.reserve(n_pts);
    int solver_idx = 0;
    int count_free = 0, count_fixed = 0, count_driven = 0, count_roller_x = 0, count_roller_y = 0;

    for (size_t i = 0; i < n_pts; ++i) {
        int role = node_bc_role[i];
        if (role == 0 || role == 3 || role == 4) {
            interior_mapping.emplace_back(static_cast<int>(i), solver_idx);
            full_mapping.emplace_back(static_cast<int>(i), solver_idx);
            ++solver_idx;
            if (role == 0) {
                ++count_free;
            } else if (role == 3) {
                ++count_roller_y;
                has_partial_dof_constraints = true;
            } else if (role == 4) {
                ++count_roller_x;
                has_partial_dof_constraints = true;
            }
        } else {
            full_mapping.emplace_back(static_cast<int>(i), -1);
            if (role == 1) ++count_fixed;
            else ++count_driven;
        }
    }

    std::cout << "[MacroscopicGeometry] Boundary DOFs classified: "
              << count_free << " Free, "
              << count_fixed << " Fixed (ux=0, uy=0), "
              << count_driven << " Driven (ux, uy), "
              << count_roller_x << " Roller-X (Free ux, Constrained uy), "
              << count_roller_y << " Roller-Y (Constrained ux, Free uy)\n";

    if (hasTorsionDrivenNodes() && count_fixed + count_roller_x + count_roller_y == 0) {
        std::cerr << "[MacroscopicGeometry] WARNING: torsion (circumferential_shear) is active but no node is "
                     "Fixed or on a Roller. A free specimen only rotates rigidly, so the torque stays ~0. "
                     "Clamp an inner boundary (e.g. hole_surfaces fixed).\n";
    }
}

bool MacroscopicGeometryConfig::hasTractionRules() const {
    if (!enabled) return false;
    for (const auto& rule : boundary_rules) {
        if (rule.enabled && rule.kind == BoundaryConditionKind::PrescribedTraction) return true;
    }
    return false;
}

bool MacroscopicGeometryConfig::finalizeBoundaryTractions(
    const std::vector<Point2D>& reference_points,
    const std::vector<ElementTriangle2D>& elements) const {
    has_external_tractions = false;
    const size_t n_pts = reference_points.size();
    cached_node_ext_force_unit.assign(n_pts, Eigen::Vector2d::Zero());
    cached_node_ext_force_ref.resize(n_pts);
    for (size_t i = 0; i < n_pts; ++i) cached_node_ext_force_ref[i] = reference_points[i].coord;
    if (!enabled || (cached_traction_rule_index.empty() && cached_force_grips.empty())) return true;
    for (const auto& mem : cached_traction_membership) {
        if (mem.size() != n_pts) {
            std::cerr << "[Traction] ERROR: boundary DOFs were built for a different point set\n";
            return false;
        }
    }

    // Boundary edges of the reference mesh: edges used by exactly one triangle (keep the third vertex
    // to orient the outward normal). The solid area normalizes the conjugate strain.
    struct EdgeInfo { int count = 0; int a = -1; int b = -1; int third = -1; };
    std::unordered_map<uint64_t, EdgeInfo> edges;
    edges.reserve(elements.size() * 2);
    double solid_area = 0.0;
    for (const auto& el : elements) {
        int nn[3] = {el.getNodeIndex(0), el.getNodeIndex(1), el.getNodeIndex(2)};
        bool valid = true;
        for (int k = 0; k < 3; ++k) valid = valid && nn[k] >= 0 && static_cast<size_t>(nn[k]) < n_pts;
        if (!valid) continue;
        const Eigen::Vector2d e1 = reference_points[nn[1]].coord - reference_points[nn[0]].coord;
        const Eigen::Vector2d e2 = reference_points[nn[2]].coord - reference_points[nn[0]].coord;
        solid_area += 0.5 * std::abs(e1.x() * e2.y() - e1.y() * e2.x());
        for (int k = 0; k < 3; ++k) {
            const int a = nn[k], b = nn[(k + 1) % 3], c = nn[(k + 2) % 3];
            const uint64_t key = static_cast<uint64_t>(std::min(a, b)) * static_cast<uint64_t>(n_pts) +
                                 static_cast<uint64_t>(std::max(a, b));
            EdgeInfo& info = edges[key];
            info.count++;
            info.a = a; info.b = b; info.third = c;
        }
    }
    cached_reference_solid_area = solid_area;

    const Eigen::Vector2d center(x_min + 0.5 * Lx, y_min + 0.5 * Ly);
    const size_t n_trac = cached_traction_rule_index.size();
    std::vector<double> bm_y_mean(n_trac, center.y());
    std::vector<double> bm_tx_bias(n_trac, 0.0);
    auto edgeFaceDir = [](BoundaryRegionType region) -> Eigen::Vector2d {
        switch (region) {
        case BoundaryRegionType::TopEdge: return Eigen::Vector2d(0.0, 1.0);
        case BoundaryRegionType::BottomEdge: return Eigen::Vector2d(0.0, -1.0);
        case BoundaryRegionType::LeftEdge: return Eigen::Vector2d(-1.0, 0.0);
        case BoundaryRegionType::RightEdge: return Eigen::Vector2d(1.0, 0.0);
        default: return Eigen::Vector2d::Zero();
        }
    };
    bool any_bending_moment = false;
    for (size_t m = 0; m < n_trac; ++m) {
        if (boundary_rules[cached_traction_rule_index[m]].traction_mode == "bending_moment") {
            any_bending_moment = true;
            break;
        }
    }
    if (any_bending_moment) {
        const double half_h = std::max(0.5 * Ly, 1e-12);
        std::vector<double> sum_len(n_trac, 0.0);
        std::vector<double> sum_y_len(n_trac, 0.0);
        for (const auto& [key, info] : edges) {
            if (info.count != 1) continue;
            const Eigen::Vector2d pa = reference_points[info.a].coord;
            const Eigen::Vector2d pb = reference_points[info.b].coord;
            const Eigen::Vector2d mid = 0.5 * (pa + pb);
            const double len = (pb - pa).norm();
            if (len < 1e-12) continue;
            Eigen::Vector2d n_hat((pb - pa).y() / len, -(pb - pa).x() / len);
            if (n_hat.dot(reference_points[info.third].coord - mid) > 0.0) n_hat = -n_hat;
            for (size_t m = 0; m < n_trac; ++m) {
                const BoundaryZoneRule& rule = boundary_rules[cached_traction_rule_index[m]];
                if (rule.traction_mode != "bending_moment") continue;
                const auto& mem = cached_traction_membership[m];
                if (!mem[info.a] || !mem[info.b]) continue;
                const Eigen::Vector2d face_dir = edgeFaceDir(rule.region);
                if (face_dir.squaredNorm() > 0.0 && n_hat.dot(face_dir) < 0.5) continue;
                sum_len[m] += len;
                sum_y_len[m] += len * mid.y();
            }
        }
        for (size_t m = 0; m < n_trac; ++m) {
            if (sum_len[m] > 1e-12) bm_y_mean[m] = sum_y_len[m] / sum_len[m];
        }
        std::vector<double> sum_raw_x_len(n_trac, 0.0);
        for (const auto& [key, info] : edges) {
            if (info.count != 1) continue;
            const Eigen::Vector2d pa = reference_points[info.a].coord;
            const Eigen::Vector2d pb = reference_points[info.b].coord;
            const Eigen::Vector2d mid = 0.5 * (pa + pb);
            const double len = (pb - pa).norm();
            if (len < 1e-12) continue;
            Eigen::Vector2d n_hat((pb - pa).y() / len, -(pb - pa).x() / len);
            if (n_hat.dot(reference_points[info.third].coord - mid) > 0.0) n_hat = -n_hat;
            for (size_t m = 0; m < n_trac; ++m) {
                const BoundaryZoneRule& rule = boundary_rules[cached_traction_rule_index[m]];
                if (rule.traction_mode != "bending_moment") continue;
                const auto& mem = cached_traction_membership[m];
                if (!mem[info.a] || !mem[info.b]) continue;
                const Eigen::Vector2d face_dir = edgeFaceDir(rule.region);
                if (face_dir.squaredNorm() > 0.0 && n_hat.dot(face_dir) < 0.5) continue;
                const double tx_raw = -((mid.y() - bm_y_mean[m]) / half_h) * n_hat.x();
                sum_raw_x_len[m] += len * tx_raw;
            }
        }
        for (size_t m = 0; m < n_trac; ++m) {
            if (sum_len[m] > 1e-12) bm_tx_bias[m] = sum_raw_x_len[m] / sum_len[m];
        }
    }

    int loaded_edges = 0;
    for (const auto& [key, info] : edges) {
        if (info.count != 1) continue;
        const Eigen::Vector2d pa = reference_points[info.a].coord;
        const Eigen::Vector2d pb = reference_points[info.b].coord;
        const Eigen::Vector2d mid = 0.5 * (pa + pb);
        const double len = (pb - pa).norm();
        if (len < 1e-12) continue;
        Eigen::Vector2d n_hat((pb - pa).y() / len, -(pb - pa).x() / len);
        if (n_hat.dot(reference_points[info.third].coord - mid) > 0.0) n_hat = -n_hat; // outward of the solid

        for (size_t m = 0; m < n_trac; ++m) {
            const auto& mem = cached_traction_membership[m];
            if (!mem[info.a] || !mem[info.b]) continue;
            const BoundaryZoneRule& rule = boundary_rules[cached_traction_rule_index[m]];
            // Edge rules load only the faces that look that way: a thick strip also captures the
            // short side edges next to the corners, which must stay traction-free.
            const Eigen::Vector2d face_dir = edgeFaceDir(rule.region);
            if (face_dir.squaredNorm() > 0.0 && n_hat.dot(face_dir) < 0.5) continue;
            const bool on_hole = (rule.region == BoundaryRegionType::HoleSurfaces);
            Eigen::Vector2d t0 = Eigen::Vector2d::Zero();
            if (rule.traction_mode == "radial_outward" || rule.traction_mode == "radial_inward") {
                // Radially away from the contour's pivot: +n on outer contours, -n on hole faces
                const double s = on_hole ? -1.0 : 1.0;
                t0 = (rule.traction_mode == "radial_outward" ? s : -s) * n_hat;
            } else if (rule.traction_mode == "circumferential_shear" || rule.traction_mode == "torsion") {
                const double strip = std::max(0.35, rule.thickness_a0) * a0;
                const Eigen::Vector2d pivot = on_hole ? cutoutPivot(findCutoutNear(mid.x(), mid.y(), strip)) : center;
                const Eigen::Vector2d r = mid - pivot;
                if (r.norm() > 1e-12) t0 = Eigen::Vector2d(-r.y(), r.x()) / r.norm();
            } else if (rule.traction_mode == "bending_moment") {
                const double half_h = std::max(0.5 * Ly, 1e-12);
                const double tx_raw = -((mid.y() - bm_y_mean[m]) / half_h) * n_hat.x();
                t0 = Eigen::Vector2d(tx_raw - bm_tx_bias[m], 0.0);
            } else {
                t0 = Eigen::Vector2d(rule.tx, rule.ty);
            }
            const Eigen::Vector2d share = 0.5 * len * t0;
            cached_node_ext_force_unit[info.a] += share;
            cached_node_ext_force_unit[info.b] += share;
            ++loaded_edges;
        }
    }

    // Rigid force grips: F0 = (tx, ty) * L_face, with L_face the reference length of the grip's
    // boundary edges that face the region's direction (all boundary edges for non-edge regions)
    for (auto& grip : cached_force_grips) {
        const BoundaryZoneRule& rule = boundary_rules[grip.rule_index];
        Eigen::Vector2d face_dir = Eigen::Vector2d::Zero();
        switch (rule.region) {
        case BoundaryRegionType::TopEdge: face_dir = Eigen::Vector2d(0.0, 1.0); break;
        case BoundaryRegionType::BottomEdge: face_dir = Eigen::Vector2d(0.0, -1.0); break;
        case BoundaryRegionType::LeftEdge: face_dir = Eigen::Vector2d(-1.0, 0.0); break;
        case BoundaryRegionType::RightEdge: face_dir = Eigen::Vector2d(1.0, 0.0); break;
        default: break;
        }
        double face_length = 0.0;
        for (const auto& [key, info] : edges) {
            if (info.count != 1 || !isGripNode(info.a) || !isGripNode(info.b)) continue;
            if (cached_node_grip[info.a] != cached_node_grip[info.b]) continue;
            if (&cached_force_grips[cached_node_grip[info.a]] != &grip) continue;
            const Eigen::Vector2d pa = reference_points[info.a].coord, pb = reference_points[info.b].coord;
            const double len = (pb - pa).norm();
            if (len < 1e-12) continue;
            Eigen::Vector2d n_hat((pb - pa).y() / len, -(pb - pa).x() / len);
            if (n_hat.dot(reference_points[info.third].coord - 0.5 * (pa + pb)) > 0.0) n_hat = -n_hat;
            if (face_dir.squaredNorm() > 0.0 && n_hat.dot(face_dir) < 0.5) continue;
            face_length += len;
        }
        grip.face_length = face_length;
        grip.F0 = face_length * Eigen::Vector2d(rule.tx, rule.ty);
        if (!grip.free_x) grip.F0.x() = 0.0;
        if (!grip.free_y) grip.F0.y() = 0.0;
        std::cout << "[Force Grip] rule '" << rule.id << "': " << grip.nodes.size() << " gripped atoms, face length "
                  << face_length << ", F0 = (" << grip.F0.x() << ", " << grip.F0.y() << ") per unit alpha, U free in "
                  << (grip.free_x ? "x" : "") << (grip.free_y ? "y" : "")
                  << ((grip.free_x || grip.free_y) ? "" : "none") << "\n";
        if (grip.nodes.empty()) {
            std::cerr << "[Force Grip] WARNING: grip rule '" << rule.id << "' matched no atom.\n";
        }
    }
    if (!cached_force_grips.empty()) {
        // A force grip only transmits the load: some other kinematic boundary must hold the specimen
        bool other_support = false;
        for (size_t i = 0; i < n_pts && i < cached_node_bc_role.size(); ++i) {
            if (cached_node_bc_role[i] != 0 && !isGripNode(i)) { other_support = true; break; }
        }
        if (!other_support) {
            std::cerr << "[Force Grip] ERROR: a rigid force grip needs another Fixed, Prescribed, Affine or "
                         "Roller boundary to react the load (e.g. clamp the opposite edge).\n";
            return false;
        }
    }

    double force_scale = 0.0;
    Eigen::Vector2d resultant = Eigen::Vector2d::Zero();
    Eigen::Vector2d centroid = Eigen::Vector2d::Zero();
    for (const auto& pt : reference_points) centroid += pt.coord;
    if (n_pts > 0) centroid /= static_cast<double>(n_pts);
    double moment = 0.0;
    int loaded_nodes = 0;
    for (size_t i = 0; i < n_pts; ++i) {
        const Eigen::Vector2d& f = cached_node_ext_force_unit[i];
        if (f.squaredNorm() == 0.0) continue;
        ++loaded_nodes;
        force_scale += f.norm();
        resultant += f;
        const Eigen::Vector2d r = reference_points[i].coord - centroid;
        moment += r.x() * f.y() - r.y() * f.x();
    }
    has_external_tractions = (force_scale > 0.0);
    if (cached_traction_rule_index.empty()) return true; // grips only

    std::cout << "[Traction] " << cached_traction_rule_index.size() << " traction rule(s): " << loaded_edges
              << " boundary edge share(s) on " << loaded_nodes << " contour atoms | sum|f0| = " << force_scale
              << " | R = (" << resultant.x() << ", " << resultant.y() << "), M = " << moment
              << " (per unit alpha) | A_solid = " << solid_area << "\n";
    if (!has_external_tractions) {
        std::cerr << "[Traction] WARNING: traction rule(s) matched no boundary edge; no load is applied.\n";
        return true;
    }
    if (traction_anchor_active) {
        const double l_char = std::max(Lx, Ly);
        const bool unbalanced = resultant.norm() > 1e-10 * force_scale ||
                                std::abs(moment) > 1e-10 * force_scale * l_char;
        if (unbalanced) {
            std::cerr << "[Traction] ERROR: the dead load is not self-equilibrated (R = (" << resultant.x() << ", "
                      << resultant.y() << "), M = " << moment << " per unit alpha) and no Fixed, Prescribed, "
                      << "Affine or Roller boundary holds the specimen. Add a support or balance the load.\n";
            return false;
        }
    } else if (cached_force_grips.empty()) { // grip loads act through U, not through the nodal forces
        // The supports can leave rigid-body modes free (rollers, a single pinned atom): a translation along x (y) when no
        // node locks u_x (u_y), and a rotation about (x0, y0) when every x-locked node lies on y = y0 and every
        // y-locked node on x = x0. The load must have no component along a free mode.
        const double tol_pos = 1e-3 * a0;
        bool lock_x = false, lock_y = false, rot_free = true, have_y0 = false, have_x0 = false;
        double x0 = centroid.x(), y0 = centroid.y();
        for (size_t i = 0; i < n_pts && i < cached_node_bc_role.size(); ++i) {
            const int role = cached_node_bc_role[i];
            if (role == 0) continue;
            bool hold_x = (role == 1 || role == 2 || role == 3), hold_y = (role == 1 || role == 2 || role == 4);
            const Eigen::Vector2d& p = reference_points[i].coord;
            if (hold_x) { // u_x held
                lock_x = true;
                if (!have_y0) { y0 = p.y(); have_y0 = true; }
                else if (std::abs(p.y() - y0) > tol_pos) rot_free = false;
            }
            if (hold_y) { // u_y held
                lock_y = true;
                if (!have_x0) { x0 = p.x(); have_x0 = true; }
                else if (std::abs(p.x() - x0) > tol_pos) rot_free = false;
            }
        }
        double moment_pivot = 0.0;
        for (size_t i = 0; i < n_pts; ++i) {
            const Eigen::Vector2d& f = cached_node_ext_force_unit[i];
            const Eigen::Vector2d r = reference_points[i].coord - Eigen::Vector2d(x0, y0);
            moment_pivot += r.x() * f.y() - r.y() * f.x();
        }
        const double l_char = std::max(Lx, Ly);
        const bool free_x = !lock_x && std::abs(resultant.x()) > 1e-10 * force_scale;
        const bool free_y = !lock_y && std::abs(resultant.y()) > 1e-10 * force_scale;
        const bool free_rot = rot_free && std::abs(moment_pivot) > 1e-10 * force_scale * l_char;
        if (free_x || free_y || free_rot) {
            std::cerr << "[Traction] ERROR: the supports leave a rigid-body "
                      << (free_rot ? "rotation" : "translation") << " free and the dead load acts along it (R = ("
                      << resultant.x() << ", " << resultant.y() << "), M = " << moment_pivot
                      << " per unit alpha). Add a support that holds it or balance the load.\n";
            return false;
        }
    }
    return true;
}

Eigen::Vector2d MacroscopicGeometryConfig::gripDisplacement(int g, const std::vector<Point2D>& points) const {
    if (g < 0 || g >= static_cast<int>(cached_force_grips.size()) || cached_force_grips[g].nodes.empty()) {
        return Eigen::Vector2d::Zero();
    }
    const size_t n0 = static_cast<size_t>(cached_force_grips[g].nodes.front());
    if (n0 >= points.size() || n0 >= cached_node_ext_force_ref.size()) return Eigen::Vector2d::Zero();
    return points[n0].coord - cached_node_ext_force_ref[n0];
}

void MacroscopicGeometryConfig::setGripPositions(int g, const Eigen::Vector2d& U, std::vector<Point2D>& points) const {
    if (g < 0 || g >= static_cast<int>(cached_force_grips.size())) return;
    for (int n : cached_force_grips[g].nodes) {
        if (n >= 0 && static_cast<size_t>(n) < points.size() && static_cast<size_t>(n) < cached_node_ext_force_ref.size()) {
            points[n].coord = cached_node_ext_force_ref[n] + U;
        }
    }
}

double MacroscopicGeometryConfig::computeExternalForcePotential(
    const std::vector<Point2D>& points, double alpha) const {
    if (!hasForceControl() || alpha == 0.0) return 0.0;
    double energy = 0.0;
    for (int g = 0; g < static_cast<int>(cached_force_grips.size()); ++g) {
        energy -= alpha * cached_force_grips[g].F0.dot(gripDisplacement(g, points));
    }
    if (!hasExternalTractionForces()) return energy;
    const size_t n = std::min({points.size(), cached_node_ext_force_unit.size(),
                               cached_node_ext_force_ref.size(), cached_node_bc_role.size()});
    for (size_t i = 0; i < n; ++i) {
        const int role = cached_node_bc_role[i];
        if (role != 0 && role != 3 && role != 4) continue; // same node set as the optimizer's DOFs
        const Eigen::Vector2d& f0 = cached_node_ext_force_unit[i];
        if (f0.squaredNorm() == 0.0) continue;
        energy -= alpha * f0.dot(points[i].coord - cached_node_ext_force_ref[i]);
    }
    return energy;
}

double MacroscopicGeometryConfig::accumulateExternalForcePotential(
    const alglib::real_1d_array& x,
    const std::vector<std::pair<int, int>>& interior_mapping,
    alglib::real_1d_array& grad,
    double alpha) const {
    if (!hasExternalTractionForces() || alpha == 0.0) return 0.0;
    const int n_vars = static_cast<int>(interior_mapping.size());
    const int n_forces = static_cast<int>(std::min(cached_node_ext_force_unit.size(), cached_node_ext_force_ref.size()));
    double energy = 0.0;
    for (int i = 0; i < n_vars; ++i) {
        const auto& [point_idx, dof_idx] = interior_mapping[i];
        if (point_idx < 0 || point_idx >= n_forces || dof_idx < 0 || dof_idx >= n_vars) continue;
        const Eigen::Vector2d& f0 = cached_node_ext_force_unit[point_idx];
        if (f0.squaredNorm() == 0.0) continue;
        const Eigen::Vector2d f = alpha * f0;
        const Eigen::Vector2d& X = cached_node_ext_force_ref[point_idx];
        energy -= f.x() * (x[dof_idx] - X.x()) + f.y() * (x[n_vars + dof_idx] - X.y());
        grad[dof_idx] -= f.x();
        grad[n_vars + dof_idx] -= f.y();
    }
    return energy;
}

double MacroscopicGeometryConfig::computeTractionConjugateStrain(const std::vector<Point2D>& points) const {
    if (!hasForceControl() || cached_reference_solid_area <= 0.0) return 0.0;
    const size_t n = std::min({points.size(), cached_node_ext_force_unit.size(),
                               cached_node_ext_force_ref.size(), cached_node_bc_role.size()});
    double work = 0.0;
    for (int g = 0; g < static_cast<int>(cached_force_grips.size()); ++g) {
        work += cached_force_grips[g].F0.dot(gripDisplacement(g, points));
    }
    for (size_t i = 0; i < n; ++i) {
        const int role = cached_node_bc_role[i];
        if (role != 0 && role != 3 && role != 4) continue;
        work += cached_node_ext_force_unit[i].dot(points[i].coord - cached_node_ext_force_ref[i]);
    }
    return work / cached_reference_solid_area;
}

void MacroscopicGeometryConfig::setRunawayReference(const std::vector<Point2D>& points, double limit) const {
    runaway_limit = limit;
    runaway_reference_points.clear();
    if (limit <= 0.0) return;
    runaway_reference_points.reserve(points.size());
    for (const auto& pt : points) runaway_reference_points.push_back(pt.coord);
}

double MacroscopicGeometryConfig::maxDisplacementSinceStepStart(const std::vector<Point2D>& points) const {
    double max_jump = 0.0;
    const size_t n = std::min(points.size(), runaway_reference_points.size());
    for (size_t i = 0; i < n; ++i) {
        max_jump = std::max(max_jump, (points[i].coord - runaway_reference_points[i]).norm());
    }
    return max_jump;
}

bool MacroscopicGeometryConfig::hasTorsionDrivenNodes() const {
    for (char flag : cached_node_rotation_driven) {
        if (flag) return true;
    }
    return false;
}

double MacroscopicGeometryConfig::computeRimTorque(
    const UserData* userData,
    const std::vector<Point2D>& current_points) const {
    if (!userData || !hasTorsionDrivenNodes()) return 0.0;
    const double normalisation = userData->calculator.getUnitCellArea();
    const size_t n_flags = cached_node_rotation_driven.size();
    double torque = 0.0;

    for (size_t elem_idx : userData->active_elements) {
        const auto& elem = userData->elements[elem_idx];
        int idx[3] = {elem.getNodeIndex(0), elem.getNodeIndex(1), elem.getNodeIndex(2)};
        bool touches_rim = false;
        for (int k = 0; k < 3; ++k) {
            if (idx[k] >= 0 && static_cast<size_t>(idx[k]) < n_flags && cached_node_rotation_driven[idx[k]]) {
                touches_rim = true;
            }
        }
        if (!touches_rim) continue;

        const Eigen::Matrix2d& F = elem.getDeformationGradient();
        Eigen::Matrix2d C = elem.getMetricTensor();
        auto result = reduce_metric(C);
        Eigen::Matrix2d dE_dC = userData->calculator.calculate_derivative(
            result.C_reduced, userData->derivative_function) / normalisation;
        Eigen::Matrix2d P_stress = 2.0 * F * result.m_matrix * dE_dC * result.m_matrix.transpose();
        auto nodal_forces = elem.calculate_nodal_forces(P_stress);

        for (int k = 0; k < 3; ++k) {
            const int n = idx[k];
            if (n < 0 || static_cast<size_t>(n) >= n_flags || !cached_node_rotation_driven[n] ||
                static_cast<size_t>(n) >= current_points.size()) continue;
            // nodal_forces = dE/dx: the load the grips must apply to hold the rim at R(alpha)
            const Eigen::Vector2d r = current_points[n].coord - cached_node_rotation_pivot[n];
            torque += r.x() * nodal_forces[k].y() - r.y() * nodal_forces[k].x();
        }
    }
    return torque;
}

std::vector<double> MacroscopicGeometryConfig::computeTangentialShiftCandidates(
    const std::string& lattice_type) const {
    if (microstructure.mode != MicrostructureMode::Bicrystal || !microstructure.auto_scan_gb_shift) {
        return {microstructure.gb_tangential_shift_a0};
    }

    const double sym_period = (lattice_type == "triangular") ? 60.0 : 90.0;
    const double misori = std::abs(microstructure.theta2_deg - microstructure.theta1_deg);
    const double misori_mod = std::fmod(misori, sym_period);
    if (misori_mod < 1e-3 || std::abs(misori_mod - sym_period) < 1e-3) {
        // Perfect single crystal (0 deg or symmetry equivalent): shift is trivial
        return {0.0};
    }

    const int steps = std::clamp(microstructure.gb_shift_scan_steps, 2, 25);
    const double sqrt3 = std::sqrt(3.0);

    // Fold any angle into (-sym_period/2, +sym_period/2] under the crystal's rotational symmetry
    auto wrapSym = [](double deg, double sym) -> double {
        double r = std::fmod(deg, sym);
        if (r > 0.5 * sym) r -= sym;
        if (r <= -0.5 * sym) r += sym;
        return r;
    };

    // Match repeat length D (in units of a0) along the GB plane for a symmetry-folded relative angle
    auto matchRepeatLengthFromAbsRel = [&](double abs_rel_deg) -> double {
        double best_diff = 0.025;
        double best_L = -1.0;
        if (lattice_type == "triangular") {
            for (int m = 1; m <= 18; ++m) {
                for (int n = 0; n <= m; ++n) {
                    if (n == 0 && m > 1) continue;
                    if (n == m && m > 1) continue;
                    if (n > 0 && std::gcd(m, n) != 1) continue;
                    const double exact_abs =
                        std::atan2(sqrt3 * static_cast<double>(n), static_cast<double>(2 * m + n)) * 180.0 / M_PI;
                    const double diff = std::abs(abs_rel_deg - exact_abs);
                    if (diff < best_diff) {
                        best_diff = diff;
                        const int s_val = m * m + m * n + n * n;
                        const int sigma = s_val / std::gcd(s_val, 3);
                        best_L = (s_val % 3 == 0)
                            ? std::sqrt(static_cast<double>(sigma))
                            : std::sqrt(3.0 * static_cast<double>(sigma));
                    }
                }
            }
        } else if (lattice_type == "square") {
            for (int m = 1; m <= 18; ++m) {
                for (int n = 0; n <= m; ++n) {
                    if (n == 0 && m > 1) continue;
                    if (n == m && m > 1) continue;
                    if (n > 0 && std::gcd(m, n) != 1) continue;
                    const double exact_abs = std::atan2(static_cast<double>(n), static_cast<double>(m)) * 180.0 / M_PI;
                    const double diff = std::abs(abs_rel_deg - exact_abs);
                    if (diff < best_diff) {
                        best_diff = diff;
                        best_L = std::sqrt(static_cast<double>(m * m + n * n));
                    }
                }
            }
        }
        return best_L;
    };

    const double rel1 = wrapSym(microstructure.theta1_deg - microstructure.gb_angle_deg, sym_period);
    const double rel2 = wrapSym(microstructure.theta2_deg - microstructure.gb_angle_deg, sym_period);
    const bool is_symmetric = (std::abs(wrapSym(rel1 + rel2, sym_period)) < 0.05);

    std::vector<double> candidates;
    candidates.reserve(static_cast<size_t>(steps) + 1);

    if (is_symmetric) {
        // Symmetric tilt: δ_∥ and -δ_∥ are mirror images, so scanning [0, half_period] covers all distinct registries.
        // Match using the mean half-angle (falling back to individual grains) and clamp smoothly to <= 2.5 a0.
        const double mean_abs_rel = 0.5 * (std::abs(rel1) + std::abs(rel2));
        double L_csl = matchRepeatLengthFromAbsRel(mean_abs_rel);
        if (L_csl <= 0.5) L_csl = matchRepeatLengthFromAbsRel(std::abs(rel1));
        if (L_csl <= 0.5) L_csl = matchRepeatLengthFromAbsRel(std::abs(rel2));
        const double max_shift = (L_csl > 0.5) ? std::min(0.5 * L_csl, 2.5) : 1.0;
        for (int k = 0; k < steps; ++k) {
            const double t = static_cast<double>(k) / static_cast<double>(steps - 1);
            candidates.push_back(t * max_shift);
        }
    } else {
        // Asymmetric tilt: use Coffman & Sethna Eq. (1) minimal non-redundant range Δ, centered around 0
        double span = 1.0;
        const double d1_raw = matchRepeatLengthFromAbsRel(std::abs(rel1));
        const double d2_raw = matchRepeatLengthFromAbsRel(std::abs(rel2));
        if (d1_raw > 0.5 && d2_raw > 0.5) {
            const double d_small = std::min(d1_raw, d2_raw);
            const double d_large = std::max(d1_raw, d2_raw);
            const double ratio = d_large / d_small;
            const double rem_floor = std::abs(d_large - std::floor(ratio) * d_small);
            const double rem_ceil = std::abs(d_large - std::ceil(ratio) * d_small);
            const double delta = (rem_floor < 1e-4 || rem_ceil < 1e-4)
                ? d_small
                : std::min(rem_floor, rem_ceil);
            span = std::clamp(delta, 0.5, 2.5);
        }
        // Exactly `steps` candidates covering [-0.5*span, +0.5*span) with 0.0 placed first
        candidates.push_back(0.0);
        for (int k = 0; k < steps; ++k) {
            const int offset = k - (steps / 2);
            if (offset == 0) continue;
            candidates.push_back((static_cast<double>(offset) / static_cast<double>(steps)) * span);
        }
    }

    // Keep user-specified shift if non-zero and not already near a grid point
    const double user_sh = microstructure.gb_tangential_shift_a0;
    bool has_user = false;
    for (double c : candidates) {
        if (std::abs(c - user_sh) < 1e-5) {
            has_user = true;
            break;
        }
    }
    if (!has_user) {
        candidates.push_back(user_sh);
    }
    return candidates;
}

std::vector<BoundaryZoneRule> MacroscopicGeometryConfig::buildStage1RelaxationRules() const {
    if (!stage1_boundary_rules.empty()) {
        return stage1_boundary_rules;
    }
    if (microstructure.mode == MicrostructureMode::Bicrystal) {
        std::vector<BoundaryZoneRule> rules;
        const double phi_rad = microstructure.gb_angle_deg * M_PI / 180.0;
        const bool is_vertical_gb = std::abs(std::cos(phi_rad)) >= std::abs(std::sin(phi_rad));

        if (is_vertical_gb) {
            // Vertical-dominant GB:
            // Top & Bottom on RollerX (lock uy = 0, free ux) -> keeps GB terminations flat, allows normal breathing
            BoundaryZoneRule r_top;
            r_top.id = "stage1_gb_top_roller";
            r_top.region = BoundaryRegionType::TopEdge;
            r_top.kind = BoundaryConditionKind::RollerX;
            r_top.thickness_a0 = 1.5;
            r_top.lock_x = false;
            r_top.lock_y = true;
            rules.push_back(r_top);

            BoundaryZoneRule r_bot;
            r_bot.id = "stage1_gb_bot_roller";
            r_bot.region = BoundaryRegionType::BottomEdge;
            r_bot.kind = BoundaryConditionKind::RollerX;
            r_bot.thickness_a0 = 1.5;
            r_bot.lock_x = false;
            r_bot.lock_y = true;
            rules.push_back(r_bot);

            // Left Edge on RollerY (lock ux = 0, free uy) -> anchors Grain 1 horizontally while Right Edge is FreeSurface
            // so Grain 2 can freely adjust both normal expansion Δu_⊥ and tangential shift Δu_∥
            BoundaryZoneRule r_left;
            r_left.id = "stage1_gb_left_pin";
            r_left.region = BoundaryRegionType::LeftEdge;
            r_left.kind = BoundaryConditionKind::RollerY;
            r_left.thickness_a0 = 1.5;
            r_left.lock_x = true;
            r_left.lock_y = false;
            rules.push_back(r_left);
        } else {
            // Horizontal-dominant GB:
            // Left & Right on RollerY (lock ux = 0, free uy) -> keeps GB terminations flat
            BoundaryZoneRule r_left;
            r_left.id = "stage1_gb_left_roller";
            r_left.region = BoundaryRegionType::LeftEdge;
            r_left.kind = BoundaryConditionKind::RollerY;
            r_left.thickness_a0 = 1.5;
            r_left.lock_x = true;
            r_left.lock_y = false;
            rules.push_back(r_left);

            BoundaryZoneRule r_right;
            r_right.id = "stage1_gb_right_roller";
            r_right.region = BoundaryRegionType::RightEdge;
            r_right.kind = BoundaryConditionKind::RollerY;
            r_right.thickness_a0 = 1.5;
            r_right.lock_x = true;
            r_right.lock_y = false;
            rules.push_back(r_right);

            // Bottom Edge on RollerX (lock uy = 0, free ux) -> anchors bottom grain vertically while Top Edge breathes
            BoundaryZoneRule r_bot;
            r_bot.id = "stage1_gb_bot_pin";
            r_bot.region = BoundaryRegionType::BottomEdge;
            r_bot.kind = BoundaryConditionKind::RollerX;
            r_bot.thickness_a0 = 1.5;
            r_bot.lock_x = false;
            r_bot.lock_y = true;
            rules.push_back(r_bot);
        }
        return rules;
    }

    if (microstructure.mode == MicrostructureMode::VoronoiPolycrystal) {
        // Minimal anchor: just enough constraint to remove rigid-body motion, so the grain boundary network
        // relaxes (and the specimen breathes) without the loading grips clamping it at its unrelaxed size.
        // Bottom Edge on RollerX (uy = 0, ux free) blocks vertical translation; Left Edge on RollerY
        // (ux = 0, uy free) blocks horizontal translation and rotation. Top and right stay traction-free.
        std::vector<BoundaryZoneRule> rules;
        BoundaryZoneRule r_bot;
        r_bot.id = "stage1_voronoi_bot_roller";
        r_bot.region = BoundaryRegionType::BottomEdge;
        r_bot.kind = BoundaryConditionKind::RollerX;
        r_bot.thickness_a0 = 1.5;
        r_bot.lock_x = false;
        r_bot.lock_y = true;
        rules.push_back(r_bot);

        BoundaryZoneRule r_left;
        r_left.id = "stage1_voronoi_left_roller";
        r_left.region = BoundaryRegionType::LeftEdge;
        r_left.kind = BoundaryConditionKind::RollerY;
        r_left.thickness_a0 = 1.5;
        r_left.lock_x = true;
        r_left.lock_y = false;
        rules.push_back(r_left);
        return rules;
    }

    // Single crystal with cutouts: no explicit Stage 1 rules -> relax under the studio rules evaluated at alpha = 0
    return boundary_rules;
}

std::vector<BoundaryZoneRule> MacroscopicGeometryConfig::buildStage2LoadingRules(
    const std::string& fallback_affine_mode) const {

    const std::string& preset = microstructure.loading_bc_preset;
    const std::string& ltype = microstructure.stage2_load_type;
    if (preset.empty() || preset == "keep_studio") {
        return boundary_rules;
    }

    // Map stage2_load_type to affine mode and grip displacement vector
    std::string aff_mode = fallback_affine_mode;
    if (ltype == "shear_parallel_gb") aff_mode = "simple_shear_y";
    else if (ltype == "shear_horizontal") aff_mode = "simple_shear_x";
    else if (ltype == "tension_normal_x" || ltype == "compression_normal_x") aff_mode = "uniaxial_x";
    else if (ltype == "tension_vertical_y" || ltype == "compression_vertical_y") aff_mode = "uniaxial_y";
    else {
        for (const auto& r : boundary_rules) {
            if (r.enabled && r.kind == BoundaryConditionKind::AffineDeformation && !r.affine_mode.empty()) {
                aff_mode = r.affine_mode;
                break;
            }
        }
    }

    if (preset == "affine_from_relaxed") {
        std::vector<BoundaryZoneRule> rules;
        BoundaryZoneRule r_aff;
        r_aff.id = "stage2_affine_outer";
        r_aff.region = BoundaryRegionType::OuterPerimeter;
        r_aff.kind = BoundaryConditionKind::AffineDeformation;
        r_aff.thickness_a0 = 2.0;
        r_aff.lock_x = true;
        r_aff.lock_y = true;
        r_aff.affine_mode = aff_mode;
        rules.push_back(r_aff);
        return rules;
    }

    if (preset == "x_grips_y_roller") {
        // Left & Right edges driven (shear or normal tension/compression across vertical GB), Top & Bottom on RollerX
        std::vector<BoundaryZoneRule> rules;
        double drive_ux = 0.0;
        double drive_uy = 1.0;
        if (ltype == "tension_normal_x") {
            drive_ux = 1.0; drive_uy = 0.0;
        } else if (ltype == "compression_normal_x") {
            drive_ux = -1.0; drive_uy = 0.0;
        } else if (ltype == "shear_parallel_gb") {
            drive_ux = 0.0; drive_uy = 1.0;
        } else if (primary_stress_component == "sigma_xx") {
            drive_ux = 1.0; drive_uy = 0.0;
        } else {
            drive_ux = 0.0; drive_uy = 1.0;
        }

        BoundaryZoneRule r_left;
        r_left.id = "stage2_left_grip";
        r_left.region = BoundaryRegionType::LeftEdge;
        r_left.kind = BoundaryConditionKind::FixedClamped;
        r_left.thickness_a0 = 2.0;
        r_left.lock_x = true;
        r_left.lock_y = true;
        rules.push_back(r_left);

        BoundaryZoneRule r_right;
        r_right.id = "stage2_right_grip";
        r_right.region = BoundaryRegionType::RightEdge;
        r_right.kind = BoundaryConditionKind::PrescribedDisplacement;
        r_right.thickness_a0 = 2.0;
        r_right.ux = drive_ux;
        r_right.uy = drive_uy;
        r_right.lock_x = true;
        r_right.lock_y = true;
        rules.push_back(r_right);

        BoundaryZoneRule r_top;
        r_top.id = "stage2_top_roller";
        r_top.region = BoundaryRegionType::TopEdge;
        r_top.kind = BoundaryConditionKind::RollerX;
        r_top.thickness_a0 = 1.5;
        r_top.lock_x = false;
        r_top.lock_y = true;
        rules.push_back(r_top);

        BoundaryZoneRule r_bot;
        r_bot.id = "stage2_bot_roller";
        r_bot.region = BoundaryRegionType::BottomEdge;
        r_bot.kind = BoundaryConditionKind::RollerX;
        r_bot.thickness_a0 = 1.5;
        r_bot.lock_x = false;
        r_bot.lock_y = true;
        rules.push_back(r_bot);
        return rules;
    }

    if (preset == "y_grips_x_roller") {
        // Top & Bottom edges driven, Left & Right on RollerY
        std::vector<BoundaryZoneRule> rules;
        double drive_ux = 1.0;
        double drive_uy = 0.0;
        if (ltype == "tension_vertical_y") {
            drive_ux = 0.0; drive_uy = 1.0;
        } else if (ltype == "compression_vertical_y") {
            drive_ux = 0.0; drive_uy = -1.0;
        } else if (ltype == "shear_horizontal") {
            drive_ux = 1.0; drive_uy = 0.0;
        } else if (primary_stress_component == "sigma_yy") {
            drive_ux = 0.0; drive_uy = 1.0;
        } else {
            drive_ux = 1.0; drive_uy = 0.0;
        }

        BoundaryZoneRule r_bot;
        r_bot.id = "stage2_bot_grip";
        r_bot.region = BoundaryRegionType::BottomEdge;
        r_bot.kind = BoundaryConditionKind::FixedClamped;
        r_bot.thickness_a0 = 2.0;
        r_bot.lock_x = true;
        r_bot.lock_y = true;
        rules.push_back(r_bot);

        BoundaryZoneRule r_top;
        r_top.id = "stage2_top_grip";
        r_top.region = BoundaryRegionType::TopEdge;
        r_top.kind = BoundaryConditionKind::PrescribedDisplacement;
        r_top.thickness_a0 = 2.0;
        r_top.ux = drive_ux;
        r_top.uy = drive_uy;
        r_top.lock_x = true;
        r_top.lock_y = true;
        rules.push_back(r_top);

        BoundaryZoneRule r_left;
        r_left.id = "stage2_left_roller";
        r_left.region = BoundaryRegionType::LeftEdge;
        r_left.kind = BoundaryConditionKind::RollerY;
        r_left.thickness_a0 = 1.5;
        r_left.lock_x = true;
        r_left.lock_y = false;
        rules.push_back(r_left);

        BoundaryZoneRule r_right;
        r_right.id = "stage2_right_roller";
        r_right.region = BoundaryRegionType::RightEdge;
        r_right.kind = BoundaryConditionKind::RollerY;
        r_right.thickness_a0 = 1.5;
        r_right.lock_x = true;
        r_right.lock_y = false;
        rules.push_back(r_right);
        return rules;
    }

    return boundary_rules;
}

Eigen::Matrix2d MacroscopicGeometryConfig::computeMacroscopicF(double alpha) const {
    Eigen::Matrix2d F = Eigen::Matrix2d::Identity();
    if (!enabled) {
        F(0, 1) = alpha;
        return F;
    }

    // Infer dominant loading mode from active driven boundary rules
    for (const auto& rule : boundary_rules) {
        if (!rule.enabled) continue;
        if (rule.kind == BoundaryConditionKind::AffineDeformation) {
            if (rule.affine_mode == "uniaxial_y") {
                F(1, 1) = 1.0 + alpha;
            } else if (rule.affine_mode == "uniaxial_x") {
                F(0, 0) = 1.0 + alpha;
            } else if (rule.affine_mode == "pure_shear") {
                F(0, 0) = 1.0 + alpha;
                F(1, 1) = 1.0 - alpha;
            } else if (rule.affine_mode == "biaxial" || rule.affine_mode == "radial_outward") {
                F(0, 0) = 1.0 + alpha;
                F(1, 1) = 1.0 + alpha;
            } else if (rule.affine_mode == "radial_inward" || rule.affine_mode == "biaxial_compression") {
                F(0, 0) = 1.0 - alpha;
                F(1, 1) = 1.0 - alpha;
            } else if (rule.affine_mode == "circumferential_shear" || rule.affine_mode == "torsion") {
                // Exact rotation R(alpha), alpha in radians (no spurious sqrt(1 + alpha^2) stretch)
                F(0, 0) = std::cos(alpha);
                F(0, 1) = -std::sin(alpha);
                F(1, 0) = std::sin(alpha);
                F(1, 1) = std::cos(alpha);
            } else if (rule.affine_mode == "combined_shear_normal") {
                F(0, 1) = alpha;
                F(1, 1) = 1.0 + rule.normal_ratio * alpha;
            } else if (rule.affine_mode == "bending" || rule.affine_mode == "bending_finite" ||
                       rule.affine_mode == "k_field_mode1" || rule.affine_mode == "k_field_mode2") {
                // Non-affine boundary field: keep macroscopic warm-start identity
                F = Eigen::Matrix2d::Identity();
            } else if (rule.affine_mode == "simple_shear_y") {
                F(1, 0) = alpha;
            } else {
                F(0, 1) = alpha;
            }
            return F;
        } else if (rule.kind == BoundaryConditionKind::PrescribedDisplacement) {
            if (rule.region == BoundaryRegionType::TopEdge || rule.region == BoundaryRegionType::BottomEdge) {
                double sign = (rule.region == BoundaryRegionType::TopEdge) ? 1.0 : -1.0;
                F(0, 1) += sign * alpha * rule.ux;
                F(1, 1) += sign * alpha * rule.uy;
            } else if (rule.region == BoundaryRegionType::RightEdge || rule.region == BoundaryRegionType::LeftEdge) {
                double sign = (rule.region == BoundaryRegionType::RightEdge) ? 1.0 : -1.0;
                double scale = (Lx > 1e-8) ? (Ly / Lx) : 1.0;
                F(0, 0) += sign * alpha * rule.ux * scale;
                F(1, 0) += sign * alpha * rule.uy * scale;
            }
        }
    }
    return F;
}

Eigen::Vector2d MacroscopicGeometryConfig::computeAffineOrigin() const {
    bool use_center_origin = false;
    for (const auto& rule : boundary_rules) {
        if (!rule.enabled) continue;
        if (rule.kind == BoundaryConditionKind::AffineDeformation && affineRuleUsesCenterOrigin(rule)) {
            use_center_origin = true;
            break;
        }
    }
    return use_center_origin
        ? Eigen::Vector2d(x_min + 0.5 * Lx, y_min + 0.5 * Ly)
        : Eigen::Vector2d(x_min, y_min);
}

void MacroscopicGeometryConfig::applyLoadStep(
    std::vector<Point2D>& current_points,
    const std::vector<Point2D>& points_ref,
    const std::vector<int>& node_bc_role,
    const std::vector<Eigen::Vector2d>& node_bc_velocity,
    double alpha,
    double dalpha,
    bool is_first_step,
    unsigned int seed,
    double noise_level) const {

    const size_t n_pts = current_points.size();
    if (n_pts == 0 || points_ref.size() != n_pts) return;

    Eigen::Matrix2d F_macro_alpha = computeMacroscopicF(alpha);
    // Linear modes: dF = F(dalpha) - I. Torsion's R(alpha) is non-linear, so use the exact
    // increment R(alpha) - R(alpha - dalpha) there.
    Eigen::Matrix2d dF_macro = hasTorsionDrivenNodes()
        ? Eigen::Matrix2d(F_macro_alpha - computeMacroscopicF(alpha - dalpha))
        : Eigen::Matrix2d(computeMacroscopicF(dalpha) - Eigen::Matrix2d::Identity());
    Eigen::Vector2d origin = computeAffineOrigin();

    if (is_first_step) {
        if (std::abs(alpha) > 1e-12) {
            std::cout << std::defaultfloat << std::setprecision(6)
                      << "  📐 [Affine Pre-Strain] Deforming full crystal (interior + boundaries) to α_start = "
                      << alpha << " | F_macro = [[" << F_macro_alpha(0,0) << ", " << F_macro_alpha(0,1)
                      << "], [" << F_macro_alpha(1,0) << ", " << F_macro_alpha(1,1) << "]]" << std::endl;
        }
        if (noise_level > 0.0) {
            std::cout << std::scientific << std::setprecision(2)
                      << "  🎲 [Loading Stage Noise] Seeding positional thermal noise (σ = "
                      << noise_level << ", seed = " << seed << ") at loading onset"
                      << std::defaultfloat << std::endl;
        }
    }

    std::mt19937 gen(seed);
    const double a0_scale = (a0 > 1e-8) ? a0 : 1.0;
    std::normal_distribution<double> noise_dist(0.0, std::max(0.0, noise_level) * a0_scale);
    const Eigen::Vector2d beam_center(x_min + 0.5 * Lx, y_min + 0.5 * Ly);
    const double kappa_1_bend = 2.0 / std::max(Ly, 1.0);
    auto evalBendingArc = [&](const Eigen::Vector2d& p_ref, double a) -> Eigen::Vector2d {
        const double kappa = a * kappa_1_bend;
        const double rx = p_ref.x() - beam_center.x();
        const double ry = p_ref.y() - beam_center.y();
        const double theta = kappa * rx;
        const double s1 = (std::abs(theta) > 1e-7) ? (std::sin(theta) / theta) : (1.0 - (theta * theta) / 6.0);
        const double s2 = (std::abs(theta) > 1e-7) ? ((1.0 - std::cos(theta)) / theta)
                                                   : (0.5 * theta - (theta * theta * theta) / 24.0);
        return Eigen::Vector2d(
            beam_center.x() + rx * s1 - ry * std::sin(theta),
            beam_center.y() + rx * s2 + ry * std::cos(theta)
        );
    };
    const bool has_bending_finite = std::any_of(
        cached_node_bending_finite.begin(), cached_node_bending_finite.end(),
        [](char f) { return f != 0; }
    );

    for (size_t j = 0; j < n_pts; ++j) {
        Eigen::Vector2d noise_vec = (is_first_step && noise_level > 0.0)
            ? Eigen::Vector2d(noise_dist(gen), noise_dist(gen))
            : Eigen::Vector2d::Zero();

        // At the first loading step (`is_first_step`), measure `rel` from the Stage 1 relaxed
        // coordinates `current_points[j].coord` so that any Stage 1 grain-boundary or defect
        // relaxation is preserved and affinely mapped by F_macro(alpha), even if
        // `reanchor_ref_after_relax` is false.
        const Eigen::Vector2d base_coord = is_first_step ? current_points[j].coord : points_ref[j].coord;

        if (node_bc_role[j] == 1) {
            // Fixed / Clamped node: stays strictly at reference position X_0.
            // When an indenter is active, only true clamped specimen boundary nodes
            // (e.g. bottom clamped base) must stay at X_0.
            // Upper solid nodes that were in dynamic indenter contact must NEVER be reset to X_0!
            if (isIndenterActive() && points_ref[j].coord.y() >= y_min + 0.4 * Ly) {
                // Keep current deformed position from prior steps
            } else {
                current_points[j].coord = points_ref[j].coord;
            }
        } else if (node_bc_role[j] == 2 && isGripNode(j)) {
            // Rigid force grip: position X + U is a solver unknown; keep the current one as the guess
        } else if (node_bc_role[j] == 2) {
            // Driven / Prescribed node: exact boundary trajectory X_0 + alpha * v_j
            // (torsion rims: exact rotation X_c + R(alpha) (X_0 - X_c) about their pivot)
            if (j < cached_node_rotation_driven.size() && cached_node_rotation_driven[j]) {
                const Eigen::Vector2d& pc = cached_node_rotation_pivot[j];
                const double c = std::cos(alpha), s = std::sin(alpha);
                const Eigen::Vector2d d = points_ref[j].coord - pc;
                current_points[j].coord = pc + Eigen::Vector2d(c * d.x() - s * d.y(), s * d.x() + c * d.y());
            } else if (j < cached_node_bending_finite.size() && cached_node_bending_finite[j]) {
                current_points[j].coord = evalBendingArc(points_ref[j].coord, alpha);
            } else {
                current_points[j].coord = points_ref[j].coord + alpha * node_bc_velocity[j];
            }
        } else if (node_bc_role[j] == 3) {
            // Roller-Y / X-Constrained, Y-Free: lock x(alpha) = X_0.x + alpha * vx, free predictor on y
            Eigen::Vector2d rel = base_coord - origin;
            current_points[j].coord.x() = points_ref[j].coord.x() + alpha * node_bc_velocity[j].x();
            if (is_first_step) {
                current_points[j].coord.y() = (origin + F_macro_alpha * rel + noise_vec).y();
            } else {
                current_points[j].coord.y() += (dF_macro * rel).y();
            }
        } else if (node_bc_role[j] == 4) {
            // Roller-X / Y-Constrained, X-Free: lock y(alpha) = X_0.y + alpha * vy, free predictor on x
            Eigen::Vector2d rel = base_coord - origin;
            current_points[j].coord.y() = points_ref[j].coord.y() + alpha * node_bc_velocity[j].y();
            if (is_first_step) {
                current_points[j].coord.x() = (origin + F_macro_alpha * rel + noise_vec).x();
            } else {
                current_points[j].coord.x() += (dF_macro * rel).x();
            }
        } else {
            // Free node (interior or traction-free hole/outer surface):
            // Warm-start predictor using smooth circular arc for finite bending, or macroscopic affine map otherwise
            if (has_bending_finite) {
                if (is_first_step) {
                    current_points[j].coord = evalBendingArc(base_coord, alpha) + noise_vec;
                } else {
                    current_points[j].coord += evalBendingArc(points_ref[j].coord, alpha)
                                             - evalBendingArc(points_ref[j].coord, alpha - dalpha);
                }
            } else {
                Eigen::Vector2d rel = base_coord - origin;
                if (is_first_step) {
                    current_points[j].coord = origin + F_macro_alpha * rel + noise_vec;
                } else {
                    current_points[j].coord += dF_macro * rel;
                }
            }
        }
    }
}

double MacroscopicGeometryConfig::computeBendingMoment(
    const UserData* userData,
    const std::vector<Point2D>& current_points) const {
    if (!userData || current_points.empty() || userData->active_elements.empty()) return 0.0;
    const double normalisation = userData->calculator.getUnitCellArea();
    if (normalisation <= 1e-15 || Ly <= 1e-12) return 0.0;

    const double y_c = y_min + 0.5 * Ly;
    double area_tot = 0.0;
    double moment_sum = 0.0;
    const size_t n_pts = current_points.size();

    for (size_t elem_idx : userData->active_elements) {
        if (elem_idx >= userData->elements.size()) continue;
        const auto& elem = userData->elements[elem_idx];
        const int i0 = elem.getNodeIndex(0);
        const int i1 = elem.getNodeIndex(1);
        const int i2 = elem.getNodeIndex(2);
        if (i0 < 0 || i1 < 0 || i2 < 0 ||
            static_cast<size_t>(i0) >= n_pts ||
            static_cast<size_t>(i1) >= n_pts ||
            static_cast<size_t>(i2) >= n_pts) continue;

        const Eigen::Vector2d& p0 = current_points[i0].coord;
        const Eigen::Vector2d& p1 = current_points[i1].coord;
        const Eigen::Vector2d& p2 = current_points[i2].coord;
        const double A_e = 0.5 * std::abs((p1.x() - p0.x()) * (p2.y() - p0.y()) -
                                          (p2.x() - p0.x()) * (p1.y() - p0.y()));
        if (A_e <= 1e-15) continue;

        const Eigen::Matrix2d& F = elem.getDeformationGradient();
        const double detF = F.determinant();
        if (std::abs(detF) <= 1e-12) continue;

        const auto result = reduce_metric(elem.getMetricTensor());
        const Eigen::Matrix2d dE_dC = userData->calculator.calculate_derivative(
            result.C_reduced, userData->derivative_function) / normalisation;
        const Eigen::Matrix2d P_stress = 2.0 * F * result.m_matrix * dE_dC * result.m_matrix.transpose();
        const double sigma_xx = (P_stress * F.transpose())(0, 0) / detF;
        const double y_e = (p0.y() + p1.y() + p2.y()) / 3.0;

        area_tot += A_e;
        moment_sum += A_e * (y_e - y_c) * sigma_xx;
    }

    if (area_tot <= 1e-15) return 0.0;
    return -(12.0 / (area_tot * Ly)) * moment_sum;
}

double MacroscopicGeometryConfig::extractPrimaryStress(
    const Eigen::Matrix2d& stress_tensor,
    const std::vector<Point2D>* current_points,
    double alpha,
    const UserData* userData,
    const std::vector<int>* contact_atoms) const {
    if (!enabled) return stress_tensor(0, 1);

    if (primary_stress_component == "indentation_load" || isIndenterActive()) {
        if (indenter.contact_mode == IndenterContactMode::KinematicProjection) {
            if (userData != nullptr && contact_atoms != nullptr) {
                return computeKinematicContactForce(userData, *contact_atoms);
            }
        } else if (current_points != nullptr) {
            return computeIndenterVerticalForce(*current_points, alpha);
        }
    }

    const bool torque_available = (userData != nullptr && current_points != nullptr && hasTorsionDrivenNodes());
    if (primary_stress_component == "torque") {
        return torque_available ? computeRimTorque(userData, *current_points) : stress_tensor(0, 1);
    }
    if (primary_stress_component == "bending_moment") {
        return (userData != nullptr && current_points != nullptr)
            ? computeBendingMoment(userData, *current_points)
            : stress_tensor(0, 0);
    }
    if (primary_stress_component == "sigma_yy") return stress_tensor(1, 1);
    if (primary_stress_component == "sigma_xx") return stress_tensor(0, 0);
    if (primary_stress_component == "sigma_xy") return stress_tensor(0, 1);
    if (primary_stress_component == "hydrostatic") return 0.5 * (stress_tensor(0, 0) + stress_tensor(1, 1));
    if (primary_stress_component == "von_mises") {
        double sxx = stress_tensor(0, 0), syy = stress_tensor(1, 1), sxy = stress_tensor(0, 1);
        return std::sqrt(std::max(0.0, sxx * sxx - sxx * syy + syy * syy + 3.0 * sxy * sxy));
    }

    // "auto": inspect active driven rules to pick the conjugate stress component
    for (const auto& rule : boundary_rules) {
        if (!rule.enabled) continue;
        if (rule.kind == BoundaryConditionKind::RigidForceGrip) {
            const bool horizontal_face = (rule.region == BoundaryRegionType::TopEdge ||
                                          rule.region == BoundaryRegionType::BottomEdge);
            const bool vertical_face = (rule.region == BoundaryRegionType::LeftEdge ||
                                        rule.region == BoundaryRegionType::RightEdge);
            if (horizontal_face && std::abs(rule.ty) > std::abs(rule.tx)) return stress_tensor(1, 1);
            if (vertical_face && std::abs(rule.tx) > std::abs(rule.ty)) return stress_tensor(0, 0);
            return stress_tensor(0, 1);
        }
        if (rule.kind == BoundaryConditionKind::PrescribedTraction) {
            if (rule.traction_mode == "bending_moment") {
                return (userData != nullptr && current_points != nullptr)
                    ? computeBendingMoment(userData, *current_points)
                    : stress_tensor(0, 0);
            }
            if (rule.traction_mode == "radial_outward" || rule.traction_mode == "radial_inward") {
                return 0.5 * (stress_tensor(0, 0) + stress_tensor(1, 1));
            }
            if (rule.traction_mode == "cartesian") {
                const bool horizontal_face = (rule.region == BoundaryRegionType::TopEdge ||
                                              rule.region == BoundaryRegionType::BottomEdge);
                const bool vertical_face = (rule.region == BoundaryRegionType::LeftEdge ||
                                            rule.region == BoundaryRegionType::RightEdge);
                if (horizontal_face && std::abs(rule.ty) > std::abs(rule.tx)) return stress_tensor(1, 1);
                if (vertical_face && std::abs(rule.tx) > std::abs(rule.ty)) return stress_tensor(0, 0);
            }
            return stress_tensor(0, 1);
        }
        if (rule.kind == BoundaryConditionKind::PrescribedDisplacement) {
            if ((rule.region == BoundaryRegionType::TopEdge || rule.region == BoundaryRegionType::BottomEdge) &&
                std::abs(rule.uy) > std::abs(rule.ux)) {
                return stress_tensor(1, 1);
            }
            if ((rule.region == BoundaryRegionType::RightEdge || rule.region == BoundaryRegionType::LeftEdge) &&
                std::abs(rule.ux) > std::abs(rule.uy)) {
                return stress_tensor(0, 0);
            }
            return stress_tensor(0, 1);
        } else if (rule.kind == BoundaryConditionKind::AffineDeformation) {
            if (rule.affine_mode == "uniaxial_y") return stress_tensor(1, 1);
            if (rule.affine_mode == "uniaxial_x") return stress_tensor(0, 0);
            if (rule.affine_mode == "biaxial" || rule.affine_mode == "radial_outward" ||
                rule.affine_mode == "radial_inward" || rule.affine_mode == "biaxial_compression") {
                return 0.5 * (stress_tensor(0, 0) + stress_tensor(1, 1));
            }
            if (rule.affine_mode == "pure_shear") {
                return 0.5 * (stress_tensor(0, 0) - stress_tensor(1, 1));
            }
            if (rule.affine_mode == "bending" || rule.affine_mode == "bending_finite") {
                return (userData != nullptr && current_points != nullptr)
                    ? computeBendingMoment(userData, *current_points)
                    : stress_tensor(0, 0);
            }
            if (rule.affine_mode == "k_field_mode1") {
                return stress_tensor(1, 1);
            }
            if (rule.affine_mode == "k_field_mode2") {
                return stress_tensor(0, 1);
            }
            if ((rule.affine_mode == "circumferential_shear" || rule.affine_mode == "torsion") && torque_available) {
                return computeRimTorque(userData, *current_points);
            }
            return stress_tensor(0, 1);
        }
    }
    return stress_tensor(0, 1);
}
