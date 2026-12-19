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

void MacroscopicGeometryConfig::setupIndenterBounds(double lattice_a0,
                                                    const std::vector<Point2D>* carved_points) {
    a0 = (lattice_a0 > 1e-8) ? lattice_a0 : 1.0;
    indenter.physical_radius = std::max(1e-4 * a0, indenter.radius_a0 * a0);
    indenter.physical_max_depth = std::max(0.0, indenter.max_depth_a0 * a0);
    indenter.physical_start_depth = std::max(0.0, indenter.start_depth_a0 * a0);
    indenter.physical_lateral_stroke = indenter.lateral_stroke_a0 * a0;
    indenter.physical_cx = x_min + indenter.cx * Lx;
    indenter.physical_cushion_offset = std::max(0.0, indenter.cushion_offset_a0 * a0);

    // Determine initial top surface height at indenter.physical_cx from actual carved crystal sites
    double y_top = carved_y_max;
    if (carved_points != nullptr && !carved_points->empty()) {
        double search_half_w = std::max(2.5 * a0, 0.5 * indenter.physical_radius);
        double max_y_local = -1e30;
        for (const auto& pt : *carved_points) {
            if (std::abs(pt.coord.x() - indenter.physical_cx) <= search_half_w) {
                max_y_local = std::max(max_y_local, pt.coord.y());
            }
        }
        if (max_y_local > -1e20) {
            y_top = max_y_local;
        }
    }
    indenter.physical_y_top = y_top;
}

Eigen::Vector2d MacroscopicGeometryConfig::getIndenterPosition(double alpha) const {
    const double depth = indenter.use_depth_ramp
        ? std::max(0.0, indenter.physical_start_depth + alpha * (indenter.physical_max_depth - indenter.physical_start_depth))
        : std::max(0.0, alpha) * indenter.physical_max_depth;
    const double cx = indenter.use_depth_ramp
        ? (indenter.physical_cx + alpha * indenter.physical_lateral_stroke)
        : indenter.physical_cx;
    double y_center = indenter.physical_y_top + indenter.physical_radius - depth;
    return Eigen::Vector2d(cx, y_center);
}

MacroscopicGeometryConfig::IndenterPointContact
MacroscopicGeometryConfig::evaluateIndenterContact(const Eigen::Vector2d& p,
                                                   double alpha,
                                                   double extra_margin) const {
    IndenterPointContact res;
    if (!isIndenterActive()) return res;

    const double depth = indenter.use_depth_ramp
        ? std::max(0.0, indenter.physical_start_depth + alpha * (indenter.physical_max_depth - indenter.physical_start_depth))
        : std::max(0.0, alpha) * indenter.physical_max_depth;
    const double y_tip = indenter.physical_y_top - depth - extra_margin;
    const double R_eff = indenter.physical_radius + extra_margin;
    const double kc = indenter.penalty_stiffness;
    const double cx = indenter.use_depth_ramp
        ? (indenter.physical_cx + alpha * indenter.physical_lateral_stroke)
        : indenter.physical_cx;

    switch (indenter.shape) {
    case IndenterShapeType::Cylinder: {
        Eigen::Vector2d c(cx, y_tip + R_eff);
        if (p.y() < c.y()) {
            Eigen::Vector2d diff = p - c;
            double d = diff.norm();
            if (d < R_eff) {
                res.in_contact = true;
                res.penetration = R_eff - d;
                res.normal = (d > 1e-12) ? (diff / d) : Eigen::Vector2d(0.0, -1.0);
                res.surface_point = c + R_eff * res.normal;
                res.hessian = kc * (res.normal * res.normal.transpose());
            }
        }
        break;
    }
    case IndenterShapeType::FlatPunch: {
        const double r_c = std::min(0.5 * a0, 0.15 * R_eff);
        const double w_flat = std::max(0.0, R_eff - r_c);
        const double dx = p.x() - cx;
        const double adx = std::abs(dx);
        if (p.y() <= indenter.physical_y_top + 2.5 * a0) {
            if (adx <= w_flat) {
                if (p.y() > y_tip) {
                    res.in_contact = true;
                    res.penetration = p.y() - y_tip;
                    res.normal = Eigen::Vector2d(0.0, -1.0);
                    res.surface_point = Eigen::Vector2d(p.x(), y_tip);
                    res.hessian = kc * (res.normal * res.normal.transpose());
                }
            } else if (adx < R_eff) {
                Eigen::Vector2d c_corner(cx + (dx >= 0.0 ? w_flat : -w_flat), y_tip + r_c);
                if (p.y() < c_corner.y()) {
                    Eigen::Vector2d diff = p - c_corner;
                    double d = diff.norm();
                    if (d < r_c) {
                        res.in_contact = true;
                        res.penetration = r_c - d;
                        res.normal = (d > 1e-12) ? (diff / d) : Eigen::Vector2d(0.0, -1.0);
                        res.surface_point = c_corner + r_c * res.normal;
                        res.hessian = kc * (res.normal * res.normal.transpose());
                    }
                } else {
                    double u_c = adx - w_flat;
                    double y_arc = c_corner.y() - std::sqrt(std::max(0.0, r_c * r_c - u_c * u_c));
                    res.in_contact = true;
                    res.penetration = p.y() - y_arc;
                    res.normal = Eigen::Vector2d(0.0, -1.0);
                    res.surface_point = Eigen::Vector2d(p.x(), y_arc);
                    res.hessian = kc * (res.normal * res.normal.transpose());
                }
            }
        }
        break;
    }
    case IndenterShapeType::Wedge: {
        const double theta_rad = std::clamp(indenter.wedge_half_angle_deg, 15.0, 85.0) * M_PI / 180.0;
        const double sin_t = std::sin(theta_rad);
        const double cos_t = std::cos(theta_rad);
        const double r_tip = 0.25 * a0;
        const Eigen::Vector2d c_tip(cx, y_tip + r_tip);
        const double dx = p.x() - cx;
        const double adx = std::abs(dx);
        const double s = (dx >= 0.0) ? 1.0 : -1.0;

        if (adx <= R_eff && p.y() <= indenter.physical_y_top + 2.5 * a0) {
            const double qy = p.y() - c_tip.y();
            const double tau = adx * sin_t + qy * cos_t;
            if (tau <= 0.0) {
                if (qy < 0.0) {
                    Eigen::Vector2d diff(dx, qy);
                    double d = diff.norm();
                    if (d < r_tip) {
                        res.in_contact = true;
                        res.penetration = r_tip - d;
                        res.normal = (d > 1e-12) ? (diff / d) : Eigen::Vector2d(0.0, -1.0);
                        res.surface_point = c_tip + r_tip * res.normal;
                        res.hessian = kc * (res.normal * res.normal.transpose());
                    }
                } else {
                    res.in_contact = true;
                    res.penetration = p.y() - y_tip;
                    res.normal = Eigen::Vector2d(0.0, -1.0);
                    res.surface_point = Eigen::Vector2d(p.x(), y_tip);
                    res.hessian = kc * (res.normal * res.normal.transpose());
                }
            } else {
                const double q_dot_u = adx * cos_t - qy * sin_t;
                const double pen = r_tip - q_dot_u;
                if (pen > 0.0) {
                    res.in_contact = true;
                    res.penetration = pen;
                    res.normal = Eigen::Vector2d(s * cos_t, -sin_t);
                    res.surface_point = p + pen * res.normal;
                    res.hessian = kc * (res.normal * res.normal.transpose());
                }
            }
        }
        break;
    }
    }

    return res;
}

double MacroscopicGeometryConfig::computeIndenterPenaltyEnergy(
    const std::vector<Point2D>& points, double alpha) const {
    if (!isIndenterActive()) return 0.0;
    const double kc = indenter.penalty_stiffness;
    double total_energy = 0.0;

    for (const auto& pt : points) {
        auto contact = evaluateIndenterContact(pt.coord, alpha, 0.0);
        if (contact.in_contact && contact.penetration > 0.0) {
            total_energy += 0.5 * kc * contact.penetration * contact.penetration;
        }
    }
    return total_energy;
}

double MacroscopicGeometryConfig::accumulateIndenterPenalty(
    const alglib::real_1d_array& x,
    const std::vector<std::pair<int, int>>& interior_mapping,
    alglib::real_1d_array& grad,
    double alpha) const {
    if (!isIndenterActive()) return 0.0;
    const double kc = indenter.penalty_stiffness;
    const int n_vars = static_cast<int>(interior_mapping.size());
    double total_energy = 0.0;

    for (int i = 0; i < n_vars; ++i) {
        int dof_idx = interior_mapping[i].second;
        if (dof_idx < 0 || dof_idx >= n_vars) continue;
        Eigen::Vector2d p(x[dof_idx], x[n_vars + dof_idx]);
        auto contact = evaluateIndenterContact(p, alpha, 0.0);
        if (contact.in_contact && contact.penetration > 0.0) {
            total_energy += 0.5 * kc * contact.penetration * contact.penetration;
            // Conservative force: F = -grad(E) -> dE/dx = -kc * penetration * normal
            Eigen::Vector2d dE_dx = -kc * contact.penetration * contact.normal;
            grad[dof_idx] += dE_dx.x();
            grad[n_vars + dof_idx] += dE_dx.y();
        }
    }
    return total_energy;
}

double MacroscopicGeometryConfig::computeIndenterVerticalForce(
    const std::vector<Point2D>& points, double alpha) const {
    if (!isIndenterActive()) return 0.0;
    const double kc = indenter.penalty_stiffness;
    double total_Fy = 0.0;

    for (const auto& pt : points) {
        auto contact = evaluateIndenterContact(pt.coord, alpha, 0.0);
        if (contact.in_contact && contact.penetration > 0.0) {
            // Upward vertical reaction force exerted by substrate on indenter:
            // contact.normal.y() is negative (pointing into substrate), so -normal.y() > 0
            total_Fy += kc * contact.penetration * (-contact.normal.y());
        }
    }
    return total_Fy;
}

void MacroscopicGeometryConfig::updateIndenterContactKinematics(
    std::vector<Point2D>& current_points,
    const std::vector<Point2D>& points_ref,
    const std::vector<int>& baseline_bc_role,
    std::vector<int>& node_bc_role,
    std::vector<int>& out_contact_atoms,
    double alpha) const {
    out_contact_atoms.clear();
    if (!isIndenterActive()) return;

    // Restore baseline BC roles first so user-defined Fixed/Driven BCs are preserved
    // while previously pinned indenter atoms revert to Free before re-detecting contact
    if (baseline_bc_role.size() == current_points.size()) {
        node_bc_role = baseline_bc_role;
    }

    const double y_cutoff = carved_y_min + 0.4 * std::max(1e-8, carved_y_max - carved_y_min);
    const double contact_band = 1e-5 * ((a0 > 1e-8) ? a0 : 1.0);
    std::vector<int> direct_contact;
    for (size_t i = 0; i < current_points.size(); ++i) {
        if (node_bc_role[i] != 0) continue; // Only unconstrained nodes can enter indenter contact
        if (points_ref[i].coord.y() >= y_cutoff) {
            auto contact = evaluateIndenterContact(current_points[i].coord, alpha, contact_band);
            if (contact.in_contact) {
                // Place atom 0.5 * contact_band inside the contact_band detection band (on the exact surface)
                // so re-evaluating at the same alpha never drops contact due to roundoff.
                current_points[i].coord = contact.surface_point - 0.5 * contact_band * contact.normal;
                node_bc_role[i] = 1; // Pinned on indenter surface
                direct_contact.push_back(static_cast<int>(i));
            }
        }
    }

    if (indenter.cushion_subsurface && !direct_contact.empty()) {
        double horiz_tol = 1.25 * a0;
        double vert_tol = 1.25 * a0;
        for (int c_idx : direct_contact) {
            const auto& c_pt = current_points[c_idx].coord;
            for (size_t i = 0; i < current_points.size(); ++i) {
                if (static_cast<int>(i) == c_idx || node_bc_role[i] != 0) continue;
                double dx = std::abs(current_points[i].coord.x() - c_pt.x());
                double dy = c_pt.y() - current_points[i].coord.y();
                if (dx <= horiz_tol && dy > 0.0 && dy <= vert_tol) {
                    auto cush = evaluateIndenterContact(
                        current_points[i].coord, alpha, indenter.physical_cushion_offset);
                    if (cush.in_contact) {
                        // Smoothly nudge subsurface atom downward to avoid triangle inversion,
                        // leaving node_bc_role = 0 so it relaxes freely during L-BFGS
                        current_points[i].coord = cush.surface_point;
                    }
                }
            }
        }
    }

    out_contact_atoms = direct_contact;
    std::sort(out_contact_atoms.begin(), out_contact_atoms.end());
    out_contact_atoms.erase(std::unique(out_contact_atoms.begin(), out_contact_atoms.end()), out_contact_atoms.end());
}

void MacroscopicGeometryConfig::rebuildBoundaryDOFs(
    const std::vector<int>& node_bc_role,
    std::vector<std::pair<int, int>>& interior_mapping,
    std::vector<std::pair<int, int>>& full_mapping) const {
    const size_t n_pts = node_bc_role.size();
    interior_mapping.clear();
    full_mapping.clear();
    cached_node_bc_role = node_bc_role;
    has_partial_dof_constraints = false;
    int next_solver_idx = 0;
    for (size_t i = 0; i < n_pts; ++i) {
        int role = node_bc_role[i];
        if (role == 0 || role == 3 || role == 4) {
            interior_mapping.emplace_back(static_cast<int>(i), next_solver_idx);
            full_mapping.emplace_back(static_cast<int>(i), next_solver_idx);
            ++next_solver_idx;
            if (role == 3 || role == 4) {
                has_partial_dof_constraints = true;
            }
        } else {
            full_mapping.emplace_back(static_cast<int>(i), -1);
        }
    }
}

void MacroscopicGeometryConfig::zeroConstrainedComponentGradients(
    const std::vector<std::pair<int, int>>& interior_mapping,
    alglib::real_1d_array& grad) const {
    if (!has_partial_dof_constraints || cached_node_bc_role.empty()) return;
    const int n_vars = static_cast<int>(interior_mapping.size());
    const int n_roles = static_cast<int>(cached_node_bc_role.size());
    for (int i = 0; i < n_vars; ++i) {
        const auto& [point_idx, dof_idx] = interior_mapping[i];
        if (point_idx < 0 || point_idx >= n_roles || dof_idx < 0 || dof_idx >= n_vars) continue;
        const int role = cached_node_bc_role[point_idx];
        if (role == 3) {
            grad[dof_idx] = 0.0; // X-DOF constrained, Y-DOF free
        } else if (role == 4) {
            grad[n_vars + dof_idx] = 0.0; // Y-DOF constrained, X-DOF free
        }
    }
}

double MacroscopicGeometryConfig::computeKinematicContactForce(
    const UserData* userData,
    const std::vector<int>& contact_atoms) const {
    if (!userData || contact_atoms.empty()) return 0.0;
    const double normalisation = userData->calculator.getUnitCellArea();
    std::unordered_set<int> contact_set(contact_atoms.begin(), contact_atoms.end());
    double total_contact_Fy = 0.0;

    for (size_t elem_idx : userData->active_elements) {
        const auto& elem = userData->elements[elem_idx];
        int i0 = elem.getNodeIndex(0);
        int i1 = elem.getNodeIndex(1);
        int i2 = elem.getNodeIndex(2);
        bool touches_contact = (contact_set.count(i0) || contact_set.count(i1) || contact_set.count(i2));
        if (!touches_contact) continue;

        const Eigen::Matrix2d& F = elem.getDeformationGradient();
        Eigen::Matrix2d C = elem.getMetricTensor();
        auto result = reduce_metric(C);
        Eigen::Matrix2d dE_dC = userData->calculator.calculate_derivative(
            result.C_reduced, userData->derivative_function) / normalisation;
        Eigen::Matrix2d P_stress = 2.0 * F * result.m_matrix * dE_dC * result.m_matrix.transpose();

        auto nodal_forces = elem.calculate_nodal_forces(P_stress);
        // Reaction force exerted by crystal substrate UPWARD onto indenter tip:
        // Downward indentation induces negative dE/dy on contact nodes,
        // so upward contact reaction force is -nodal_forces[...].y()
        if (contact_set.count(i0)) total_contact_Fy -= nodal_forces[0].y();
        if (contact_set.count(i1)) total_contact_Fy -= nodal_forces[1].y();
        if (contact_set.count(i2)) total_contact_Fy -= nodal_forces[2].y();
    }
    return std::max(0.0, total_contact_Fy);
}

