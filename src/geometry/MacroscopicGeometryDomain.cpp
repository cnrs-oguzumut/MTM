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

void MacroscopicGeometryConfig::setPhysicalBoundsFromPoints(
    const std::vector<Point2D>& raw_points, double lattice_a0) {
    a0 = (lattice_a0 > 1e-8) ? lattice_a0 : 1.0;
    if (raw_points.empty()) {
        x_min = 0.0;
        y_min = 0.0;
        Lx = 100.0;
        Ly = 100.0;
        carved_x_min = 0.0;
        carved_x_max = 100.0;
        carved_y_min = 0.0;
        carved_y_max = 100.0;
        return;
    }
    double min_x = raw_points[0].coord.x();
    double max_x = raw_points[0].coord.x();
    double min_y = raw_points[0].coord.y();
    double max_y = raw_points[0].coord.y();
    for (const auto& p : raw_points) {
        min_x = std::min(min_x, p.coord.x());
        max_x = std::max(max_x, p.coord.x());
        min_y = std::min(min_y, p.coord.y());
        max_y = std::max(max_y, p.coord.y());
    }
    x_min = min_x;
    y_min = min_y;
    Lx = std::max(1e-8, max_x - min_x);
    Ly = std::max(1e-8, max_y - min_y);
    carved_x_min = min_x;
    carved_x_max = max_x;
    carved_y_min = min_y;
    carved_y_max = max_y;
    setupIndenterBounds(lattice_a0, &raw_points);
}

int MacroscopicGeometryConfig::findCutoutNear(double x, double y, double margin_phys) const {
    const double min_dim = std::min(Lx, Ly);
    const double x_hat = (x - x_min) / Lx;
    const double y_hat = (y - y_min) / Ly;

    for (size_t ci = 0; ci < cutouts.size(); ++ci) {
        const auto& c = cutouts[ci];
        if (!c.enabled) continue;
        const double cx_phys = x_min + c.cx * Lx;
        const double cy_phys = y_min + c.cy * Ly;
        const double dx = x - cx_phys;
        const double dy = y - cy_phys;

        switch (c.type) {
        case CutoutShapeType::Circle: {
            double r_phys = c.rx * min_dim + margin_phys;
            if (dx * dx + dy * dy < r_phys * r_phys) return static_cast<int>(ci);
            break;
        }
        case CutoutShapeType::Ellipse: {
            double phi = c.rotation_deg * M_PI / 180.0;
            double cos_p = std::cos(-phi);
            double sin_p = std::sin(-phi);
            double lx = cos_p * dx - sin_p * dy;
            double ly = sin_p * dx + cos_p * dy;
            double rx_phys = std::max(1e-8, c.rx * Lx + margin_phys);
            double ry_phys = std::max(1e-8, c.ry * Ly + margin_phys);
            if ((lx * lx) / (rx_phys * rx_phys) + (ly * ly) / (ry_phys * ry_phys) < 1.0) return static_cast<int>(ci);
            break;
        }
        case CutoutShapeType::Rectangle: {
            double phi = c.rotation_deg * M_PI / 180.0;
            double cos_p = std::cos(-phi);
            double sin_p = std::sin(-phi);
            double lx = cos_p * dx - sin_p * dy;
            double ly = sin_p * dx + cos_p * dy;
            double hw_phys = c.rx * Lx + margin_phys;
            double hh_phys = c.ry * Ly + margin_phys;
            if (std::abs(lx) < hw_phys && std::abs(ly) < hh_phys) return static_cast<int>(ci);
            break;
        }
        case CutoutShapeType::EdgeNotch: {
            // Notch from one of the 4 outer edges
            double depth_norm = c.rx;
            double half_w_norm = c.ry;
            double margin_x = margin_phys / Lx;
            double margin_y = margin_phys / Ly;
            if (c.notch_edge == "left") {
                double u = x_hat; // distance from left edge
                double v = std::abs(y_hat - c.cy);
                double d_eff = depth_norm + margin_x;
                double w_eff = std::max(1e-6, half_w_norm + margin_y);
                if (u <= d_eff) {
                    if (c.notch_profile == "u_notch") {
                        if (v < w_eff) return static_cast<int>(ci);
                    } else {
                        // V-notch tapering linearly from half-width w_eff at u=0 to 0 at u=d_eff
                        if (v < w_eff * (1.0 - u / std::max(1e-6, d_eff))) return static_cast<int>(ci);
                    }
                }
            } else if (c.notch_edge == "right") {
                double u = 1.0 - x_hat;
                double v = std::abs(y_hat - c.cy);
                double d_eff = depth_norm + margin_x;
                double w_eff = std::max(1e-6, half_w_norm + margin_y);
                if (u <= d_eff) {
                    if (c.notch_profile == "u_notch") {
                        if (v < w_eff) return static_cast<int>(ci);
                    } else {
                        if (v < w_eff * (1.0 - u / std::max(1e-6, d_eff))) return static_cast<int>(ci);
                    }
                }
            } else if (c.notch_edge == "bottom") {
                double u = y_hat;
                double v = std::abs(x_hat - c.cx);
                double d_eff = depth_norm + margin_y;
                double w_eff = std::max(1e-6, half_w_norm + margin_x);
                if (u <= d_eff) {
                    if (c.notch_profile == "u_notch") {
                        if (v < w_eff) return static_cast<int>(ci);
                    } else {
                        if (v < w_eff * (1.0 - u / std::max(1e-6, d_eff))) return static_cast<int>(ci);
                    }
                }
            } else if (c.notch_edge == "top") {
                double u = 1.0 - y_hat;
                double v = std::abs(x_hat - c.cx);
                double d_eff = depth_norm + margin_y;
                double w_eff = std::max(1e-6, half_w_norm + margin_x);
                if (u <= d_eff) {
                    if (c.notch_profile == "u_notch") {
                        if (v < w_eff) return static_cast<int>(ci);
                    } else {
                        if (v < w_eff * (1.0 - u / std::max(1e-6, d_eff))) return static_cast<int>(ci);
                    }
                }
            }
            break;
        }
        case CutoutShapeType::PreCrack: {
            Eigen::Vector2d a(x_min + c.x1 * Lx, y_min + c.y1 * Ly);
            Eigen::Vector2d b(x_min + c.x2 * Lx, y_min + c.y2 * Ly);
            double half_t = 0.5 * c.thickness * min_dim + margin_phys;
            if (pointToSegmentDistance(Eigen::Vector2d(x, y), a, b) < half_t) return static_cast<int>(ci);
            break;
        }
        case CutoutShapeType::Polygon: {
            if (isPointInPolygon(x_hat, y_hat, c.vertices)) return static_cast<int>(ci);
            if (margin_phys > 0.0 && c.vertices.size() >= 3) {
                double dist = distanceToPolygonEdges(x, y, x_min, y_min, Lx, Ly, c.vertices);
                if (dist <= margin_phys) return static_cast<int>(ci);
            }
            break;
        }
        }
    }
    return -1;
}

bool MacroscopicGeometryConfig::isPointNearCutout(double x, double y, double margin_phys) const {
    return findCutoutNear(x, y, margin_phys) >= 0;
}

Eigen::Vector2d MacroscopicGeometryConfig::cutoutPivot(int idx) const {
    const Eigen::Vector2d specimen_center(x_min + 0.5 * Lx, y_min + 0.5 * Ly);
    if (idx < 0 || idx >= static_cast<int>(cutouts.size())) return specimen_center;
    const auto& c = cutouts[idx];
    switch (c.type) {
    case CutoutShapeType::Circle:
    case CutoutShapeType::Ellipse:
    case CutoutShapeType::Rectangle:
        return Eigen::Vector2d(x_min + c.cx * Lx, y_min + c.cy * Ly);
    case CutoutShapeType::Polygon: {
        if (c.vertices.empty()) return Eigen::Vector2d(x_min + c.cx * Lx, y_min + c.cy * Ly);
        double sx = 0.0, sy = 0.0;
        for (const auto& v : c.vertices) { sx += v.first; sy += v.second; }
        const double n = static_cast<double>(c.vertices.size());
        return Eigen::Vector2d(x_min + (sx / n) * Lx, y_min + (sy / n) * Ly);
    }
    case CutoutShapeType::PreCrack:
        return Eigen::Vector2d(x_min + 0.5 * (c.x1 + c.x2) * Lx, y_min + 0.5 * (c.y1 + c.y2) * Ly);
    case CutoutShapeType::EdgeNotch:
        break;
    }
    return specimen_center;
}

bool MacroscopicGeometryConfig::isPointInsideSolid(double x, double y) const {
    if (!enabled) return true;

    const double x_hat = (x - x_min) / Lx;
    const double y_hat = (y - y_min) / Ly;
    const double min_dim = std::min(Lx, Ly);

    // 1. Check outer domain shape
    switch (outer_shape) {
    case OuterDomainShapeType::Rectangle: {
        if (x_hat < -1e-6 || x_hat > 1.0 + 1e-6 || y_hat < -1e-6 || y_hat > 1.0 + 1e-6) {
            return false;
        }
        break;
    }
    case OuterDomainShapeType::Dogbone: {
        // Vertical tensile dogbone centered at x_hat = 0.5, y_hat = 0.5
        if (x_hat < -1e-6 || x_hat > 1.0 + 1e-6 || y_hat < -1e-6 || y_hat > 1.0 + 1e-6) {
            return false;
        }
        double half_gauge_w = 0.5 * std::clamp(dogbone_gauge_width, 0.15, 0.98);
        double half_gauge_l = 0.5 * std::clamp(dogbone_gauge_length, 0.10, 0.90);
        double r_f = std::max(0.02, dogbone_fillet_radius);
        double dy = std::abs(y_hat - 0.5);
        double half_w_allowed = 0.5;
        if (dy <= half_gauge_l) {
            half_w_allowed = half_gauge_w;
        } else if (dy <= half_gauge_l + r_f) {
            // Circular fillet transition from gauge width to full grip shoulder
            double u = dy - half_gauge_l;
            double fillet_dx = r_f - std::sqrt(std::max(0.0, r_f * r_f - u * u));
            half_w_allowed = std::min(0.5, half_gauge_w + fillet_dx * ((0.5 - half_gauge_w) / r_f));
        } else {
            half_w_allowed = 0.5;
        }
        if (std::abs(x_hat - 0.5) > half_w_allowed + 1e-6) {
            return false;
        }
        break;
    }
    case OuterDomainShapeType::Disk: {
        double cx = x_min + 0.5 * Lx;
        double cy = y_min + 0.5 * Ly;
        double r_phys = disk_radius * min_dim;
        double dx = x - cx;
        double dy = y - cy;
        if (dx * dx + dy * dy > r_phys * r_phys) return false;
        break;
    }
    case OuterDomainShapeType::Polygon: {
        if (outer_polygon.size() >= 3 && !isPointInPolygon(x_hat, y_hat, outer_polygon)) {
            return false;
        }
        break;
    }
    }

    // 2. Check cutouts (holes, notches, cracks)
    if (isPointNearCutout(x, y, 0.0)) {
        return false;
    }

    return true;
}

bool MacroscopicGeometryConfig::shouldRejectTriangle(
    const Eigen::Vector2d& p0,
    const Eigen::Vector2d& p1,
    const Eigen::Vector2d& p2) const {
    if (!enabled) return false;

    // 1. Check triangle centroid
    Eigen::Vector2d centroid = (p0 + p1 + p2) / 3.0;
    if (!isPointInsideSolid(centroid.x(), centroid.y())) {
        return true;
    }

    // 2. Check edge midpoints (prevents bridging across narrow notches, slots, or dogbone fillets)
    // For small crystalline edges (length <= 1.25 * a0), chord sagitta along curved boundaries (e.g. circle)
    // is tiny (~ 0.01 a0). Only check midpoint solid containment for edges > 1.25 * a0 to prevent
    // falsely rejecting genuine crystalline surface facets.
    Eigen::Vector2d m01 = 0.5 * (p0 + p1);
    Eigen::Vector2d m12 = 0.5 * (p1 + p2);
    Eigen::Vector2d m20 = 0.5 * (p2 + p0);
    double l01 = (p1 - p0).norm();
    double l12 = (p2 - p1).norm();
    double l20 = (p0 - p2).norm();

    if (l01 > 1.25 * a0 && !isPointInsideSolid(m01.x(), m01.y())) return true;
    if (l12 > 1.25 * a0 && !isPointInsideSolid(m12.x(), m12.y())) return true;
    if (l20 > 1.25 * a0 && !isPointInsideSolid(m20.x(), m20.y())) return true;

    // 3. Check if any edge crosses a PreCrack slit segment or Polygon boundary
    if (outer_shape == OuterDomainShapeType::Polygon && outer_polygon.size() >= 3) {
        if ((l01 > 1.25 * a0 && segmentIntersectsPolygonEdges(p0, p1, x_min, y_min, Lx, Ly, outer_polygon)) ||
            (l12 > 1.25 * a0 && segmentIntersectsPolygonEdges(p1, p2, x_min, y_min, Lx, Ly, outer_polygon)) ||
            (l20 > 1.25 * a0 && segmentIntersectsPolygonEdges(p2, p0, x_min, y_min, Lx, Ly, outer_polygon))) {
            return true;
        }
    }

    for (const auto& c : cutouts) {
        if (!c.enabled) continue;
        if (c.type == CutoutShapeType::PreCrack) {
            Eigen::Vector2d a(x_min + c.x1 * Lx, y_min + c.y1 * Ly);
            Eigen::Vector2d b(x_min + c.x2 * Lx, y_min + c.y2 * Ly);
            if (segmentsIntersect(p0, p1, a, b) ||
                segmentsIntersect(p1, p2, a, b) ||
                segmentsIntersect(p2, p0, a, b)) {
                return true;
            }
        } else if (c.type == CutoutShapeType::Polygon && c.vertices.size() >= 3) {
            if (segmentIntersectsPolygonEdges(p0, p1, x_min, y_min, Lx, Ly, c.vertices) ||
                segmentIntersectsPolygonEdges(p1, p2, x_min, y_min, Lx, Ly, c.vertices) ||
                segmentIntersectsPolygonEdges(p2, p0, x_min, y_min, Lx, Ly, c.vertices)) {
                return true;
            }
        }
    }

    return false;
}

std::vector<Point2D> MacroscopicGeometryConfig::carveLatticePoints(
    const std::vector<Point2D>& raw_points, double lattice_a0) {
    setPhysicalBoundsFromPoints(raw_points, lattice_a0);
    if (!enabled) return raw_points;

    std::vector<Point2D> carved;
    carved.reserve(raw_points.size());
    for (const auto& pt : raw_points) {
        if (isPointInsideSolid(pt.coord.x(), pt.coord.y())) {
            carved.push_back(pt);
        }
    }

    if (!carved.empty()) {
        double c_min_x = carved[0].coord.x();
        double c_max_x = carved[0].coord.x();
        double c_min_y = carved[0].coord.y();
        double c_max_y = carved[0].coord.y();
        for (const auto& p : carved) {
            c_min_x = std::min(c_min_x, p.coord.x());
            c_max_x = std::max(c_max_x, p.coord.x());
            c_min_y = std::min(c_min_y, p.coord.y());
            c_max_y = std::max(c_max_y, p.coord.y());
        }
        carved_x_min = c_min_x;
        carved_x_max = c_max_x;
        carved_y_min = c_min_y;
        carved_y_max = c_max_y;
    }

    setupIndenterBounds(lattice_a0, &carved);

    std::cout << "[MacroscopicGeometry] Carved discrete crystal lattice (fixed a0 = " << a0 << "): kept "
              << carved.size() << " / " << raw_points.size() << " lattice sites ("
              << (raw_points.size() - carved.size()) << " removed by geometry/holes)\n";
    return carved;
}

