#pragma once

#include "../../include/geometry/MacroscopicGeometry.h"

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace macro_geom_detail {

// Centre-symmetric affine modes (biaxial, radial, pure shear, torsion) pivot about the specimen
// centre only when applied on a closed contour (outer rim or hole rims). Edge and custom-box
// rules keep the bottom-left corner origin, so their strain matches a one-sided grip.
inline bool affineRuleUsesCenterOrigin(const BoundaryZoneRule& rule) {
    if (rule.kind != BoundaryConditionKind::AffineDeformation) return false;
    if (rule.region != BoundaryRegionType::OuterPerimeter &&
        rule.region != BoundaryRegionType::HoleSurfaces) return false;
    const std::string& m = rule.affine_mode;
    return m == "biaxial" || m == "radial_outward" || m == "radial_inward" ||
           m == "biaxial_compression" || m == "pure_shear" ||
           m == "circumferential_shear" || m == "torsion";
}

// Point-in-polygon test (ray casting)
inline bool isPointInPolygon(double x, double y, const std::vector<std::pair<double, double>>& poly) {
    if (poly.size() < 3) return false;
    bool inside = false;
    for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
        double xi = poly[i].first, yi = poly[i].second;
        double xj = poly[j].first, yj = poly[j].second;
        if ((yi > y) != (yj > y)) {
            double x_intersect = (xj - xi) * (y - yi) / (yj - yi) + xi;
            if (x < x_intersect) inside = !inside;
        }
    }
    return inside;
}

// Distance from point P to segment AB
inline double pointToSegmentDistance(const Eigen::Vector2d& p,
                                     const Eigen::Vector2d& a,
                                     const Eigen::Vector2d& b) {
    Eigen::Vector2d ab = b - a;
    double len2 = ab.squaredNorm();
    if (len2 < 1e-14) return (p - a).norm();
    double t = std::clamp((p - a).dot(ab) / len2, 0.0, 1.0);
    Eigen::Vector2d proj = a + t * ab;
    return (p - proj).norm();
}

// Proper 2D segment-segment intersection test (p1-p2 vs q1-q2)
inline bool segmentsIntersect(const Eigen::Vector2d& p1, const Eigen::Vector2d& p2,
                              const Eigen::Vector2d& q1, const Eigen::Vector2d& q2) {
    auto ccw = [](const Eigen::Vector2d& A, const Eigen::Vector2d& B, const Eigen::Vector2d& C) {
        return (C.y() - A.y()) * (B.x() - A.x()) > (B.y() - A.y()) * (C.x() - A.x());
    };
    return (ccw(p1, q1, q2) != ccw(p2, q1, q2)) && (ccw(p1, p2, q1) != ccw(p1, p2, q2));
}

// Minimum physical distance from physical point (x, y) to any edge of a normalized [0, 1]^2 polygon
inline double distanceToPolygonEdges(double x, double y,
                                     double x_min, double y_min, double Lx, double Ly,
                                     const std::vector<std::pair<double, double>>& poly) {
    if (poly.size() < 2) return 1e30;
    Eigen::Vector2d p(x, y);
    double min_dist = 1e30;
    for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
        Eigen::Vector2d a(x_min + poly[j].first * Lx, y_min + poly[j].second * Ly);
        Eigen::Vector2d b(x_min + poly[i].first * Lx, y_min + poly[i].second * Ly);
        min_dist = std::min(min_dist, pointToSegmentDistance(p, a, b));
    }
    return min_dist;
}

// Check if physical segment p0-p1 properly intersects any edge of a normalized [0, 1]^2 polygon
inline bool segmentIntersectsPolygonEdges(const Eigen::Vector2d& p0, const Eigen::Vector2d& p1,
                                          double x_min, double y_min, double Lx, double Ly,
                                          const std::vector<std::pair<double, double>>& poly) {
    if (poly.size() < 3) return false;
    // Shrink segment slightly so vertices lying right on the polygon boundary are not flagged
    Eigen::Vector2d dir = p1 - p0;
    Eigen::Vector2d s0 = p0 + 1e-4 * dir;
    Eigen::Vector2d s1 = p1 - 1e-4 * dir;
    for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
        Eigen::Vector2d a(x_min + poly[j].first * Lx, y_min + poly[j].second * Ly);
        Eigen::Vector2d b(x_min + poly[i].first * Lx, y_min + poly[i].second * Ly);
        if (segmentsIntersect(s0, s1, a, b)) return true;
    }
    return false;
}

} // namespace macro_geom_detail
