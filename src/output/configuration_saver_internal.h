#pragma once

#include "../../include/output/configuration_saver.h"
#include "../../include/lattice_energy/ReferenceFrame.h"

#include <cmath>
#include <cstdint>
#include <cstring>

namespace config_saver_detail {

inline uint32_t vtk_swap32(uint32_t val) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_bswap32(val);
#else
    return ((val >> 24) & 0xff) | ((val << 8) & 0xff0000) |
           ((val >> 8) & 0xff00) | ((val << 24) & 0xff000000);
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

double& reference_rotation_deg_storage();
double& reference_rotation_rad_storage();

inline Eigen::Matrix2d getReferenceRotationMatrix() {
    const double rad = reference_rotation_rad_storage();
    const double c = std::cos(rad);
    const double s = std::sin(rad);
    Eigen::Matrix2d R_theta;
    R_theta << c, -s,
               s,  c;
    return R_theta;
}

inline Eigen::Matrix2d computeAlignmentMatrixInternal(
    const Eigen::Matrix2d& F,
    double theta_rad)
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

inline Eigen::Matrix2d computeAlignmentMatrixInternal(const Eigen::Matrix2d& F) {
    return computeAlignmentMatrixInternal(F, reference_rotation_rad_storage());
}

inline Eigen::Matrix2d computeAlignedDeformationGradient(
    const Eigen::Matrix2d& F,
    double theta_rad)
{
    return F * computeAlignmentMatrixInternal(F, theta_rad);
}

inline Eigen::Matrix2d computeAlignedDeformationGradient(const Eigen::Matrix2d& F) {
    return computeAlignedDeformationGradient(F, reference_rotation_rad_storage());
}

} // namespace config_saver_detail
