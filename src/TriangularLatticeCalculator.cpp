#include "../include/lattice_energy/TriangularLatticeCalculator.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <utility>

namespace {
constexpr int kMaxLatticeSumBound = 64;
std::atomic<long> g_cap_hit_count{0};
std::atomic<bool> g_cap_warned{false};

std::pair<int, int> compute_lattice_sum_bounds(const Eigen::Matrix2d& C,
                                               double rcut,
                                               double scal,
                                               int min_bound) {
    if (scal <= 1e-12 || !C.allFinite()) {
        return {min_bound, min_bound};
    }
    // B = [[1, 0.5], [0, sqrt(3)/2]], G = B^T C B
    Eigen::Matrix2d B;
    B << 1.0, 0.5,
         0.0, std::sqrt(3.0) / 2.0;
    const Eigen::Matrix2d G = B.transpose() * C * B;
    const double detG = G(0, 0) * G(1, 1) - G(0, 1) * G(1, 0);
    if (!(detG > 1e-12 && G(0, 0) > 1e-12 && G(1, 1) > 1e-12)) {
        return {min_bound, min_bound};
    }

    const double invG00 = G(1, 1) / detG;
    const double invG11 = G(0, 0) / detG;
    const double ratio = rcut / scal;
    const double raw0 = std::ceil(ratio * std::sqrt(std::max(0.0, invG00))) + 1.0;
    const double raw1 = std::ceil(ratio * std::sqrt(std::max(0.0, invG11))) + 1.0;

    int nmax0 = min_bound;
    int nmax1 = min_bound;
    bool capped = false;
    if (raw0 > static_cast<double>(kMaxLatticeSumBound)) {
        nmax0 = kMaxLatticeSumBound;
        capped = true;
    } else if (raw0 > static_cast<double>(min_bound)) {
        nmax0 = static_cast<int>(raw0);
    }
    if (raw1 > static_cast<double>(kMaxLatticeSumBound)) {
        nmax1 = kMaxLatticeSumBound;
        capped = true;
    } else if (raw1 > static_cast<double>(min_bound)) {
        nmax1 = static_cast<int>(raw1);
    }

    // Warn once when a non-collapsed state (det(C) >= 0.25, excluding crushed line-search trial steps)
    // hits the summation window cap
    const double detC = C(0, 0) * C(1, 1) - C(0, 1) * C(1, 0);
    if (capped && detC >= 0.25) {
        const long c = g_cap_hit_count.fetch_add(1, std::memory_order_relaxed) + 1;
        bool expected = false;
        if (g_cap_warned.compare_exchange_strong(expected, true)) {
            std::cerr << "[TriangularLatticeCalculator] WARNING: lattice-sum window hit the cap (+/-"
                      << kMaxLatticeSumBound << ", raw bounds " << raw0 << " x " << raw1
                      << " at det(C) = " << detC
                      << "); the pair-potential cutoff ellipse exceeds the summation box (hit #"
                      << c << ")." << std::endl;
        }
    }
    return {nmax0, nmax1};
}
} // namespace

TriangularLatticeCalculator::TriangularLatticeCalculator(double scale,double cutoff_radius) : 
    rcut(cutoff_radius),
    scal(scale),
    burgers(scale),
    nb_atoms(10),
    normalisation(std::pow(burgers, 2.0) * std::sqrt(3.0) / 2.0),
    r_cutoff_sq(rcut*rcut),  // Added cutoff radius squared for efficiency
    triangular_basis({{
        {0.0, 0.0}
    }}) {}

// Calculate energy
double TriangularLatticeCalculator::calculate_energy(const Eigen::Matrix2d& C, 
                                const std::function<double(double)>& pot, 
                                double zero) {
    double phi = 0.0;
    const auto [nmax0, nmax1] = compute_lattice_sum_bounds(C, rcut, scal, nb_atoms);
    
    // In a triangular lattice, points are at positions:
    // r = m*a₁ + n*a₂ where a₁ = [1,0] and a₂ = [1/2, √3/2]
    // We transform these coordinates using matrix multiplication
    
    for (int m = -nmax0; m <= nmax0; ++m) {
        for (int n = -nmax1; n <= nmax1; ++n) {
            // Convert from lattice coordinates to Cartesian coordinates
            // For triangular lattice, points are at m*[1,0] + n*[1/2, √3/2]
            double px = m + 0.5 * n;
            double py = sqrt(3.)/2. * n; // √3/2 = 0.866025404
            // double px = m;
            // double py = n;

            
            // Skip the origin
            if (std::abs(px) < 1e-10 && std::abs(py) < 1e-10) continue;
            
            Eigen::Vector2d p(px, py);
            
            // Calculate distance with scaling
            double r_squared = p.transpose() * C * p;
            if (!(r_squared > 1e-24)) continue;
            double r = scal * std::sqrt(r_squared);

            if (r <= rcut) {
                phi += 0.5 * pot(r);
            }
        }
    }
    return phi - zero;
}

// Calculate energy derivative
Eigen::Matrix2d TriangularLatticeCalculator::calculate_derivative(const Eigen::Matrix2d& C,
                                    const std::function<double(double)>& dpot) {
    Eigen::Matrix2d phi = Eigen::Matrix2d::Zero();
    const auto [nmax0, nmax1] = compute_lattice_sum_bounds(C, rcut, scal, nb_atoms);
    
    for (int m = -nmax0; m <= nmax0; ++m) {
        for (int n = -nmax1; n <= nmax1; ++n) {
            // Convert from lattice coordinates to Cartesian coordinates
            double px = static_cast<double>(m) + 0.5 * static_cast<double>(n);
            double py = sqrt(3.)/2 * static_cast<double>(n); // √3/2

            // double px = m;
            // double py = n;

            
            // Skip the origin
            if (std::abs(px) < 1e-10 && std::abs(py) < 1e-10) continue;
            
            Eigen::Vector2d p(px, py);
            
            // Calculate distance with scaling
            double r_squared = p.transpose() * C * p;
            if (!(r_squared > 1e-24)) continue;
            double r = scal * std::sqrt(r_squared);

            if (r <= rcut) {
                double tmp_d = dpot(r);
                double dphi = 0.5 * tmp_d / r;
                
                phi(0, 0) += 0.5 * dphi * px * px * scal * scal;
                phi(1, 1) += 0.5 * dphi * py * py * scal * scal;
                phi(0, 1) += dphi * px * py * scal * scal;
                phi(1, 0) += dphi * px * py * scal * scal;
            }
        }
    }
    
    // Apply symmetry factors
    // it brings us from DE/DX to J; we dont do it for Hessian
    phi(0, 1) *= 0.5;
    phi(1, 0) *= 0.5;
    
    return phi;
}

// UNIFORM INTERFACE: Calculate second derivatives as 4th order ITensor
itensor::ITensor TriangularLatticeCalculator::calculate_dseconderivative(const Eigen::Matrix2d& C,
                                                                        const std::function<double(double)>& dpot,
                                                                        const std::function<double(double)>& d2pot) {
    // For this implementation, we'll use a dummy pot function since we only need dpot and d2pot
    auto dummy_pot = [](double r) { return 0.0; };
    
    HessianComponents hess = calculate_hessian_components(C, dummy_pot, dpot, d2pot);
    return hessianComponentsToITensor(hess);
}

HessianComponents TriangularLatticeCalculator::calculate_dseconderivative_components(const Eigen::Matrix2d& C,
                                                              const std::function<double(double)>& dpot,
                                                              const std::function<double(double)>& d2pot) {
    auto dummy_pot = [](double r) { return 0.0; };
    return calculate_hessian_components(C, dummy_pot, dpot, d2pot);
}

// Private helper method: Calculate second derivatives (Hessian) of energy w.r.t. metric tensor components
HessianComponents TriangularLatticeCalculator::calculate_hessian_components(const Eigen::Matrix2d& C,
                                                                           const std::function<double(double)>& pot,
                                                                           const std::function<double(double)>& dpot,
                                                                           const std::function<double(double)>& d2pot) {
    HessianComponents hessian;
    double scale_4 = scal * scal * scal * scal; // (scal^4) factor for Hessian terms
    const auto [nmax0, nmax1] = compute_lattice_sum_bounds(C, rcut, scal, nb_atoms);
    
    // Loop over lattice points (adapted from square lattice for triangular geometry)
    for (int m = -nmax0; m <= nmax0; ++m) {
        for (int n = -nmax1; n <= nmax1; ++n) {
            // Skip the origin
            if (m == 0 && n == 0) continue;
            
            // Convert from lattice coordinates to Cartesian coordinates
            // For triangular lattice: px = m + 0.5*n, py = √3/2 * n
            double px = static_cast<double>(m) + 0.5 * static_cast<double>(n);
            double py = sqrt(3.)/2 * static_cast<double>(n); // √3/2

            // double px = m;
            // double py = n;


            // Calculate squared distance using metric tensor
            // double r2 = px * px * C(0,0) + py * py * C(1,1) + 2.0 * px * py * C(0,1);
            Eigen::Vector2d p(px, py);
            double r_squared = p.transpose() * C * p;
            if (!(r_squared > 1e-24)) continue;

            // Apply cutoff
            double r = std::sqrt(r_squared) * scal;
            if (r > rcut)
                continue;
            
            // Calculate potential derivatives
            double tempf  = 0.5 * dpot(r) / r;        // First derivative factor
            double tempf2 = 0.5 * d2pot(r) / r;     // Second derivative factor
            
            // Calculate geometric factors using triangular lattice coordinates
            double A = px * px * px * px*scale_4;        // px⁴
            double B = py * py * py * py*scale_4;        // py⁴  
            double C_geom = px * px * py * py*scale_4;   // px²py²
            double D = px * px * px * py*scale_4;        // px³py
            double E = py * py * py * px*scale_4;        // py³px
            
            // Calculate Hessian components (same formulas as square lattice)
            hessian.c11_c11 += 0.25 * tempf2 * A / r - 0.25 * tempf * A / (r * r);
            hessian.c22_c22 += 0.25 * tempf2 * B / r - 0.25 * tempf * B / (r * r);
            hessian.c12_c12 += tempf2 * C_geom / r - tempf * C_geom / (r * r);
            
            hessian.c11_c12 += 0.5 * tempf2 * D / r - 0.5 * tempf * D / (r * r);
            hessian.c22_c12 += 0.5 * tempf2 * E / r - 0.5 * tempf * E / (r * r);
            hessian.c11_c22 += 0.25 * tempf2 * C_geom / r - 0.25 * tempf * C_geom / (r * r);


			//using 2E + I= (C)
			//since it already divided by r;normally there is r^2 and r^3 see notes
            // hessian.c11_c11 += tempf2*A/r - tempf*A/(r*r);
            // hessian.c22_c22 += tempf2*B/r - tempf*B/(r*r);
            // hessian.c12_c12 += 4.0*(tempf2*C_geom/r - tempf*C_geom/(r*r));

            // hessian.c11_c12 += 2.0*(tempf2*D/r - tempf*D/(r*r));
            // hessian.c22_c12 += 2.0*(tempf2*E/r - tempf*E/(r*r));
            // hessian.c11_c22 += tempf2*C_geom/r - tempf*C_geom/(r*r);



        }
    }
    
    return hessian;
}

// Private helper method: Convert HessianComponents to 4th order ITensor
itensor::ITensor TriangularLatticeCalculator::hessianComponentsToITensor(const HessianComponents& hess) const {
    // Create indices for the 4th order tensor (i,j,k,l) where ∂²E/∂C_ij∂C_kl
    auto i = itensor::Index(2, "i");
    auto j = itensor::Index(2, "j");
    auto k = itensor::Index(2, "k");
    auto l = itensor::Index(2, "l");
    
    itensor::ITensor tensor(i, j, k, l);
    
    // Set tensor components based on Hessian components
    // Note: ITensor uses 1-based indexing
    tensor.set(i=1, j=1, k=1, l=1, hess.c11_c11);  // ∂²E/∂c₁₁²
    tensor.set(i=2, j=2, k=2, l=2, hess.c22_c22);  // ∂²E/∂c₂₂²
    tensor.set(i=1, j=2, k=1, l=2, hess.c12_c12);  // ∂²E/∂c₁₂²
    tensor.set(i=2, j=1, k=2, l=1, hess.c12_c12);  // ∂²E/∂c₂₁² (symmetry)
    tensor.set(i=1, j=2, k=2, l=1, hess.c12_c12);  // ∂²E/∂c₁₂∂c₂₁ (symmetry)
    tensor.set(i=2, j=1, k=1, l=2, hess.c12_c12);  // ∂²E/∂c₂₁∂c₁₂ (symmetry)
    
    // Mixed derivatives
    tensor.set(i=1, j=1, k=2, l=2, hess.c11_c22);  // ∂²E/∂c₁₁∂c₂₂
    tensor.set(i=2, j=2, k=1, l=1, hess.c11_c22);  // ∂²E/∂c₂₂∂c₁₁ (symmetry)
    
    tensor.set(i=1, j=1, k=1, l=2, hess.c11_c12);  // ∂²E/∂c₁₁∂c₁₂
    tensor.set(i=1, j=1, k=2, l=1, hess.c11_c12);  // ∂²E/∂c₁₁∂c₂₁ (symmetry)
    tensor.set(i=1, j=2, k=1, l=1, hess.c11_c12);  // ∂²E/∂c₁₂∂c₁₁ (symmetry)
    tensor.set(i=2, j=1, k=1, l=1, hess.c11_c12);  // ∂²E/∂c₂₁∂c₁₁ (symmetry)
    
    tensor.set(i=2, j=2, k=1, l=2, hess.c22_c12);  // ∂²E/∂c₂₂∂c₁₂
    tensor.set(i=2, j=2, k=2, l=1, hess.c22_c12);  // ∂²E/∂c₂₂∂c₂₁ (symmetry)
    tensor.set(i=1, j=2, k=2, l=2, hess.c22_c12);  // ∂²E/∂c₁₂∂c₂₂ (symmetry)
    tensor.set(i=2, j=1, k=2, l=2, hess.c22_c12);  // ∂²E/∂c₂₁∂c₂₂ (symmetry)
    
    return tensor;
}

// Calculate acoustic tensor components as 2x2 blocks
std::vector<Eigen::Matrix2d> TriangularLatticeCalculator::calculateAcousticTensorBlocks(const Eigen::Matrix2d& C,
                                                                                       const std::function<double(double)>& pot,
                                                                                       const std::function<double(double)>& dpot,
                                                                                       const std::function<double(double)>& d2pot) {
    HessianComponents hess = calculate_hessian_components(C, pot, dpot, d2pot);
    
    std::vector<Eigen::Matrix2d> blocks(4);
    
    // Block (0,0): ∂²E/∂c₁ᵢ∂c₁ⱼ
    blocks[0] << hess.c11_c11, hess.c11_c12,
                 hess.c11_c12, hess.c12_c12;
    
    // Block (0,1): ∂²E/∂c₁ᵢ∂c₂ⱼ  
    blocks[1] << hess.c11_c12, hess.c11_c22,
                 hess.c12_c12, hess.c22_c12;
    
    // Block (1,0): ∂²E/∂c₂ᵢ∂c₁ⱼ (should be transpose of block (0,1))
    blocks[2] << hess.c11_c12, hess.c12_c12,
                 hess.c11_c22, hess.c22_c12;
    
    // Block (1,1): ∂²E/∂c₂ᵢ∂c₂ⱼ
    blocks[3] << hess.c12_c12, hess.c22_c12,
                 hess.c22_c12, hess.c22_c22;
    
    return blocks;
}

// Helper method to get nearest neighbor distance in perfect lattice
double TriangularLatticeCalculator::getNearestNeighborDistance() const {
    return scal;
}

// Helper method to get area of unit cell
double TriangularLatticeCalculator::getUnitCellArea() const {
    return normalisation;
}