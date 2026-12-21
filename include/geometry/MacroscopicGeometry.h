#pragma once
#ifndef MACROSCOPIC_GEOMETRY_H
#define MACROSCOPIC_GEOMETRY_H

#include <string>
#include <vector>
#include <utility>
#include <Eigen/Dense>
#include "Point2D.h"
#include "DomainDimensions.h"

struct UserData;
class ElementTriangle2D;

enum class OuterDomainShapeType {
    Rectangle = 0,
    Dogbone = 1,
    Disk = 2,
    Polygon = 3
};

enum class CutoutShapeType {
    Circle = 0,
    Ellipse = 1,
    Rectangle = 2,
    EdgeNotch = 3,
    PreCrack = 4,
    Polygon = 5
};

struct GeometryCutout {
    std::string id = "cutout_1";
    CutoutShapeType type = CutoutShapeType::Circle;
    bool enabled = true;

    // Normalized center (cx, cy) in [0, 1] x [0, 1]
    double cx = 0.5;
    double cy = 0.5;

    // Normalized radii / half-dimensions
    // For Circle: radius r is scaled by min(Lx, Ly)
    // For Ellipse/Rectangle: rx is scaled by Lx, ry is scaled by Ly (width = 2*rx, height = 2*ry)
    double rx = 0.15;
    double ry = 0.15;
    double rotation_deg = 0.0;

    // EdgeNotch specific: edge = "left", "right", "top", "bottom"
    // cx or cy acts as position along edge, rx = depth, ry = half-width
    std::string notch_edge = "left";
    std::string notch_profile = "v_notch"; // "v_notch" or "u_notch"

    // PreCrack segment endpoints in normalized [0, 1]^2 coordinates & half-thickness
    double x1 = 0.0;
    double y1 = 0.5;
    double x2 = 0.35;
    double y2 = 0.5;
    double thickness = 0.015; // Normalized thickness

    // Polygon cutout vertices in normalized [0, 1]^2 coordinates
    std::vector<std::pair<double, double>> vertices;
};

enum class BoundaryRegionType {
    TopEdge = 0,
    BottomEdge = 1,
    LeftEdge = 2,
    RightEdge = 3,
    OuterPerimeter = 4,
    HoleSurfaces = 5,
    CustomBox = 6
};

enum class IndenterShapeType {
    Cylinder = 0,   // Spherical / Cylindrical 2D indenter
    FlatPunch = 1,  // Flat punch indenter
    Wedge = 2       // 2D Wedge / Berkovich cross-section
};

enum class IndenterContactMode {
    KinematicProjection = 0, // Option A: Hard projection onto indenter profile + Dirichlet constraint
    RepulsivePenalty = 1     // Option B: Smooth harmonic penalty potential
};

struct IndenterConfig {
    bool enabled = false;
    IndenterShapeType shape = IndenterShapeType::Cylinder;
    IndenterContactMode contact_mode = IndenterContactMode::KinematicProjection;

    // Normalized horizontal tip center in [0, 1]
    double cx = 0.50;

    // Radius in units of lattice spacing a_0 (e.g. 25.0)
    double radius_a0 = 25.0;

    // Maximum indentation stroke delta_max in units of a_0 (e.g. 5.0)
    double max_depth_a0 = 5.0;

    // Sub-surface cushion flag to prevent inverted elements (Option A)
    bool cushion_subsurface = true;
    double cushion_offset_a0 = 0.20;

    // Penalty stiffness k_c for Option B (energy units / a0^2)
    double penalty_stiffness = 100.0;

    // Wedge half-angle in degrees (for IndenterShapeType::Wedge)
    double wedge_half_angle_deg = 70.3;

    // Optional general ramp for Indent -> Scratch -> Retract/Unload protocols:
    // When use_depth_ramp is true, depth(alpha) = start_depth_a0 + alpha*(max_depth_a0 - start_depth_a0)
    // and tip center moves laterally by alpha * lateral_stroke_a0 (in units of a_0).
    bool use_depth_ramp = false;
    double start_depth_a0 = 0.0;
    double lateral_stroke_a0 = 0.0;

    // Cached physical parameters computed during bounds setup
    double physical_radius = 25.0;
    double physical_max_depth = 5.0;
    double physical_start_depth = 0.0;
    double physical_lateral_stroke = 0.0;
    double physical_cx = 50.0;
    double physical_y_top = 100.0;
    double physical_cushion_offset = 0.20;
};

enum class BoundaryConditionKind {
    FreeSurface = 0,            // Unconstrained DOF (natural traction-free boundary)
    FixedClamped = 1,           // Clamped u = 0 (or single-axis lock if lock_x/lock_y toggled)
    PrescribedDisplacement = 2, // Driven u(alpha) = alpha * (ux * L_ref, uy * L_ref)
    AffineDeformation = 3,      // Driven x(alpha) = F(alpha) * X_0
    RollerX = 4,                // Free ux, Fixed uy = 0 (horizontal slide / normal volume relaxation)
    RollerY = 5,                // Fixed ux = 0, Free uy (vertical slide)
    PrescribedTraction = 6,     // Dead-load nominal traction t(alpha) = alpha * t0 on the outer contour atoms (DOFs stay free)
    RigidForceGrip = 7          // Rigid grip x = X + U with total force alpha * (tx, ty) * L_face; U is solved for
};

struct BoundaryZoneRule {
    std::string id = "bc_1";
    BoundaryRegionType region = BoundaryRegionType::TopEdge;
    BoundaryConditionKind kind = BoundaryConditionKind::FreeSurface;
    bool enabled = true;

    // Grip thickness in units of equilibrium lattice spacing a_0
    double thickness_a0 = 2.0;

    // CustomBox bounds in normalized [0, 1]^2 coordinates
    double box_x_min = 0.0;
    double box_y_min = 0.0;
    double box_x_max = 1.0;
    double box_y_max = 0.1;

    // Prescribed displacement multipliers per unit alpha (scaled by Ly by default)
    double ux = 0.0;
    double uy = 1.0;

    // Per-axis DOF constraint locks for FixedClamped and PrescribedDisplacement
    bool lock_x = true;
    bool lock_y = true;

    // Affine mode: "simple_shear_x", "simple_shear_y", "uniaxial_y", "uniaxial_x", "pure_shear", "biaxial",
    // "bending", "k_field_mode1", "k_field_mode2", "combined_shear_normal"
    std::string affine_mode = "simple_shear_x";
    // Ratio for combined_shear_normal (eyy / gxy) or effective Poisson ratio for bending/k_field
    double normal_ratio = 0.0;

    // PrescribedTraction: "cartesian" (t0 = (tx, ty)), "radial_outward" / "radial_inward" (unit normal
    // traction away from / toward the contour's pivot), "circumferential_shear" (unit tangential traction)
    std::string traction_mode = "cartesian";
    double tx = 0.0;
    double ty = 1.0;
};

enum class MicrostructureMode {
    SingleCrystal = 0,
    Bicrystal = 1,
    VoronoiPolycrystal = 2,
    PeriodicDislocations = 3,
    SubgrainNetwork = 4
};

struct SeededDislocation {
    int id = 0;
    int glide_plane_row = 25; // Horizontal slip plane between row j and j+1: y_k = (glide_plane_row + 0.5) * h_y
    double x_frac = 0.50;     // Normalized horizontal core coordinate in (0, 1): x_k = x_frac * Lx
    int burgers_sign = 1;     // +1 for b = (+a0, 0), -1 for b = (-a0, 0)
    bool enabled = true;
};

enum class SeamOverlapResolution {
    MergeMidpoint = 0, // Replace close cross-grain pair (r_ij < d_min * a0) with midpoint
    DeleteSecond = 1   // Keep lower grain_id atom, remove higher grain_id atom
};

struct VoronoiGrainSeed {
    int id = 0;
    double cx = 0.5;        // Normalized [0, 1] x-coordinate
    double cy = 0.5;        // Normalized [0, 1] y-coordinate
    double theta_deg = 0.0; // Crystal lattice orientation in degrees
};

struct MicrostructureConfig {
    MicrostructureMode mode = MicrostructureMode::SingleCrystal;
    SeamOverlapResolution seam_resolution = SeamOverlapResolution::MergeMidpoint;
    double min_seam_distance_a0 = 0.55; // Minimum interatomic spacing across GB seam in units of a_0
    double max_gb_edge_a0 = 2.60;       // Max allowed element edge length across GB / interior (in units of a_0)
    bool pre_relax_gb = true;           // Stage 1: Relax grain boundaries with GB-Frame Roller BCs at alpha = 0 before loading
    bool relax_only = false;            // Stop cleanly after Stage 1 (alpha = 0) equilibration and GB energy logging
    bool reanchor_ref_after_relax = true; // Re-anchor X_0 <- x_eq(alpha = 0) before Stage 2 loading
    int max_relax_remesh_passes = 5;    // Max L-BFGS + Delaunay core reconstruction passes during Stage 1
    std::string loading_bc_preset = "x_grips_y_roller"; // Stage 2 Loading BCs: "x_grips_y_roller", "affine_from_relaxed", "y_grips_x_roller", "keep_studio"
    std::string stage2_load_type = "shear_parallel_gb"; // Stage 2 Load Direction: "shear_parallel_gb", "tension_normal_x", "compression_normal_x", "shear_horizontal", "tension_vertical_y", "compression_vertical_y"

    // Bicrystal parameters (Method A)
    double gb_cx = 0.50;        // Normalized point on GB plane
    double gb_cy = 0.50;
    double gb_angle_deg = 0.0;  // 0 deg = vertical GB (x = cx), 90 deg = horizontal GB (y = cy)
    double theta1_deg = -15.0;  // Grain 1 orientation (degrees)
    double theta2_deg = +15.0;  // Grain 2 orientation (degrees)
    double gb_normal_gap_a0 = 0.0;       // Normal separation δ_⊥ between Grain 1 and Grain 2 (in units of a_0)
    double gb_tangential_shift_a0 = 0.0; // Relative tangential shift δ_∥ along GB plane (in units of a_0)
    bool auto_scan_gb_shift = false;     // Stage 1: automatically scan δ_∥ and pick minimum γ_GB(Interior)
    int gb_shift_scan_steps = 9;         // Number of candidate δ_∥ trial shifts when auto_scan_gb_shift is enabled

    // 2D Voronoi Polycrystal parameters (Method C)
    int num_grains = 6;
    int random_seed = 42;
    double theta_min_deg = -30.0;
    double theta_max_deg = +30.0;
    double min_misorientation_deg = 0.0; // Redraw a grain's theta if it lies within this angle of a neighbouring grain (0 = off)
    bool voronoi_periodic = false;       // Periodic (T^2 torus) Voronoi tessellation: no free surfaces, all DOFs free
    std::vector<VoronoiGrainSeed> seeds;

    // Multi-Plane Single-Dislocation Periodic Setup (2M active glide planes, 1 dislocation per plane, sum(b) = 0)
    int dislocation_pair_count = 2;              // M pairs -> 2M active glide planes
    std::string dislocation_layout = "alternating_random_x"; // "alternating_staggered", "alternating_random_x", "random_planes_random_signs", "custom"
    int min_plane_spacing_rows = 6;              // Minimum vertical spacing between active glide planes (in lattice rows)
    double dislocation_core_radius_a0 = 0.8;     // Core regularization radius r_0 / a_0 for Stroh/Volterra initialization
    bool bound_strip_excess = true;              // Keep |n_strip(j)| <= 1 (alternating +b / -b across sorted glide planes)
    bool enforce_periodic_bc = true;             // Enforce full 2D periodic boundary conditions (T^2 torus)
    std::vector<SeededDislocation> dislocations; // Explicit list of seeded glide-plane dislocations

    // Hallberg et al. (2026) Fig. 1a/1b CSL Subgrain Network parameters
    bool subgrain_with_hagb = true;              // true = Fig. 1a (Sigma-13 HAGB frame), false = Fig. 1b (LAGB-only frame)
    int subgrain_csl_m = 0;                      // 0 = auto: (3,1) Sigma-13 27.8 deg triangular, (5,1) Sigma-13 22.6 deg square
    int subgrain_csl_n = 0;
    double subgrain_frame_frac_x = 0.14;         // Total vertical Grain 1 framing width fraction of Lx
    double subgrain_frame_frac_y = 0.14;         // Total horizontal Grain 2 framing height fraction of Ly
    int subgrain_hex_nx = 3;                     // Subgrain grid columns inside [x0, x1]
    int subgrain_hex_ny = 3;                     // Subgrain grid rows inside [y0, y1]
    double subgrain_misorientation_deg = 2.5;    // Random subgrain tilt offset in [-delta, +delta] relative to Grain 2
    int subgrain_interior_patches = 6;           // Rotated circular interior dislocation patches per subgrain
    double subgrain_patch_radius_a0 = 3.0;       // Patch radius in units of a_0
    double subgrain_patch_angle_deg = 2.5;       // Patch rotation magnitude relative to host subgrain
};

// Deterministic Voronoi seed layout shared with the LatticeLauncher GUI (VoronoiGrainSeedModel.regenerateSeeds):
// identical LCG stream, stratified jitter, margins and rounding, so a JSON without explicit seeds
// reproduces the layout the GUI shows for the same (num_grains, random_seed, theta range).
// aspect = Lx / Ly is used only for the neighbour test of min_misorientation_deg.
std::vector<VoronoiGrainSeed> generateVoronoiSeeds(const MicrostructureConfig& micro, double aspect, bool periodic,
                                                   double symmetry_deg);

// Symmetry-reduced misorientation |theta_a - theta_b| modulo the lattice rotation symmetry (60 or 90 deg)
double latticeMisorientationDeg(double theta_a_deg, double theta_b_deg, double symmetry_deg);

// Pairs (i < j) of Voronoi cells sharing an edge, from a sampled ownership grid in physical aspect
std::vector<std::pair<int, int>> voronoiNeighbourPairs(const std::vector<VoronoiGrainSeed>& seeds,
                                                       double aspect, bool periodic, int samples = 160);

// Periodic Voronoi: index of a grain whose cell reaches its own periodic image (self-contact), or -1
// (a separating grain thinner than min_gap is treated as contact, since the seam filter would erase it)
int findSelfContactingVoronoiCell(const std::vector<VoronoiGrainSeed>& seeds, double size_x, double size_y,
                                  double min_gap);

struct MacroscopicGeometryConfig {
    bool enabled = false;
    std::string preset_name = "custom";

    // Outer domain shape parameters
    OuterDomainShapeType outer_shape = OuterDomainShapeType::Rectangle;
    double dogbone_gauge_width = 0.50;   // Ratio of central gauge width to Lx
    double dogbone_gauge_length = 0.44;  // Ratio of central straight gauge length to Ly
    double dogbone_fillet_radius = 0.12; // Normalized fillet transition radius
    double disk_radius = 0.48;           // Normalized radius in units of min(Lx, Ly)
    std::vector<std::pair<double, double>> outer_polygon;

    // Cutouts (holes, slots, notches, cracks)
    std::vector<GeometryCutout> cutouts;

    // Boundary condition rules for Stage 2 Loading (or single-stage runs)
    std::vector<BoundaryZoneRule> boundary_rules;

    // Boundary condition rules for Stage 1 Relaxation (alpha = 0 equilibration)
    std::vector<BoundaryZoneRule> stage1_boundary_rules;

    // Nanoindenter Contact Tool configuration
    IndenterConfig indenter;

    // Microstructure configuration (SingleCrystal, Bicrystal, VoronoiPolycrystal, PeriodicDislocations)
    MicrostructureConfig microstructure;

    // Primary macroscopic stress component to log in Stress-Strain curves:
    // "auto", "sigma_xy", "sigma_yy", "sigma_xx", "von_mises", "hydrostatic", "indentation_load"
    std::string primary_stress_component = "auto";

    // Cached physical bounding box of the uncarved reference crystal
    double x_min = 0.0;
    double y_min = 0.0;
    double Lx = 100.0;
    double Ly = 100.0;
    double a0 = 1.0;

    // Cached physical bounding box of the carved solid crystal
    double carved_x_min = 0.0;
    double carved_x_max = 100.0;
    double carved_y_min = 0.0;
    double carved_y_max = 100.0;

    bool isPeriodicMicrostructure() const {
        return (microstructure.mode == MicrostructureMode::PeriodicDislocations && microstructure.enforce_periodic_bc) ||
               (microstructure.mode == MicrostructureMode::VoronoiPolycrystal && microstructure.voronoi_periodic) ||
               (microstructure.mode == MicrostructureMode::SubgrainNetwork);
    }

    // Load from JSON file
    static bool loadFromJSON(const std::string& filepath, MacroscopicGeometryConfig& out_config);

    // Generate multi-grain (Bicrystal, 2D Voronoi Polycrystal, or Periodic Dislocation Array) lattice points
    std::pair<std::vector<Point2D>, DomainDimensions> generateMicrostructureLattice(
        const std::string& lattice_type,
        int nx, int ny,
        double lattice_a0,
        double fallback_theta_deg = 0.0,
        int potential_mode = 3);

    // Generate 2D periodic crystal with 2M active glide planes (strictly 1 dislocation per glide plane, sum(b) = 0)
    std::pair<std::vector<Point2D>, DomainDimensions> generatePeriodicDislocationLattice(
        const std::string& lattice_type,
        int nx, int ny,
        double lattice_a0,
        int potential_mode = 3);

    // Initialize bounding box from uncarved reference crystal
    void setPhysicalBoundsFromPoints(const std::vector<Point2D>& raw_points, double lattice_a0);

    // Test if a physical point (x, y) is inside the macroscopic solid (inside outer shape & outside cutouts)
    bool isPointInsideSolid(double x, double y) const;

    // Test if a physical point (x, y) is inside any active cutout (expanded by optional margin)
    bool isPointNearCutout(double x, double y, double margin_phys) const;
    // Index of the first enabled cutout within margin_phys of (x, y), or -1
    int findCutoutNear(double x, double y, double margin_phys) const;
    // Physical pivot of a cutout: centre (circle/ellipse/rectangle), vertex average (polygon),
    // segment midpoint (pre-crack); the specimen centre for edge notches or idx = -1
    Eigen::Vector2d cutoutPivot(int idx) const;

    // Test if a triangle (p0, p1, p2) in reference/initial space should be rejected
    // (centroid or edge midpoint outside solid, or edge crosses a pre-crack slit)
    bool shouldRejectTriangle(const Eigen::Vector2d& p0,
                              const Eigen::Vector2d& p1,
                              const Eigen::Vector2d& p2) const;

    // Carve lattice points: retains only points inside solid
    std::vector<Point2D> carveLatticePoints(const std::vector<Point2D>& raw_points, double lattice_a0);

    // Classify surviving nodes and build DOF mappings + per-node BC roles and velocity vectors
    // bc_role:
    //   0 = Free (interior or traction-free surface)
    //   1 = Fixed (ux = 0, uy = 0)
    //   2 = Driven (ux(alpha), uy(alpha))
    //   3 = X-Constrained / Y-Free (RollerY or partial X lock: ux(alpha) prescribed/0, uy free)
    //   4 = Y-Constrained / X-Free (RollerX or partial Y lock: ux free, uy(alpha) prescribed/0)
    mutable std::vector<int> cached_node_bc_role;
    mutable bool has_partial_dof_constraints = false;
    // Nodes driven by a torsion (circumferential_shear) rule follow an exact rigid rotation
    // x = X_c + R(alpha) (X - X_c) about their pivot instead of the linearized X + alpha * v.
    mutable std::vector<char> cached_node_rotation_driven;
    mutable std::vector<Eigen::Vector2d> cached_node_rotation_pivot;
    // Nodes driven by finite-rotation pure bending ("bending_finite") follow the exact circular-arc
    // neutral-axis map (zero membrane stretch) with rigidly rotated end cross-sections.
    mutable std::vector<char> cached_node_bending_finite;
    bool hasTorsionDrivenNodes() const;
    // Torque exerted on the torsion-driven rim nodes, T = sum (x - X_c) x f (z-component)
    double computeRimTorque(const UserData* userData, const std::vector<Point2D>& current_points) const;

    // Dead-load tractions (PrescribedTraction rules). Membership is set by buildBoundaryDOFs; nodal
    // reference forces f0 are assembled from boundary-edge shares by finalizeBoundaryTractions once
    // the reference mesh exists. External work potential: -alpha * sum_i f0_i . (x_i - X_i).
    mutable std::vector<std::vector<char>> cached_traction_membership; // [rule][node]
    mutable std::vector<int> cached_traction_rule_index;               // rule index into boundary_rules
    mutable std::vector<Eigen::Vector2d> cached_node_ext_force_unit;   // f0_i (zero when not loaded)
    mutable std::vector<Eigen::Vector2d> cached_node_ext_force_ref;    // X_i used by the work term
    mutable bool has_external_tractions = false;
    mutable bool traction_anchor_active = false;
    mutable double cached_reference_solid_area = 0.0;
    bool hasTractionRules() const;
    bool hasExternalTractionForces() const { return enabled && has_external_tractions; }

    // Rigid force grips (RigidForceGrip rules): all gripped atoms share one displacement U, solved for
    // inside relax_configuration with Pi = E_el - alpha * F0 . U. A loaded component of U is always free;
    // an unloaded one is held at its current value when lock_x / lock_y is set, else it slides freely.
    struct ForceGrip {
        int rule_index = -1;
        std::vector<int> nodes;
        Eigen::Vector2d F0 = Eigen::Vector2d::Zero(); // total force per unit alpha, (tx, ty) * L_face
        bool free_x = true;
        bool free_y = true;
        double face_length = 0.0;
    };
    mutable std::vector<ForceGrip> cached_force_grips;
    mutable std::vector<int> cached_node_grip; // grip index per node, or -1
    bool hasForceGrips() const { return enabled && !cached_force_grips.empty(); }
    bool hasForceControl() const { return hasExternalTractionForces() || hasForceGrips(); }
    bool isGripNode(size_t node) const {
        return node < cached_node_grip.size() && cached_node_grip[node] >= 0;
    }
    // U of grip g, read from its first atom: x - X (X = reference used by the work terms)
    Eigen::Vector2d gripDisplacement(int g, const std::vector<Point2D>& points) const;
    void setGripPositions(int g, const Eigen::Vector2d& U, std::vector<Point2D>& points) const;
    // Assemble f0 from the reference mesh; checks force/torque balance. Returns false when the load
    // is unbalanced and nothing but the isostatic anchor holds the specimen (run must be refused).
    bool finalizeBoundaryTractions(const std::vector<Point2D>& reference_points,
                                   const std::vector<ElementTriangle2D>& elements) const;
    double computeExternalForcePotential(const std::vector<Point2D>& points, double alpha) const;
    double accumulateExternalForcePotential(const alglib::real_1d_array& x,
                                            const std::vector<std::pair<int, int>>& interior_mapping,
                                            alglib::real_1d_array& grad,
                                            double alpha) const;
    // Work-conjugate strain of the dead load: sum_i f0_i . (x_i - X_i) / A_solid
    double computeTractionConjugateStrain(const std::vector<Point2D>& points) const;
    // Limit-load guard for force control: largest nodal displacement since the start of the load step
    mutable std::vector<Eigen::Vector2d> runaway_reference_points;
    mutable double runaway_limit = 0.0; // <= 0: guard off (strain control)
    void setRunawayReference(const std::vector<Point2D>& points, double limit) const;
    double maxDisplacementSinceStepStart(const std::vector<Point2D>& points) const;
    bool exceedsRunawayLimit(const std::vector<Point2D>& points) const {
        return runaway_limit > 0.0 && maxDisplacementSinceStepStart(points) > runaway_limit;
    }

    bool hasPartialDOFConstraints() const { return enabled && has_partial_dof_constraints; }
    bool isNodeXConstrained(int node_idx) const {
        return (node_idx >= 0 && node_idx < static_cast<int>(cached_node_bc_role.size())) &&
               (cached_node_bc_role[node_idx] == 1 || cached_node_bc_role[node_idx] == 2 || cached_node_bc_role[node_idx] == 3);
    }
    bool isNodeYConstrained(int node_idx) const {
        return (node_idx >= 0 && node_idx < static_cast<int>(cached_node_bc_role.size())) &&
               (cached_node_bc_role[node_idx] == 1 || cached_node_bc_role[node_idx] == 2 || cached_node_bc_role[node_idx] == 4);
    }
    void zeroConstrainedComponentGradients(
        const std::vector<std::pair<int, int>>& interior_mapping,
        alglib::real_1d_array& grad) const;

    void buildBoundaryDOFs(
        const std::vector<Point2D>& carved_points,
        std::vector<std::pair<int, int>>& interior_mapping,
        std::vector<std::pair<int, int>>& full_mapping,
        std::vector<int>& node_bc_role,
        std::vector<Eigen::Vector2d>& node_bc_velocity) const;

    // Build Stage 1 (alpha = 0) relaxation boundary rules (GB-Frame Roller for Bicrystals)
    std::vector<BoundaryZoneRule> buildStage1RelaxationRules() const;

    // Candidate tangential shifts δ_∥ (in units of a_0) for Stage-1 global GB energy minimization
    std::vector<double> computeTangentialShiftCandidates(const std::string& lattice_type) const;

    // Build Stage 2 (alpha > 0) loading boundary rules from loading_bc_preset (or keep studio rules)
    std::vector<BoundaryZoneRule> buildStage2LoadingRules(const std::string& fallback_affine_mode = "simple_shear_x") const;

    // Apply load step alpha to points (updates Fixed and Driven nodes exactly,
    // and applies a smooth predictor increment to Free nodes)
    void applyLoadStep(
        std::vector<Point2D>& current_points,
        const std::vector<Point2D>& points_ref,
        const std::vector<int>& node_bc_role,
        const std::vector<Eigen::Vector2d>& node_bc_velocity,
        double alpha,
        double dalpha,
        bool is_first_step,
        unsigned int seed = 42,
        double noise_level = 0.0) const;

    // Compute approximate macroscopic F_ext(alpha) for DefectAnalysis & reference frame
    Eigen::Matrix2d computeMacroscopicF(double alpha) const;
    Eigen::Vector2d computeAffineOrigin() const;

    // Extract the conjugate scalar stress component for logging and avalanche detection
    double computeBendingMoment(const UserData* userData,
                                const std::vector<Point2D>& current_points) const;
    double extractPrimaryStress(const Eigen::Matrix2d& stress_tensor,
                                const std::vector<Point2D>* current_points = nullptr,
                                double alpha = 0.0,
                                const UserData* userData = nullptr,
                                const std::vector<int>* contact_atoms = nullptr) const;

    struct IndenterPointContact {
        bool in_contact = false;
        double penetration = 0.0;
        Eigen::Vector2d surface_point = Eigen::Vector2d::Zero();
        Eigen::Vector2d normal = Eigen::Vector2d(0.0, -1.0); // Outward from indenter into substrate
        Eigen::Matrix2d hessian = Eigen::Matrix2d::Zero();   // 2x2 nodal Hessian of penalty energy
    };

    // Nanoindenter contact helpers
    bool isIndenterActive() const { return enabled && indenter.enabled; }
    void setupIndenterBounds(double lattice_a0, const std::vector<Point2D>* carved_points = nullptr);
    Eigen::Vector2d getIndenterPosition(double alpha) const;
    IndenterPointContact evaluateIndenterContact(const Eigen::Vector2d& p,
                                                 double alpha,
                                                 double extra_margin = 0.0) const;
    double computeIndenterPenaltyEnergy(const std::vector<Point2D>& points, double alpha) const;
    double accumulateIndenterPenalty(const alglib::real_1d_array& x,
                                     const std::vector<std::pair<int, int>>& interior_mapping,
                                     alglib::real_1d_array& grad,
                                     double alpha) const;
    double computeIndenterVerticalForce(const std::vector<Point2D>& points, double alpha) const;
    void updateIndenterContactKinematics(std::vector<Point2D>& current_points,
                                        const std::vector<Point2D>& points_ref,
                                        const std::vector<int>& baseline_bc_role,
                                        std::vector<int>& node_bc_role,
                                        std::vector<int>& out_contact_atoms,
                                        double alpha) const;
    void rebuildBoundaryDOFs(const std::vector<int>& node_bc_role,
                             std::vector<std::pair<int, int>>& interior_mapping,
                             std::vector<std::pair<int, int>>& full_mapping) const;
    double computeKinematicContactForce(const UserData* userData,
                                        const std::vector<int>& contact_atoms) const;
};

#endif // MACROSCOPIC_GEOMETRY_H
