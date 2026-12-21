import Foundation

public enum SchemeTemplates {
    public static var allTemplates: [WorkflowScheme] {
        [
            pbcSimpleShear(),
            cyclicBauschinger(),
            bicrystalRelaxShearEigen(),
            nanoindentationLoadUnload(),
            volterraPeierlsCycle(),
            crackTipKField(),
            prestrainedNotchTension(),
            pureBendingFiniteArc(),
            microCantileverBending(),
            threePointBending(),
            momentControlledPureBending(),
            hallbergSubgrainRecovery(),
            periodicPolycrystalAnneal(),
            deformAnnealReload()
        ]
    }

    public static func pbcSimpleShear() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 40; spec.ny = 40
        spec.latticeSymmetry = .square
        spec.potentialMode = .zanzotto
        spec.beta = -0.25; spec.bulkK = 5.0
        spec.boundaryRegime = .periodic

        return WorkflowScheme(
            name: "PBC Simple Shear + Avalanches",
            notes: "Periodic crystal sheared past yield with adaptive Delaunay remeshing.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Simple Shear (0 → 0.25)",
                    kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.25, stepSize: 0.002, enableRemeshing: true, noiseLevel: 0.04))
                )
            ]
        )
    }

    public static func cyclicBauschinger() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 32; spec.ny = 32
        spec.latticeSymmetry = .square
        spec.potentialMode = .zanzotto
        spec.boundaryRegime = .periodic

        return WorkflowScheme(
            name: "Cyclic Hysteresis (Bauschinger)",
            notes: "Forward shear past yield, reverse unloading, and negative shear on the same deformed crystal.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Forward Shear (0 → +0.18)",
                    kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.18, stepSize: 0.002, enableRemeshing: true, noiseLevel: 0.02))
                ),
                WorkflowStage(
                    name: "Reverse Shear (+0.18 → −0.18)",
                    kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.18, alphaEnd: -0.18, stepSize: -0.002, enableRemeshing: true, noiseLevel: 0.0)),
                    handoff: StageHandoffPolicy(usePreviousCheckpoint: true, reanchorReference: false, resetPlasticMemory: false)
                )
            ]
        )
    }

    public static func bicrystalRelaxShearEigen() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 40; spec.ny = 40
        spec.boundaryRegime = .finite
        spec.geometry.enabled = true
        spec.geometry.microstructure.mode = .bicrystal
        spec.geometry.microstructure.theta1_deg = -15
        spec.geometry.microstructure.theta2_deg = 15
        spec.geometry.microstructure.gb_angle_deg = 0
        spec.geometry.microstructure.pre_relax_gb = true

        return WorkflowScheme(
            name: "Bicrystal: Relax → Shear → Eigenmodes",
            notes: "Equilibrates the grain boundary at zero load, shears parallel to the GB, and computes tangent stiffness soft modes.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Equilibrate GB (α = 0)",
                    kind: .equilibrateRelax(RelaxStageConfig(useZeroStressPBC: false, maxRemeshPasses: 5, enableRemeshing: true))
                ),
                WorkflowStage(
                    name: "Shear Along GB (0 → 0.16)",
                    kind: .strainLoad(StrainLoadStageConfig(
                        alphaStart: 0.0, alphaEnd: 0.16, stepSize: 0.002, enableRemeshing: true, noiseLevel: 0.01,
                        useCustomBCs: true, affineMode: "simple_shear_x",
                        boundaryRules: [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .affine, thickness_a0: 2.0, affine_mode: "simple_shear_x")
                        ]
                    ))
                ),
                WorkflowStage(
                    name: "Tangent Stiffness Eigenmodes",
                    kind: .stiffnessSpectrum(StiffnessStageConfig(evaluateOnUpstreamCheckpoint: true, singleAlphaOnly: true))
                )
            ]
        )
    }

    public static func nanoindentationLoadUnload() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 48; spec.ny = 32
        spec.boundaryRegime = .finite
        spec.geometry.enabled = true

        return WorkflowScheme(
            name: "Nanoindentation: Load → Scratch → Unload",
            notes: "Indents a free surface, scratches laterally at fixed depth, and retracts to measure unloading stiffness and residual imprint.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Indent (0 → 3.5 a₀)",
                    kind: .nanoindentation(IndenterStageConfig(shape: .cylinder, contactMode: .kinematic, cx: 0.45, radiusA0: 12.0, startDepthA0: 0.0, endDepthA0: 3.5, lateralStrokeA0: 0.0, steps: 20))
                ),
                WorkflowStage(
                    name: "Lateral Scratch (Δx = +4 a₀)",
                    kind: .nanoindentation(IndenterStageConfig(shape: .cylinder, contactMode: .kinematic, cx: 0.45, radiusA0: 12.0, startDepthA0: 3.5, endDepthA0: 3.5, lateralStrokeA0: 4.0, steps: 16)),
                    handoff: StageHandoffPolicy(usePreviousCheckpoint: true, reanchorReference: false, resetPlasticMemory: false)
                ),
                WorkflowStage(
                    name: "Unload / Retract (3.5 → 0 a₀)",
                    kind: .nanoindentation(IndenterStageConfig(shape: .cylinder, contactMode: .kinematic, cx: 0.45 + 4.0 / Double(spec.nx - 1), radiusA0: 12.0, startDepthA0: 3.5, endDepthA0: 0.0, lateralStrokeA0: 0.0, steps: 15)),
                    handoff: StageHandoffPolicy(usePreviousCheckpoint: true, reanchorReference: false, resetPlasticMemory: false)
                )
            ]
        )
    }

    public static func volterraPeierlsCycle() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 50; spec.ny = 50
        spec.latticeSymmetry = .triangular
        spec.potentialMode = .zanzotto
        spec.boundaryRegime = .finite

        return WorkflowScheme(
            name: "Volterra Single Dislocation Peierls Cycle",
            notes: "Relaxes a single edge dislocation in a cylinder and executes a stress-controlled forward/reverse Peierls cycle.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Peierls Cycle (τ control)",
                    kind: .volterraPeierls(VolterraStageConfig(rFreeA0: 20.0, enableRemeshing: false, loadMode: .stress, alphaStart: 0.0, alphaEnd: 0.08, stepSize: 0.002, coreShiftB: 0.5, cycleAmplitudeB: 2.0))
                )
            ]
        )
    }

    public static func crackTipKField() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 48; spec.ny = 48
        spec.boundaryRegime = .finite
        spec.geometry.enabled = true
        spec.geometry.cutouts = [
            GeometryCutoutItem(id: "crack_1", type: .preCrack, enabled: true, x1: 0.0, y1: 0.5, x2: 0.38, y2: 0.5, thickness: 0.02)
        ]

        return WorkflowScheme(
            name: "Crack-Tip Mode-I K-Field Loading",
            notes: "Applies the asymptotic 2D Williams Mode-I displacement field on the outer perimeter around a pre-crack tip.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Mode-I K-Field Ramp",
                    kind: .strainLoad(StrainLoadStageConfig(
                        alphaStart: 0.0, alphaEnd: 0.08, stepSize: 0.002, enableRemeshing: true, noiseLevel: 0.0,
                        useCustomBCs: true, affineMode: "k_field_mode1", normalRatio: 0.30, primaryStressComponent: "sigma_yy",
                        boundaryRules: [
                            BoundaryZoneRuleModel(region: .outerPerimeter, kind: .affine, thickness_a0: 2.0, affine_mode: "k_field_mode1", normal_ratio: 0.30)
                        ]
                    ))
                ),
                WorkflowStage(
                    name: "Crack-Tip Soft Modes",
                    kind: .stiffnessSpectrum(StiffnessStageConfig(evaluateOnUpstreamCheckpoint: true, singleAlphaOnly: true))
                )
            ]
        )
    }

    public static func prestrainedNotchTension() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 36; spec.ny = 36
        spec.latticeSymmetry = .square
        spec.potentialMode = .zanzotto
        spec.boundaryRegime = .periodic

        return WorkflowScheme(
            name: "Pre-Strained Crystal → Recarve Hole → Tension",
            notes: "Shears a periodic crystal, carves a circular hole out of the deformed state mid-pipeline, then loads in uniaxial tension.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Pre-Shear PBC (0 → 0.06)",
                    kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.06, stepSize: 0.005, enableRemeshing: true, noiseLevel: 0.01))
                ),
                WorkflowStage(
                    name: "Carve Circular Hole",
                    kind: .geometrySurgery(SurgeryStageConfig(
                        cutout: GeometryCutoutItem(id: "hole_1", type: .circle, enabled: true, cx: 0.5, cy: 0.5, rx: 0.16, ry: 0.16),
                        outerShape: .rectangle,
                        relaxAfterCarve: true,
                        boundaryRules: [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .fixed, thickness_a0: 2.0)
                        ]
                    ))
                ),
                WorkflowStage(
                    name: "Uniaxial Y Tension (0 → 0.12)",
                    kind: .strainLoad(StrainLoadStageConfig(
                        alphaStart: 0.0, alphaEnd: 0.12, stepSize: 0.003, enableRemeshing: true, noiseLevel: 0.0,
                        useCustomBCs: true, affineMode: "uniaxial_y", primaryStressComponent: "sigma_yy",
                        boundaryRules: [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .affine, thickness_a0: 2.0, affine_mode: "uniaxial_y")
                        ]
                    ))
                )
            ]
        )
    }

    public static func pureBendingFiniteArc() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 60; spec.ny = 24
        spec.latticeSymmetry = .square
        spec.potentialMode = .zanzotto
        spec.beta = -0.25; spec.bulkK = 5.0
        spec.boundaryRegime = .finite
        spec.geometry.enabled = true
        spec.geometry.outer_shape = .rectangle
        spec.geometry.primary_stress_component = "bending_moment"
        let rules = [
            BoundaryZoneRuleModel(region: .left, kind: .affine, thickness_a0: 2.0, affine_mode: "bending_finite"),
            BoundaryZoneRuleModel(region: .right, kind: .affine, thickness_a0: 2.0, affine_mode: "bending_finite")
        ]
        spec.geometry.boundary_rules = rules

        return WorkflowScheme(
            name: "Pure Bending (Finite-Rotation Arc)",
            notes: "60×24 finite beam with rigidly rotating left/right end planes and traction-free top/bottom surfaces for GND plasticity without membrane tension.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Finite-Arc Bending (0 → 0.18)",
                    kind: .strainLoad(StrainLoadStageConfig(
                        alphaStart: 0.0, alphaEnd: 0.18, stepSize: 0.005, enableRemeshing: true, noiseLevel: 0.0,
                        useCustomBCs: true, affineMode: "bending_finite", primaryStressComponent: "bending_moment",
                        boundaryRules: rules
                    ))
                )
            ]
        )
    }

    public static func microCantileverBending() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 60; spec.ny = 24
        spec.latticeSymmetry = .square
        spec.potentialMode = .zanzotto
        spec.beta = -0.25; spec.bulkK = 5.0
        spec.boundaryRegime = .finite
        spec.geometry.enabled = true
        spec.geometry.outer_shape = .rectangle
        let rules = [
            BoundaryZoneRuleModel(region: .left, kind: .fixed, thickness_a0: 2.0),
            BoundaryZoneRuleModel(region: .right, kind: .prescribed, thickness_a0: 2.0, ux: 0.0, uy: -1.0, lock_x: false, lock_y: true)
        ]
        spec.geometry.boundary_rules = rules

        return WorkflowScheme(
            name: "Micro-Cantilever Bending",
            notes: "60×24 finite cantilever clamped on the left and deflected downward on the right (ux free) with traction-free top and bottom faces.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Cantilever Deflection (0 → 0.20)",
                    kind: .strainLoad(StrainLoadStageConfig(
                        alphaStart: 0.0, alphaEnd: 0.20, stepSize: 0.005, enableRemeshing: true, noiseLevel: 0.0,
                        useCustomBCs: true, affineMode: "simple_shear_x", primaryStressComponent: "sigma_xx",
                        boundaryRules: rules
                    ))
                )
            ]
        )
    }

    public static func threePointBending() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 60; spec.ny = 24
        spec.latticeSymmetry = .square
        spec.potentialMode = .zanzotto
        spec.beta = -0.25; spec.bulkK = 5.0
        spec.boundaryRegime = .finite
        spec.geometry.enabled = true
        spec.geometry.outer_shape = .rectangle
        let supports = [
            BoundaryZoneRuleModel(region: .customBox, kind: .fixed, thickness_a0: 1.5,
                                  box_x_min: 0.04, box_y_min: 0.0, box_x_max: 0.12, box_y_max: 0.10),
            BoundaryZoneRuleModel(region: .customBox, kind: .rollerX, thickness_a0: 1.5,
                                  box_x_min: 0.88, box_y_min: 0.0, box_x_max: 0.96, box_y_max: 0.10)
        ]
        spec.geometry.boundary_rules = supports

        return WorkflowScheme(
            name: "3-Point Bending (Pin + Roller + Punch)",
            notes: "60×24 simply supported beam on a bottom-left fixed pin and bottom-right rollerX, loaded at midspan by a cylindrical punch.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Midspan Punch (0 → 4 a₀)",
                    kind: .nanoindentation(IndenterStageConfig(
                        shape: .cylinder, contactMode: .kinematic, cx: 0.50, radiusA0: 6.0,
                        startDepthA0: 0.0, endDepthA0: 4.0, lateralStrokeA0: 0.0, steps: 25,
                        enableRemeshing: true, useCustomBoundaryRules: true, boundaryRules: supports
                    ))
                )
            ]
        )
    }

    public static func momentControlledPureBending() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 60; spec.ny = 24
        spec.latticeSymmetry = .square
        spec.potentialMode = .zanzotto
        spec.beta = -0.25; spec.bulkK = 5.0
        spec.boundaryRegime = .finite
        spec.geometry.enabled = true
        spec.geometry.outer_shape = .rectangle
        spec.geometry.primary_stress_component = "bending_moment"
        let rules = [
            BoundaryZoneRuleModel(region: .left, kind: .traction, thickness_a0: 2.0, traction_mode: "bending_moment", tx: 0.0, ty: 0.0),
            BoundaryZoneRuleModel(region: .right, kind: .traction, thickness_a0: 2.0, traction_mode: "bending_moment", tx: 0.0, ty: 0.0)
        ]
        spec.geometry.boundary_rules = rules

        return WorkflowScheme(
            name: "Moment-Controlled Pure Bending",
            notes: "60×24 finite beam with self-equilibrated linear bending-moment dead loads on left and right ends (free top, bottom, and end atoms; automatic 3-DOF anchor).",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Moment Ramp (0 → 0.12)",
                    kind: .stressLoad(StressLoadStageConfig(
                        stressStart: 0.0, stressEnd: 0.12, stressStep: 0.005, enableRemeshing: true,
                        noiseLevel: 0.0, useSpecimenTractions: true, boundaryRules: rules
                    ))
                )
            ]
        )
    }

    public static func hallbergSubgrainRecovery() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 64; spec.ny = 64
        spec.latticeSymmetry = .triangular
        spec.potentialMode = .zanzotto
        spec.beta = 3.5; spec.bulkK = 5.0
        spec.boundaryRegime = .periodic
        spec.geometry.enabled = true
        spec.geometry.outer_shape = .rectangle
        spec.geometry.microstructure.mode = .subgrainNetwork
        spec.geometry.microstructure.subgrain_with_hagb = true
        spec.geometry.microstructure.subgrain_hex_nx = 3
        spec.geometry.microstructure.subgrain_hex_ny = 3
        spec.geometry.microstructure.subgrain_misorientation_deg = 2.5
        spec.geometry.microstructure.subgrain_interior_patches = 4
        spec.geometry.microstructure.subgrain_patch_radius_a0 = 2.5
        spec.geometry.microstructure.subgrain_patch_angle_deg = 2.5
        spec.geometry.microstructure.random_seed = 42

        return WorkflowScheme(
            name: "Hallberg Subgrain Recovery (Σ13 HAGB)",
            notes: "64×64 periodic triangular CSL Σ13 subgrain network (Fig. 1a) annealed with Laplacian-preconditioned overdamped Langevin dynamics (toggle HAGB OFF for Fig. 1b control).",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Thermal Anneal (kBT=0.05)",
                    kind: .thermalAnneal(LangevinAnnealStageConfig(
                        kBT: 0.05, dt: 0.002, numSteps: 5000,
                        preconditioner: .laplacian, precondShiftRel: 1e-4, useMALA: false,
                        enableRemeshing: true, remeshCheckEvery: 10, fullRemeshEvery: 500,
                        preRelaxPasses: 5, logEvery: 50, saveVTKEvery: 250, quenchSnapshots: true
                    ))
                )
            ]
        )
    }

    public static func periodicPolycrystalAnneal() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 64; spec.ny = 64
        spec.latticeSymmetry = .triangular
        spec.potentialMode = .zanzotto
        spec.beta = 3.5; spec.bulkK = 5.0
        spec.boundaryRegime = .periodic
        spec.geometry.enabled = true
        spec.geometry.outer_shape = .rectangle
        spec.geometry.microstructure.mode = .voronoi
        spec.geometry.microstructure.voronoi_periodic = true
        spec.geometry.microstructure.num_grains = 12
        spec.geometry.microstructure.random_seed = 42
        spec.geometry.microstructure.theta_min_deg = -28.0
        spec.geometry.microstructure.theta_max_deg = 28.0
        spec.geometry.microstructure.min_misorientation_deg = 8.0
        let aspect = Double(spec.nx) / (Double(spec.ny) * sqrt(3.0) / 2.0)
        spec.geometry.microstructure.regenerateSeeds(aspect: aspect, symmetryDeg: 60.0)

        return WorkflowScheme(
            name: "Periodic Polycrystal Grain Growth (Langevin)",
            notes: "64×64 periodic triangular 12-grain Voronoi polycrystal annealed with Laplacian-preconditioned Langevin dynamics (β = 3.5 keeps triangular ground state).",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Grain Growth Anneal (kBT=0.06)",
                    kind: .thermalAnneal(LangevinAnnealStageConfig(
                        kBT: 0.06, dt: 0.002, numSteps: 10000,
                        preconditioner: .laplacian, precondShiftRel: 1e-4, useMALA: false,
                        enableRemeshing: true, remeshCheckEvery: 10, fullRemeshEvery: 500,
                        preRelaxPasses: 5, logEvery: 100, saveVTKEvery: 500, quenchSnapshots: true
                    ))
                )
            ]
        )
    }

    public static func deformAnnealReload() -> WorkflowScheme {
        var spec = SpecimenDefinition()
        spec.nx = 40; spec.ny = 40
        spec.latticeSymmetry = .triangular
        spec.potentialMode = .zanzotto
        spec.beta = 3.5; spec.bulkK = 5.0
        spec.boundaryRegime = .periodic

        return WorkflowScheme(
            name: "Deform → Thermal Anneal → Reload",
            notes: "Three-stage recovery protocol: shear past yield, hold at fixed F_ext under Langevin annealing, then reload to measure recovery softening.",
            specimen: spec,
            stages: [
                WorkflowStage(
                    name: "Pre-Shear Past Yield (0 → 0.16)",
                    kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.16, stepSize: 0.002, enableRemeshing: true, noiseLevel: 0.04))
                ),
                WorkflowStage(
                    name: "Thermal Recovery Anneal",
                    kind: .thermalAnneal(LangevinAnnealStageConfig(
                        kBT: 0.05, dt: 0.002, numSteps: 3000,
                        preconditioner: .laplacian, precondShiftRel: 1e-4, useMALA: false,
                        enableRemeshing: true, remeshCheckEvery: 10, fullRemeshEvery: 500,
                        preRelaxPasses: 0, logEvery: 50, saveVTKEvery: 250, quenchSnapshots: true
                    )),
                    handoff: StageHandoffPolicy(usePreviousCheckpoint: true, reanchorReference: false, resetPlasticMemory: false, saveFinalCheckpoint: true)
                ),
                WorkflowStage(
                    name: "Reload Shear (0.16 → 0.28)",
                    kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.16, alphaEnd: 0.28, stepSize: 0.002, enableRemeshing: true, noiseLevel: 0.0)),
                    handoff: StageHandoffPolicy(usePreviousCheckpoint: true, reanchorReference: false, resetPlasticMemory: false, saveFinalCheckpoint: true)
                )
            ]
        )
    }

    /// Maps every legacy `SampleExperimentPreset` (Menu Bar + Tour Gallery) directly into a native `WorkflowScheme`.
    public static func fromPreset(_ preset: SampleExperimentPreset) -> (scheme: WorkflowScheme, openPreview: Bool) {
        switch preset {
        case .homogeneousShearAvalanches:
            var spec = SpecimenDefinition()
            spec.nx = 100; spec.ny = 100
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .periodic
            let s = WorkflowScheme(
                name: "Homogeneous PBC Shear + Avalanches",
                notes: "100×100 periodic square crystal sheared past yield with adaptive Delaunay remeshing.",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "Simple Shear (0 → 0.20)",
                        kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.20, stepSize: 0.0005, enableRemeshing: true, noiseLevel: 0.04))
                    )
                ]
            )
            return (s, false)

        case .periodicDislocations6D:
            var spec = SpecimenDefinition()
            spec.nx = 100; spec.ny = 100
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .periodic
            spec.geometry.enabled = true
            spec.geometry.outer_shape = .rectangle
            spec.geometry.microstructure.mode = .periodicDislocations
            spec.geometry.microstructure.dislocation_pair_count = 3
            spec.geometry.microstructure.dislocation_layout = DislocationLayoutPreset.equispacedRandomSigns.rawValue
            spec.geometry.microstructure.regeneratePeriodicDislocations(nx: 100, ny: 100)
            let s = WorkflowScheme(
                name: "Periodic Dislocations (6D)",
                notes: "100×100 periodic torus with 3 opposite-sign dislocation pairs (net b = 0).",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "Core Relaxation (α = 0)",
                        kind: .equilibrateRelax(RelaxStageConfig(useZeroStressPBC: true, maxRemeshPasses: 5, enableRemeshing: false))
                    ),
                    WorkflowStage(
                        name: "PBC Shear (0 → 0.10)",
                        kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.10, stepSize: 0.0005, enableRemeshing: false, noiseLevel: 0.0))
                    )
                ]
            )
            return (s, true)

        case .periodicDislocations60D:
            var spec = SpecimenDefinition()
            spec.nx = 240; spec.ny = 240
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .periodic
            spec.geometry.enabled = true
            spec.geometry.outer_shape = .rectangle
            spec.geometry.microstructure.mode = .periodicDislocations
            spec.geometry.microstructure.dislocation_pair_count = 30
            spec.geometry.microstructure.dislocation_layout = DislocationLayoutPreset.equispacedRandomSigns.rawValue
            spec.geometry.microstructure.regeneratePeriodicDislocations(nx: 240, ny: 240)
            let s = WorkflowScheme(
                name: "Periodic Dislocations (60D)",
                notes: "240×240 periodic torus with 30 opposite-sign dislocation pairs (net b = 0).",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "Core Relaxation (α = 0)",
                        kind: .equilibrateRelax(RelaxStageConfig(useZeroStressPBC: true, maxRemeshPasses: 5, enableRemeshing: false))
                    ),
                    WorkflowStage(
                        name: "PBC Shear (0 → 0.10)",
                        kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.10, stepSize: 0.0005, enableRemeshing: false, noiseLevel: 0.0))
                    )
                ]
            )
            return (s, true)

        case .sigma5SymmetricTiltGB:
            let match = CSLRationalizer.makeMatch(m: 3, n: 1)
            let boxN = match.commensurateSize(periods: 30)
            var spec = SpecimenDefinition()
            spec.nx = boxN; spec.ny = boxN
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .finite
            spec.geometry.enabled = true
            spec.geometry.outer_shape = .rectangle
            spec.geometry.microstructure.mode = .bicrystal
            spec.geometry.microstructure.gb_angle_deg = 0.0
            spec.geometry.microstructure.theta1_deg = -match.halfAngleDeg
            spec.geometry.microstructure.theta2_deg = match.halfAngleDeg
            spec.geometry.microstructure.min_seam_distance_a0 = match.recommendedDMinA0
            spec.geometry.microstructure.gb_normal_gap_a0 = match.recommendedGapA0
            spec.geometry.primary_stress_component = "sigma_xy"
            let rules: [BoundaryZoneRuleModel] = [
                BoundaryZoneRuleModel(region: .left, kind: .fixed, thickness_a0: 2.0),
                BoundaryZoneRuleModel(region: .right, kind: .prescribed, thickness_a0: 2.0, ux: 0.0, uy: 1.0, lock_x: true, lock_y: true),
                BoundaryZoneRuleModel(region: .bottom, kind: .free, thickness_a0: 1.5),
                BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5)
            ]
            spec.geometry.boundary_rules = rules
            let s = WorkflowScheme(
                name: "Σ5 Symmetric Tilt Bicrystal GB",
                notes: "Commensurate Σ5 (36.87°) symmetric tilt grain boundary relaxed at α = 0 then sheared along the GB plane.",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "Equilibrate GB (α = 0)",
                        kind: .equilibrateRelax(RelaxStageConfig(useZeroStressPBC: false, maxRemeshPasses: 5, enableRemeshing: true, boundaryRules: rules, useCustomBoundaryRules: true))
                    ),
                    WorkflowStage(
                        name: "Shear Along GB (0 → 0.12)",
                        kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.12, stepSize: 0.0005, enableRemeshing: true, noiseLevel: 0.0, useCustomBCs: true, affineMode: "simple_shear_y", primaryStressComponent: "sigma_xy", boundaryRules: rules))
                    )
                ]
            )
            return (s, true)

        case .gbEnergyReadShockleySweep:
            var spec = SpecimenDefinition()
            spec.nx = 95; spec.ny = 95
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .finite
            spec.geometry.enabled = true
            spec.geometry.outer_shape = .rectangle
            spec.geometry.microstructure.mode = .bicrystal
            spec.geometry.microstructure.gb_angle_deg = 0.0
            let s = WorkflowScheme(
                name: "GB Energy Sweep γ_GB(Δθ)",
                notes: "Automated Read–Shockley bicrystal misorientation sweep with commensurate boxes and low-Σ cusps.",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "γ_GB(Δθ) Sweep",
                        kind: .gbEnergySweep(GBSweepStageConfig(continuousMode: true, thetaMinDeg: 0.0, thetaMaxDeg: 45.0, deltaThetaStepDeg: 2.5, includeExactCusps: true, autoCommensurateBox: true, enableRemeshing: true))
                    )
                ]
            )
            return (s, false)

        case .nanoindentationCrystal:
            var spec = SpecimenDefinition()
            spec.nx = 100; spec.ny = 100
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .finite
            spec.geometry.enabled = true
            spec.geometry.applyPreset(.nanoIndentation)
            let s = WorkflowScheme(
                name: "Nanoindentation Crystal",
                notes: "Cylindrical kinematic indentation on a 100×100 square crystal free surface.",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "Indent (0 → 5 a₀)",
                        kind: .nanoindentation(IndenterStageConfig(shape: .cylinder, contactMode: .kinematic, cx: 0.5, radiusA0: 25.0, startDepthA0: 0.0, endDepthA0: 5.0, lateralStrokeA0: 0.0, steps: 100, enableRemeshing: true, penaltyStiffness: 100.0, cushionSubsurface: true, cushionOffsetA0: 0.20, bottomClampThicknessA0: 2.5))
                    )
                ]
            )
            return (s, true)

        case .plateWithHoleTension:
            var spec = SpecimenDefinition()
            spec.nx = 100; spec.ny = 100
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .finite
            spec.geometry.enabled = true
            spec.geometry.applyPreset(.plateWithHoleTension)
            let s = WorkflowScheme(
                name: "Plate with Hole Tension",
                notes: "Uniaxial tension of a 100×100 square plate with a centered circular hole.",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "Tension (0 → 0.12)",
                        kind: .strainLoad(StrainLoadStageConfig(alphaStart: 0.0, alphaEnd: 0.12, stepSize: 0.0005, enableRemeshing: true, noiseLevel: 0.0, useCustomBCs: true, affineMode: "uniaxial_y", primaryStressComponent: "sigma_yy", boundaryRules: spec.geometry.boundary_rules))
                    )
                ]
            )
            return (s, true)

        case .singleVolterraDislocation:
            var spec = SpecimenDefinition()
            spec.nx = 100; spec.ny = 100
            spec.latticeSymmetry = .square
            spec.potentialMode = .zanzotto
            spec.beta = -0.25; spec.bulkK = 5.0
            spec.boundaryRegime = .finite
            let s = WorkflowScheme(
                name: "Single Volterra Dislocation",
                notes: "Relaxes a single Volterra/Stroh edge dislocation with macroscopic stress relaxation and core stability eigenvalues.",
                specimen: spec,
                stages: [
                    WorkflowStage(
                        name: "Core Relaxation + Eigenmodes",
                        kind: .volterraPeierls(VolterraStageConfig(rFreeA0: 35.0, enableRemeshing: false, exportFullMesh: true, relaxMacroStress: true, loadMode: .none, eigEvery: 1))
                    )
                ]
            )
            return (s, false)
        }
    }
}
