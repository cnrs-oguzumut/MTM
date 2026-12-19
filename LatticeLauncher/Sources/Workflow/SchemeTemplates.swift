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
            prestrainedNotchTension()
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
}
