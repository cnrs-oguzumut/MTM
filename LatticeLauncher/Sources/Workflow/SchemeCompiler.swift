import Foundation

// MARK: - Compiled Stage Job Specification

public struct CompiledStageJob: Identifiable, Equatable, Sendable {
    public var id: UUID { stageID }
    public let stageID: UUID
    public let stageIndex: Int
    public let stageName: String
    public let kindSlug: String
    public let workingDirectory: URL
    public let arguments: [String]
    public let geometryJSONContent: String?
    public let geometryJSONPath: URL?
    public let inputCheckpointPath: String?
    public let expectedFinalCheckpointPath: String?
    public let isAnalysisOnly: Bool
    public let signatureHash: String
}

// MARK: - Workflow Scheme Compiler

public enum SchemeCompiler {
    /// Compiles a `WorkflowScheme` into sequential CLI stage jobs rooted under `runRootURL`.
    /// Optional `overrides` map parameter keys (from Parameter Sweeps) onto specimen/stage fields.
    public static func compile(
        scheme: WorkflowScheme,
        runRootURL: URL,
        overrides: [SweepParameterKey: Double] = [:],
        compactOverride: Bool? = nil,
        sharedPrefixCheckpoints: [UUID: String] = [:]
    ) -> [CompiledStageJob] {
        var s = scheme
        applyOverrides(overrides, to: &s)

        let compact = compactOverride ?? s.solverDefaults.compactOutput
        let spec = s.specimen
        let effectiveNy = (spec.latticeSymmetry == .triangular && spec.ny % 2 != 0) ? spec.ny + 1 : spec.ny
        let enabledStages = s.stages.filter(\.isEnabled)
        var jobs: [CompiledStageJob] = []
        var upstreamCheckpoint: String? = spec.initialCheckpointPath.isEmpty ? nil : spec.initialCheckpointPath
        var currentGeometry = spec.geometry

        for (idx, stage) in enabledStages.enumerated() {
            let folderName = String(format: "stage_%02d_%@", idx + 1, stage.kind.shortSlug)
            let workDir = runRootURL.appendingPathComponent(folderName, isDirectory: true)
            let geomPath = workDir.appendingPathComponent("geometry_config.json")
            var geomJSON: String? = nil

            let useUpstream = stage.handoff.usePreviousCheckpoint ? upstreamCheckpoint : nil
            var args: [String] = []

            let appendCommonSolverFlags = { (args: inout [String]) in
                args.append("--lattice=\(spec.latticeSymmetry.rawValue)")
                args.append("--potential-mode=\(spec.potentialMode.rawValue)")
                if spec.effectiveTriangularReference {
                    args.append("--triangular-reference=1")
                }
                if spec.potentialMode == .zanzotto {
                    args.append("--beta=\(pf("%.6f", spec.beta))")
                    args.append("--K=\(pf("%.6f", spec.bulkK))")
                }
                if spec.useRotation {
                    args.append("--use-rotation")
                    args.append("--rotation-angle=\(pf("%.6f", spec.rotationAngle))")
                    if spec.isPeriodicBase {
                        args.append("--csl-m=\(spec.cslM)")
                        args.append("--csl-n=\(spec.cslN)")
                        args.append("--csl-kx=\(spec.cslKx)")
                        args.append("--csl-ky=\(spec.cslKy)")
                    }
                }
                args.append("--precond=\(s.solverDefaults.preconditioner.rawValue)")
                if s.solverDefaults.preconditioner != .none {
                    args.append("--precond-tol=\(pf("%.3e", s.solverDefaults.gradTol))")
                    args.append("--precond-refresh=\(s.solverDefaults.precondRefreshEvery)")
                    args.append("--precond-from-step=\(s.solverDefaults.precondFromStep)")
                }
                args.append("--eig-solver=\(s.solverDefaults.eigenSolver.rawValue)")
                args.append("--checkpoint-interval=\(compact ? 0 : s.solverDefaults.checkpointInterval)")
                args.append("--stress-drop-threshold=\(pf("%.4f", s.solverDefaults.stressDropThreshold))")
                args.append("--save-final-checkpoint=\(stage.handoff.saveFinalCheckpoint ? 1 : 0)")
                if compact {
                    args.append("--compact-output=1")
                    args.append("--no-triangle-data")
                    args.append("--save-vtk-every=0")
                } else {
                    args.append(s.solverDefaults.saveTriangleData ? "--save-triangle-data" : "--no-triangle-data")
                    args.append("--save-vtk-every=\(s.solverDefaults.saveVTKEvery)")
                    if s.solverDefaults.traceAvalanche { args.append("--trace-avalanche=1") }
                    if s.solverDefaults.saveSurgeryVTK { args.append("--save-surgery-vtk=1") }
                }
            }

            switch stage.kind {
            case .equilibrateRelax(let cfg):
                args = ["\(spec.nx)", "\(effectiveNy)", "positive", "\(spec.seed)", cfg.enableRemeshing ? "1" : "0"]
                if let chk = useUpstream {
                    args.append("--init-from-checkpoint=\(chk)")
                    args.append("--reanchor-reference=\(stage.handoff.reanchorReference ? 1 : 0)")
                    args.append("--reset-plastic-memory=\(stage.handoff.resetPlasticMemory ? 1 : 0)")
                }
                if cfg.useZeroStressPBC || (spec.isPeriodicBase && !cfg.useCustomBoundaryRules) {
                    args.append("--bc=periodic")
                    args.append("--stress-control=relax_normal")
                    args.append("--relax-stress=1")
                    args.append("--alpha-start=0")
                    args.append("--alpha-end=0")
                    args.append("--step-size=0.01")
                    args.append("--noise-level=0")
                } else {
                    var g = currentGeometry
                    g.enabled = true
                    g.microstructure.relax_only = true
                    g.microstructure.pre_relax_gb = true
                    g.microstructure.max_relax_remesh_passes = cfg.maxRemeshPasses
                    g.microstructure.reanchor_ref_after_relax = stage.handoff.reanchorReference
                    if cfg.useCustomBoundaryRules && !cfg.boundaryRules.isEmpty {
                        g.boundary_rules = cfg.boundaryRules
                    } else if g.boundary_rules.isEmpty {
                        g.boundary_rules = g.stage1RelaxationRules()
                    }
                    g.indenter.enabled = false
                    geomJSON = encodeGeometry(g)
                    args.append("--bc=fixed")
                    args.append("--geometry-json=\(geomPath.path)")
                    args.append("--alpha-start=0")
                    args.append("--alpha-end=0")
                    args.append("--step-size=0.01")
                    args.append("--noise-level=0")
                    currentGeometry = g
                }
                appendCommonSolverFlags(&args)

            case .strainLoad(let cfg):
                let magStep = max(1e-8, abs(cfg.stepSize))
                let signedStep = (cfg.alphaEnd >= cfg.alphaStart) ? magStep : -magStep
                let useNegMode = (useUpstream == nil && abs(cfg.alphaStart) < 1e-12 && cfg.alphaEnd < 0)
                let modeStr = useNegMode ? "negative" : "positive"
                args = ["\(spec.nx)", "\(effectiveNy)", modeStr, "\(spec.seed)", cfg.enableRemeshing ? "1" : "0"]
                if let chk = useUpstream {
                    args.append("--init-from-checkpoint=\(chk)")
                    args.append("--reanchor-reference=\(stage.handoff.reanchorReference ? 1 : 0)")
                    args.append("--reset-plastic-memory=\(stage.handoff.resetPlasticMemory ? 1 : 0)")
                }
                if useNegMode {
                    args.append("--alpha-start=0")
                    args.append("--alpha-end=\(pf("%.8f", abs(cfg.alphaEnd)))")
                    args.append("--step-size=\(pf("%.8f", magStep))")
                } else {
                    args.append("--alpha-start=\(pf("%.8f", cfg.alphaStart))")
                    args.append("--alpha-end=\(pf("%.8f", cfg.alphaEnd))")
                    args.append("--step-size=\(pf("%.8f", signedStep))")
                }
                args.append("--noise-level=\(pf("%.6f", cfg.noiseLevel))")
                if cfg.maxAvalanches > 0 { args.append("--max-avalanches=\(cfg.maxAvalanches)") }
                if cfg.eigEvery > 0 { args.append("--eig-every=\(cfg.eigEvery)") }
                if cfg.eigAtAvalanche { args.append("--eig-at-avalanche=1") }
                if cfg.eigEvery > 0 || cfg.eigAtAvalanche {
                    args.append("--eig-modes=\(s.solverDefaults.eigModes)")
                    args.append("--eig-vectors=\(s.solverDefaults.eigVectors)")
                }
                if cfg.langevinStepsPerLoad > 0 {
                    args.append("--langevin-steps-per-load=\(cfg.langevinStepsPerLoad)")
                    args.append("--kbt=\(pf("%.6g", cfg.langevinKBT))")
                    args.append("--langevin-dt=\(pf("%.6g", cfg.langevinDt))")
                    args.append("--langevin-precond=\(cfg.langevinPreconditioner.rawValue)")
                    args.append("--langevin-mala=\(cfg.langevinUseMALA ? 1 : 0)")
                    args.append("--langevin-remesh-every=\(max(0, cfg.langevinRemeshEvery))")
                }

                let isPeriodicMicroOnly = !cfg.useCustomBCs && currentGeometry.enabled && spec.isPeriodicBase
                if isPeriodicMicroOnly || cfg.useCustomBCs || (currentGeometry.enabled && !spec.isPeriodicBase) {
                    var g = currentGeometry
                    g.enabled = true
                    g.microstructure.relax_only = false
                    g.microstructure.pre_relax_gb = false
                    g.indenter.enabled = false
                    g.primary_stress_component = cfg.primaryStressComponent
                    if cfg.useCustomBCs && !cfg.boundaryRules.isEmpty {
                        g.boundary_rules = cfg.boundaryRules
                    } else if cfg.useCustomBCs {
                        if cfg.affineMode == "bending" || cfg.affineMode == "bending_finite" {
                            g.boundary_rules = [
                                BoundaryZoneRuleModel(
                                    region: .left,
                                    kind: .affine,
                                    thickness_a0: 2.0,
                                    affine_mode: cfg.affineMode,
                                    normal_ratio: cfg.normalRatio
                                ),
                                BoundaryZoneRuleModel(
                                    region: .right,
                                    kind: .affine,
                                    thickness_a0: 2.0,
                                    affine_mode: cfg.affineMode,
                                    normal_ratio: cfg.normalRatio
                                )
                            ]
                        } else if cfg.affineMode.hasPrefix("k_field") {
                            g.boundary_rules = [
                                BoundaryZoneRuleModel(
                                    region: .outerPerimeter,
                                    kind: .affine,
                                    thickness_a0: 2.0,
                                    affine_mode: cfg.affineMode,
                                    normal_ratio: cfg.normalRatio
                                )
                            ]
                        } else {
                            g.boundary_rules = [
                                BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                                BoundaryZoneRuleModel(
                                    region: .top,
                                    kind: .affine,
                                    thickness_a0: 2.0,
                                    affine_mode: cfg.affineMode,
                                    normal_ratio: cfg.normalRatio
                                )
                            ]
                        }
                    }
                    geomJSON = encodeGeometry(g)
                    args.append(isPeriodicMicroOnly ? "--bc=periodic" : "--bc=fixed")
                    args.append("--geometry-json=\(geomPath.path)")
                    currentGeometry = g
                } else {
                    args.append("--bc=\(spec.boundaryRegime.rawValue)")
                }
                appendCommonSolverFlags(&args)

            case .stressLoad(let cfg):
                let magStep = max(1e-8, abs(cfg.stressStep))
                let signedStep = (cfg.stressEnd >= cfg.stressStart) ? magStep : -magStep
                let useNegMode = (useUpstream == nil && abs(cfg.stressStart) < 1e-12 && cfg.stressEnd < 0)
                let modeStr = useNegMode ? "negative" : "positive"
                args = ["\(spec.nx)", "\(effectiveNy)", modeStr, "\(spec.seed)", cfg.enableRemeshing ? "1" : "0"]
                if let chk = useUpstream {
                    args.append("--init-from-checkpoint=\(chk)")
                    args.append("--reanchor-reference=\(stage.handoff.reanchorReference ? 1 : 0)")
                    args.append("--reset-plastic-memory=\(stage.handoff.resetPlasticMemory ? 1 : 0)")
                }
                if useNegMode {
                    args.append("--alpha-start=0")
                    args.append("--alpha-end=\(pf("%.8f", abs(cfg.stressEnd)))")
                    args.append("--step-size=\(pf("%.8f", magStep))")
                } else {
                    args.append("--alpha-start=\(pf("%.8f", cfg.stressStart))")
                    args.append("--alpha-end=\(pf("%.8f", cfg.stressEnd))")
                    args.append("--step-size=\(pf("%.8f", signedStep))")
                }
                args.append("--noise-level=\(pf("%.6f", cfg.noiseLevel))")
                if cfg.eigEvery > 0 { args.append("--eig-every=\(cfg.eigEvery)") }
                if cfg.eigAtAvalanche { args.append("--eig-at-avalanche=1") }
                if cfg.eigEvery > 0 || cfg.eigAtAvalanche {
                    args.append("--eig-modes=\(s.solverDefaults.eigModes)")
                    args.append("--eig-vectors=\(s.solverDefaults.eigVectors)")
                }
                if cfg.langevinStepsPerLoad > 0 {
                    args.append("--langevin-steps-per-load=\(cfg.langevinStepsPerLoad)")
                    args.append("--kbt=\(pf("%.6g", cfg.langevinKBT))")
                    args.append("--langevin-dt=\(pf("%.6g", cfg.langevinDt))")
                    args.append("--langevin-precond=\(cfg.langevinPreconditioner.rawValue)")
                    args.append("--langevin-mala=\(cfg.langevinUseMALA ? 1 : 0)")
                    args.append("--langevin-remesh-every=\(max(0, cfg.langevinRemeshEvery))")
                }
                if cfg.useSpecimenTractions {
                    var g = currentGeometry
                    g.enabled = true
                    g.microstructure.relax_only = false
                    g.microstructure.pre_relax_gb = false
                    g.indenter.enabled = false
                    if !cfg.boundaryRules.isEmpty {
                        g.boundary_rules = cfg.boundaryRules
                    }
                    geomJSON = encodeGeometry(g)
                    args.append("--bc=fixed")
                    args.append("--geometry-json=\(geomPath.path)")
                    currentGeometry = g
                } else {
                    args.append("--bc=periodic")
                    args.append("--stress-control=\(cfg.preset)")
                    args.append("--relax-stress=\(cfg.relaxStressFirst ? 1 : 0)")
                    if abs(cfg.relaxStrain) > 1e-12 {
                        args.append("--relax-strain=\(pf("%.6f", cfg.relaxStrain))")
                    }
                }
                appendCommonSolverFlags(&args)

            case .nanoindentation(let cfg):
                args = ["\(spec.nx)", "\(effectiveNy)", "positive", "\(spec.seed)", cfg.enableRemeshing ? "1" : "0"]
                if let chk = useUpstream {
                    args.append("--init-from-checkpoint=\(chk)")
                    args.append("--reanchor-reference=\(stage.handoff.reanchorReference ? 1 : 0)")
                    args.append("--reset-plastic-memory=\(stage.handoff.resetPlasticMemory ? 1 : 0)")
                }
                var g = currentGeometry
                g.enabled = true
                g.microstructure.relax_only = false
                g.microstructure.pre_relax_gb = false
                g.primary_stress_component = "indentation_load"
                if cfg.useCustomBoundaryRules && !cfg.boundaryRules.isEmpty {
                    g.boundary_rules = cfg.boundaryRules
                } else {
                    g.boundary_rules = [
                        BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: cfg.bottomClampThicknessA0),
                        BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5)
                    ]
                }
                g.indenter = IndenterConfigModel(
                    enabled: true,
                    shape: cfg.shape,
                    contact_mode: cfg.contactMode,
                    cx: cfg.cx,
                    radius_a0: cfg.radiusA0,
                    max_depth_a0: cfg.endDepthA0,
                    cushion_subsurface: cfg.cushionSubsurface,
                    cushion_offset_a0: cfg.cushionOffsetA0,
                    penalty_stiffness: cfg.penaltyStiffness,
                    wedge_half_angle_deg: cfg.wedgeHalfAngleDeg,
                    use_depth_ramp: true,
                    start_depth_a0: cfg.startDepthA0,
                    lateral_stroke_a0: cfg.lateralStrokeA0
                )
                geomJSON = encodeGeometry(g)
                args.append("--bc=fixed")
                args.append("--geometry-json=\(geomPath.path)")
                args.append("--alpha-start=0")
                args.append("--alpha-end=1")
                args.append("--step-size=\(pf("%.8f", 1.0 / Double(max(1, cfg.steps))))")
                args.append("--noise-level=0")
                currentGeometry = g
                appendCommonSolverFlags(&args)

            case .staircaseShift(let cfg):
                args = ["\(spec.nx)", "\(effectiveNy)", "shift", "\(spec.seed)", cfg.enableRemeshing ? "1" : "0"]
                args.append("--shift")
                args.append("--shift-amplitude=\(pf("%.6f", cfg.amplitude))")
                args.append("--shift-step-size=\(pf("%.6f", max(1e-6, abs(cfg.stepSize))))")
                args.append("--shift-perturb=\(cfg.perturbMesh ? 1 : 0)")
                appendCommonSolverFlags(&args)
                args.append("--eig-every=0")

            case .volterraPeierls(let cfg):
                args = ["\(spec.nx)", "\(effectiveNy)", "volterra", "\(spec.seed)", cfg.enableRemeshing ? "1" : "0"]
                args.append("--volterra")
                args.append("--r-free=\(pf("%.4f", cfg.rFreeA0))")
                args.append(cfg.exportFullMesh ? "--full-mesh" : "--circle-only")
                args.append("--relax-stress=\(cfg.relaxMacroStress ? 1 : 0)")
                if cfg.relaxMacroStress && cfg.loadMode == .none {
                    args.append("--stress-tol=\(pf("%.1e", cfg.stressTol))")
                    args.append("--max-macro-iters=\(cfg.maxMacroIters)")
                }
                if cfg.loadMode != .none {
                    args.append("--cyl-load=\(cfg.loadMode.rawValue)")
                    args.append("--alpha-start=\(pf("%.8f", cfg.alphaStart))")
                    args.append("--alpha-end=\(pf("%.8f", cfg.alphaEnd))")
                    args.append("--step-size=\(pf("%.8f", cfg.stepSize))")
                    args.append("--cyl-step-remesh=\(cfg.stepRemesh ? 1 : 0)")
                    args.append("--cyl-avg-stress=\(cfg.averageStress ? 1 : 0)")
                    if abs(cfg.cylinderSigmaXX) > 1e-12 {
                        args.append("--cyl-sxx=\(pf("%.8g", cfg.cylinderSigmaXX))")
                    }
                    if abs(cfg.cylinderSigmaYY) > 1e-12 {
                        args.append("--cyl-syy=\(pf("%.8g", cfg.cylinderSigmaYY))")
                    }
                    if abs(cfg.coreShiftB) > 1e-12 {
                        args.append("--cyl-core-shift=\(pf("%.6f", cfg.coreShiftB))")
                    }
                    if cfg.cycleAmplitudeB > 0 {
                        args.append("--cyl-cycle=\(pf("%.6f", cfg.cycleAmplitudeB))")
                    }
                }
                if cfg.dipoleEnabled {
                    args.append("--dipole-dx=\(cfg.dipoleDx)")
                    args.append("--dipole-dy=\(cfg.dipoleDy)")
                }
                if cfg.eigEvery > 0 || cfg.eigAtAvalanche {
                    args.append("--eig-every=\(max(1, cfg.eigEvery))")
                    args.append("--eig-modes=\(s.solverDefaults.eigModes)")
                    args.append("--eig-vectors=\(s.solverDefaults.eigVectors)")
                }
                appendCommonSolverFlags(&args)

            case .geometrySurgery(let cfg):
                args = ["\(spec.nx)", "\(effectiveNy)", "positive", "\(spec.seed)", "1"]
                if let chk = useUpstream {
                    args.append("--init-from-checkpoint=\(chk)")
                    args.append("--reanchor-reference=1")
                    args.append("--recarve-geometry=1")
                    args.append("--reset-plastic-memory=\(stage.handoff.resetPlasticMemory ? 1 : 0)")
                }
                var g = currentGeometry
                g.enabled = true
                g.outer_shape = cfg.outerShape
                g.cutouts.append(cfg.cutout)
                g.boundary_rules = cfg.boundaryRules
                g.indenter.enabled = false
                g.microstructure.relax_only = cfg.relaxAfterCarve
                g.microstructure.pre_relax_gb = false
                geomJSON = encodeGeometry(g)
                args.append("--bc=fixed")
                args.append("--geometry-json=\(geomPath.path)")
                args.append("--alpha-start=0")
                args.append("--alpha-end=0")
                args.append("--step-size=0.01")
                args.append("--noise-level=0")
                currentGeometry = g
                appendCommonSolverFlags(&args)

            case .thermalAnneal(let cfg):
                args = ["\(spec.nx)", "\(effectiveNy)", "langevin", "\(spec.seed)", cfg.enableRemeshing ? "1" : "0"]
                args.append("--mode=langevin")
                args.append("--seed=\(spec.seed)")
                args.append("--lattice=\(spec.latticeSymmetry.rawValue)")
                args.append("--potential-mode=\(spec.potentialMode.rawValue)")
                if spec.effectiveTriangularReference {
                    args.append("--triangular-reference=1")
                }
                if spec.potentialMode == .zanzotto {
                    args.append("--beta=\(pf("%.6f", spec.beta))")
                    args.append("--K=\(pf("%.6f", spec.bulkK))")
                }
                if let chk = useUpstream {
                    args.append("--init-from-checkpoint=\(chk)")
                }
                if currentGeometry.enabled {
                    geomJSON = encodeGeometry(currentGeometry)
                    args.append("--geometry-json=\(geomPath.path)")
                }
                args.append("--kbt=\(pf("%.6g", cfg.kBT))")
                args.append("--langevin-dt=\(pf("%.6g", cfg.dt))")
                args.append("--langevin-steps=\(max(0, cfg.numSteps))")
                args.append("--langevin-precond=\(cfg.preconditioner.rawValue)")
                args.append("--langevin-shift=\(pf("%.6g", cfg.precondShiftRel))")
                args.append("--langevin-mala=\(cfg.useMALA ? 1 : 0)")
                args.append("--langevin-remesh-every=\(max(0, cfg.remeshCheckEvery))")
                args.append("--langevin-full-remesh-every=\(max(0, cfg.fullRemeshEvery))")
                args.append("--langevin-log-every=\(max(1, cfg.logEvery))")
                args.append("--langevin-vtk-every=\(compact ? 0 : max(0, cfg.saveVTKEvery))")
                args.append("--langevin-quench-vtk=\(cfg.quenchSnapshots ? 1 : 0)")
                args.append("--langevin-pre-relax=\(max(0, cfg.preRelaxPasses))")
                args.append("--save-final-checkpoint=\(stage.handoff.saveFinalCheckpoint ? 1 : 0)")
                if compact {
                    args.append("--compact-output=1")
                }

            case .gbEnergySweep:
                args = ["--gb-sweep-orchestrated"]

            case .stiffnessSpectrum(let cfg):
                args = ["--stiffness-study", "--nx=\(spec.nx)", "--ny=\(effectiveNy)"]
                args.append("--lattice=\(spec.latticeSymmetry.rawValue)")
                args.append("--potential-mode=\(spec.potentialMode.rawValue)")
                args.append("--beta=\(pf("%.6f", spec.beta))")
                args.append("--K=\(pf("%.6f", spec.bulkK))")
                args.append("--bc=\((currentGeometry.enabled && !currentGeometry.microstructure.isPeriodic) ? "fixed" : spec.boundaryRegime.rawValue)")
                if cfg.uniqueLevelsOnly { args.append("--unique-levels") }
                if cfg.evaluateOnUpstreamCheckpoint, let chk = useUpstream {
                    args.append("--stiffness-from-checkpoint=\(chk)")
                    args.append("--single-alpha=0")
                } else {
                    if cfg.singleAlphaOnly {
                        args.append("--single-alpha=0")
                    } else {
                        args.append("--alpha-min=\(pf("%.6f", cfg.alphaMin))")
                        args.append("--alpha-max=\(pf("%.6f", cfg.alphaMax))")
                        args.append("--dalpha=\(pf("%.6f", max(1e-5, cfg.dalpha)))")
                    }
                }
                if currentGeometry.enabled {
                    geomJSON = encodeGeometry(currentGeometry)
                    args.append("--geometry-json=\(geomPath.path)")
                }
                args.append("--stiffness-csv=stiffness_shear_study.csv")
                args.append("--stiffness-json=stiffness_shear_study.json")
                args.append("--stiffness-fullscale-json=stiffness_fullscale.json")

            case .acousticStudy(let cfg):
                args = ["--acoustic-study"]
                args.append("--lattice=\(spec.latticeSymmetry.rawValue)")
                args.append("--potential-mode=\(spec.potentialMode.rawValue)")
                args.append("--beta=\(pf("%.6f", spec.beta))")
                args.append("--K=\(pf("%.6f", spec.bulkK))")
                args.append("--path-type=\(cfg.pathType)")
                args.append("--shear-theta=\(pf("%.4f", cfg.shearThetaDeg))")
                args.append("--alpha-min=\(pf("%.6f", cfg.alphaMin))")
                args.append("--alpha-max=\(pf("%.6f", cfg.alphaMax))")
                args.append("--dalpha=\(pf("%.6f", max(1e-5, cfg.dalpha)))")
                if cfg.onlyElasticConstants { args.append("--elastic-constants") }
                args.append("--csv-output=energy_path.csv")
                args.append("--dat-output=acoustic_study_results.dat")
                args.append("--json-output=acoustic_study_results.json")
            }

            let expectedFinal: String? = (stage.kind.producesCheckpoint && stage.handoff.saveFinalCheckpoint)
                ? workDir.appendingPathComponent("checkpoints/final.chk").path
                : nil

            let sigInput = (args.joined(separator: " ") + (geomJSON ?? "") + (useUpstream ?? ""))
            let sigHash = fnv1a64Hex(sigInput)

            // If a shared-prefix checkpoint exists for this invariant stage, reuse it as upstream
            if let sharedChk = sharedPrefixCheckpoints[stage.id] {
                upstreamCheckpoint = sharedChk
            } else if let finalChk = expectedFinal {
                upstreamCheckpoint = finalChk
            }

            jobs.append(CompiledStageJob(
                stageID: stage.id,
                stageIndex: idx,
                stageName: stage.name,
                kindSlug: stage.kind.shortSlug,
                workingDirectory: workDir,
                arguments: args,
                geometryJSONContent: geomJSON,
                geometryJSONPath: geomJSON != nil ? geomPath : nil,
                inputCheckpointPath: useUpstream,
                expectedFinalCheckpointPath: expectedFinal,
                isAnalysisOnly: stage.kind.isAnalysisOnly,
                signatureHash: sigHash
            ))
        }
        return jobs
    }

    /// Human-readable stage-by-stage CLI preview string for inspection & copy-to-clipboard.
    public static func cliPreviewText(scheme: WorkflowScheme, binaryPath: String) -> String {
        let dummyRoot = URL(fileURLWithPath: "<run_folder>", isDirectory: true)
        let jobs = compile(scheme: scheme, runRootURL: dummyRoot)
        let enabledStages = scheme.stages.filter(\.isEnabled)
        guard !jobs.isEmpty else { return "# No enabled stages in scheme." }

        var lines: [String] = []
        lines.append("# Scheme: \(scheme.name)")
        lines.append("# Specimen: \(scheme.specimen.nx)×\(scheme.specimen.ny) \(scheme.specimen.latticeSymmetry.rawValue) (\(scheme.specimen.isPeriodicBase ? "PBC" : "Finite"))")
        lines.append("")
        for (idx, job) in jobs.enumerated() {
            lines.append("# Stage \(idx + 1): \(job.stageName) [\(job.kindSlug)]")
            if idx < enabledStages.count, case .gbEnergySweep(let cfg) = enabledStages[idx].kind {
                let cands = cfg.candidates(for: scheme.specimen.latticeSymmetry)
                lines.append("# Orchestrated bicrystal sweep across \(cands.count) angles (Δθ = \(DoubleField.formatDecimal(cfg.thetaMinDeg))°…\(DoubleField.formatDecimal(cfg.thetaMaxDeg))°, commensurate box: \(cfg.autoCommensurateBox), δ_∥ scan: \(cfg.autoScanGBShift))")
                lines.append("# Runs \(binaryPath) per angle inside \(job.workingDirectory.lastPathComponent)/angle_XX_...")
            } else {
                let quotedArgs = job.arguments.map { a in
                    (a.contains(" ") || a.contains("<")) ? "\"\(a)\"" : a
                }.joined(separator: " \\\n  ")
                lines.append("cd \(job.workingDirectory.path) && \\")
                lines.append("\(binaryPath) \\\n  \(quotedArgs)")
            }
            lines.append("")
        }
        return lines.joined(separator: "\n")
    }

    private static func pf(_ fmt: String, _ val: Double) -> String {
        String(format: fmt, locale: Locale(identifier: "en_US_POSIX"), val)
    }

    /// Deterministic 64-bit FNV-1a hash (stable across launches unlike Swift `Hasher`).
    private static func fnv1a64Hex(_ s: String) -> String {
        var hash: UInt64 = 0xcbf29ce484222325
        let prime: UInt64 = 0x100000001b3
        for byte in s.utf8 {
            hash ^= UInt64(byte)
            hash &*= prime
        }
        return String(format: "%016llx", hash)
    }

    private static func encodeGeometry(_ g: MacroscopicGeometryConfigModel) -> String? {
        let encoder = JSONEncoder()
        encoder.outputFormatting = [.prettyPrinted, .sortedKeys]
        guard let data = try? encoder.encode(g) else { return nil }
        return String(data: data, encoding: .utf8)
    }

    private static func applyOverrides(_ overrides: [SweepParameterKey: Double], to scheme: inout WorkflowScheme) {
        for (key, value) in overrides {
            switch key {
            case .seed: scheme.specimen.seed = Int(value.rounded())
            case .nx: scheme.specimen.nx = max(4, Int(value.rounded()))
            case .ny: scheme.specimen.ny = max(4, Int(value.rounded()))
            case .bulkK: scheme.specimen.bulkK = value
            case .beta: scheme.specimen.beta = value
            case .rotationAngle: scheme.specimen.rotationAngle = value
            case .gbAngle: scheme.specimen.geometry.microstructure.gb_angle_deg = value
            case .gbTheta1: scheme.specimen.geometry.microstructure.theta1_deg = value
            case .gbTheta2: scheme.specimen.geometry.microstructure.theta2_deg = value
            case .numGrains: scheme.specimen.geometry.microstructure.num_grains = max(2, Int(value.rounded()))
            case .stageAlphaEnd(let idx):
                guard idx >= 0 && idx < scheme.stages.count else { continue }
                switch scheme.stages[idx].kind {
                case .strainLoad(var c): c.alphaEnd = value; scheme.stages[idx].kind = .strainLoad(c)
                case .stressLoad(var c): c.stressEnd = value; scheme.stages[idx].kind = .stressLoad(c)
                case .volterraPeierls(var c): c.alphaEnd = value; scheme.stages[idx].kind = .volterraPeierls(c)
                default: break
                }
            case .stageNoise(let idx):
                guard idx >= 0 && idx < scheme.stages.count else { continue }
                switch scheme.stages[idx].kind {
                case .strainLoad(var c): c.noiseLevel = value; scheme.stages[idx].kind = .strainLoad(c)
                case .stressLoad(var c): c.noiseLevel = value; scheme.stages[idx].kind = .stressLoad(c)
                default: break
                }
            case .stageStepSize(let idx):
                guard idx >= 0 && idx < scheme.stages.count else { continue }
                switch scheme.stages[idx].kind {
                case .strainLoad(var c): c.stepSize = value; scheme.stages[idx].kind = .strainLoad(c)
                case .stressLoad(var c): c.stressStep = value; scheme.stages[idx].kind = .stressLoad(c)
                case .volterraPeierls(var c): c.stepSize = value; scheme.stages[idx].kind = .volterraPeierls(c)
                default: break
                }
            case .stageIndenterDepth(let idx):
                guard idx >= 0 && idx < scheme.stages.count else { continue }
                if case .nanoindentation(var c) = scheme.stages[idx].kind {
                    c.endDepthA0 = value
                    scheme.stages[idx].kind = .nanoindentation(c)
                }
            case .stageNormalRatio(let idx):
                guard idx >= 0 && idx < scheme.stages.count else { continue }
                if case .strainLoad(var c) = scheme.stages[idx].kind {
                    c.normalRatio = value
                    scheme.stages[idx].kind = .strainLoad(c)
                }
            case .stageKBT(let idx):
                guard idx >= 0 && idx < scheme.stages.count else { continue }
                switch scheme.stages[idx].kind {
                case .thermalAnneal(var c): c.kBT = value; scheme.stages[idx].kind = .thermalAnneal(c)
                case .strainLoad(var c): c.langevinKBT = value; scheme.stages[idx].kind = .strainLoad(c)
                case .stressLoad(var c): c.langevinKBT = value; scheme.stages[idx].kind = .stressLoad(c)
                default: break
                }
            case .stageLangevinSteps(let idx):
                guard idx >= 0 && idx < scheme.stages.count else { continue }
                if case .thermalAnneal(var c) = scheme.stages[idx].kind {
                    c.numSteps = max(0, Int(value.rounded()))
                    scheme.stages[idx].kind = .thermalAnneal(c)
                }
            case .subgrainWithHAGB:
                scheme.specimen.geometry.microstructure.subgrain_with_hagb = (value >= 0.5)
            }
        }
    }
}
