import Foundation

// MARK: - Root Scheme Document (.mtmscheme.json)

public struct WorkflowScheme: Codable, Identifiable, Equatable {
    public var id: UUID = UUID()
    public var schemaVersion: Int = 1
    public var name: String = "Untitled Workflow"
    public var notes: String = ""
    public var specimen: SpecimenDefinition = SpecimenDefinition()
    public var stages: [WorkflowStage] = []
    public var solverDefaults: SolverDefaults = SolverDefaults()
    public var sweep: ParameterSweepConfig = ParameterSweepConfig()

    public init(
        id: UUID = UUID(),
        schemaVersion: Int = 1,
        name: String = "Untitled Workflow",
        notes: String = "",
        specimen: SpecimenDefinition = SpecimenDefinition(),
        stages: [WorkflowStage] = [],
        solverDefaults: SolverDefaults = SolverDefaults(),
        sweep: ParameterSweepConfig = ParameterSweepConfig()
    ) {
        self.id = id
        self.schemaVersion = schemaVersion
        self.name = name
        self.notes = notes
        self.specimen = specimen
        self.stages = stages
        self.solverDefaults = solverDefaults
        self.sweep = sweep
    }

    public func writeJSON(to url: URL) throws {
        let encoder = JSONEncoder()
        encoder.outputFormatting = [.prettyPrinted, .sortedKeys]
        let data = try encoder.encode(self)
        try FileManager.default.createDirectory(at: url.deletingLastPathComponent(), withIntermediateDirectories: true)
        try data.write(to: url, options: .atomic)
    }

    public static func loadJSON(from url: URL) throws -> WorkflowScheme {
        let data = try Data(contentsOf: url)
        return try JSONDecoder().decode(WorkflowScheme.self, from: data)
    }
}

// MARK: - Specimen Definition (Initial Condition)

public struct SpecimenDefinition: Codable, Equatable {
    public var nx: Int = 40
    public var ny: Int = 40
    public var latticeSymmetry: LatticeSymmetry = .square
    public var potentialMode: PotentialMode = .zanzotto
    public var triangularReference: Bool = false
    public var beta: Double = -0.25
    public var bulkK: Double = 5.0
    public var boundaryRegime: SpecimenRegime = .periodic
    public var useRotation: Bool = false
    public var rotationAngle: Double = 0.0
    public var cslM: Int = 1
    public var cslN: Int = 0
    public var cslKx: Int = 1
    public var cslKy: Int = 1
    public var seed: Int = 42
    public var initialCheckpointPath: String = ""
    public var geometry: MacroscopicGeometryConfigModel = MacroscopicGeometryConfigModel()

    public init() {}

    public var isPeriodicBase: Bool {
        if geometry.enabled && geometry.microstructure.isPeriodicVoronoi { return true }
        if geometry.enabled && geometry.microstructure.mode == .periodicDislocations { return true }
        return boundaryRegime == .periodic && !geometry.enabled
    }

    public var effectiveTriangularReference: Bool {
        latticeSymmetry == .triangular && potentialMode != .zanzotto && triangularReference
    }
}

public enum SpecimenRegime: String, CaseIterable, Codable, Identifiable {
    case periodic = "periodic"
    case finite = "fixed"

    public var id: String { rawValue }
    public var title: String {
        switch self {
        case .periodic: return "Periodic Box (PBC)"
        case .finite: return "Finite Specimen"
        }
    }
    public var icon: String {
        switch self {
        case .periodic: return "repeat"
        case .finite: return "square.dashed"
        }
    }
}

// MARK: - Solver Defaults

public struct SolverDefaults: Codable, Equatable {
    public var preconditioner: PreconditionerType = .stiffness
    public var gradTol: Double = 1e-6
    public var precondRefreshEvery: Int = 0
    public var precondFromStep: Int = 0
    public var eigenSolver: EigenSolverType = .fast
    public var ompThreads: Int = max(1, ProcessInfo.processInfo.activeProcessorCount - 2)
    public var blasThreads: Int = max(1, ProcessInfo.processInfo.activeProcessorCount - 2)
    public var checkpointInterval: Int = 200
    public var stressDropThreshold: Double = 0.10
    public var saveVTKEvery: Int = 10
    public var saveSurgeryVTK: Bool = false
    public var traceAvalanche: Bool = false
    public var saveTriangleData: Bool = false
    public var compactOutput: Bool = false

    public init() {}
}

// MARK: - Stage Handoff Policy

public struct StageHandoffPolicy: Codable, Equatable {
    public var usePreviousCheckpoint: Bool = true
    public var reanchorReference: Bool = true
    public var resetPlasticMemory: Bool = false
    public var saveFinalCheckpoint: Bool = true

    public init(
        usePreviousCheckpoint: Bool = true,
        reanchorReference: Bool = true,
        resetPlasticMemory: Bool = false,
        saveFinalCheckpoint: Bool = true
    ) {
        self.usePreviousCheckpoint = usePreviousCheckpoint
        self.reanchorReference = reanchorReference
        self.resetPlasticMemory = resetPlasticMemory
        self.saveFinalCheckpoint = saveFinalCheckpoint
    }
}

// MARK: - Workflow Stage & 8 Operation Kinds

public struct WorkflowStage: Codable, Identifiable, Equatable {
    public var id: UUID = UUID()
    public var name: String
    public var isEnabled: Bool = true
    public var kind: WorkflowStageKind
    public var handoff: StageHandoffPolicy = StageHandoffPolicy()

    public init(
        id: UUID = UUID(),
        name: String,
        isEnabled: Bool = true,
        kind: WorkflowStageKind,
        handoff: StageHandoffPolicy = StageHandoffPolicy()
    ) {
        self.id = id
        self.name = name
        self.isEnabled = isEnabled
        self.kind = kind
        self.handoff = handoff
    }
}

public enum WorkflowStageCategory: String, CaseIterable, Identifiable {
    case preparation = "Preparation"
    case loading = "Loading & Contact"
    case analysis = "Analysis & Studies"
    public var id: String { rawValue }
}

public enum WorkflowStageKind: Codable, Equatable {
    case equilibrateRelax(RelaxStageConfig)
    case strainLoad(StrainLoadStageConfig)
    case stressLoad(StressLoadStageConfig)
    case nanoindentation(IndenterStageConfig)
    case volterraPeierls(VolterraStageConfig)
    case geometrySurgery(SurgeryStageConfig)
    case stiffnessSpectrum(StiffnessStageConfig)
    case acousticStudy(AcousticStageConfig)

    public var displayTitle: String {
        switch self {
        case .equilibrateRelax: return "Equilibrate / Relax"
        case .strainLoad: return "Strain Load"
        case .stressLoad: return "Stress / Force Load"
        case .nanoindentation: return "Nanoindentation"
        case .volterraPeierls: return "Volterra / Peierls"
        case .geometrySurgery: return "Geometry Surgery"
        case .stiffnessSpectrum: return "Stiffness Eigenmodes"
        case .acousticStudy: return "Acoustic Stability"
        }
    }

    public var icon: String {
        switch self {
        case .equilibrateRelax: return "waveform.path.ecg.rectangle"
        case .strainLoad: return "arrow.left.and.right.righttriangle.left.righttriangle.right"
        case .stressLoad: return "arrow.up.and.down.and.arrow.left.and.right"
        case .nanoindentation: return "arrow.down.to.line.compact"
        case .volterraPeierls: return "circle.dotted"
        case .geometrySurgery: return "scissors"
        case .stiffnessSpectrum: return "point.3.filled.connected.trianglepath.dotted"
        case .acousticStudy: return "waveform.path.ecg"
        }
    }

    public var shortSlug: String {
        switch self {
        case .equilibrateRelax: return "relax"
        case .strainLoad: return "strain"
        case .stressLoad: return "stress"
        case .nanoindentation: return "indent"
        case .volterraPeierls: return "peierls"
        case .geometrySurgery: return "surgery"
        case .stiffnessSpectrum: return "stiffness"
        case .acousticStudy: return "acoustic"
        }
    }

    public var producesCheckpoint: Bool {
        switch self {
        case .stiffnessSpectrum, .acousticStudy: return false
        default: return true
        }
    }

    public var isAnalysisOnly: Bool {
        !producesCheckpoint
    }

    public static func defaultStage(for template: String) -> WorkflowStage {
        switch template {
        case "relax":
            return WorkflowStage(name: "Equilibrate / Relax", kind: .equilibrateRelax(RelaxStageConfig()))
        case "strain":
            return WorkflowStage(name: "Shear Loading", kind: .strainLoad(StrainLoadStageConfig()))
        case "stress":
            return WorkflowStage(name: "Stress Control", kind: .stressLoad(StressLoadStageConfig()))
        case "indent":
            return WorkflowStage(
                name: "Indent / Scratch / Unload",
                kind: .nanoindentation(IndenterStageConfig()),
                handoff: StageHandoffPolicy(usePreviousCheckpoint: true, reanchorReference: false, resetPlasticMemory: false, saveFinalCheckpoint: true)
            )
        case "peierls":
            return WorkflowStage(name: "Volterra / Peierls", kind: .volterraPeierls(VolterraStageConfig()))
        case "surgery":
            return WorkflowStage(name: "Recarve Cutout", kind: .geometrySurgery(SurgeryStageConfig()))
        case "stiffness":
            return WorkflowStage(name: "Stiffness Eigenmodes", kind: .stiffnessSpectrum(StiffnessStageConfig()))
        case "acoustic":
            return WorkflowStage(name: "Acoustic Stability", kind: .acousticStudy(AcousticStageConfig()))
        default:
            return WorkflowStage(name: "Shear Loading", kind: .strainLoad(StrainLoadStageConfig()))
        }
    }
}

public struct RelaxStageConfig: Codable, Equatable {
    public var useZeroStressPBC: Bool = false
    public var maxRemeshPasses: Int = 5
    public var enableRemeshing: Bool = true
    public var boundaryRules: [BoundaryZoneRuleModel] = []
    public var useCustomBoundaryRules: Bool = false

    public init(
        useZeroStressPBC: Bool = false,
        maxRemeshPasses: Int = 5,
        enableRemeshing: Bool = true,
        boundaryRules: [BoundaryZoneRuleModel] = [],
        useCustomBoundaryRules: Bool = false
    ) {
        self.useZeroStressPBC = useZeroStressPBC
        self.maxRemeshPasses = maxRemeshPasses
        self.enableRemeshing = enableRemeshing
        self.boundaryRules = boundaryRules
        self.useCustomBoundaryRules = useCustomBoundaryRules
    }
}

public struct StrainLoadStageConfig: Codable, Equatable {
    public var alphaStart: Double = 0.0
    public var alphaEnd: Double = 0.20
    public var stepSize: Double = 0.002
    public var enableRemeshing: Bool = true
    public var noiseLevel: Double = 0.04
    public var maxAvalanches: Int = 0
    public var useCustomBCs: Bool = false
    public var affineMode: String = "simple_shear_x"
    public var normalRatio: Double = 0.0
    public var primaryStressComponent: String = "auto"
    public var boundaryRules: [BoundaryZoneRuleModel] = []
    public var eigEvery: Int = 0
    public var eigAtAvalanche: Bool = false

    public init(
        alphaStart: Double = 0.0,
        alphaEnd: Double = 0.20,
        stepSize: Double = 0.002,
        enableRemeshing: Bool = true,
        noiseLevel: Double = 0.04,
        maxAvalanches: Int = 0,
        useCustomBCs: Bool = false,
        affineMode: String = "simple_shear_x",
        normalRatio: Double = 0.0,
        primaryStressComponent: String = "auto",
        boundaryRules: [BoundaryZoneRuleModel] = [],
        eigEvery: Int = 0,
        eigAtAvalanche: Bool = false
    ) {
        self.alphaStart = alphaStart
        self.alphaEnd = alphaEnd
        self.stepSize = stepSize
        self.enableRemeshing = enableRemeshing
        self.noiseLevel = noiseLevel
        self.maxAvalanches = maxAvalanches
        self.useCustomBCs = useCustomBCs
        self.affineMode = affineMode
        self.normalRatio = normalRatio
        self.primaryStressComponent = primaryStressComponent
        self.boundaryRules = boundaryRules
        self.eigEvery = eigEvery
        self.eigAtAvalanche = eigAtAvalanche
    }
}

public struct StressLoadStageConfig: Codable, Equatable {
    public var preset: String = "shear" // shear, uniaxial_y, uniaxial_x, cauchy_shear, cauchy_uniaxial_y, cauchy_uniaxial_x, relax_normal
    public var relaxStressFirst: Bool = true
    public var relaxStrain: Double = 0.0
    public var stressStart: Double = 0.0
    public var stressEnd: Double = 0.20
    public var stressStep: Double = 0.005
    public var enableRemeshing: Bool = true
    public var noiseLevel: Double = 0.02
    public var useSpecimenTractions: Bool = false
    public var boundaryRules: [BoundaryZoneRuleModel] = []

    public init(
        preset: String = "shear",
        relaxStressFirst: Bool = true,
        relaxStrain: Double = 0.0,
        stressStart: Double = 0.0,
        stressEnd: Double = 0.20,
        stressStep: Double = 0.005,
        enableRemeshing: Bool = true,
        noiseLevel: Double = 0.02,
        useSpecimenTractions: Bool = false,
        boundaryRules: [BoundaryZoneRuleModel] = []
    ) {
        self.preset = preset
        self.relaxStressFirst = relaxStressFirst
        self.relaxStrain = relaxStrain
        self.stressStart = stressStart
        self.stressEnd = stressEnd
        self.stressStep = stressStep
        self.enableRemeshing = enableRemeshing
        self.noiseLevel = noiseLevel
        self.useSpecimenTractions = useSpecimenTractions
        self.boundaryRules = boundaryRules
    }
}

public struct IndenterStageConfig: Codable, Equatable {
    public var shape: IndenterShapeModel = .cylinder
    public var contactMode: IndenterContactModeModel = .kinematic
    public var cx: Double = 0.50
    public var radiusA0: Double = 15.0
    public var startDepthA0: Double = 0.0
    public var endDepthA0: Double = 4.0
    public var lateralStrokeA0: Double = 0.0
    public var steps: Int = 20
    public var enableRemeshing: Bool = true
    public var penaltyStiffness: Double = 100.0
    public var wedgeHalfAngleDeg: Double = 70.3
    public var cushionSubsurface: Bool = true
    public var cushionOffsetA0: Double = 0.20
    public var bottomClampThicknessA0: Double = 2.0

    public init(
        shape: IndenterShapeModel = .cylinder,
        contactMode: IndenterContactModeModel = .kinematic,
        cx: Double = 0.50,
        radiusA0: Double = 15.0,
        startDepthA0: Double = 0.0,
        endDepthA0: Double = 4.0,
        lateralStrokeA0: Double = 0.0,
        steps: Int = 20,
        enableRemeshing: Bool = true,
        penaltyStiffness: Double = 100.0,
        wedgeHalfAngleDeg: Double = 70.3,
        cushionSubsurface: Bool = true,
        cushionOffsetA0: Double = 0.20,
        bottomClampThicknessA0: Double = 2.0
    ) {
        self.shape = shape
        self.contactMode = contactMode
        self.cx = cx
        self.radiusA0 = radiusA0
        self.startDepthA0 = startDepthA0
        self.endDepthA0 = endDepthA0
        self.lateralStrokeA0 = lateralStrokeA0
        self.steps = steps
        self.enableRemeshing = enableRemeshing
        self.penaltyStiffness = penaltyStiffness
        self.wedgeHalfAngleDeg = wedgeHalfAngleDeg
        self.cushionSubsurface = cushionSubsurface
        self.cushionOffsetA0 = cushionOffsetA0
        self.bottomClampThicknessA0 = bottomClampThicknessA0
    }
}

public struct VolterraStageConfig: Codable, Equatable {
    public var rFreeA0: Double = 20.0
    public var enableRemeshing: Bool = false
    public var exportFullMesh: Bool = true
    public var relaxMacroStress: Bool = false
    public var loadMode: CylinderLoadMode = .stress
    public var alphaStart: Double = 0.0
    public var alphaEnd: Double = 0.10
    public var stepSize: Double = 0.002
    public var coreShiftB: Double = 0.0
    public var cycleAmplitudeB: Double = 0.0
    public var stepRemesh: Bool = false
    public var averageStress: Bool = false
    public var dipoleEnabled: Bool = false
    public var dipoleDx: Int = 10
    public var dipoleDy: Int = 10

    public init(
        rFreeA0: Double = 20.0,
        enableRemeshing: Bool = false,
        exportFullMesh: Bool = true,
        relaxMacroStress: Bool = false,
        loadMode: CylinderLoadMode = .stress,
        alphaStart: Double = 0.0,
        alphaEnd: Double = 0.10,
        stepSize: Double = 0.002,
        coreShiftB: Double = 0.0,
        cycleAmplitudeB: Double = 0.0,
        stepRemesh: Bool = false,
        averageStress: Bool = false,
        dipoleEnabled: Bool = false,
        dipoleDx: Int = 10,
        dipoleDy: Int = 10
    ) {
        self.rFreeA0 = rFreeA0
        self.enableRemeshing = enableRemeshing
        self.exportFullMesh = exportFullMesh
        self.relaxMacroStress = relaxMacroStress
        self.loadMode = loadMode
        self.alphaStart = alphaStart
        self.alphaEnd = alphaEnd
        self.stepSize = stepSize
        self.coreShiftB = coreShiftB
        self.cycleAmplitudeB = cycleAmplitudeB
        self.stepRemesh = stepRemesh
        self.averageStress = averageStress
        self.dipoleEnabled = dipoleEnabled
        self.dipoleDx = dipoleDx
        self.dipoleDy = dipoleDy
    }
}

public struct SurgeryStageConfig: Codable, Equatable {
    public var cutout: GeometryCutoutItem = GeometryCutoutItem(type: .circle)
    public var outerShape: OuterDomainShape = .rectangle
    public var relaxAfterCarve: Bool = true
    public var boundaryRules: [BoundaryZoneRuleModel] = [
        BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
        BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 2.0)
    ]

    public init(
        cutout: GeometryCutoutItem = GeometryCutoutItem(type: .circle),
        outerShape: OuterDomainShape = .rectangle,
        relaxAfterCarve: Bool = true,
        boundaryRules: [BoundaryZoneRuleModel] = [
            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
            BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 2.0)
        ]
    ) {
        self.cutout = cutout
        self.outerShape = outerShape
        self.relaxAfterCarve = relaxAfterCarve
        self.boundaryRules = boundaryRules
    }
}

public struct StiffnessStageConfig: Codable, Equatable {
    public var evaluateOnUpstreamCheckpoint: Bool = true
    public var singleAlphaOnly: Bool = true
    public var alphaMin: Double = -0.30
    public var alphaMax: Double = 0.30
    public var dalpha: Double = 0.01
    public var uniqueLevelsOnly: Bool = true

    public init(
        evaluateOnUpstreamCheckpoint: Bool = true,
        singleAlphaOnly: Bool = true,
        alphaMin: Double = -0.30,
        alphaMax: Double = 0.30,
        dalpha: Double = 0.01,
        uniqueLevelsOnly: Bool = true
    ) {
        self.evaluateOnUpstreamCheckpoint = evaluateOnUpstreamCheckpoint
        self.singleAlphaOnly = singleAlphaOnly
        self.alphaMin = alphaMin
        self.alphaMax = alphaMax
        self.dalpha = dalpha
        self.uniqueLevelsOnly = uniqueLevelsOnly
    }
}

public struct AcousticStageConfig: Codable, Equatable {
    public var pathType: String = "simple_shear"
    public var shearThetaDeg: Double = 0.0
    public var alphaMin: Double = -0.5
    public var alphaMax: Double = 0.5
    public var dalpha: Double = 0.01
    public var onlyElasticConstants: Bool = false

    public init(
        pathType: String = "simple_shear",
        shearThetaDeg: Double = 0.0,
        alphaMin: Double = -0.5,
        alphaMax: Double = 0.5,
        dalpha: Double = 0.01,
        onlyElasticConstants: Bool = false
    ) {
        self.pathType = pathType
        self.shearThetaDeg = shearThetaDeg
        self.alphaMin = alphaMin
        self.alphaMax = alphaMax
        self.dalpha = dalpha
        self.onlyElasticConstants = onlyElasticConstants
    }
}

// MARK: - Stage Validation Diagnostics

public enum ValidationQuickFix: Equatable {
    case switchToFiniteSpecimen
    case enableSpecimenTractions(stageID: UUID)
}

public struct StageValidationIssue: Identifiable, Equatable {
    public enum Severity: String {
        case warning
        case error
    }
    public let id = UUID()
    public let stageID: UUID?
    public let severity: Severity
    public let message: String
    public let suggestion: String?
    public let quickFix: ValidationQuickFix?

    public init(
        stageID: UUID?,
        severity: Severity,
        message: String,
        suggestion: String?,
        quickFix: ValidationQuickFix? = nil
    ) {
        self.stageID = stageID
        self.severity = severity
        self.message = message
        self.suggestion = suggestion
        self.quickFix = quickFix
    }
}

public enum StageValidationEngine {
    public static func validate(_ scheme: WorkflowScheme) -> [StageValidationIssue] {
        var issues: [StageValidationIssue] = []

        if scheme.specimen.effectiveTriangularReference != scheme.specimen.triangularReference &&
            scheme.specimen.triangularReference {
            issues.append(StageValidationIssue(
                stageID: nil,
                severity: .error,
                message: "Triangular reference frame requires Triangular lattice and non-Zanzotto potential.",
                suggestion: "Disable Triangular Reference or switch lattice/potential."
            ))
        }
        if scheme.specimen.nx < 4 || scheme.specimen.ny < 4 {
            issues.append(StageValidationIssue(
                stageID: nil,
                severity: .warning,
                message: "Very small grid (\(scheme.specimen.nx)×\(scheme.specimen.ny)) may suffer severe boundary effects.",
                suggestion: "Use at least 16×16 for physical runs."
            ))
        }

        let enabled = scheme.stages.filter(\.isEnabled)
        if enabled.isEmpty {
            issues.append(StageValidationIssue(
                stageID: nil,
                severity: .warning,
                message: "No enabled stages in the pipeline.",
                suggestion: "Add or enable at least one operation."
            ))
        }

        var hasUpstreamCheckpoint = !scheme.specimen.initialCheckpointPath.isEmpty
        var hasFiniteBCs = !scheme.specimen.isPeriodicBase

        for stage in enabled {
            switch stage.kind {
            case .strainLoad(let cfg):
                if abs(cfg.stepSize) < 1e-12 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Step size Δα cannot be zero.",
                        suggestion: "Set a non-zero step size (e.g. 0.002)."
                    ))
                }
                if cfg.useCustomBCs && !hasFiniteBCs && !scheme.specimen.geometry.enabled {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "Custom specimen BCs applied on a Periodic Box base.",
                        suggestion: "Switch Specimen to Finite Specimen or disable custom BCs.",
                        quickFix: .switchToFiniteSpecimen
                    ))
                }
                if cfg.useCustomBCs { hasFiniteBCs = true }
            case .stressLoad(let cfg):
                if abs(cfg.stressStep) < 1e-12 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Stress step cannot be zero.",
                        suggestion: "Set a non-zero stress increment."
                    ))
                }
                if !cfg.useSpecimenTractions && hasFiniteBCs && !scheme.specimen.isPeriodicBase {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "PBC stress control expects a periodic cell.",
                        suggestion: "Enable 'Use Specimen Tractions / Dead Load' for finite specimens.",
                        quickFix: .enableSpecimenTractions(stageID: stage.id)
                    ))
                }
            case .nanoindentation(let cfg):
                if cfg.steps < 1 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Indenter stage needs at least 1 step.",
                        suggestion: "Set steps >= 10 for smooth load-depth curves."
                    ))
                }
                hasFiniteBCs = true
            case .geometrySurgery:
                if !hasUpstreamCheckpoint {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "Geometry Surgery has no upstream stage checkpoint yet.",
                        suggestion: "Add a Relax or Load stage before Surgery (or specify an initial .chk)."
                    ))
                }
                hasFiniteBCs = true
            case .stiffnessSpectrum(let cfg):
                if cfg.evaluateOnUpstreamCheckpoint && !hasUpstreamCheckpoint {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "Stiffness Eigenmodes expects an upstream checkpoint; it will fall back to the pristine specimen.",
                        suggestion: "Place a Relax or Load stage before Stiffness Eigenmodes."
                    ))
                }
            default:
                break
            }
            if stage.kind.producesCheckpoint {
                hasUpstreamCheckpoint = true
            }
        }
        return issues
    }
}
