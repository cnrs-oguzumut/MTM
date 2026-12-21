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
    public var autoScaleSupercell: Bool = true
    public var seed: Int = 42
    public var initialCheckpointPath: String = ""
    public var geometry: MacroscopicGeometryConfigModel = MacroscopicGeometryConfigModel()

    public init() {}

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        nx = try c.decodeIfPresent(Int.self, forKey: .nx) ?? 40
        ny = try c.decodeIfPresent(Int.self, forKey: .ny) ?? 40
        latticeSymmetry = try c.decodeIfPresent(LatticeSymmetry.self, forKey: .latticeSymmetry) ?? .square
        potentialMode = try c.decodeIfPresent(PotentialMode.self, forKey: .potentialMode) ?? .zanzotto
        triangularReference = try c.decodeIfPresent(Bool.self, forKey: .triangularReference) ?? false
        beta = try c.decodeIfPresent(Double.self, forKey: .beta) ?? -0.25
        bulkK = try c.decodeIfPresent(Double.self, forKey: .bulkK) ?? 5.0
        boundaryRegime = try c.decodeIfPresent(SpecimenRegime.self, forKey: .boundaryRegime) ?? .periodic
        useRotation = try c.decodeIfPresent(Bool.self, forKey: .useRotation) ?? false
        rotationAngle = try c.decodeIfPresent(Double.self, forKey: .rotationAngle) ?? 0.0
        cslM = try c.decodeIfPresent(Int.self, forKey: .cslM) ?? 1
        cslN = try c.decodeIfPresent(Int.self, forKey: .cslN) ?? 0
        cslKx = try c.decodeIfPresent(Int.self, forKey: .cslKx) ?? 1
        cslKy = try c.decodeIfPresent(Int.self, forKey: .cslKy) ?? 1
        autoScaleSupercell = try c.decodeIfPresent(Bool.self, forKey: .autoScaleSupercell) ?? true
        seed = try c.decodeIfPresent(Int.self, forKey: .seed) ?? 42
        initialCheckpointPath = try c.decodeIfPresent(String.self, forKey: .initialCheckpointPath) ?? ""
        geometry = try c.decodeIfPresent(MacroscopicGeometryConfigModel.self, forKey: .geometry) ?? MacroscopicGeometryConfigModel()
    }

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
    public var eigModes: Int = 5
    public var eigVectors: Int = 2
    public var ompThreads: Int = max(1, ProcessInfo.processInfo.activeProcessorCount - 2)
    public var blasThreads: Int = max(1, ProcessInfo.processInfo.activeProcessorCount - 2)
    public var checkpointInterval: Int = 200
    public var stressDropThreshold: Double = 0.10
    public var saveVTKEvery: Int = 10
    public var saveSurgeryVTK: Bool = false
    public var traceAvalanche: Bool = false
    public var saveTriangleData: Bool = false
    public var compactOutput: Bool = false
    public var customBaseOutputDirectory: String = ""

    public init() {}

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        let defaultThreads = max(1, ProcessInfo.processInfo.activeProcessorCount - 2)
        preconditioner = try c.decodeIfPresent(PreconditionerType.self, forKey: .preconditioner) ?? .stiffness
        gradTol = try c.decodeIfPresent(Double.self, forKey: .gradTol) ?? 1e-6
        precondRefreshEvery = try c.decodeIfPresent(Int.self, forKey: .precondRefreshEvery) ?? 0
        precondFromStep = try c.decodeIfPresent(Int.self, forKey: .precondFromStep) ?? 0
        eigenSolver = try c.decodeIfPresent(EigenSolverType.self, forKey: .eigenSolver) ?? .fast
        eigModes = try c.decodeIfPresent(Int.self, forKey: .eigModes) ?? 5
        eigVectors = try c.decodeIfPresent(Int.self, forKey: .eigVectors) ?? 2
        ompThreads = try c.decodeIfPresent(Int.self, forKey: .ompThreads) ?? defaultThreads
        blasThreads = try c.decodeIfPresent(Int.self, forKey: .blasThreads) ?? defaultThreads
        checkpointInterval = try c.decodeIfPresent(Int.self, forKey: .checkpointInterval) ?? 200
        stressDropThreshold = try c.decodeIfPresent(Double.self, forKey: .stressDropThreshold) ?? 0.10
        saveVTKEvery = try c.decodeIfPresent(Int.self, forKey: .saveVTKEvery) ?? 10
        saveSurgeryVTK = try c.decodeIfPresent(Bool.self, forKey: .saveSurgeryVTK) ?? false
        traceAvalanche = try c.decodeIfPresent(Bool.self, forKey: .traceAvalanche) ?? false
        saveTriangleData = try c.decodeIfPresent(Bool.self, forKey: .saveTriangleData) ?? false
        compactOutput = try c.decodeIfPresent(Bool.self, forKey: .compactOutput) ?? false
        customBaseOutputDirectory = try c.decodeIfPresent(String.self, forKey: .customBaseOutputDirectory) ?? ""
    }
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
    case staircaseShift(ShiftStageConfig)
    case volterraPeierls(VolterraStageConfig)
    case geometrySurgery(SurgeryStageConfig)
    case thermalAnneal(LangevinAnnealStageConfig)
    case gbEnergySweep(GBSweepStageConfig)
    case stiffnessSpectrum(StiffnessStageConfig)
    case acousticStudy(AcousticStageConfig)

    public var displayTitle: String {
        switch self {
        case .equilibrateRelax: return "Equilibrate / Relax"
        case .strainLoad: return "Strain Load"
        case .stressLoad: return "Stress / Force Load"
        case .nanoindentation: return "Nanoindentation"
        case .staircaseShift: return "Staircase Shift"
        case .volterraPeierls: return "Volterra / Peierls"
        case .geometrySurgery: return "Geometry Surgery"
        case .thermalAnneal: return "Thermal Anneal (Langevin)"
        case .gbEnergySweep: return "GB Energy Sweep γ_GB(Δθ)"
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
        case .staircaseShift: return "stairs"
        case .volterraPeierls: return "circle.dotted"
        case .geometrySurgery: return "scissors"
        case .thermalAnneal: return "flame.fill"
        case .gbEnergySweep: return "chart.xyaxis.line"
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
        case .staircaseShift: return "shift"
        case .volterraPeierls: return "peierls"
        case .geometrySurgery: return "surgery"
        case .thermalAnneal: return "anneal"
        case .gbEnergySweep: return "gb_sweep"
        case .stiffnessSpectrum: return "stiffness"
        case .acousticStudy: return "acoustic"
        }
    }

    public var producesCheckpoint: Bool {
        switch self {
        case .stiffnessSpectrum, .acousticStudy, .staircaseShift, .gbEnergySweep: return false
        default: return true
        }
    }

    public var isAnalysisOnly: Bool {
        switch self {
        case .stiffnessSpectrum, .acousticStudy: return true
        default: return false
        }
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
        case "shift":
            return WorkflowStage(name: "Staircase Shift", kind: .staircaseShift(ShiftStageConfig()))
        case "peierls":
            return WorkflowStage(name: "Volterra / Peierls", kind: .volterraPeierls(VolterraStageConfig()))
        case "surgery":
            return WorkflowStage(name: "Recarve Cutout", kind: .geometrySurgery(SurgeryStageConfig()))
        case "anneal":
            return WorkflowStage(name: "Thermal Anneal (Langevin)", kind: .thermalAnneal(LangevinAnnealStageConfig()))
        case "gb_sweep":
            return WorkflowStage(name: "GB Energy Sweep", kind: .gbEnergySweep(GBSweepStageConfig()))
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

public enum LangevinPrecondMode: String, Codable, CaseIterable, Identifiable {
    case laplacian = "laplacian"
    case none = "none"

    public var id: String { rawValue }
    public var displayName: String {
        switch self {
        case .laplacian: return "Laplacian (Preconditioned)"
        case .none: return "Plain (Identity M = I)"
        }
    }
}

public struct LangevinAnnealStageConfig: Codable, Equatable {
    public var kBT: Double = 0.05
    public var dt: Double = 0.002
    public var numSteps: Int = 5000
    public var preconditioner: LangevinPrecondMode = .laplacian
    public var precondShiftRel: Double = 1e-4
    public var useMALA: Bool = false
    public var enableRemeshing: Bool = true
    public var remeshCheckEvery: Int = 10
    public var fullRemeshEvery: Int = 500
    public var preRelaxPasses: Int = 5
    public var logEvery: Int = 50
    public var saveVTKEvery: Int = 500
    public var quenchSnapshots: Bool = true

    public var estimatedTau: Double {
        Double(max(0, numSteps)) * max(0.0, dt)
    }

    public init(
        kBT: Double = 0.05,
        dt: Double = 0.002,
        numSteps: Int = 5000,
        preconditioner: LangevinPrecondMode = .laplacian,
        precondShiftRel: Double = 1e-4,
        useMALA: Bool = false,
        enableRemeshing: Bool = true,
        remeshCheckEvery: Int = 10,
        fullRemeshEvery: Int = 500,
        preRelaxPasses: Int = 5,
        logEvery: Int = 50,
        saveVTKEvery: Int = 500,
        quenchSnapshots: Bool = true
    ) {
        self.kBT = kBT
        self.dt = dt
        self.numSteps = numSteps
        self.preconditioner = preconditioner
        self.precondShiftRel = precondShiftRel
        self.useMALA = useMALA
        self.enableRemeshing = enableRemeshing
        self.remeshCheckEvery = remeshCheckEvery
        self.fullRemeshEvery = fullRemeshEvery
        self.preRelaxPasses = preRelaxPasses
        self.logEvery = logEvery
        self.saveVTKEvery = saveVTKEvery
        self.quenchSnapshots = quenchSnapshots
    }

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        kBT = try c.decodeIfPresent(Double.self, forKey: .kBT) ?? 0.05
        dt = try c.decodeIfPresent(Double.self, forKey: .dt) ?? 0.002
        numSteps = try c.decodeIfPresent(Int.self, forKey: .numSteps) ?? 5000
        preconditioner = try c.decodeIfPresent(LangevinPrecondMode.self, forKey: .preconditioner) ?? .laplacian
        precondShiftRel = try c.decodeIfPresent(Double.self, forKey: .precondShiftRel) ?? 1e-4
        useMALA = try c.decodeIfPresent(Bool.self, forKey: .useMALA) ?? false
        enableRemeshing = try c.decodeIfPresent(Bool.self, forKey: .enableRemeshing) ?? true
        remeshCheckEvery = try c.decodeIfPresent(Int.self, forKey: .remeshCheckEvery) ?? 10
        fullRemeshEvery = try c.decodeIfPresent(Int.self, forKey: .fullRemeshEvery) ?? 500
        preRelaxPasses = try c.decodeIfPresent(Int.self, forKey: .preRelaxPasses) ?? 5
        logEvery = try c.decodeIfPresent(Int.self, forKey: .logEvery) ?? 50
        saveVTKEvery = try c.decodeIfPresent(Int.self, forKey: .saveVTKEvery) ?? 500
        quenchSnapshots = try c.decodeIfPresent(Bool.self, forKey: .quenchSnapshots) ?? true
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
    public var langevinStepsPerLoad: Int = 0
    public var langevinKBT: Double = 0.05
    public var langevinDt: Double = 0.002
    public var langevinPreconditioner: LangevinPrecondMode = .laplacian
    public var langevinUseMALA: Bool = false
    public var langevinRemeshEvery: Int = 10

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
        eigAtAvalanche: Bool = false,
        langevinStepsPerLoad: Int = 0,
        langevinKBT: Double = 0.05,
        langevinDt: Double = 0.002,
        langevinPreconditioner: LangevinPrecondMode = .laplacian,
        langevinUseMALA: Bool = false,
        langevinRemeshEvery: Int = 10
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
        self.langevinStepsPerLoad = langevinStepsPerLoad
        self.langevinKBT = langevinKBT
        self.langevinDt = langevinDt
        self.langevinPreconditioner = langevinPreconditioner
        self.langevinUseMALA = langevinUseMALA
        self.langevinRemeshEvery = langevinRemeshEvery
    }

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        alphaStart = try c.decodeIfPresent(Double.self, forKey: .alphaStart) ?? 0.0
        alphaEnd = try c.decodeIfPresent(Double.self, forKey: .alphaEnd) ?? 0.20
        stepSize = try c.decodeIfPresent(Double.self, forKey: .stepSize) ?? 0.002
        enableRemeshing = try c.decodeIfPresent(Bool.self, forKey: .enableRemeshing) ?? true
        noiseLevel = try c.decodeIfPresent(Double.self, forKey: .noiseLevel) ?? 0.04
        maxAvalanches = try c.decodeIfPresent(Int.self, forKey: .maxAvalanches) ?? 0
        useCustomBCs = try c.decodeIfPresent(Bool.self, forKey: .useCustomBCs) ?? false
        affineMode = try c.decodeIfPresent(String.self, forKey: .affineMode) ?? "simple_shear_x"
        normalRatio = try c.decodeIfPresent(Double.self, forKey: .normalRatio) ?? 0.0
        primaryStressComponent = try c.decodeIfPresent(String.self, forKey: .primaryStressComponent) ?? "auto"
        boundaryRules = try c.decodeIfPresent([BoundaryZoneRuleModel].self, forKey: .boundaryRules) ?? []
        eigEvery = try c.decodeIfPresent(Int.self, forKey: .eigEvery) ?? 0
        eigAtAvalanche = try c.decodeIfPresent(Bool.self, forKey: .eigAtAvalanche) ?? false
        langevinStepsPerLoad = try c.decodeIfPresent(Int.self, forKey: .langevinStepsPerLoad) ?? 0
        langevinKBT = try c.decodeIfPresent(Double.self, forKey: .langevinKBT) ?? 0.05
        langevinDt = try c.decodeIfPresent(Double.self, forKey: .langevinDt) ?? 0.002
        langevinPreconditioner = try c.decodeIfPresent(LangevinPrecondMode.self, forKey: .langevinPreconditioner) ?? .laplacian
        langevinUseMALA = try c.decodeIfPresent(Bool.self, forKey: .langevinUseMALA) ?? false
        langevinRemeshEvery = try c.decodeIfPresent(Int.self, forKey: .langevinRemeshEvery) ?? 10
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
    public var eigEvery: Int = 0
    public var eigAtAvalanche: Bool = false
    public var langevinStepsPerLoad: Int = 0
    public var langevinKBT: Double = 0.05
    public var langevinDt: Double = 0.002
    public var langevinPreconditioner: LangevinPrecondMode = .laplacian
    public var langevinUseMALA: Bool = false
    public var langevinRemeshEvery: Int = 10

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
        boundaryRules: [BoundaryZoneRuleModel] = [],
        eigEvery: Int = 0,
        eigAtAvalanche: Bool = false,
        langevinStepsPerLoad: Int = 0,
        langevinKBT: Double = 0.05,
        langevinDt: Double = 0.002,
        langevinPreconditioner: LangevinPrecondMode = .laplacian,
        langevinUseMALA: Bool = false,
        langevinRemeshEvery: Int = 10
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
        self.eigEvery = eigEvery
        self.eigAtAvalanche = eigAtAvalanche
        self.langevinStepsPerLoad = langevinStepsPerLoad
        self.langevinKBT = langevinKBT
        self.langevinDt = langevinDt
        self.langevinPreconditioner = langevinPreconditioner
        self.langevinUseMALA = langevinUseMALA
        self.langevinRemeshEvery = langevinRemeshEvery
    }

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        preset = try c.decodeIfPresent(String.self, forKey: .preset) ?? "shear"
        relaxStressFirst = try c.decodeIfPresent(Bool.self, forKey: .relaxStressFirst) ?? true
        relaxStrain = try c.decodeIfPresent(Double.self, forKey: .relaxStrain) ?? 0.0
        stressStart = try c.decodeIfPresent(Double.self, forKey: .stressStart) ?? 0.0
        stressEnd = try c.decodeIfPresent(Double.self, forKey: .stressEnd) ?? 0.20
        stressStep = try c.decodeIfPresent(Double.self, forKey: .stressStep) ?? 0.005
        enableRemeshing = try c.decodeIfPresent(Bool.self, forKey: .enableRemeshing) ?? true
        noiseLevel = try c.decodeIfPresent(Double.self, forKey: .noiseLevel) ?? 0.02
        useSpecimenTractions = try c.decodeIfPresent(Bool.self, forKey: .useSpecimenTractions) ?? false
        boundaryRules = try c.decodeIfPresent([BoundaryZoneRuleModel].self, forKey: .boundaryRules) ?? []
        eigEvery = try c.decodeIfPresent(Int.self, forKey: .eigEvery) ?? 0
        eigAtAvalanche = try c.decodeIfPresent(Bool.self, forKey: .eigAtAvalanche) ?? false
        langevinStepsPerLoad = try c.decodeIfPresent(Int.self, forKey: .langevinStepsPerLoad) ?? 0
        langevinKBT = try c.decodeIfPresent(Double.self, forKey: .langevinKBT) ?? 0.05
        langevinDt = try c.decodeIfPresent(Double.self, forKey: .langevinDt) ?? 0.002
        langevinPreconditioner = try c.decodeIfPresent(LangevinPrecondMode.self, forKey: .langevinPreconditioner) ?? .laplacian
        langevinUseMALA = try c.decodeIfPresent(Bool.self, forKey: .langevinUseMALA) ?? false
        langevinRemeshEvery = try c.decodeIfPresent(Int.self, forKey: .langevinRemeshEvery) ?? 10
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
    public var useCustomBoundaryRules: Bool = false
    public var boundaryRules: [BoundaryZoneRuleModel] = []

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
        bottomClampThicknessA0: Double = 2.0,
        useCustomBoundaryRules: Bool = false,
        boundaryRules: [BoundaryZoneRuleModel] = []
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
        self.useCustomBoundaryRules = useCustomBoundaryRules
        self.boundaryRules = boundaryRules
    }

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        self.shape = try c.decodeIfPresent(IndenterShapeModel.self, forKey: .shape) ?? .cylinder
        self.contactMode = try c.decodeIfPresent(IndenterContactModeModel.self, forKey: .contactMode) ?? .kinematic
        self.cx = try c.decodeIfPresent(Double.self, forKey: .cx) ?? 0.50
        self.radiusA0 = try c.decodeIfPresent(Double.self, forKey: .radiusA0) ?? 15.0
        self.startDepthA0 = try c.decodeIfPresent(Double.self, forKey: .startDepthA0) ?? 0.0
        self.endDepthA0 = try c.decodeIfPresent(Double.self, forKey: .endDepthA0) ?? 4.0
        self.lateralStrokeA0 = try c.decodeIfPresent(Double.self, forKey: .lateralStrokeA0) ?? 0.0
        self.steps = try c.decodeIfPresent(Int.self, forKey: .steps) ?? 20
        self.enableRemeshing = try c.decodeIfPresent(Bool.self, forKey: .enableRemeshing) ?? true
        self.penaltyStiffness = try c.decodeIfPresent(Double.self, forKey: .penaltyStiffness) ?? 100.0
        self.wedgeHalfAngleDeg = try c.decodeIfPresent(Double.self, forKey: .wedgeHalfAngleDeg) ?? 70.3
        self.cushionSubsurface = try c.decodeIfPresent(Bool.self, forKey: .cushionSubsurface) ?? true
        self.cushionOffsetA0 = try c.decodeIfPresent(Double.self, forKey: .cushionOffsetA0) ?? 0.20
        self.bottomClampThicknessA0 = try c.decodeIfPresent(Double.self, forKey: .bottomClampThicknessA0) ?? 2.0
        self.useCustomBoundaryRules = try c.decodeIfPresent(Bool.self, forKey: .useCustomBoundaryRules) ?? false
        self.boundaryRules = try c.decodeIfPresent([BoundaryZoneRuleModel].self, forKey: .boundaryRules) ?? []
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
    public var cylinderSigmaXX: Double = 0.0
    public var cylinderSigmaYY: Double = 0.0
    public var stressTol: Double = 1e-5
    public var maxMacroIters: Int = 30
    public var eigEvery: Int = 0
    public var eigAtAvalanche: Bool = false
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
        cylinderSigmaXX: Double = 0.0,
        cylinderSigmaYY: Double = 0.0,
        stressTol: Double = 1e-5,
        maxMacroIters: Int = 30,
        eigEvery: Int = 0,
        eigAtAvalanche: Bool = false,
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
        self.cylinderSigmaXX = cylinderSigmaXX
        self.cylinderSigmaYY = cylinderSigmaYY
        self.stressTol = stressTol
        self.maxMacroIters = maxMacroIters
        self.eigEvery = eigEvery
        self.eigAtAvalanche = eigAtAvalanche
        self.dipoleEnabled = dipoleEnabled
        self.dipoleDx = dipoleDx
        self.dipoleDy = dipoleDy
    }

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        rFreeA0 = try c.decodeIfPresent(Double.self, forKey: .rFreeA0) ?? 20.0
        enableRemeshing = try c.decodeIfPresent(Bool.self, forKey: .enableRemeshing) ?? false
        exportFullMesh = try c.decodeIfPresent(Bool.self, forKey: .exportFullMesh) ?? true
        relaxMacroStress = try c.decodeIfPresent(Bool.self, forKey: .relaxMacroStress) ?? false
        loadMode = try c.decodeIfPresent(CylinderLoadMode.self, forKey: .loadMode) ?? .stress
        alphaStart = try c.decodeIfPresent(Double.self, forKey: .alphaStart) ?? 0.0
        alphaEnd = try c.decodeIfPresent(Double.self, forKey: .alphaEnd) ?? 0.10
        stepSize = try c.decodeIfPresent(Double.self, forKey: .stepSize) ?? 0.002
        coreShiftB = try c.decodeIfPresent(Double.self, forKey: .coreShiftB) ?? 0.0
        cycleAmplitudeB = try c.decodeIfPresent(Double.self, forKey: .cycleAmplitudeB) ?? 0.0
        stepRemesh = try c.decodeIfPresent(Bool.self, forKey: .stepRemesh) ?? false
        averageStress = try c.decodeIfPresent(Bool.self, forKey: .averageStress) ?? false
        cylinderSigmaXX = try c.decodeIfPresent(Double.self, forKey: .cylinderSigmaXX) ?? 0.0
        cylinderSigmaYY = try c.decodeIfPresent(Double.self, forKey: .cylinderSigmaYY) ?? 0.0
        stressTol = try c.decodeIfPresent(Double.self, forKey: .stressTol) ?? 1e-5
        maxMacroIters = try c.decodeIfPresent(Int.self, forKey: .maxMacroIters) ?? 30
        eigEvery = try c.decodeIfPresent(Int.self, forKey: .eigEvery) ?? 0
        eigAtAvalanche = try c.decodeIfPresent(Bool.self, forKey: .eigAtAvalanche) ?? false
        dipoleEnabled = try c.decodeIfPresent(Bool.self, forKey: .dipoleEnabled) ?? false
        dipoleDx = try c.decodeIfPresent(Int.self, forKey: .dipoleDx) ?? 10
        dipoleDy = try c.decodeIfPresent(Int.self, forKey: .dipoleDy) ?? 10
    }
}

public struct ShiftStageConfig: Codable, Equatable {
    public var amplitude: Double = 2.0
    public var stepSize: Double = 0.02
    public var perturbMesh: Bool = false
    public var enableRemeshing: Bool = true

    public init(
        amplitude: Double = 2.0,
        stepSize: Double = 0.02,
        perturbMesh: Bool = false,
        enableRemeshing: Bool = true
    ) {
        self.amplitude = amplitude
        self.stepSize = stepSize
        self.perturbMesh = perturbMesh
        self.enableRemeshing = enableRemeshing
    }

    public var estimatedTotalSteps: Int {
        let amp = max(0.0, amplitude)
        let du = max(1e-6, abs(stepSize))
        var hLevel = 0.0
        var vLevel = 0.0
        var count = 0
        while hLevel < amp - 1e-12 || vLevel < amp - 1e-12 {
            if hLevel < amp - 1e-12 {
                let nextH = min(amp, hLevel + 1.0)
                count += max(1, Int(ceil((nextH - hLevel) / du - 1e-9)))
                hLevel = nextH
            }
            if vLevel < amp - 1e-12 {
                let nextV = min(amp, vLevel + 1.0)
                count += max(1, Int(ceil((nextV - vLevel) / du - 1e-9)))
                vLevel = nextV
            }
        }
        return count
    }
}

public struct GBSweepStageConfig: Codable, Equatable {
    public var continuousMode: Bool = true
    public var thetaMinDeg: Double = 0.0
    public var thetaMaxDeg: Double = 45.0
    public var deltaThetaStepDeg: Double = 2.5
    public var includeExactCusps: Bool = true
    public var useCuratedCSLOnly: Bool = true
    public var autoCommensurateBox: Bool = true
    public var autoScanGBShift: Bool = false
    public var gbShiftScanSteps: Int = 9
    public var enableRemeshing: Bool = true

    public init(
        continuousMode: Bool = true,
        thetaMinDeg: Double = 0.0,
        thetaMaxDeg: Double = 45.0,
        deltaThetaStepDeg: Double = 2.5,
        includeExactCusps: Bool = true,
        useCuratedCSLOnly: Bool = true,
        autoCommensurateBox: Bool = true,
        autoScanGBShift: Bool = false,
        gbShiftScanSteps: Int = 9,
        enableRemeshing: Bool = true
    ) {
        self.continuousMode = continuousMode
        self.thetaMinDeg = thetaMinDeg
        self.thetaMaxDeg = thetaMaxDeg
        self.deltaThetaStepDeg = deltaThetaStepDeg
        self.includeExactCusps = includeExactCusps
        self.useCuratedCSLOnly = useCuratedCSLOnly
        self.autoCommensurateBox = autoCommensurateBox
        self.autoScanGBShift = autoScanGBShift
        self.gbShiftScanSteps = gbShiftScanSteps
        self.enableRemeshing = enableRemeshing
    }

    public func candidates(for lattice: LatticeSymmetry) -> [CSLRationalMatch] {
        let isTri = (lattice == .triangular)
        if continuousMode {
            return CSLRationalizer.buildContinuousSweep(
                thetaMinDeg: thetaMinDeg,
                thetaMaxDeg: thetaMaxDeg,
                stepDeltaThetaDeg: max(0.25, deltaThetaStepDeg),
                isTriangular: isTri,
                includeExactCusps: includeExactCusps
            )
        }
        let symDeg = isTri ? 60.0 : 90.0
        let lo = min(thetaMinDeg, thetaMaxDeg)
        let hi = min(0.5 * symDeg, max(thetaMinDeg, thetaMaxDeg))
        let source: [CSLRationalMatch]
        if isTri {
            source = useCuratedCSLOnly ? CSLRationalizer.curatedTriangularCatalog : CSLRationalizer.allTriangularCandidates
        } else {
            source = useCuratedCSLOnly ? CSLRationalizer.curatedCatalog : CSLRationalizer.allCandidates
        }
        return source.filter { $0.halfAngleDeg >= lo - 1e-4 && $0.halfAngleDeg <= hi + 1e-4 }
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
    case switchToPeriodicSpecimen
    case setTriangularZanzottoBeta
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
                if cfg.langevinStepsPerLoad > 0 && (cfg.langevinKBT < 0 || cfg.langevinDt <= 0) {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Thermal assist requires k_B T ≥ 0 and Δτ > 0.",
                        suggestion: "Fix k_B T and Step Δτ inside Thermal Assist."
                    ))
                }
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
                if cfg.useSpecimenTractions {
                    let activeRules = cfg.boundaryRules.isEmpty ? scheme.specimen.geometry.boundary_rules : cfg.boundaryRules
                    let hasLoadRule = activeRules.contains { $0.enabled && ($0.kind == .traction || $0.kind == .forceGrip) }
                    if !hasLoadRule {
                        issues.append(StageValidationIssue(
                            stageID: stage.id, severity: .warning,
                            message: "No active dead-load traction or rigid force grip rule.",
                            suggestion: "Add a Prescribed Traction or Rigid Force Grip boundary rule."
                        ))
                    }
                }
                if cfg.langevinStepsPerLoad > 0 && (cfg.langevinKBT < 0 || cfg.langevinDt <= 0) {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Thermal assist requires k_B T ≥ 0 and Δτ > 0.",
                        suggestion: "Fix k_B T and Step Δτ inside Thermal Assist."
                    ))
                }
            case .thermalAnneal(let cfg):
                if cfg.kBT < 0 || cfg.dt <= 0 || cfg.numSteps < 0 || cfg.logEvery < 1 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Thermal Anneal requires k_B T ≥ 0, Δτ > 0, steps ≥ 0, and log interval ≥ 1.",
                        suggestion: "Use e.g. k_B T = 0.05, Δτ = 0.002, steps = 5000, log every 50."
                    ))
                }
                if cfg.useMALA && cfg.dt > 0.001 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "Large Δτ (\(DoubleField.formatDecimal(cfg.dt))) may reduce MALA acceptance.",
                        suggestion: "Use Δτ ≤ 0.0005–0.001 when Exact MALA is enabled."
                    ))
                }
                if !scheme.specimen.isPeriodicBase && !scheme.specimen.geometry.microstructure.isPeriodic {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "Thermal Anneal (Langevin) runs on the periodic torus (T²).",
                        suggestion: "Switch Initial Specimen Base Regime to Periodic Box (PBC).",
                        quickFix: .switchToPeriodicSpecimen
                    ))
                }
                if scheme.specimen.latticeSymmetry == .triangular &&
                    scheme.specimen.potentialMode == .zanzotto &&
                    scheme.specimen.beta < 0.5 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "Zanzotto β = \(DoubleField.formatDecimal(scheme.specimen.beta)) favors a square crystal over triangular during thermal annealing.",
                        suggestion: "Use β = 3.5 (true triangular ground state) or Lennard-Jones Mode 1.",
                        quickFix: .setTriangularZanzottoBeta
                    ))
                }
            case .staircaseShift(let cfg):
                if cfg.amplitude <= 0 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Shift amplitude must be positive.",
                        suggestion: "Set amplitude > 0 (e.g. 2.0 a₀)."
                    ))
                }
                if abs(cfg.stepSize) < 1e-12 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Shift step Δu cannot be zero.",
                        suggestion: "Set a non-zero step size (e.g. 0.02 a₀)."
                    ))
                }
            case .gbEnergySweep(let cfg):
                if cfg.deltaThetaStepDeg <= 0 {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "Misorientation step Δθ must be positive.",
                        suggestion: "Set Δθ > 0 (e.g. 2.5°)."
                    ))
                }
                if cfg.thetaMaxDeg < cfg.thetaMinDeg {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .error,
                        message: "θ Max must be ≥ θ Min.",
                        suggestion: "Swap θ Min and θ Max."
                    ))
                }
                if cfg.candidates(for: scheme.specimen.latticeSymmetry).isEmpty {
                    issues.append(StageValidationIssue(
                        stageID: stage.id, severity: .warning,
                        message: "No CSL candidates fall within [θ Min, θ Max].",
                        suggestion: "Widen the angle range or enable Continuous Sweep."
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
