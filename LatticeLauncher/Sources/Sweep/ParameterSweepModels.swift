import Foundation

// MARK: - Sweep Parameter Keys

public enum SweepParameterKey: Codable, Hashable, Identifiable {
    case seed
    case nx
    case ny
    case bulkK
    case beta
    case rotationAngle
    case gbAngle
    case gbTheta1
    case gbTheta2
    case numGrains
    case stageAlphaEnd(Int)
    case stageNoise(Int)
    case stageStepSize(Int)
    case stageIndenterDepth(Int)
    case stageNormalRatio(Int)
    case stageKBT(Int)
    case stageLangevinSteps(Int)
    case subgrainWithHAGB

    public var id: String { stableKey }

    public var stableKey: String {
        switch self {
        case .seed: return "seed"
        case .nx: return "nx"
        case .ny: return "ny"
        case .bulkK: return "bulkK"
        case .beta: return "beta"
        case .rotationAngle: return "rotationAngle"
        case .gbAngle: return "gbAngle"
        case .gbTheta1: return "gbTheta1"
        case .gbTheta2: return "gbTheta2"
        case .numGrains: return "numGrains"
        case .stageAlphaEnd(let i): return "stage[\(i)].alphaEnd"
        case .stageNoise(let i): return "stage[\(i)].noise"
        case .stageStepSize(let i): return "stage[\(i)].stepSize"
        case .stageIndenterDepth(let i): return "stage[\(i)].indenterDepth"
        case .stageNormalRatio(let i): return "stage[\(i)].normalRatio"
        case .stageKBT(let i): return "stage[\(i)].kBT"
        case .stageLangevinSteps(let i): return "stage[\(i)].langevinSteps"
        case .subgrainWithHAGB: return "subgrainWithHAGB"
        }
    }

    public var displayTitle: String {
        switch self {
        case .seed: return "Random Seed"
        case .nx: return "Lattice Size Nx"
        case .ny: return "Lattice Size Ny"
        case .bulkK: return "Bulk Modulus K"
        case .beta: return "Zanzotto β"
        case .rotationAngle: return "Crystal Rotation (°)"
        case .gbAngle: return "GB Inclination (°)"
        case .gbTheta1: return "Grain 1 Angle θ₁ (°)"
        case .gbTheta2: return "Grain 2 Angle θ₂ (°)"
        case .numGrains: return "Number of Grains"
        case .stageAlphaEnd(let i): return "Stage \(i + 1): Target α / σ"
        case .stageNoise(let i): return "Stage \(i + 1): Noise Level"
        case .stageStepSize(let i): return "Stage \(i + 1): Step Size Δα"
        case .stageIndenterDepth(let i): return "Stage \(i + 1): Indenter Depth (a₀)"
        case .stageNormalRatio(let i): return "Stage \(i + 1): Normal/Shear Ratio"
        case .stageKBT(let i): return "Stage \(i + 1): Thermal k_B T"
        case .stageLangevinSteps(let i): return "Stage \(i + 1): Langevin Steps"
        case .subgrainWithHAGB: return "Subgrain HAGB Frame (0/1)"
        }
    }

    public var shortColumnName: String {
        switch self {
        case .seed: return "seed"
        case .nx: return "Nx"
        case .ny: return "Ny"
        case .bulkK: return "K"
        case .beta: return "β"
        case .rotationAngle: return "θ (°)"
        case .gbAngle: return "φ_GB"
        case .gbTheta1: return "θ₁"
        case .gbTheta2: return "θ₂"
        case .numGrains: return "N_g"
        case .stageAlphaEnd(let i): return "S\(i + 1) α_end"
        case .stageNoise(let i): return "S\(i + 1) noise"
        case .stageStepSize(let i): return "S\(i + 1) dα"
        case .stageIndenterDepth(let i): return "S\(i + 1) depth"
        case .stageNormalRatio(let i): return "S\(i + 1) n/s"
        case .stageKBT(let i): return "S\(i + 1) kBT"
        case .stageLangevinSteps(let i): return "S\(i + 1) N_L"
        case .subgrainWithHAGB: return "HAGB"
        }
    }

    public var isInteger: Bool {
        switch self {
        case .seed, .nx, .ny, .numGrains, .stageLangevinSteps, .subgrainWithHAGB: return true
        default: return false
        }
    }

    public var defaultAxisSpec: SweepAxisSpec {
        switch self {
        case .subgrainWithHAGB:
            return .explicitValues([0, 1])
        case .stageKBT:
            return .explicitValues([0.02, 0.05, 0.08])
        case .stageLangevinSteps:
            return .intRange(start: 2000, end: 10000, step: 2000)
        case .seed:
            return .intRange(start: 1, end: 10, step: 1)
        case .nx, .ny:
            return .intRange(start: 32, end: 96, step: 16)
        case .numGrains:
            return .intRange(start: 4, end: 16, step: 4)
        default:
            return .linearRange(min: 0.01, max: 0.10, count: 5)
        }
    }

    public static func availableKeys(for scheme: WorkflowScheme) -> [SweepParameterKey] {
        var keys: [SweepParameterKey] = [.seed, .nx, .ny, .bulkK, .beta, .rotationAngle]
        if scheme.specimen.geometry.enabled {
            let mode = scheme.specimen.geometry.microstructure.mode
            if mode == .bicrystal {
                keys.append(contentsOf: [.gbAngle, .gbTheta1, .gbTheta2])
            } else if mode == .voronoi {
                keys.append(.numGrains)
            } else if mode == .subgrainNetwork {
                keys.append(.subgrainWithHAGB)
            }
        }
        for (i, stage) in scheme.stages.enumerated() {
            switch stage.kind {
            case .strainLoad(let c):
                keys.append(contentsOf: [.stageAlphaEnd(i), .stageNoise(i), .stageStepSize(i)])
                if c.affineMode == "combined_shear_normal" {
                    keys.append(.stageNormalRatio(i))
                }
                if c.langevinStepsPerLoad > 0 {
                    keys.append(.stageKBT(i))
                }
            case .stressLoad(let c):
                keys.append(contentsOf: [.stageAlphaEnd(i), .stageNoise(i), .stageStepSize(i)])
                if c.langevinStepsPerLoad > 0 {
                    keys.append(.stageKBT(i))
                }
            case .thermalAnneal:
                keys.append(contentsOf: [.stageKBT(i), .stageLangevinSteps(i)])
            case .nanoindentation:
                keys.append(.stageIndenterDepth(i))
            case .volterraPeierls:
                keys.append(contentsOf: [.stageAlphaEnd(i), .stageStepSize(i)])
            default:
                break
            }
        }
        return keys
    }
}

// MARK: - Axis Sampling Specifications

public enum SweepAxisSpec: Codable, Equatable {
    case linearRange(min: Double, max: Double, count: Int)
    case intRange(start: Int, end: Int, step: Int)
    case explicitValues([Double])
    case randomUniform(min: Double, max: Double, count: Int, rngSeed: UInt64)

    public var sampleCount: Int {
        switch self {
        case .linearRange(_, _, let count):
            return max(1, count)
        case .intRange(let start, let end, let step):
            let s = max(1, abs(step))
            if end < start { return 1 }
            return (end - start) / s + 1
        case .explicitValues(let vals):
            return max(0, vals.count)
        case .randomUniform(_, _, let count, _):
            return max(1, count)
        }
    }

    public func values() -> [Double] {
        switch self {
        case .linearRange(let minVal, let maxVal, let count):
            let n = max(1, count)
            if n == 1 { return [minVal] }
            let step = (maxVal - minVal) / Double(n - 1)
            return (0..<n).map { minVal + Double($0) * step }
        case .intRange(let start, let end, let step):
            let s = max(1, abs(step))
            if end < start { return [Double(start)] }
            var out: [Double] = []
            var v = start
            while v <= end {
                out.append(Double(v))
                v += s
            }
            return out
        case .explicitValues(let vals):
            return vals
        case .randomUniform(let minVal, let maxVal, let count, let rngSeed):
            var rng = SplitMix64(seed: rngSeed)
            let n = max(1, count)
            return (0..<n).map { _ in
                minVal + rng.nextUnitDouble() * (maxVal - minVal)
            }
        }
    }

    public var bounds: (Double, Double) {
        switch self {
        case .linearRange(let a, let b, _): return (min(a, b), max(a, b))
        case .intRange(let a, let b, _): return (Double(min(a, b)), Double(max(a, b)))
        case .explicitValues(let vals):
            guard let lo = vals.min(), let hi = vals.max() else { return (0, 0) }
            return (lo, hi)
        case .randomUniform(let a, let b, _, _): return (min(a, b), max(a, b))
        }
    }
}

public struct SweepAxis: Codable, Identifiable, Equatable {
    public var id: UUID
    public var key: SweepParameterKey
    public var spec: SweepAxisSpec
    public var isEnabled: Bool

    public init(
        id: UUID = UUID(),
        key: SweepParameterKey = .seed,
        spec: SweepAxisSpec = .intRange(start: 1, end: 10, step: 1),
        isEnabled: Bool = true
    ) {
        self.id = id
        self.key = key
        self.spec = spec
        self.isEnabled = isEnabled
    }
}

public enum SweepCombinationMode: Codable, Equatable {
    case cartesianGrid
    case latinHypercube(sampleCount: Int, rngSeed: UInt64)

    public var title: String {
        switch self {
        case .cartesianGrid: return "Cartesian Grid"
        case .latinHypercube: return "Latin Hypercube (LHS)"
        }
    }
}

// MARK: - Deterministic PRNG (SplitMix64)

public struct SplitMix64 {
    private var state: UInt64

    public init(seed: UInt64) {
        self.state = seed == 0 ? 0x9e3779b97f4a7c15 : seed
    }

    public mutating func nextUInt64() -> UInt64 {
        state &+= 0x9e3779b97f4a7c15
        var z = state
        z = (z ^ (z >> 30)) &* 0xbf58476d1ce4e5b9
        z = (z ^ (z >> 27)) &* 0x94d049bb133111eb
        return z ^ (z >> 31)
    }

    public mutating func nextUnitDouble() -> Double {
        Double(nextUInt64() >> 11) * (1.0 / 9007199254740992.0)
    }

    public mutating func shuffle<T>(_ array: inout [T]) {
        guard array.count > 1 else { return }
        for i in stride(from: array.count - 1, through: 1, by: -1) {
            let j = Int(nextUInt64() % UInt64(i + 1))
            array.swapAt(i, j)
        }
    }
}

// MARK: - Root Sweep Configuration & Job Expansion

public struct SweepJobSpec: Identifiable, Equatable {
    public var id: String { runID }
    public let runIndex: Int
    public let runID: String
    public let overrides: [SweepParameterKey: Double]
    public let relativeFolderName: String
}

public struct ParameterSweepConfig: Codable, Equatable {
    public var enabled: Bool = false
    public var axes: [SweepAxis] = [
        SweepAxis(key: .seed, spec: .intRange(start: 1, end: 20, step: 1))
    ]
    public var combinationMode: SweepCombinationMode = .cartesianGrid
    public var maxParallelWorkers: Int = max(1, min(8, ProcessInfo.processInfo.activeProcessorCount / 2))
    public var ompThreadsPerWorker: Int = max(1, ProcessInfo.processInfo.activeProcessorCount / max(1, min(8, ProcessInfo.processInfo.activeProcessorCount / 2)))
    public var compactDiskMode: Bool = true
    public var reuseSharedPrefixStages: Bool = true
    public var maxRunsCap: Int = 10_000

    public init() {}

    public var activeAxes: [SweepAxis] {
        axes.filter { $0.isEnabled && $0.spec.sampleCount > 0 }
    }

    public var estimatedRunCount: Int {
        let active = activeAxes
        guard !active.isEmpty else { return 0 }
        switch combinationMode {
        case .cartesianGrid:
            var total = 1
            for ax in active {
                let c = max(1, ax.spec.sampleCount)
                if total > maxRunsCap / c {
                    return maxRunsCap
                }
                total *= c
            }
            return total
        case .latinHypercube(let sampleCount, _):
            return min(maxRunsCap, max(1, sampleCount))
        }
    }

    public func expandRuns(limit: Int? = nil) -> [SweepJobSpec] {
        let active = activeAxes
        guard !active.isEmpty else { return [] }
        let cap = min(limit ?? maxRunsCap, maxRunsCap)
        var paramRows: [[SweepParameterKey: Double]] = []

        switch combinationMode {
        case .cartesianGrid:
            let axisValues = active.map { ($0.key, $0.spec.values()) }
            guard axisValues.allSatisfy({ !$0.1.isEmpty }) else { return [] }
            paramRows.append([:])
            for (key, vals) in axisValues {
                var next: [[SweepParameterKey: Double]] = []
                next.reserveCapacity(min(cap, paramRows.count * vals.count))
                outer: for row in paramRows {
                    for v in vals {
                        var copy = row
                        copy[key] = v
                        next.append(copy)
                        if next.count >= cap { break outer }
                    }
                }
                paramRows = next
                if paramRows.count >= cap { break }
            }

        case .latinHypercube(let sampleCount, let rngSeed):
            let n = min(cap, max(1, sampleCount))
            var rng = SplitMix64(seed: rngSeed)
            var strataPerAxis: [[Double]] = []
            for ax in active {
                let (lo, hi) = ax.spec.bounds
                if case .explicitValues(let explicitVals) = ax.spec, !explicitVals.isEmpty {
                    var sampled = (0..<n).map { i in explicitVals[i % explicitVals.count] }
                    rng.shuffle(&sampled)
                    strataPerAxis.append(sampled)
                } else {
                    var perm = Array(0..<n)
                    rng.shuffle(&perm)
                    let vals = perm.map { slot -> Double in
                        let u = (Double(slot) + rng.nextUnitDouble()) / Double(n)
                        let raw = lo + u * (hi - lo)
                        return ax.key.isInteger ? raw.rounded() : raw
                    }
                    strataPerAxis.append(vals)
                }
            }
            paramRows.reserveCapacity(n)
            for rowIdx in 0..<n {
                var dict: [SweepParameterKey: Double] = [:]
                for (axIdx, ax) in active.enumerated() {
                    dict[ax.key] = strataPerAxis[axIdx][rowIdx]
                }
                paramRows.append(dict)
            }
        }

        let width = max(4, String(max(1, paramRows.count)).count)
        return paramRows.enumerated().map { idx, overrides in
            let runID = String(format: "run_%0*d", width, idx + 1)
            return SweepJobSpec(
                runIndex: idx,
                runID: runID,
                overrides: overrides,
                relativeFolderName: "runs/\(runID)"
            )
        }
    }
}

// MARK: - Lightweight Scalar Run Summary (for 1,000–10,000 Row Manifests)

public enum BatchRunStatus: String, Codable, Equatable {
    case pending
    case running
    case completed
    case failed
    case cancelled
}

public struct BatchRunSummary: Codable, Identifiable, Equatable {
    public var id: String { runID }
    public let runIndex: Int
    public let runID: String
    public var status: BatchRunStatus
    public var durationSec: Double
    public var parameters: [String: Double]
    public var peakStress: Double?
    public var yieldStrain: Double?
    public var finalStress: Double?
    public var finalEnergy: Double?
    public var avalancheCount: Int
    public var maxStressDrop: Double?
    public var minLambda: Double?
    public var finalDislocations: Int?
    public var finalMeanAbsMisorientDeg: Double?
    public var finalDisorderFrac: Double?
    public var relativeDirectory: String
    public var errorMessage: String?

    public init(
        runIndex: Int,
        runID: String,
        status: BatchRunStatus,
        durationSec: Double = 0,
        parameters: [String: Double] = [:],
        peakStress: Double? = nil,
        yieldStrain: Double? = nil,
        finalStress: Double? = nil,
        finalEnergy: Double? = nil,
        avalancheCount: Int = 0,
        maxStressDrop: Double? = nil,
        minLambda: Double? = nil,
        finalDislocations: Int? = nil,
        finalMeanAbsMisorientDeg: Double? = nil,
        finalDisorderFrac: Double? = nil,
        relativeDirectory: String = "",
        errorMessage: String? = nil
    ) {
        self.runIndex = runIndex
        self.runID = runID
        self.status = status
        self.durationSec = durationSec
        self.parameters = parameters
        self.peakStress = peakStress
        self.yieldStrain = yieldStrain
        self.finalStress = finalStress
        self.finalEnergy = finalEnergy
        self.avalancheCount = avalancheCount
        self.maxStressDrop = maxStressDrop
        self.minLambda = minLambda
        self.finalDislocations = finalDislocations
        self.finalMeanAbsMisorientDeg = finalMeanAbsMisorientDeg
        self.finalDisorderFrac = finalDisorderFrac
        self.relativeDirectory = relativeDirectory
        self.errorMessage = errorMessage
    }

    public init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        runIndex = try c.decode(Int.self, forKey: .runIndex)
        runID = try c.decode(String.self, forKey: .runID)
        status = try c.decode(BatchRunStatus.self, forKey: .status)
        durationSec = try c.decodeIfPresent(Double.self, forKey: .durationSec) ?? 0
        parameters = try c.decodeIfPresent([String: Double].self, forKey: .parameters) ?? [:]
        peakStress = try c.decodeIfPresent(Double.self, forKey: .peakStress)
        yieldStrain = try c.decodeIfPresent(Double.self, forKey: .yieldStrain)
        finalStress = try c.decodeIfPresent(Double.self, forKey: .finalStress)
        finalEnergy = try c.decodeIfPresent(Double.self, forKey: .finalEnergy)
        avalancheCount = try c.decodeIfPresent(Int.self, forKey: .avalancheCount) ?? 0
        maxStressDrop = try c.decodeIfPresent(Double.self, forKey: .maxStressDrop)
        minLambda = try c.decodeIfPresent(Double.self, forKey: .minLambda)
        finalDislocations = try c.decodeIfPresent(Int.self, forKey: .finalDislocations)
        finalMeanAbsMisorientDeg = try c.decodeIfPresent(Double.self, forKey: .finalMeanAbsMisorientDeg)
        finalDisorderFrac = try c.decodeIfPresent(Double.self, forKey: .finalDisorderFrac)
        relativeDirectory = try c.decodeIfPresent(String.self, forKey: .relativeDirectory) ?? ""
        errorMessage = try c.decodeIfPresent(String.self, forKey: .errorMessage)
    }

    public func metricValue(for metric: BatchMetricKind) -> Double? {
        switch metric {
        case .peakStress: return peakStress
        case .yieldStrain: return yieldStrain
        case .finalStress: return finalStress
        case .finalEnergy: return finalEnergy
        case .avalancheCount: return Double(avalancheCount)
        case .maxStressDrop: return maxStressDrop
        case .minLambda: return minLambda
        case .finalDislocations: return finalDislocations.map(Double.init)
        case .finalMeanAbsMisorientDeg: return finalMeanAbsMisorientDeg
        case .finalDisorderFrac: return finalDisorderFrac
        case .durationSec: return durationSec
        }
    }
}

public enum BatchMetricKind: String, CaseIterable, Identifiable {
    case peakStress = "Peak Stress"
    case yieldStrain = "Yield Strain"
    case finalStress = "Final Stress"
    case finalEnergy = "Final Energy"
    case avalancheCount = "Avalanche Count"
    case maxStressDrop = "Max Stress Drop"
    case minLambda = "Min Eigenvalue λ"
    case finalDislocations = "Final Dislocations"
    case finalMeanAbsMisorientDeg = "Final Mean |Δθ| (°)"
    case finalDisorderFrac = "Final Disorder Fraction"
    case durationSec = "Runtime (s)"

    public var id: String { rawValue }
}
