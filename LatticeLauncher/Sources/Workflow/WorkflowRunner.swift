import Foundation
import Combine
import SwiftUI

// MARK: - Stage Run State & Stitched Telemetry Models

public struct StageRunSummary: Equatable {
    public let stepCount: Int
    public let finalAlpha: Double?
    public let finalStress: Double?
    public let peakStress: Double?
    public let finalEnergy: Double?
    public let avalancheCount: Int
    public let minLambda: Double?
    public let finalDislocations: Int?
    public let finalMeanAbsMisorientDeg: Double?
    public let finalDisorderFrac: Double?

    public init(
        stepCount: Int = 0,
        finalAlpha: Double? = nil,
        finalStress: Double? = nil,
        peakStress: Double? = nil,
        finalEnergy: Double? = nil,
        avalancheCount: Int = 0,
        minLambda: Double? = nil,
        finalDislocations: Int? = nil,
        finalMeanAbsMisorientDeg: Double? = nil,
        finalDisorderFrac: Double? = nil
    ) {
        self.stepCount = stepCount
        self.finalAlpha = finalAlpha
        self.finalStress = finalStress
        self.peakStress = peakStress
        self.finalEnergy = finalEnergy
        self.avalancheCount = avalancheCount
        self.minLambda = minLambda
        self.finalDislocations = finalDislocations
        self.finalMeanAbsMisorientDeg = finalMeanAbsMisorientDeg
        self.finalDisorderFrac = finalDisorderFrac
    }
}

public enum WorkflowStageRunState: Equatable {
    case pending
    case running(step: Int, alpha: Double, stress: Double, energy: Double, elapsed: TimeInterval)
    case completed(duration: TimeInterval, finalCheckpointPath: String?, summary: StageRunSummary)
    case failed(exitCode: Int32, message: String)
    case stopped
    case skipped

    public var isRunning: Bool {
        if case .running = self { return true }
        return false
    }

    public var isCompleted: Bool {
        if case .completed = self { return true }
        return false
    }

    public var statusLabel: String {
        switch self {
        case .pending: return "Pending"
        case .running(let step, let alpha, _, _, _):
            return String(format: "Step %d · α=%.3f", locale: Locale(identifier: "en_US_POSIX"), step, alpha)
        case .completed(let dur, _, _):
            return String(format: "Done (%.1fs)", locale: Locale(identifier: "en_US_POSIX"), dur)
        case .failed(let code, _):
            return "Failed (\(code))"
        case .stopped:
            return "Stopped"
        case .skipped:
            return "Skipped"
        }
    }

    public var color: Color {
        switch self {
        case .pending: return AppTheme.statusReady
        case .running: return AppTheme.statusRunning
        case .completed: return AppTheme.statusDone
        case .failed: return AppTheme.statusError
        case .stopped, .skipped: return AppTheme.statusWarning
        }
    }

    public var checkpointPath: String? {
        if case .completed(_, let path, _) = self { return path }
        return nil
    }
}

public struct StitchedCurvePoint: Identifiable, Equatable {
    public let id: String
    public let globalIndex: Int
    public let stageID: UUID
    public let stageIndex: Int
    public let stageName: String
    public let localIteration: Int
    public let alpha: Double
    public let cumulativeAlpha: Double
    public let postStress: Double
    public let preStress: Double
    public let postEnergy: Double
    public let preEnergy: Double
    public let effectiveStrain: Double
    public let indenterLoad: Double
    public let shouldRemesh: Bool
    public let cauchyXX: Double
    public let cauchyXY: Double
    public let cauchyYY: Double
    public let hydrostaticPressure: Double
    public let piola11: Double
    public let piola12: Double
    public let piola22: Double
    public let vonMisesAvg: Double
    public let vonMisesMax: Double
    public let meanContactPressure: Double
    public let contactAtoms: Double
    public let elasticEnergy: Double?
    public let coreShift: Double?
    public let coreShiftRelaxed: Double?
    public let appliedSigmaXY: Double?
    public let burgers: Double?
    public let coreStart: Double?
    public var isLangevin: Bool = false
    public var tau: Double? = nil
    public var energyLive: Double? = nil
    public var energyQuenched: Double? = nil
    public var minDetF: Double? = nil
    public var dislocations: Int? = nil
    public var meanAbsMisorientDeg: Double? = nil
    public var stdOrientDeg: Double? = nil
    public var disorderFrac: Double? = nil
    public var flips: Int? = nil

    public func value(for component: StressComponentType) -> Double {
        switch component {
        case .primary: return postStress
        case .cauchyXY: return cauchyXY
        case .cauchyXX: return cauchyXX
        case .cauchyYY: return cauchyYY
        case .hydrostaticPressure: return hydrostaticPressure
        case .piola12: return piola12
        case .piola11: return piola11
        case .piola22: return piola22
        case .vonMisesAvg: return vonMisesAvg
        case .vonMisesMax: return vonMisesMax
        case .indenterLoad: return indenterLoad
        case .meanContactPressure: return meanContactPressure
        case .contactAtoms: return contactAtoms
        case .effectiveStrain: return effectiveStrain
        case .coreShift: return coreShift ?? 0.0
        case .appliedSigmaXY: return appliedSigmaXY ?? 0.0
        }
    }
}

public struct StitchedEigenPoint: Identifiable, Equatable {
    public let id: String
    public let stageID: UUID
    public let stageIndex: Int
    public let stageName: String
    public let cumulativeAlpha: Double
    public let point: EigenPoint
}

public struct StageBoundaryMarker: Identifiable, Equatable {
    public var id: UUID { stageID }
    public let stageID: UUID
    public let stageIndex: Int
    public let stageName: String
    public let globalIndex: Int
    public let cumulativeAlpha: Double
}

public struct CrossStageVTKFrame: Identifiable, Equatable {
    public var id: String { fileURL.path }
    public let stageID: UUID
    public let stageIndex: Int
    public let stageName: String
    public let fileURL: URL
    public let filename: String
    public let loadParameter: Double?
    public let matchedPointIndex: Int?
}

// MARK: - Lightweight Shared CSV Reader (reusable by BatchSweepRunner)

public enum EigenLogParser {
    /// Header-aware parser for `eigen_log.csv` (reads `lambda_1` col 5 / named column, NOT `FailedShifts` col 3).
    public static func parse(fileAt path: String) -> [EigenPoint] {
        guard let content = try? String(contentsOfFile: path, encoding: .utf8) else { return [] }
        let lines = content.components(separatedBy: .newlines)
        var colIndex: [String: Int] = [:]
        var points: [EigenPoint] = []
        points.reserveCapacity(lines.count)

        for raw in lines {
            let trimmed = raw.trimmingCharacters(in: .whitespacesAndNewlines)
            if trimmed.isEmpty { continue }
            let parts = trimmed.components(separatedBy: ",").map { $0.trimmingCharacters(in: .whitespaces) }
            if parts.first == "Iteration" {
                colIndex = [:]
                for (i, name) in parts.enumerated() {
                    colIndex[name.lowercased()] = i
                }
                continue
            }
            guard parts.count >= 6,
                  let iter = Int(parts[0]),
                  let alpha = Double(parts[1]), alpha.isFinite else { continue }
            let trigger = parts[2]
            let failedIdx = colIndex["failedshifts"] ?? 3
            let failed = (failedIdx < parts.count ? Int(parts[failedIdx]) : nil) ?? 0
            let lam1Idx = colIndex["lambda_1"] ?? colIndex["lambda1"] ?? 5
            guard lam1Idx < parts.count, let lam1 = Double(parts[lam1Idx]), lam1.isFinite else { continue }
            let lam2Idx = colIndex["lambda_2"] ?? colIndex["lambda2"] ?? 6
            let lam2: Double? = (lam2Idx < parts.count ? Double(parts[lam2Idx]) : nil).flatMap { $0.isFinite ? $0 : nil }
            let strainIdx = colIndex["strain"]
            let strain: Double? = strainIdx.flatMap { $0 < parts.count ? Double(parts[$0]) : nil }.flatMap { $0.isFinite ? $0 : nil }
            let lamBoxIdx = colIndex["lambda_box"]
            let lamBox: Double? = lamBoxIdx.flatMap { $0 < parts.count ? Double(parts[$0]) : nil }.flatMap { $0.isFinite ? $0 : nil }
            let boxTanIdx = colIndex["box_tangent"]
            let boxTan: Double? = boxTanIdx.flatMap { $0 < parts.count ? Double(parts[$0]) : nil }.flatMap { $0.isFinite ? $0 : nil }

            points.append(EigenPoint(
                iteration: iter,
                alpha: alpha,
                trigger: trigger,
                lambdaMin: lam1,
                lambda2: lam2,
                failedShifts: failed,
                strain: strain,
                lambdaBox: lamBox,
                boxTangent: boxTan
            ))
        }
        return points.sorted { a, b in
            if a.iteration != b.iteration { return a.iteration < b.iteration }
            return a.alpha < b.alpha
        }
    }
}

public enum GBEnergyCSVParser {
    /// Parses `gb_energy_summary.csv` (16 cols) or `gb_energy_vs_misorientation.csv` (20 cols).
    public static func parse(fileAt path: String) -> [GBEnergyPoint] {
        guard let content = try? String(contentsOfFile: path, encoding: .utf8) else { return [] }
        let lines = content.components(separatedBy: .newlines)
        var headerCols: [String]? = nil
        var points: [GBEnergyPoint] = []
        for raw in lines {
            let trimmed = raw.trimmingCharacters(in: .whitespacesAndNewlines)
            if trimmed.isEmpty { continue }
            let parts = trimmed.components(separatedBy: ",").map { $0.trimmingCharacters(in: .whitespaces) }
            if trimmed.hasPrefix("MisorientationDeg") {
                headerCols = parts
                continue
            }
            guard parts.count >= 13,
                  let misori = Double(parts[0]),
                  let half = Double(parts[1]),
                  let th1 = Double(parts[2]),
                  let th2 = Double(parts[3]),
                  let gbAng = Double(parts[4]),
                  let nx = Int(parts[5]),
                  let ny = Int(parts[6]),
                  let lGB = Double(parts[7]),
                  let lInt = Double(parts[8]),
                  let totE = Double(parts[9]),
                  let intE = Double(parts[10]),
                  let gTot = Double(parts[11]),
                  let gInt = Double(parts[12]),
                  misori.isFinite, gTot.isFinite, gInt.isFinite else { continue }
            let gap = parts.count > 13 ? (Double(parts[13]) ?? 0.0) : 0.0
            let dMin = parts.count > 14 ? (Double(parts[14]) ?? 0.0) : 0.0
            var sigma = 0, m = 0, n = 0
            var vtkPath = ""
            var shiftPar = 0.0
            if let hdr = headerCols {
                if let i = hdr.firstIndex(of: "Sigma"), i < parts.count { sigma = Int(parts[i]) ?? 0 }
                if let i = hdr.firstIndex(of: "m"), i < parts.count { m = Int(parts[i]) ?? 0 }
                if let i = hdr.firstIndex(of: "n"), i < parts.count { n = Int(parts[i]) ?? 0 }
                if let i = hdr.firstIndex(of: "RelaxedVTKPath"), i < parts.count { vtkPath = parts[i] }
                if let i = hdr.firstIndex(of: "ShiftParA0"), i < parts.count { shiftPar = Double(parts[i]) ?? 0.0 }
            } else if parts.count == 16 {
                shiftPar = Double(parts[15]) ?? 0.0
            } else if parts.count >= 19 {
                sigma = Int(parts[15]) ?? 0
                m = Int(parts[16]) ?? 0
                n = Int(parts[17]) ?? 0
                vtkPath = parts[18]
                if parts.count >= 20 { shiftPar = Double(parts[19]) ?? 0.0 }
            }
            points.append(GBEnergyPoint(
                misorientationDeg: misori,
                halfAngleDeg: half,
                theta1Deg: th1,
                theta2Deg: th2,
                gbAngleDeg: gbAng,
                nx: nx,
                ny: ny,
                lengthGBA0: lGB,
                lengthIntA0: lInt,
                totalEnergy: totE,
                interiorEnergy: intE,
                gbEnergyTotal: gTot,
                gbEnergyInterior: gInt,
                normalGapA0: gap,
                seamDMinA0: dMin,
                tangentialShiftA0: shiftPar,
                sigma: sigma,
                m: m,
                n: n,
                relaxedVTKPath: vtkPath
            ))
        }
        return points.sorted { $0.misorientationDeg < $1.misorientationDeg }
    }
}

public enum EnergyStressCSVParser {
    public struct ParsedRow {
        public let iteration: Int
        public let alpha: Double
        public let preEnergy: Double
        public let postEnergy: Double
        public let preStress: Double
        public let postStress: Double
        public let shouldRemesh: Bool
        public let cauchyXX: Double
        public let cauchyXY: Double
        public let cauchyYY: Double
        public let hydrostaticPressure: Double
        public let piola11: Double
        public let piola12: Double
        public let piola22: Double
        public let vonMisesAvg: Double
        public let vonMisesMax: Double
        public let indenterLoad: Double
        public let meanContactPressure: Double
        public let contactAtoms: Double
        public let effectiveStrain: Double
        public let elasticEnergy: Double?
        public let coreShift: Double?
        public let coreShiftRelaxed: Double?
        public let appliedSigmaXY: Double?
        public let burgers: Double?
        public let coreStart: Double?
    }

    public static func parse(fileAt path: String) -> [ParsedRow] {
        guard let content = try? String(contentsOfFile: path, encoding: .utf8) else { return [] }
        let lines = content.components(separatedBy: .newlines)
        var colMap: [String: Int] = [:]
        if let header = lines.first(where: { $0.hasPrefix("Iteration") }) {
            let names = header.components(separatedBy: ",").map { $0.trimmingCharacters(in: .whitespacesAndNewlines) }
            for (i, n) in names.enumerated() { colMap[n] = i }
        }

        var rows: [ParsedRow] = []
        rows.reserveCapacity(lines.count)
        for line in lines {
            let trimmed = line.trimmingCharacters(in: .whitespacesAndNewlines)
            if trimmed.isEmpty || trimmed.hasPrefix("Iteration") { continue }
            let parts = trimmed.components(separatedBy: ",")
            guard parts.count >= 11,
                  let iter = Int(parts[0].trimmingCharacters(in: .whitespaces)),
                  let alpha = Double(parts[1].trimmingCharacters(in: .whitespaces)),
                  let preE = Double(parts[2].trimmingCharacters(in: .whitespaces)),
                  let preS = Double(parts[3].trimmingCharacters(in: .whitespaces)),
                  let postE = Double(parts[4].trimmingCharacters(in: .whitespaces)),
                  let postS = Double(parts[5].trimmingCharacters(in: .whitespaces)),
                  alpha.isFinite, postE.isFinite, postS.isFinite else {
                continue
            }
            func col(_ idx: Int, fallback: Double = 0.0) -> Double {
                guard idx < parts.count,
                      let v = Double(parts[idx].trimmingCharacters(in: .whitespaces)),
                      v.isFinite else { return fallback }
                return v
            }
            func optCol(_ name: String) -> Double? {
                guard let idx = colMap[name], idx < parts.count,
                      let v = Double(parts[idx].trimmingCharacters(in: .whitespaces)),
                      v.isFinite else { return nil }
                return v
            }
            let remeshStr = parts[10].trimmingCharacters(in: .whitespacesAndNewlines)
            let remesh = (remeshStr == "1" || remeshStr.lowercased() == "true")
            let effStrain = optCol("EffectiveStrain") ?? alpha
            rows.append(ParsedRow(
                iteration: iter,
                alpha: alpha,
                preEnergy: preE,
                postEnergy: postE,
                preStress: preS,
                postStress: postS,
                shouldRemesh: remesh,
                cauchyXX: col(11),
                cauchyXY: col(12, fallback: postS),
                cauchyYY: col(13),
                hydrostaticPressure: col(14),
                piola11: col(15),
                piola12: col(16),
                piola22: col(17),
                vonMisesAvg: col(18),
                vonMisesMax: col(19),
                indenterLoad: col(20),
                meanContactPressure: col(21),
                contactAtoms: col(22),
                effectiveStrain: effStrain,
                elasticEnergy: optCol("ElasticEnergy"),
                coreShift: optCol("CoreShift"),
                coreShiftRelaxed: optCol("CoreShiftRelaxed"),
                appliedSigmaXY: optCol("AppliedSigmaXY"),
                burgers: optCol("Burgers"),
                coreStart: optCol("CoreStart")
            ))
        }
        return rows
    }

    public static func readMinLambda(inDirectory dir: String) -> Double? {
        let eigenPath = (dir as NSString).appendingPathComponent("eigen_log.csv")
        let eigs = EigenLogParser.parse(fileAt: eigenPath)
        if let m = eigs.map(\.lambdaMin).min() {
            return m
        }
        let stiffPath = (dir as NSString).appendingPathComponent("stiffness_shear_study.csv")
        if let content = try? String(contentsOfFile: stiffPath, encoding: .utf8) {
            let lines = content.components(separatedBy: .newlines)
            guard let header = lines.first else { return nil }
            let cols = header.components(separatedBy: ",").map { $0.trimmingCharacters(in: .whitespaces) }
            let lamIdx = cols.firstIndex(where: { $0.lowercased().contains("lambda1") || $0.lowercased().contains("lambda_min") }) ?? 1
            var minVal: Double? = nil
            for line in lines.dropFirst() {
                let parts = line.components(separatedBy: ",")
                if lamIdx < parts.count, let v = Double(parts[lamIdx].trimmingCharacters(in: .whitespaces)), v.isFinite {
                    minVal = min(minVal ?? v, v)
                }
            }
            return minVal
        }
        return nil
    }

    public static func summarize(directory: String, stressDropThreshold: Double = 0.10) -> StageRunSummary {
        let csvPath = (directory as NSString).appendingPathComponent("energy_stress_log.csv")
        let rows = parse(fileAt: csvPath)
        let minLam = readMinLambda(inDirectory: directory)
        guard !rows.isEmpty else {
            return StageRunSummary(minLambda: minLam)
        }
        var peakStress = rows[0].postStress
        var avalanches = 0
        for row in rows {
            if abs(row.postStress) > abs(peakStress) {
                peakStress = row.postStress
            }
            let drop = row.preStress - row.postStress
            let ref = max(1e-8, abs(row.preStress))
            if row.preEnergy - row.postEnergy > 1e-8 && (drop / ref >= stressDropThreshold || row.shouldRemesh) {
                avalanches += 1
            }
        }
        let last = rows[rows.count - 1]
        return StageRunSummary(
            stepCount: rows.count,
            finalAlpha: last.alpha,
            finalStress: last.postStress,
            peakStress: peakStress,
            finalEnergy: last.postEnergy,
            avalancheCount: avalanches,
            minLambda: minLam
        )
    }
}

public enum LangevinLogCSVParser {
    public struct ParsedRow {
        public let step: Int
        public let tau: Double
        public let energyLive: Double
        public let energyQuenched: Double
        public let minDetF: Double
        public let accepted: Bool
        public let halvings: Int
        public let flips: Int
        public let fullRemesh: Bool
        public let dislocations: Int
        public let meanAbsMisorientDeg: Double
        public let stdOrientDeg: Double
        public let disorderFrac: Double
        public let gradRMS: Double
    }

    public static func parse(fileAt path: String) -> [ParsedRow] {
        guard let content = try? String(contentsOfFile: path, encoding: .utf8) else { return [] }
        let lines = content.components(separatedBy: .newlines)
        var colMap: [String: Int] = [:]
        var rows: [ParsedRow] = []
        rows.reserveCapacity(lines.count)

        for raw in lines {
            let trimmed = raw.trimmingCharacters(in: .whitespacesAndNewlines)
            if trimmed.isEmpty { continue }
            let parts = trimmed.components(separatedBy: ",").map { $0.trimmingCharacters(in: .whitespaces) }
            if parts.first == "Step" {
                colMap = [:]
                for (i, name) in parts.enumerated() { colMap[name] = i }
                continue
            }
            func dCol(_ name: String, _ fallbackIdx: Int, fallback: Double = 0.0) -> Double {
                let idx = colMap[name] ?? fallbackIdx
                guard idx < parts.count, let v = Double(parts[idx]), v.isFinite else { return fallback }
                return v
            }
            func iCol(_ name: String, _ fallbackIdx: Int, fallback: Int = 0) -> Int {
                let idx = colMap[name] ?? fallbackIdx
                guard idx < parts.count, let v = Int(parts[idx]) else { return fallback }
                return v
            }
            guard parts.count >= 4, let step = Int(parts[0]) else { continue }
            let tau = dCol("Tau", 1)
            let eLive = dCol("EnergyLive", 2)
            let eQuench = dCol("EnergyQuenched", 3, fallback: eLive)
            rows.append(ParsedRow(
                step: step,
                tau: tau,
                energyLive: eLive,
                energyQuenched: eQuench,
                minDetF: dCol("MinDetF", 4, fallback: 1.0),
                accepted: iCol("Accepted", 5, fallback: 1) != 0,
                halvings: iCol("Halvings", 6),
                flips: iCol("Flips", 7),
                fullRemesh: iCol("FullRemesh", 8) != 0,
                dislocations: iCol("Dislocations", 9),
                meanAbsMisorientDeg: dCol("MeanAbsMisorientDeg", 10),
                stdOrientDeg: dCol("StdOrientDeg", 11),
                disorderFrac: dCol("DisorderFrac", 12),
                gradRMS: dCol("GradRMS", 13)
            ))
        }
        return rows
    }

    public static func summarize(directory: String) -> StageRunSummary {
        let csvPath = (directory as NSString).appendingPathComponent("langevin_log.csv")
        let rows = parse(fileAt: csvPath)
        guard let last = rows.last else { return StageRunSummary() }
        let remeshCount = rows.filter { $0.step > 0 && ($0.flips > 0 || $0.fullRemesh) }.count
        return StageRunSummary(
            stepCount: last.step,
            finalAlpha: last.tau,
            finalStress: nil,
            peakStress: nil,
            finalEnergy: last.energyQuenched,
            avalancheCount: remeshCount,
            minLambda: nil,
            finalDislocations: last.dislocations,
            finalMeanAbsMisorientDeg: last.meanAbsMisorientDeg,
            finalDisorderFrac: last.disorderFrac
        )
    }
}

// MARK: - Sequential Multi-Stage Workflow Runner

@MainActor
public final class WorkflowRunner: ObservableObject {
    @Published public var stageStates: [UUID: WorkflowStageRunState] = [:]
    @Published public var stageWorkingDirectories: [UUID: String] = [:]
    @Published public var stitchedPoints: [StitchedCurvePoint] = []
    @Published public var stitchedEigenPoints: [StitchedEigenPoint] = []
    @Published public var stageRotationPoints: [UUID: [LatticeRotationPoint]] = [:]
    @Published public var stitchedRotationPoints: [LatticeRotationPoint] = []
    @Published public var stitchedGBEnergyPoints: [GBEnergyPoint] = []
    @Published public var latestDislocationProfile: DislocationProfileJSONRoot? = nil
    @Published public var gbSweepProgressText: String = ""
    @Published public var stageBoundaries: [StageBoundaryMarker] = []
    @Published public var crossStageVTKFrames: [CrossStageVTKFrame] = []
    @Published public var stageLogs: [UUID: [LogMessage]] = [:]
    @Published public var activeStageID: UUID? = nil
    @Published public var isRunning: Bool = false
    @Published public var pauseAfterCurrentStage: Bool = false
    @Published public var runRootDirectory: String = ""
    @Published public var elapsedTotal: TimeInterval = 0
    @Published public var statusMessage: String = "Ready"

    private var currentProcess: Process?
    private var pipelineTask: Task<Void, Never>?
    private var pollTimer: Timer?
    private var runStartTime: Date?
    private var activeStageStartTime: Date?
    private var stopRequested: Bool = false
    private let maxLogsPerStage = 4_000
    private var pendingLogs: [(UUID, LogMessage)] = []
    private var flushScheduled = false
    private var vtkLoadParamCache: [String: Double] = [:]
    private var lastDislocationProfileCacheKey: String = ""

    public init() {}

    public func logs(for stageID: UUID?) -> [LogMessage] {
        if let id = stageID {
            return stageLogs[id] ?? []
        }
        if let active = activeStageID {
            return stageLogs[active] ?? []
        }
        return stageLogs.values.flatMap { $0 }.sorted { $0.timestamp < $1.timestamp }
    }

    public func clearLogs(for stageID: UUID?) {
        if let id = stageID {
            stageLogs[id] = []
        } else {
            stageLogs.removeAll()
        }
    }

    public static func defaultBinaryPath() -> String {
        let root = SimulationConfig.detectProjectRoot()
        let candidates = [
            "\(root)/build/lattice_triangulation",
            "\(root)/lattice_triangulation"
        ]
        for c in candidates where FileManager.default.isExecutableFile(atPath: c) {
            return c
        }
        return candidates[0]
    }

    public func runAll(scheme: WorkflowScheme, baseDirectory: String? = nil) {
        guard !isRunning else { return }
        let rootBase = (baseDirectory?.isEmpty == false ? baseDirectory! : "\(SimulationConfig.detectProjectRoot())/workflow_runs")
        let slug = sanitizeFilename(scheme.name)
        let formatter = DateFormatter()
        formatter.dateFormat = "yyyyMMdd_HHmmss"
        let runDir = "\(rootBase)/\(slug)_\(formatter.string(from: Date()))"
        runRootDirectory = runDir
        stageStates.removeAll()
        stageWorkingDirectories.removeAll()
        stitchedPoints.removeAll()
        stitchedEigenPoints.removeAll()
        stageRotationPoints.removeAll()
        stitchedRotationPoints.removeAll()
        stitchedGBEnergyPoints.removeAll()
        latestDislocationProfile = nil
        gbSweepProgressText = ""
        stageBoundaries.removeAll()
        crossStageVTKFrames.removeAll()
        stageLogs.removeAll()
        vtkLoadParamCache.removeAll()
        lastDislocationProfileCacheKey = ""
        executePipeline(scheme: scheme, runRootURL: URL(fileURLWithPath: runDir, isDirectory: true), startFromStageID: nil)
    }

    public func runFromStage(stageID: UUID, scheme: WorkflowScheme, baseDirectory: String? = nil) {
        guard !isRunning else { return }
        let runDir: String
        if !runRootDirectory.isEmpty && FileManager.default.fileExists(atPath: runRootDirectory) {
            runDir = runRootDirectory
        } else {
            let rootBase = (baseDirectory?.isEmpty == false ? baseDirectory! : "\(SimulationConfig.detectProjectRoot())/workflow_runs")
            let slug = sanitizeFilename(scheme.name)
            runDir = "\(rootBase)/\(slug)_resume"
            runRootDirectory = runDir
        }
        vtkLoadParamCache.removeAll()
        executePipeline(scheme: scheme, runRootURL: URL(fileURLWithPath: runDir, isDirectory: true), startFromStageID: stageID)
    }

    public func pauseAfterCurrent() {
        pauseAfterCurrentStage = true
        statusMessage = "Pausing after current stage…"
    }

    public func stop() {
        stopRequested = true
        pauseAfterCurrentStage = false
        if let proc = currentProcess, proc.isRunning {
            proc.terminate()
        }
        pipelineTask?.cancel()
        stopPolling()
        isRunning = false
        activeStageID = nil
        statusMessage = "Stopped"
    }

    public func stitchedCSVString() -> String {
        var lines = ["GlobalIndex,StageIndex,StageName,LocalIteration,Alpha,CumulativeAlpha,PreStress,PostStress,PreEnergy,PostEnergy,EffectiveStrain,IndenterLoad,Remeshed,CauchyXX,CauchyXY,CauchyYY,HydrostaticPressure,Piola11,Piola12,Piola22,VonMisesAvg,VonMisesMax,MeanContactPressure,ContactAtoms,Tau,EnergyLive,EnergyQuenched,Dislocations,MeanAbsMisorientDeg,StdOrientDeg,DisorderFrac,Flips"]
        lines.reserveCapacity(stitchedPoints.count + 1)
        func optD(_ v: Double?) -> String {
            guard let v else { return "" }
            return String(format: "%.8f", locale: Locale(identifier: "en_US_POSIX"), v)
        }
        func optI(_ v: Int?) -> String {
            v.map { "\($0)" } ?? ""
        }
        for p in stitchedPoints {
            let safeName = p.stageName.replacingOccurrences(of: ",", with: ";")
            let base = String(
                format: "%d,%d,%@,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.4f",
                locale: Locale(identifier: "en_US_POSIX"),
                p.globalIndex, p.stageIndex, safeName, p.localIteration,
                p.alpha, p.cumulativeAlpha, p.preStress, p.postStress,
                p.preEnergy, p.postEnergy, p.effectiveStrain, p.indenterLoad,
                p.shouldRemesh ? 1 : 0,
                p.cauchyXX, p.cauchyXY, p.cauchyYY, p.hydrostaticPressure,
                p.piola11, p.piola12, p.piola22, p.vonMisesAvg, p.vonMisesMax,
                p.meanContactPressure, p.contactAtoms
            )
            let thermal = "\(optD(p.tau)),\(optD(p.energyLive)),\(optD(p.energyQuenched)),\(optI(p.dislocations)),\(optD(p.meanAbsMisorientDeg)),\(optD(p.stdOrientDeg)),\(optD(p.disorderFrac)),\(optI(p.flips))"
            lines.append("\(base),\(thermal)")
        }
        return lines.joined(separator: "\n")
    }

    public func exportStitchedCSV(to url: URL) throws {
        try stitchedCSVString().write(to: url, atomically: true, encoding: .utf8)
    }

    public func exportAvalanchesCSV(to url: URL) throws {
        var lines = ["GlobalIndex,StageIndex,StageName,LocalIteration,Alpha,CumulativeAlpha,PreStress,PostStress,StressDrop,PreEnergy,PostEnergy,EnergyDrop"]
        for p in stitchedPoints where p.localIteration > 0 && p.shouldRemesh && !p.isLangevin {
            let safeName = p.stageName.replacingOccurrences(of: ",", with: ";")
            lines.append(String(
                format: "%d,%d,%@,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f",
                locale: Locale(identifier: "en_US_POSIX"),
                p.globalIndex, p.stageIndex, safeName, p.localIteration,
                p.alpha, p.cumulativeAlpha, p.preStress, p.postStress, p.preStress - p.postStress,
                p.preEnergy, p.postEnergy, p.preEnergy - p.postEnergy
            ))
        }
        try lines.joined(separator: "\n").write(to: url, atomically: true, encoding: .utf8)
    }

    private func executePipeline(scheme: WorkflowScheme, runRootURL: URL, startFromStageID: UUID?) {
        let binaryPath = Self.defaultBinaryPath()
        guard FileManager.default.isExecutableFile(atPath: binaryPath) else {
            statusMessage = "Binary not found at \(binaryPath)"
            return
        }

        let fm = FileManager.default
        try? fm.createDirectory(at: runRootURL, withIntermediateDirectories: true)
        try? scheme.writeJSON(to: runRootURL.appendingPathComponent("scheme.mtmscheme.json"))

        let jobs = SchemeCompiler.compile(scheme: scheme, runRootURL: runRootURL)
        guard !jobs.isEmpty else {
            statusMessage = "No enabled stages to execute."
            return
        }

        let startIndex: Int
        if let sid = startFromStageID, let found = jobs.firstIndex(where: { $0.stageID == sid }) {
            startIndex = found
        } else {
            startIndex = 0
        }

        for i in startIndex..<jobs.count {
            stageStates[jobs[i].stageID] = .pending
        }
        for job in jobs {
            stageWorkingDirectories[job.stageID] = job.workingDirectory.path
        }

        isRunning = true
        stopRequested = false
        pauseAfterCurrentStage = false
        runStartTime = Date()
        startPolling(jobs: jobs, stressDropThreshold: scheme.solverDefaults.stressDropThreshold)

        pipelineTask = Task { [weak self] in
            guard let self else { return }
            let omp = max(1, scheme.solverDefaults.ompThreads)
            let blas = max(1, scheme.solverDefaults.blasThreads)

            for idx in startIndex..<jobs.count {
                if self.stopRequested || Task.isCancelled { break }
                let job = jobs[idx]
                self.activeStageID = job.stageID
                self.activeStageStartTime = Date()
                self.statusMessage = "Stage \(idx + 1)/\(jobs.count): \(job.stageName)"
                self.stageStates[job.stageID] = .running(step: 0, alpha: 0, stress: 0, energy: 0, elapsed: 0)

                try? fm.createDirectory(at: job.workingDirectory, withIntermediateDirectories: true)
                if let geomJSON = job.geometryJSONContent, let geomURL = job.geometryJSONPath {
                    try? geomJSON.write(to: geomURL, atomically: true, encoding: .utf8)
                }

                // Clear stale CSVs when re-running a stage
                if !job.isAnalysisOnly {
                    try? fm.removeItem(at: job.workingDirectory.appendingPathComponent("energy_stress_log.csv"))
                    try? fm.removeItem(at: job.workingDirectory.appendingPathComponent("langevin_log.csv"))
                }

                self.enqueueLog(stageID: job.stageID, text: "=== Stage \(idx + 1)/\(jobs.count): \(job.stageName) ===")
                self.enqueueLog(stageID: job.stageID, text: "$ \(binaryPath) \(job.arguments.joined(separator: " "))")

                let enabledStages = scheme.stages.filter(\.isEnabled)
                let stageStart = Date()
                let exitCode: Int32
                if idx < enabledStages.count, case .gbEnergySweep(let sweepCfg) = enabledStages[idx].kind {
                    exitCode = await self.executeGBEnergySweepStage(
                        cfg: sweepCfg,
                        job: job,
                        scheme: scheme,
                        binaryPath: binaryPath,
                        ompThreads: omp,
                        blasThreads: blas
                    )
                } else {
                    exitCode = await self.runProcess(
                        binaryPath: binaryPath,
                        arguments: job.arguments,
                        workingDirectory: job.workingDirectory,
                        stageID: job.stageID,
                        ompThreads: omp,
                        blasThreads: blas
                    )
                }
                let duration = Date().timeIntervalSince(stageStart)

                if self.stopRequested || Task.isCancelled {
                    self.stageStates[job.stageID] = .stopped
                    self.enqueueLog(stageID: job.stageID, text: "■ Stopped by user")
                    break
                }

                if exitCode == 0 {
                    let chkPath: String? = {
                        guard let expected = job.expectedFinalCheckpointPath,
                              fm.fileExists(atPath: expected) else { return nil }
                        return expected
                    }()
                    let mechSummary = EnergyStressCSVParser.summarize(
                        directory: job.workingDirectory.path,
                        stressDropThreshold: scheme.solverDefaults.stressDropThreshold
                    )
                    let summary = mechSummary.stepCount > 0
                        ? mechSummary
                        : LangevinLogCSVParser.summarize(directory: job.workingDirectory.path)
                    self.stageStates[job.stageID] = .completed(duration: duration, finalCheckpointPath: chkPath, summary: summary)
                    self.enqueueLog(stageID: job.stageID, text: String(format: "✓ Completed in %.2fs", duration))
                    self.refreshStitchedResults(jobs: jobs)
                } else {
                    self.stageStates[job.stageID] = .failed(exitCode: exitCode, message: "Exited with status \(exitCode)")
                    self.enqueueLog(stageID: job.stageID, text: "✗ Failed with exit code \(exitCode)", isError: true)
                    self.statusMessage = "Stage \(idx + 1) failed (exit \(exitCode))"
                    break
                }

                if self.pauseAfterCurrentStage && idx + 1 < jobs.count {
                    self.enqueueLog(stageID: job.stageID, text: "⏸ Paused after stage \(idx + 1).")
                    self.statusMessage = "Paused after Stage \(idx + 1)"
                    break
                }
            }

            self.refreshStitchedResults(jobs: jobs)
            self.stopPolling()
            self.isRunning = false
            self.activeStageID = nil
            self.pauseAfterCurrentStage = false
            if !self.stopRequested && !self.stageStates.values.contains(where: {
                if case .failed = $0 { return true }
                return false
            }) {
                self.statusMessage = "Pipeline completed"
            }
        }
    }

    private func runProcess(
        binaryPath: String,
        arguments: [String],
        workingDirectory: URL,
        stageID: UUID,
        ompThreads: Int,
        blasThreads: Int
    ) async -> Int32 {
        await withCheckedContinuation { continuation in
            let proc = Process()
            proc.executableURL = URL(fileURLWithPath: binaryPath)
            proc.arguments = arguments
            proc.currentDirectoryURL = workingDirectory

            var env = ProcessInfo.processInfo.environment
            env["OMP_NUM_THREADS"] = "\(ompThreads)"
            env["OPENBLAS_NUM_THREADS"] = "\(blasThreads)"
            env["VECLIB_MAXIMUM_THREADS"] = "\(blasThreads)"
            proc.environment = env

            let outPipe = Pipe()
            let errPipe = Pipe()
            proc.standardOutput = outPipe
            proc.standardError = errPipe

            outPipe.fileHandleForReading.readabilityHandler = { [weak self] handle in
                let data = handle.availableData
                guard !data.isEmpty, let str = String(data: data, encoding: .utf8) else { return }
                for line in str.components(separatedBy: .newlines) where !line.isEmpty {
                    Task { @MainActor in
                        self?.enqueueLog(stageID: stageID, text: line, isError: false)
                    }
                }
            }
            errPipe.fileHandleForReading.readabilityHandler = { [weak self] handle in
                let data = handle.availableData
                guard !data.isEmpty, let str = String(data: data, encoding: .utf8) else { return }
                for line in str.components(separatedBy: .newlines) where !line.isEmpty {
                    Task { @MainActor in
                        self?.enqueueLog(stageID: stageID, text: line, isError: true)
                    }
                }
            }

            proc.terminationHandler = { finishedProc in
                outPipe.fileHandleForReading.readabilityHandler = nil
                errPipe.fileHandleForReading.readabilityHandler = nil
                continuation.resume(returning: finishedProc.terminationStatus)
            }

            self.currentProcess = proc
            do {
                try proc.run()
            } catch {
                outPipe.fileHandleForReading.readabilityHandler = nil
                errPipe.fileHandleForReading.readabilityHandler = nil
                Task { @MainActor in
                    self.enqueueLog(stageID: stageID, text: "Launch error: \(error.localizedDescription)", isError: true)
                }
                continuation.resume(returning: -1)
            }
        }
    }

    private func enqueueLog(stageID: UUID, text: String, isError: Bool = false) {
        pendingLogs.append((stageID, LogMessage(text: text, isError: isError)))
        guard !flushScheduled else { return }
        flushScheduled = true
        DispatchQueue.main.asyncAfter(deadline: .now() + 0.08) { [weak self] in
            guard let self else { return }
            let batch = self.pendingLogs
            self.pendingLogs.removeAll()
            self.flushScheduled = false
            for (sid, msg) in batch {
                var arr = self.stageLogs[sid] ?? []
                arr.append(msg)
                if arr.count > self.maxLogsPerStage {
                    arr.removeFirst(arr.count - self.maxLogsPerStage)
                }
                self.stageLogs[sid] = arr
            }
        }
    }

    private func startPolling(jobs: [CompiledStageJob], stressDropThreshold: Double) {
        stopPolling()
        pollTimer = Timer.scheduledTimer(withTimeInterval: 0.75, repeats: true) { [weak self] _ in
            Task { @MainActor in
                guard let self else { return }
                if let t0 = self.runStartTime {
                    self.elapsedTotal = Date().timeIntervalSince(t0)
                }
                self.refreshStitchedResults(jobs: jobs)
                if let activeID = self.activeStageID,
                   let job = jobs.first(where: { $0.stageID == activeID }) {
                    let csvPath = job.workingDirectory.appendingPathComponent("energy_stress_log.csv").path
                    let rows = EnergyStressCSVParser.parse(fileAt: csvPath)
                    let stageElapsed = self.activeStageStartTime.map { Date().timeIntervalSince($0) } ?? 0
                    if let last = rows.last {
                        self.stageStates[activeID] = .running(
                            step: last.iteration,
                            alpha: last.alpha,
                            stress: last.postStress,
                            energy: last.postEnergy,
                            elapsed: stageElapsed
                        )
                    } else {
                        let langPath = job.workingDirectory.appendingPathComponent("langevin_log.csv").path
                        if let lastL = LangevinLogCSVParser.parse(fileAt: langPath).last {
                            self.stageStates[activeID] = .running(
                                step: lastL.step,
                                alpha: lastL.tau,
                                stress: Double(lastL.dislocations),
                                energy: lastL.energyQuenched,
                                elapsed: stageElapsed
                            )
                        } else {
                            self.stageStates[activeID] = .running(step: 0, alpha: 0, stress: 0, energy: 0, elapsed: stageElapsed)
                        }
                    }
                }
                _ = stressDropThreshold
            }
        }
    }

    private func stopPolling() {
        pollTimer?.invalidate()
        pollTimer = nil
    }

    private func executeGBEnergySweepStage(
        cfg: GBSweepStageConfig,
        job: CompiledStageJob,
        scheme: WorkflowScheme,
        binaryPath: String,
        ompThreads: Int,
        blasThreads: Int
    ) async -> Int32 {
        let fm = FileManager.default
        let relaxedDir = job.workingDirectory.appendingPathComponent("relaxed_configurations", isDirectory: true)
        try? fm.createDirectory(at: relaxedDir, withIntermediateDirectories: true)

        let candidates = cfg.candidates(for: scheme.specimen.latticeSymmetry)
        guard !candidates.isEmpty else {
            enqueueLog(stageID: job.stageID, text: "No CSL candidates in range.", isError: true)
            return 1
        }

        let spec = scheme.specimen
        let baseNx = spec.nx
        let baseNy = spec.ny
        let isVerticalGB = abs(spec.geometry.microstructure.gb_angle_deg) < 1e-4
        var collected: [GBEnergyPoint] = []
        var seriesFiles: [String] = []

        for (cIdx, cand) in candidates.enumerated() {
            if stopRequested || Task.isCancelled { return 15 }
            gbSweepProgressText = "Angle \(cIdx + 1)/\(candidates.count): Δθ = \(String(format: "%.2f°", cand.fullMisoriDeg)) (Σ\(cand.sigma))"
            statusMessage = "GB Sweep \(cIdx + 1)/\(candidates.count): Δθ = \(String(format: "%.2f°", cand.fullMisoriDeg))"

            let dims: (nx: Int, ny: Int) = (cfg.autoCommensurateBox && (cand.periodA0 > 1.01 || cand.normalPeriodA0 > 1.01))
                ? cand.commensurateBoxSizes(aroundNx: baseNx, aroundNy: baseNy, isVerticalGB: isVerticalGB)
                : (baseNx, baseNy)
            let effNy = (spec.latticeSymmetry == .triangular && dims.ny % 2 != 0) ? dims.ny + 1 : dims.ny

            let folderName = String(format: "angle_%02d_dtheta_%05.2fdeg_Sigma%d_%d%d0", cIdx + 1, cand.fullMisoriDeg, cand.sigma, cand.m, cand.n)
            let angleDir = job.workingDirectory.appendingPathComponent(folderName, isDirectory: true)
            try? fm.createDirectory(at: angleDir, withIntermediateDirectories: true)

            var geom = spec.geometry
            geom.enabled = true
            geom.microstructure.mode = .bicrystal
            geom.microstructure.relax_only = true
            geom.microstructure.pre_relax_gb = false
            geom.microstructure.theta1_deg = -cand.halfAngleDeg
            geom.microstructure.theta2_deg = cand.halfAngleDeg
            geom.microstructure.min_seam_distance_a0 = cand.recommendedDMinA0
            geom.microstructure.gb_normal_gap_a0 = cand.recommendedGapA0
            geom.microstructure.gb_tangential_shift_a0 = 0.0
            geom.microstructure.auto_scan_gb_shift = cfg.autoScanGBShift
            geom.microstructure.gb_shift_scan_steps = cfg.gbShiftScanSteps
            geom.applyGBFrameRollerBCs(forAngleDeg: geom.microstructure.gb_angle_deg)

            let geomURL = angleDir.appendingPathComponent("geometry_config.json")
            let encoder = JSONEncoder()
            encoder.outputFormatting = [.prettyPrinted, .sortedKeys]
            if let data = try? encoder.encode(geom) {
                try? data.write(to: geomURL, options: .atomic)
            }

            var args: [String] = [
                "\(dims.nx)", "\(effNy)", "positive", "\(spec.seed)", cfg.enableRemeshing ? "1" : "0",
                "--bc=fixed",
                "--geometry-json=\(geomURL.path)",
                "--alpha-start=0", "--alpha-end=0", "--step-size=0.01", "--noise-level=0",
                "--lattice=\(spec.latticeSymmetry.rawValue)",
                "--potential-mode=\(spec.potentialMode.rawValue)",
                "--precond=\(scheme.solverDefaults.preconditioner.rawValue)",
                "--save-vtk-every=0", "--checkpoint-interval=0", "--save-final-checkpoint=0",
                "--no-triangle-data"
            ]
            if spec.effectiveTriangularReference { args.append("--triangular-reference=1") }
            if spec.potentialMode == .zanzotto {
                args.append(String(format: "--beta=%.6f", locale: Locale(identifier: "en_US_POSIX"), spec.beta))
                args.append(String(format: "--K=%.6f", locale: Locale(identifier: "en_US_POSIX"), spec.bulkK))
            }

            enqueueLog(stageID: job.stageID, text: "→ [GB \(cIdx + 1)/\(candidates.count)] Δθ=\(String(format: "%.2f°", cand.fullMisoriDeg)) Σ\(cand.sigma) box=\(dims.nx)×\(effNy)")
            let code = await runProcess(
                binaryPath: binaryPath,
                arguments: args,
                workingDirectory: angleDir,
                stageID: job.stageID,
                ompThreads: ompThreads,
                blasThreads: blasThreads
            )
            if stopRequested || Task.isCancelled { return 15 }
            if code != 0 {
                enqueueLog(stageID: job.stageID, text: "✗ Angle Δθ=\(String(format: "%.2f°", cand.fullMisoriDeg)) exited \(code)", isError: true)
                continue
            }

            let summaryPath = angleDir.appendingPathComponent("gb_energy_summary.csv").path
            if var pt = GBEnergyCSVParser.parse(fileAt: summaryPath).first {
                let vtkSrc = angleDir.appendingPathComponent("vtk_output/configuration_00000.vtk")
                let vtkName = String(format: "relaxed_angle_%02d_dtheta_%05.2fdeg_Sigma%d_%d%d0.vtk", cIdx + 1, cand.fullMisoriDeg, cand.sigma, cand.m, cand.n)
                let vtkDst = relaxedDir.appendingPathComponent(vtkName)
                if fm.fileExists(atPath: vtkSrc.path) {
                    try? fm.removeItem(at: vtkDst)
                    try? fm.copyItem(at: vtkSrc, to: vtkDst)
                    seriesFiles.append(vtkName)
                }
                pt = GBEnergyPoint(
                    misorientationDeg: pt.misorientationDeg,
                    halfAngleDeg: pt.halfAngleDeg,
                    theta1Deg: pt.theta1Deg,
                    theta2Deg: pt.theta2Deg,
                    gbAngleDeg: pt.gbAngleDeg,
                    nx: pt.nx, ny: pt.ny,
                    lengthGBA0: pt.lengthGBA0, lengthIntA0: pt.lengthIntA0,
                    totalEnergy: pt.totalEnergy, interiorEnergy: pt.interiorEnergy,
                    gbEnergyTotal: pt.gbEnergyTotal, gbEnergyInterior: pt.gbEnergyInterior,
                    normalGapA0: pt.normalGapA0, seamDMinA0: pt.seamDMinA0,
                    tangentialShiftA0: pt.tangentialShiftA0,
                    sigma: cand.sigma, m: cand.m, n: cand.n,
                    relaxedVTKPath: fm.fileExists(atPath: vtkDst.path) ? vtkDst.path : ""
                )
                collected.removeAll { abs($0.misorientationDeg - pt.misorientationDeg) < 0.05 }
                collected.append(pt)
                collected.sort { $0.misorientationDeg < $1.misorientationDeg }
                stitchedGBEnergyPoints = collected
                writeGBSweepFiles(points: collected, to: job.workingDirectory, seriesNames: seriesFiles, relaxedDir: relaxedDir)
            }
        }
        gbSweepProgressText = "Completed \(collected.count)/\(candidates.count) angles"
        return collected.isEmpty ? 1 : 0
    }

    private func writeGBSweepFiles(points: [GBEnergyPoint], to dir: URL, seriesNames: [String], relaxedDir: URL) {
        let header = "MisorientationDeg,HalfAngleDeg,Theta1Deg,Theta2Deg,GBAngleDeg,Nx,Ny,L_GB_a0,L_Int_a0,TotalEnergy,InteriorEnergy,GBEnergyTotal,GBEnergyInterior,NormalGapA0,SeamDMinA0,Sigma,m,n,RelaxedVTKPath,ShiftParA0"
        var lines = [header]
        for p in points {
            lines.append(String(
                format: "%.6f,%.6f,%.6f,%.6f,%.4f,%d,%d,%.6f,%.6f,%.8f,%.8f,%.8f,%.8f,%.6f,%.6f,%d,%d,%d,%@,%.6f",
                locale: Locale(identifier: "en_US_POSIX"),
                p.misorientationDeg, p.halfAngleDeg, p.theta1Deg, p.theta2Deg, p.gbAngleDeg,
                p.nx, p.ny, p.lengthGBA0, p.lengthIntA0, p.totalEnergy, p.interiorEnergy,
                p.gbEnergyTotal, p.gbEnergyInterior, p.normalGapA0, p.seamDMinA0,
                p.sigma, p.m, p.n, p.relaxedVTKPath, p.tangentialShiftA0
            ))
        }
        try? lines.joined(separator: "\n").write(to: dir.appendingPathComponent("gb_energy_vs_misorientation.csv"), atomically: true, encoding: .utf8)

        let txtLines = points.map {
            String(format: "%.6f %.8f %.8f %d", locale: Locale(identifier: "en_US_POSIX"), $0.misorientationDeg, $0.gbEnergyInterior, $0.gbEnergyTotal, $0.sigma)
        }
        try? txtLines.joined(separator: "\n").write(to: dir.appendingPathComponent("angle_vs_energy.txt"), atomically: true, encoding: .utf8)

        if !seriesNames.isEmpty {
            let entries = seriesNames.enumerated().map { idx, name in
                "    { \"name\": \"\(name)\", \"time\": \(idx) }"
            }.joined(separator: ",\n")
            let seriesJSON = "{\n  \"file-series-version\": \"1.0\",\n  \"files\": [\n\(entries)\n  ]\n}\n"
            try? seriesJSON.write(to: relaxedDir.appendingPathComponent("csl_sweep_angles.vtk.series"), atomically: true, encoding: .utf8)
        }
    }

    private func refreshStitchedResults(jobs: [CompiledStageJob]) {
        var points: [StitchedCurvePoint] = []
        var eigenPts: [StitchedEigenPoint] = []
        var rotByStage: [UUID: [LatticeRotationPoint]] = [:]
        var latestRot: [LatticeRotationPoint] = []
        var gbPts: [GBEnergyPoint] = []
        var boundaries: [StageBoundaryMarker] = []
        var frames: [CrossStageVTKFrame] = []
        var globalIdx = 0
        var cumulativeAlpha = 0.0
        let fm = FileManager.default

        for job in jobs {
            let stageStartCumAlpha = cumulativeAlpha
            let csvPath = job.workingDirectory.appendingPathComponent("energy_stress_log.csv").path
            let rows = EnergyStressCSVParser.parse(fileAt: csvPath)
            let stageStartGlobalIdx = globalIdx
            if !rows.isEmpty {
                boundaries.append(StageBoundaryMarker(
                    stageID: job.stageID,
                    stageIndex: job.stageIndex,
                    stageName: job.stageName,
                    globalIndex: globalIdx,
                    cumulativeAlpha: cumulativeAlpha
                ))
                var prevAlpha = rows[0].alpha
                for (rIdx, row) in rows.enumerated() {
                    if rIdx > 0 {
                        cumulativeAlpha += abs(row.alpha - prevAlpha)
                        prevAlpha = row.alpha
                    }
                    points.append(StitchedCurvePoint(
                        id: "\(job.stageIndex)-\(row.iteration)-\(globalIdx)",
                        globalIndex: globalIdx,
                        stageID: job.stageID,
                        stageIndex: job.stageIndex,
                        stageName: job.stageName,
                        localIteration: row.iteration,
                        alpha: row.alpha,
                        cumulativeAlpha: cumulativeAlpha,
                        postStress: row.postStress,
                        preStress: row.preStress,
                        postEnergy: row.postEnergy,
                        preEnergy: row.preEnergy,
                        effectiveStrain: row.effectiveStrain,
                        indenterLoad: row.indenterLoad,
                        shouldRemesh: row.shouldRemesh,
                        cauchyXX: row.cauchyXX,
                        cauchyXY: row.cauchyXY,
                        cauchyYY: row.cauchyYY,
                        hydrostaticPressure: row.hydrostaticPressure,
                        piola11: row.piola11,
                        piola12: row.piola12,
                        piola22: row.piola22,
                        vonMisesAvg: row.vonMisesAvg,
                        vonMisesMax: row.vonMisesMax,
                        meanContactPressure: row.meanContactPressure,
                        contactAtoms: row.contactAtoms,
                        elasticEnergy: row.elasticEnergy,
                        coreShift: row.coreShift,
                        coreShiftRelaxed: row.coreShiftRelaxed,
                        appliedSigmaXY: row.appliedSigmaXY,
                        burgers: row.burgers,
                        coreStart: row.coreStart
                    ))
                    globalIdx += 1
                }
            } else {
                let langPath = job.workingDirectory.appendingPathComponent("langevin_log.csv").path
                let langRows = LangevinLogCSVParser.parse(fileAt: langPath)
                if !langRows.isEmpty {
                    boundaries.append(StageBoundaryMarker(
                        stageID: job.stageID,
                        stageIndex: job.stageIndex,
                        stageName: job.stageName,
                        globalIndex: globalIdx,
                        cumulativeAlpha: cumulativeAlpha
                    ))
                    var prevTau = langRows[0].tau
                    for (rIdx, row) in langRows.enumerated() {
                        if rIdx > 0 {
                            cumulativeAlpha += abs(row.tau - prevTau)
                            prevTau = row.tau
                        }
                        points.append(StitchedCurvePoint(
                            id: "\(job.stageIndex)-L\(row.step)-\(globalIdx)",
                            globalIndex: globalIdx,
                            stageID: job.stageID,
                            stageIndex: job.stageIndex,
                            stageName: job.stageName,
                            localIteration: row.step,
                            alpha: row.tau,
                            cumulativeAlpha: cumulativeAlpha,
                            postStress: 0.0,
                            preStress: 0.0,
                            postEnergy: row.energyQuenched,
                            preEnergy: row.energyLive,
                            effectiveStrain: row.tau,
                            indenterLoad: 0.0,
                            shouldRemesh: (row.flips > 0 || row.fullRemesh),
                            cauchyXX: 0.0,
                            cauchyXY: 0.0,
                            cauchyYY: 0.0,
                            hydrostaticPressure: 0.0,
                            piola11: 0.0,
                            piola12: 0.0,
                            piola22: 0.0,
                            vonMisesAvg: 0.0,
                            vonMisesMax: 0.0,
                            meanContactPressure: 0.0,
                            contactAtoms: 0.0,
                            elasticEnergy: nil,
                            coreShift: nil,
                            coreShiftRelaxed: nil,
                            appliedSigmaXY: nil,
                            burgers: nil,
                            coreStart: nil,
                            isLangevin: true,
                            tau: row.tau,
                            energyLive: row.energyLive,
                            energyQuenched: row.energyQuenched,
                            minDetF: row.minDetF,
                            dislocations: row.dislocations,
                            meanAbsMisorientDeg: row.meanAbsMisorientDeg,
                            stdOrientDeg: row.stdOrientDeg,
                            disorderFrac: row.disorderFrac,
                            flips: row.flips
                        ))
                        globalIdx += 1
                    }
                }
            }
            let stageEndGlobalIdx = globalIdx

            // Eigenvalues (header-aware, reads lambda_1 col 5)
            let eigPath = job.workingDirectory.appendingPathComponent("eigen_log.csv").path
            let parsedEigs = EigenLogParser.parse(fileAt: eigPath)
            for ep in parsedEigs {
                eigenPts.append(StitchedEigenPoint(
                    id: "\(job.stageIndex)-\(ep.id)",
                    stageID: job.stageID,
                    stageIndex: job.stageIndex,
                    stageName: job.stageName,
                    cumulativeAlpha: stageStartCumAlpha + abs(ep.alpha - (rows.first?.alpha ?? 0)),
                    point: ep
                ))
            }

            // Lattice rotations
            let rotPath = job.workingDirectory.appendingPathComponent("lattice_rotation_log.csv").path
            if let rotText = try? String(contentsOfFile: rotPath, encoding: .utf8) {
                let parsedRot = LatticeRotationLog.parse(rotText)
                if !parsedRot.isEmpty {
                    rotByStage[job.stageID] = parsedRot
                    latestRot = parsedRot
                }
            }

            // GB Energy curve
            let gbPath = job.workingDirectory.appendingPathComponent("gb_energy_vs_misorientation.csv").path
            let parsedGB = GBEnergyCSVParser.parse(fileAt: gbPath)
            if !parsedGB.isEmpty {
                gbPts = parsedGB
            } else {
                let sumPath = job.workingDirectory.appendingPathComponent("gb_energy_summary.csv").path
                let parsedSum = GBEnergyCSVParser.parse(fileAt: sumPath)
                if !parsedSum.isEmpty { gbPts = parsedSum }
            }

            // Volterra dislocation core profile JSON (modTime + size cached)
            let profPath = job.workingDirectory.appendingPathComponent("dislocation_profiles.json").path
            if fm.fileExists(atPath: profPath),
               let attrs = try? fm.attributesOfItem(atPath: profPath) {
                let mtime = (attrs[.modificationDate] as? Date)?.timeIntervalSince1970 ?? 0
                let size = (attrs[.size] as? Int64) ?? 0
                let key = "\(profPath)|\(mtime)|\(size)"
                if key != lastDislocationProfileCacheKey,
                   let data = try? Data(contentsOf: URL(fileURLWithPath: profPath)),
                   let decoded = try? JSONDecoder().decode(DislocationProfileJSONRoot.self, from: data) {
                    lastDislocationProfileCacheKey = key
                    self.latestDislocationProfile = decoded
                }
            }

            let vtkDir = job.workingDirectory.appendingPathComponent("vtk_output")
            if let names = try? fm.contentsOfDirectory(atPath: vtkDir.path) {
                let sorted = names
                    .filter { $0.hasPrefix("configuration_") && $0.lowercased().hasSuffix(".vtk") }
                    .sorted()
                let stagePointIndices = Array(stageStartGlobalIdx..<stageEndGlobalIdx)
                var cursor = 0
                for (fIdx, name) in sorted.enumerated() {
                    let fileURL = vtkDir.appendingPathComponent(name)
                    let alphaVal: Double?
                    if let cached = vtkLoadParamCache[fileURL.path] {
                        alphaVal = cached
                    } else if let parsed = VTKReader.readLoadParameter(url: fileURL) {
                        vtkLoadParamCache[fileURL.path] = parsed
                        alphaVal = parsed
                    } else {
                        alphaVal = nil
                    }

                    var matched: Int? = nil
                    if !stagePointIndices.isEmpty {
                        if let a = alphaVal {
                            var bestK = cursor
                            var bestDist = abs(points[stagePointIndices[cursor]].alpha - a)
                            var movedPastDifferent = false
                            if cursor + 1 < stagePointIndices.count {
                                for k in (cursor + 1)..<stagePointIndices.count {
                                    let d = abs(points[stagePointIndices[k]].alpha - a)
                                    if d < bestDist {
                                        bestDist = d
                                        bestK = k
                                    } else if d > bestDist + 1e-12 && bestDist <= 1e-4 && movedPastDifferent {
                                        break
                                    }
                                    if d > 1e-4 {
                                        movedPastDifferent = true
                                    }
                                }
                            }
                            cursor = bestK
                            matched = stagePointIndices[bestK]
                        } else {
                            let idx = fIdx * (stagePointIndices.count - 1) / max(1, sorted.count - 1)
                            matched = stagePointIndices[min(stagePointIndices.count - 1, max(0, idx))]
                        }
                    }

                    frames.append(CrossStageVTKFrame(
                        stageID: job.stageID,
                        stageIndex: job.stageIndex,
                        stageName: job.stageName,
                        fileURL: fileURL,
                        filename: name,
                        loadParameter: alphaVal,
                        matchedPointIndex: matched
                    ))
                }
            }
        }

        self.stitchedPoints = points
        self.stitchedEigenPoints = eigenPts
        self.stageRotationPoints = rotByStage
        self.stitchedRotationPoints = latestRot
        if !gbPts.isEmpty {
            self.stitchedGBEnergyPoints = gbPts
        }
        self.stageBoundaries = boundaries
        self.crossStageVTKFrames = frames
    }

    private func sanitizeFilename(_ name: String) -> String {
        let allowed = CharacterSet.alphanumerics.union(CharacterSet(charactersIn: "-_"))
        let mapped = name.unicodeScalars.map { allowed.contains($0) ? Character($0) : "_" }
        let out = String(mapped).trimmingCharacters(in: CharacterSet(charactersIn: "_"))
        return out.isEmpty ? "workflow" : String(out.prefix(48))
    }
}
