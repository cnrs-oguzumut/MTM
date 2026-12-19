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

    public init(
        stepCount: Int = 0,
        finalAlpha: Double? = nil,
        finalStress: Double? = nil,
        peakStress: Double? = nil,
        finalEnergy: Double? = nil,
        avalancheCount: Int = 0,
        minLambda: Double? = nil
    ) {
        self.stepCount = stepCount
        self.finalAlpha = finalAlpha
        self.finalStress = finalStress
        self.peakStress = peakStress
        self.finalEnergy = finalEnergy
        self.avalancheCount = avalancheCount
        self.minLambda = minLambda
    }
}

public enum WorkflowStageRunState: Equatable {
    case pending
    case running(step: Int, alpha: Double, stress: Double, energy: Double, elapsed: TimeInterval)
    case completed(duration: TimeInterval, finalCheckpointPath: String?, summary: StageRunSummary)
    case failed(exitCode: Int32, message: String)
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
            return String(format: "Step %d · α=%.3f", step, alpha)
        case .completed(let dur, _, _):
            return String(format: "Done (%.1fs)", dur)
        case .failed(let code, _):
            return "Failed (\(code))"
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
        case .skipped: return AppTheme.statusWarning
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

public enum EnergyStressCSVParser {
    public struct ParsedRow {
        public let iteration: Int
        public let alpha: Double
        public let preEnergy: Double
        public let postEnergy: Double
        public let preStress: Double
        public let postStress: Double
        public let shouldRemesh: Bool
        public let indenterLoad: Double
        public let effectiveStrain: Double
    }

    public static func parse(fileAt path: String) -> [ParsedRow] {
        guard let content = try? String(contentsOfFile: path, encoding: .utf8) else { return [] }
        let lines = content.components(separatedBy: .newlines)
        var effectiveStrainCol: Int? = nil
        if let header = lines.first(where: { $0.hasPrefix("Iteration") }) {
            let names = header.components(separatedBy: ",").map { $0.trimmingCharacters(in: .whitespacesAndNewlines) }
            effectiveStrainCol = names.firstIndex(of: "EffectiveStrain")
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
            let remeshStr = parts[10].trimmingCharacters(in: .whitespacesAndNewlines)
            let remesh = (remeshStr == "1" || remeshStr.lowercased() == "true")
            let indentLoad: Double = (parts.count > 20 ? Double(parts[20].trimmingCharacters(in: .whitespaces)) : nil) ?? 0.0
            let effStrain: Double = {
                if let col = effectiveStrainCol, col < parts.count,
                   let v = Double(parts[col].trimmingCharacters(in: .whitespaces)), v.isFinite {
                    return v
                }
                return alpha
            }()
            rows.append(ParsedRow(
                iteration: iter,
                alpha: alpha,
                preEnergy: preE,
                postEnergy: postE,
                preStress: preS,
                postStress: postS,
                shouldRemesh: remesh,
                indenterLoad: indentLoad,
                effectiveStrain: effStrain
            ))
        }
        return rows
    }

    public static func readMinLambda(inDirectory dir: String) -> Double? {
        let eigenPath = (dir as NSString).appendingPathComponent("eigen_log.csv")
        if let content = try? String(contentsOfFile: eigenPath, encoding: .utf8) {
            var minVal: Double? = nil
            for line in content.components(separatedBy: .newlines).dropFirst() {
                let parts = line.components(separatedBy: ",")
                if parts.count >= 4, let v = Double(parts[3].trimmingCharacters(in: .whitespaces)), v.isFinite {
                    minVal = min(minVal ?? v, v)
                }
            }
            if minVal != nil { return minVal }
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

// MARK: - Sequential Multi-Stage Workflow Runner

@MainActor
public final class WorkflowRunner: ObservableObject {
    @Published public var stageStates: [UUID: WorkflowStageRunState] = [:]
    @Published public var stageWorkingDirectories: [UUID: String] = [:]
    @Published public var stitchedPoints: [StitchedCurvePoint] = []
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
        stageBoundaries.removeAll()
        crossStageVTKFrames.removeAll()
        stageLogs.removeAll()
        vtkLoadParamCache.removeAll()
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

    public func exportStitchedCSV(to url: URL) throws {
        var lines = ["GlobalIndex,StageIndex,StageName,LocalIteration,Alpha,CumulativeAlpha,PreStress,PostStress,PreEnergy,PostEnergy,EffectiveStrain,IndenterLoad,Remeshed"]
        lines.reserveCapacity(stitchedPoints.count + 1)
        for p in stitchedPoints {
            let safeName = p.stageName.replacingOccurrences(of: ",", with: ";")
            lines.append(String(
                format: "%d,%d,%@,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%d",
                p.globalIndex, p.stageIndex, safeName, p.localIteration,
                p.alpha, p.cumulativeAlpha, p.preStress, p.postStress,
                p.preEnergy, p.postEnergy, p.effectiveStrain, p.indenterLoad,
                p.shouldRemesh ? 1 : 0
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
                }

                self.enqueueLog(stageID: job.stageID, text: "=== Stage \(idx + 1)/\(jobs.count): \(job.stageName) ===")
                self.enqueueLog(stageID: job.stageID, text: "$ \(binaryPath) \(job.arguments.joined(separator: " "))")

                let stageStart = Date()
                let exitCode = await self.runProcess(
                    binaryPath: binaryPath,
                    arguments: job.arguments,
                    workingDirectory: job.workingDirectory,
                    stageID: job.stageID,
                    ompThreads: omp,
                    blasThreads: blas
                )
                let duration = Date().timeIntervalSince(stageStart)

                if self.stopRequested || Task.isCancelled {
                    self.stageStates[job.stageID] = .failed(exitCode: exitCode, message: "Cancelled")
                    break
                }

                if exitCode == 0 {
                    let chkPath: String? = {
                        guard let expected = job.expectedFinalCheckpointPath,
                              fm.fileExists(atPath: expected) else { return nil }
                        return expected
                    }()
                    let summary = EnergyStressCSVParser.summarize(
                        directory: job.workingDirectory.path,
                        stressDropThreshold: scheme.solverDefaults.stressDropThreshold
                    )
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
                        self.stageStates[activeID] = .running(step: 0, alpha: 0, stress: 0, energy: 0, elapsed: stageElapsed)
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

    private func refreshStitchedResults(jobs: [CompiledStageJob]) {
        var points: [StitchedCurvePoint] = []
        var boundaries: [StageBoundaryMarker] = []
        var frames: [CrossStageVTKFrame] = []
        var globalIdx = 0
        var cumulativeAlpha = 0.0
        let fm = FileManager.default

        for job in jobs {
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
                        shouldRemesh: row.shouldRemesh
                    ))
                    globalIdx += 1
                }
            }
            let stageEndGlobalIdx = globalIdx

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
