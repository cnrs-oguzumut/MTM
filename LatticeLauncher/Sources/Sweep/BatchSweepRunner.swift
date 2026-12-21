import Foundation
import Combine

// MARK: - Scalable Bounded Worker Pool Batch Sweep Engine

@MainActor
public final class BatchSweepRunner: ObservableObject {
    @Published public var summaries: [BatchRunSummary] = []
    @Published public var isRunning: Bool = false
    @Published public var isPaused: Bool = false
    @Published public var batchDirectory: String = ""
    @Published public var totalRuns: Int = 0
    @Published public var completedRuns: Int = 0
    @Published public var failedRuns: Int = 0
    @Published public var activeWorkers: Int = 0
    @Published public var runsPerMinute: Double = 0
    @Published public var etaSeconds: Double? = nil
    @Published public var statusMessage: String = "Ready"
    @Published public var activeParameterKeys: [SweepParameterKey] = []

    private final class ProcessRegistry: @unchecked Sendable {
        private let lock = NSLock()
        private var procs: [Int: Process] = [:]

        func set(_ key: Int, process: Process) {
            lock.lock()
            procs[key] = process
            lock.unlock()
        }

        func remove(_ key: Int) {
            lock.lock()
            procs.removeValue(forKey: key)
            lock.unlock()
        }

        func terminateAll() {
            lock.lock()
            let list = Array(procs.values)
            lock.unlock()
            for p in list where p.isRunning {
                p.terminate()
            }
        }
    }

    private var sweepTask: Task<Void, Never>?
    private let processRegistry = ProcessRegistry()
    private var cancelRequested: Bool = false
    private var pauseRequested: Bool = false
    private var startTime: Date?
    private var pendingJobs: [SweepJobSpec] = []
    private var currentScheme: WorkflowScheme?
    private var sharedPrefixCheckpoints: [UUID: String] = [:]

    public init() {}

    deinit {
        processRegistry.terminateAll()
    }

    public func startSweep(scheme: WorkflowScheme, baseDirectory: String? = nil) {
        guard !isRunning else { return }
        let jobs = scheme.sweep.expandRuns()
        guard !jobs.isEmpty else {
            statusMessage = "No sweep jobs generated. Add at least one enabled axis."
            return
        }
        let rootBase = (baseDirectory?.isEmpty == false ? baseDirectory! : "\(SimulationConfig.detectProjectRoot())/batch_sweeps")
        let slug = sanitizeFilename(scheme.name)
        let formatter = DateFormatter()
        formatter.dateFormat = "yyyyMMdd_HHmmss"
        let dir = "\(rootBase)/\(slug)_\(formatter.string(from: Date()))"
        let dirURL = URL(fileURLWithPath: dir, isDirectory: true)
        do {
            try FileManager.default.createDirectory(at: dirURL, withIntermediateDirectories: true)
            try scheme.writeJSON(to: dirURL.appendingPathComponent("scheme.mtmscheme.json"))
        } catch {
            statusMessage = "Cannot create batch directory: \(error.localizedDescription)"
            return
        }

        batchDirectory = dir
        currentScheme = scheme
        activeParameterKeys = scheme.sweep.activeAxes.map(\.key)
        totalRuns = jobs.count
        completedRuns = 0
        failedRuns = 0
        summaries = jobs.map { job in
            let paramDict = Dictionary(uniqueKeysWithValues: job.overrides.map { ($0.key.stableKey, $0.value) })
            return BatchRunSummary(
                runIndex: job.runIndex,
                runID: job.runID,
                status: .pending,
                parameters: paramDict,
                relativeDirectory: job.relativeFolderName
            )
        }
        pendingJobs = jobs
        sharedPrefixCheckpoints.removeAll()
        launchWorkerLoop(scheme: scheme, jobsToRun: jobs, batchURL: dirURL)
    }

    public func pause() {
        pauseRequested = true
        isPaused = true
        statusMessage = "Pausing after in-flight runs finish…"
    }

    public func resume(batchFolder: URL) {
        guard !isRunning else { return }
        let schemeURL = batchFolder.appendingPathComponent("scheme.mtmscheme.json")
        guard let loadedScheme = try? WorkflowScheme.loadJSON(from: schemeURL) else {
            statusMessage = "No scheme.mtmscheme.json found in selected folder."
            return
        }

        let manifestURL = batchFolder.appendingPathComponent("sweep_manifest.jsonl")
        var completedByID: [String: BatchRunSummary] = [:]
        if let content = try? String(contentsOf: manifestURL, encoding: .utf8) {
            let decoder = JSONDecoder()
            for line in content.components(separatedBy: .newlines) where !line.trimmingCharacters(in: .whitespaces).isEmpty {
                if let data = line.data(using: .utf8),
                   let row = try? decoder.decode(BatchRunSummary.self, from: data) {
                    completedByID[row.runID] = row
                }
            }
        }

        let allJobs = loadedScheme.sweep.expandRuns()
        batchDirectory = batchFolder.path
        currentScheme = loadedScheme
        activeParameterKeys = loadedScheme.sweep.activeAxes.map(\.key)
        totalRuns = allJobs.count

        var newSummaries: [BatchRunSummary] = []
        var remaining: [SweepJobSpec] = []
        var doneCount = 0
        var failCount = 0

        for job in allJobs {
            if let existing = completedByID[job.runID], existing.status == .completed {
                newSummaries.append(existing)
                doneCount += 1
            } else {
                let paramDict = Dictionary(uniqueKeysWithValues: job.overrides.map { ($0.key.stableKey, $0.value) })
                if let failed = completedByID[job.runID], failed.status == .failed {
                    newSummaries.append(failed)
                    failCount += 1
                } else {
                    newSummaries.append(BatchRunSummary(
                        runIndex: job.runIndex,
                        runID: job.runID,
                        status: .pending,
                        parameters: paramDict,
                        relativeDirectory: job.relativeFolderName
                    ))
                }
                remaining.append(job)
            }
        }

        summaries = newSummaries
        completedRuns = doneCount
        failedRuns = failCount
        if remaining.isEmpty {
            statusMessage = "All \(totalRuns) runs already completed."
            return
        }
        launchWorkerLoop(scheme: loadedScheme, jobsToRun: remaining, batchURL: batchFolder)
    }

    public func retryFailed() {
        guard !isRunning, let scheme = currentScheme, !batchDirectory.isEmpty else { return }
        let failedIndices = Set(summaries.filter { $0.status == .failed || $0.status == .cancelled }.map(\.runIndex))
        guard !failedIndices.isEmpty else { return }
        let jobs = scheme.sweep.expandRuns().filter { failedIndices.contains($0.runIndex) }
        for idx in failedIndices where idx < summaries.count {
            summaries[idx].status = .pending
            summaries[idx].errorMessage = nil
        }
        failedRuns = 0
        launchWorkerLoop(scheme: scheme, jobsToRun: jobs, batchURL: URL(fileURLWithPath: batchDirectory, isDirectory: true))
    }

    public func cancel() {
        cancelRequested = true
        pauseRequested = false
        processRegistry.terminateAll()
        sweepTask?.cancel()
        isRunning = false
        isPaused = false
        activeWorkers = 0
        statusMessage = "Cancelled"
        writeSummaryCSVAtomically()
    }

    public func exportSummaryCSV(to url: URL) throws {
        try buildSummaryCSVString().write(to: url, atomically: true, encoding: .utf8)
    }

    // MARK: Core Execution Engine

    private func launchWorkerLoop(scheme: WorkflowScheme, jobsToRun: [SweepJobSpec], batchURL: URL) {
        let binaryPath = WorkflowRunner.defaultBinaryPath()
        guard FileManager.default.isExecutableFile(atPath: binaryPath) else {
            statusMessage = "Binary not found at \(binaryPath)"
            return
        }

        isRunning = true
        isPaused = false
        cancelRequested = false
        pauseRequested = false
        startTime = Date()
        let startingCompleted = completedRuns
        let maxWorkers = max(1, scheme.sweep.maxParallelWorkers)
        let ompThreads = max(1, scheme.sweep.ompThreadsPerWorker)
        let compact = scheme.sweep.compactDiskMode
        let reusePrefix = scheme.sweep.reuseSharedPrefixStages

        sweepTask = Task { [weak self] in
            guard let self else { return }

            // Step 1: Optional shared-prefix caching across all sweep jobs
            if reusePrefix && jobsToRun.count > 1 {
                await self.prepareSharedPrefixIfPossible(
                    scheme: scheme,
                    sampleJobs: jobsToRun,
                    batchURL: batchURL,
                    binaryPath: binaryPath,
                    ompThreads: ompThreads,
                    compact: compact
                )
            }

            if self.cancelRequested || Task.isCancelled {
                self.finishLoop()
                return
            }

            // Step 2: Bounded concurrent worker pool
            let manifestURL = batchURL.appendingPathComponent("sweep_manifest.jsonl")
            var nextJobIdx = 0
            var completedSinceCSV = 0

            await withTaskGroup(of: BatchRunSummary.self) { group in
                @MainActor func submitNext() {
                    guard !self.cancelRequested, !self.pauseRequested, nextJobIdx < jobsToRun.count else { return }
                    let job = jobsToRun[nextJobIdx]
                    nextJobIdx += 1
                    self.activeWorkers += 1
                    if job.runIndex < self.summaries.count {
                        self.summaries[job.runIndex].status = .running
                    }
                    let prefixMap = self.sharedPrefixCheckpoints
                    group.addTask { [weak self] in
                        await Self.executeSingleJob(
                            binaryPath: binaryPath,
                            scheme: scheme,
                            job: job,
                            batchURL: batchURL,
                            compact: compact,
                            ompThreads: ompThreads,
                            sharedPrefixCheckpoints: prefixMap,
                            onRegisterProcess: { [weak self] runIdx, proc in
                                self?.processRegistry.set(runIdx, process: proc)
                            },
                            onUnregisterProcess: { [weak self] runIdx in
                                self?.processRegistry.remove(runIdx)
                            }
                        )
                    }
                }

                for _ in 0..<min(maxWorkers, jobsToRun.count) {
                    submitNext()
                }

                for await summary in group {
                    self.activeWorkers = max(0, self.activeWorkers - 1)
                    if summary.runIndex < self.summaries.count {
                        self.summaries[summary.runIndex] = summary
                    }
                    if summary.status == .completed {
                        self.completedRuns += 1
                    } else if summary.status == .failed {
                        self.failedRuns += 1
                    }
                    self.appendManifestLine(summary, to: manifestURL)
                    completedSinceCSV += 1
                    if completedSinceCSV >= 10 {
                        completedSinceCSV = 0
                        self.writeSummaryCSVAtomically()
                    }
                    self.updateThroughput(startingCompleted: startingCompleted)
                    submitNext()
                }
            }

            self.writeSummaryCSVAtomically()
            self.finishLoop()
        }
    }

    private func prepareSharedPrefixIfPossible(
        scheme: WorkflowScheme,
        sampleJobs: [SweepJobSpec],
        batchURL: URL,
        binaryPath: String,
        ompThreads: Int,
        compact: Bool
    ) async {
        guard let firstJob = sampleJobs.first else { return }
        let prefixRoot = batchURL.appendingPathComponent("_shared_prefix", isDirectory: true)
        let firstCompiled = SchemeCompiler.compile(scheme: scheme, runRootURL: prefixRoot, overrides: firstJob.overrides, compactOverride: compact)
        guard firstCompiled.count > 1 else { return }

        // Check how many leading stages share identical signatureHash across ALL sweep jobs
        // (never sample only a prefix, since slow-varying outer Cartesian axes can stay constant across early jobs).
        var sharedCount = firstCompiled.count - 1
        for job in sampleJobs.dropFirst() {
            let compiled = SchemeCompiler.compile(scheme: scheme, runRootURL: prefixRoot, overrides: job.overrides, compactOverride: compact)
            for i in 0..<min(sharedCount, compiled.count) {
                if compiled[i].signatureHash != firstCompiled[i].signatureHash || compiled[i].isAnalysisOnly {
                    sharedCount = i
                    break
                }
            }
            if sharedCount == 0 { return }
        }

        statusMessage = "Running shared prefix (\(sharedCount) invariant stage\(sharedCount == 1 ? "" : "s"))…"
        let fm = FileManager.default
        for i in 0..<sharedCount {
            if cancelRequested || Task.isCancelled { return }
            let stageJob = firstCompiled[i]
            try? fm.createDirectory(at: stageJob.workingDirectory, withIntermediateDirectories: true)
            if let g = stageJob.geometryJSONContent, let gp = stageJob.geometryJSONPath {
                try? g.write(to: gp, atomically: true, encoding: .utf8)
            }
            let exit = await Self.runSubprocess(
                binaryPath: binaryPath,
                arguments: stageJob.arguments,
                workingDirectory: stageJob.workingDirectory,
                ompThreads: ompThreads,
                onRegister: { [weak self] p in self?.processRegistry.set(-1, process: p) },
                onUnregister: { [weak self] in self?.processRegistry.remove(-1) }
            )
            if exit == 0, let chk = stageJob.expectedFinalCheckpointPath, fm.fileExists(atPath: chk) {
                sharedPrefixCheckpoints[stageJob.stageID] = chk
            } else {
                sharedPrefixCheckpoints.removeAll()
                return
            }
        }
    }

    private nonisolated static func executeSingleJob(
        binaryPath: String,
        scheme: WorkflowScheme,
        job: SweepJobSpec,
        batchURL: URL,
        compact: Bool,
        ompThreads: Int,
        sharedPrefixCheckpoints: [UUID: String],
        onRegisterProcess: @escaping (Int, Process) -> Void,
        onUnregisterProcess: @escaping (Int) -> Void
    ) async -> BatchRunSummary {
        let t0 = Date()
        let fm = FileManager.default
        let jobRoot = batchURL.appendingPathComponent(job.relativeFolderName, isDirectory: true)
        let paramDict = Dictionary(uniqueKeysWithValues: job.overrides.map { ($0.key.stableKey, $0.value) })
        let compiled = SchemeCompiler.compile(
            scheme: scheme,
            runRootURL: jobRoot,
            overrides: job.overrides,
            compactOverride: compact,
            sharedPrefixCheckpoints: sharedPrefixCheckpoints
        )

        var lastPeak: Double? = nil
        var lastYield: Double? = nil
        var lastFinalStress: Double? = nil
        var lastFinalEnergy: Double? = nil
        var totalAvalanches = 0
        var maxDrop: Double? = nil
        var minLambda: Double? = nil
        var lastDislocations: Int? = nil
        var lastMeanAbsMisorient: Double? = nil
        var lastDisorderFrac: Double? = nil

        var checkpointsToCleanup: [String] = []
        defer {
            // In compact disk mode, discard job-local checkpoints only after ALL downstream stages finish
            if compact {
                for chk in checkpointsToCleanup {
                    try? fm.removeItem(atPath: chk)
                }
            }
        }

        for stageJob in compiled {
            if sharedPrefixCheckpoints[stageJob.stageID] != nil { continue }
            try? fm.createDirectory(at: stageJob.workingDirectory, withIntermediateDirectories: true)
            if let g = stageJob.geometryJSONContent, let gp = stageJob.geometryJSONPath {
                try? g.write(to: gp, atomically: true, encoding: .utf8)
            }
            if let chk = stageJob.expectedFinalCheckpointPath {
                checkpointsToCleanup.append(chk)
            }
            let exit = await runSubprocess(
                binaryPath: binaryPath,
                arguments: stageJob.arguments,
                workingDirectory: stageJob.workingDirectory,
                ompThreads: ompThreads,
                onRegister: { p in onRegisterProcess(job.runIndex, p) },
                onUnregister: { onUnregisterProcess(job.runIndex) }
            )
            if exit != 0 {
                return BatchRunSummary(
                    runIndex: job.runIndex,
                    runID: job.runID,
                    status: Task.isCancelled ? .cancelled : .failed,
                    durationSec: Date().timeIntervalSince(t0),
                    parameters: paramDict,
                    relativeDirectory: job.relativeFolderName,
                    errorMessage: "Stage '\(stageJob.stageName)' exited \(exit)"
                )
            }

            let csvPath = stageJob.workingDirectory.appendingPathComponent("energy_stress_log.csv").path
            let rows = EnergyStressCSVParser.parse(fileAt: csvPath)
            if !rows.isEmpty {
                var peak = rows[0].postStress
                var yieldStr: Double? = nil
                for row in rows {
                    if abs(row.postStress) > abs(peak) { peak = row.postStress }
                    let drop = row.preStress - row.postStress
                    if drop > (maxDrop ?? -Double.infinity) { maxDrop = drop }
                    let ref = max(1e-8, abs(row.preStress))
                    if row.preEnergy - row.postEnergy > 1e-8 && (drop / ref >= scheme.solverDefaults.stressDropThreshold || row.shouldRemesh) {
                        totalAvalanches += 1
                        if yieldStr == nil { yieldStr = abs(row.alpha) }
                    }
                }
                lastPeak = peak
                if let y = yieldStr { lastYield = lastYield ?? y }
                lastFinalStress = rows.last?.postStress
                lastFinalEnergy = rows.last?.postEnergy
            } else {
                let langPath = stageJob.workingDirectory.appendingPathComponent("langevin_log.csv").path
                if let lastL = LangevinLogCSVParser.parse(fileAt: langPath).last {
                    lastFinalEnergy = lastL.energyQuenched
                    lastDislocations = lastL.dislocations
                    lastMeanAbsMisorient = lastL.meanAbsMisorientDeg
                    lastDisorderFrac = lastL.disorderFrac
                }
            }
            if let lam = EnergyStressCSVParser.readMinLambda(inDirectory: stageJob.workingDirectory.path) {
                minLambda = min(minLambda ?? lam, lam)
            }
        }

        return BatchRunSummary(
            runIndex: job.runIndex,
            runID: job.runID,
            status: .completed,
            durationSec: Date().timeIntervalSince(t0),
            parameters: paramDict,
            peakStress: lastPeak,
            yieldStrain: lastYield,
            finalStress: lastFinalStress,
            finalEnergy: lastFinalEnergy,
            avalancheCount: totalAvalanches,
            maxStressDrop: maxDrop,
            minLambda: minLambda,
            finalDislocations: lastDislocations,
            finalMeanAbsMisorientDeg: lastMeanAbsMisorient,
            finalDisorderFrac: lastDisorderFrac,
            relativeDirectory: job.relativeFolderName
        )
    }

    private nonisolated static func runSubprocess(
        binaryPath: String,
        arguments: [String],
        workingDirectory: URL,
        ompThreads: Int,
        onRegister: @escaping (Process) -> Void,
        onUnregister: @escaping () -> Void
    ) async -> Int32 {
        await withCheckedContinuation { continuation in
            let proc = Process()
            proc.executableURL = URL(fileURLWithPath: binaryPath)
            proc.arguments = arguments
            proc.currentDirectoryURL = workingDirectory
            proc.standardOutput = FileHandle.nullDevice
            proc.standardError = FileHandle.nullDevice
            var env = ProcessInfo.processInfo.environment
            env["OMP_NUM_THREADS"] = "\(ompThreads)"
            env["OPENBLAS_NUM_THREADS"] = "\(ompThreads)"
            env["VECLIB_MAXIMUM_THREADS"] = "\(ompThreads)"
            proc.environment = env
            proc.terminationHandler = { p in
                onUnregister()
                continuation.resume(returning: p.terminationStatus)
            }
            onRegister(proc)
            do {
                try proc.run()
            } catch {
                onUnregister()
                continuation.resume(returning: -1)
            }
        }
    }

    private func appendManifestLine(_ summary: BatchRunSummary, to url: URL) {
        guard let data = try? JSONEncoder().encode(summary),
              var line = String(data: data, encoding: .utf8) else { return }
        line.append("\n")
        if let handle = try? FileHandle(forWritingTo: url) {
            handle.seekToEndOfFile()
            if let d = line.data(using: .utf8) { handle.write(d) }
            try? handle.close()
        } else {
            try? line.write(to: url, atomically: true, encoding: .utf8)
        }
    }

    private func writeSummaryCSVAtomically() {
        guard !batchDirectory.isEmpty else { return }
        let csvURL = URL(fileURLWithPath: batchDirectory).appendingPathComponent("sweep_summary.csv")
        try? buildSummaryCSVString().write(to: csvURL, atomically: true, encoding: .utf8)
    }

    private func buildSummaryCSVString() -> String {
        let posix = Locale(identifier: "en_US_POSIX")
        let paramKeys = activeParameterKeys.map(\.stableKey)
        var header = ["run_id", "status", "duration_s"]
        header.append(contentsOf: paramKeys)
        header.append(contentsOf: ["peak_stress", "yield_strain", "final_stress", "final_energy", "avalanches", "max_stress_drop", "min_lambda", "final_dislocations", "final_mean_abs_misorient_deg", "final_disorder_frac", "error"])
        var lines = [header.joined(separator: ",")]
        lines.reserveCapacity(summaries.count + 1)
        for s in summaries {
            var cols = [s.runID, s.status.rawValue, String(format: "%.3f", locale: posix, s.durationSec)]
            for k in paramKeys {
                cols.append(s.parameters[k].map { String(format: "%.6g", locale: posix, $0) } ?? "")
            }
            cols.append(s.peakStress.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append(s.yieldStrain.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append(s.finalStress.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append(s.finalEnergy.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append("\(s.avalancheCount)")
            cols.append(s.maxStressDrop.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append(s.minLambda.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append(s.finalDislocations.map { "\($0)" } ?? "")
            cols.append(s.finalMeanAbsMisorientDeg.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append(s.finalDisorderFrac.map { String(format: "%.6g", locale: posix, $0) } ?? "")
            cols.append((s.errorMessage ?? "").replacingOccurrences(of: ",", with: ";"))
            lines.append(cols.joined(separator: ","))
        }
        return lines.joined(separator: "\n")
    }

    private func updateThroughput(startingCompleted: Int) {
        guard let t0 = startTime else { return }
        let elapsed = max(0.001, Date().timeIntervalSince(t0))
        let deltaDone = max(0, completedRuns + failedRuns - startingCompleted)
        let rate = Double(deltaDone) / elapsed * 60.0
        runsPerMinute = rate
        let remaining = max(0, totalRuns - completedRuns - failedRuns)
        etaSeconds = (rate > 0.01) ? Double(remaining) / rate * 60.0 : nil
        statusMessage = "\(completedRuns)/\(totalRuns) done · \(activeWorkers) active"
    }

    private func finishLoop() {
        isRunning = false
        activeWorkers = 0
        if cancelRequested {
            statusMessage = "Cancelled (\(completedRuns)/\(totalRuns) completed)"
        } else if pauseRequested {
            statusMessage = "Paused (\(completedRuns)/\(totalRuns) completed)"
        } else {
            statusMessage = "Completed \(completedRuns)/\(totalRuns) (\(failedRuns) failed)"
        }
    }

    private func sanitizeFilename(_ name: String) -> String {
        let allowed = CharacterSet.alphanumerics.union(CharacterSet(charactersIn: "-_"))
        let mapped = name.unicodeScalars.map { allowed.contains($0) ? Character($0) : "_" }
        let out = String(mapped).trimmingCharacters(in: CharacterSet(charactersIn: "_"))
        return out.isEmpty ? "sweep" : String(out.prefix(40))
    }
}
