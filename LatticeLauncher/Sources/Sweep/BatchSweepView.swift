import SwiftUI
import AppKit

public struct BatchSweepView: View {
    @Binding var scheme: WorkflowScheme
    @ObservedObject var sweepRunner: BatchSweepRunner

    @State private var selectedRunIDs: Set<String> = []
    @State private var searchText: String = ""
    @State private var statusFilter: BatchStatusFilter = .all
    @State private var sortOrder: [KeyPathComparator<BatchRunSummary>] = [
        .init(\.runIndex, order: .forward)
    ]

    private enum BatchStatusFilter: String, CaseIterable, Identifiable {
        case all = "All"
        case completed = "Done"
        case running = "Running"
        case failed = "Failed"
        var id: String { rawValue }
    }

    private var availableKeys: [SweepParameterKey] {
        SweepParameterKey.availableKeys(for: scheme)
    }

    private var filteredSummaries: [BatchRunSummary] {
        var rows = sweepRunner.summaries
        switch statusFilter {
        case .all: break
        case .completed: rows = rows.filter { $0.status == .completed }
        case .running: rows = rows.filter { $0.status == .running }
        case .failed: rows = rows.filter { $0.status == .failed }
        }
        if !searchText.isEmpty {
            rows = rows.filter { $0.runID.localizedCaseInsensitiveContains(searchText) }
        }
        rows.sort(using: sortOrder)
        return rows
    }

    public var body: some View {
        HSplitView {
            sweepConfiguratorSidebar
                .frame(minWidth: 290, idealWidth: 330, maxWidth: 400)

            VSplitView {
                VStack(spacing: 0) {
                    progressHeader
                    Divider()
                    resultsTable
                }
                .frame(minHeight: 240)

                BatchAnalyticsCharts(
                    summaries: sweepRunner.summaries,
                    parameterKeys: sweepRunner.activeParameterKeys.isEmpty ? scheme.sweep.activeAxes.map(\.key) : sweepRunner.activeParameterKeys,
                    batchDirectory: sweepRunner.batchDirectory,
                    selectedRunIDs: selectedRunIDs
                )
                .frame(minHeight: 240, idealHeight: 310)
            }
            .frame(minWidth: 620)
        }
        .background(AppTheme.windowBackground)
    }

    // MARK: Left Sweep Configurator

    private var sweepConfiguratorSidebar: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 12) {
                HStack {
                    Image(systemName: "square.grid.3x3.topright.filled")
                        .foregroundColor(AppTheme.accent)
                    Text("Batch Parameter Sweep")
                        .font(.system(size: 13.5, weight: .bold))
                    Spacer()
                }

                VStack(alignment: .leading, spacing: 8) {
                    Text("SAMPLING & AXES")
                        .font(.system(size: 9.5, weight: .bold))
                        .foregroundColor(AppTheme.textSecondary)

                    Picker("Mode", selection: combinationBinding) {
                        Text("Cartesian Grid").tag(0)
                        Text("Latin Hypercube").tag(1)
                    }
                    .pickerStyle(.segmented)
                    .controlSize(.small)

                    if case .latinHypercube(let n, let seed) = scheme.sweep.combinationMode {
                        HStack {
                            Text("Samples").font(.caption)
                            TextField("", value: Binding(
                                get: { n },
                                set: { scheme.sweep.combinationMode = .latinHypercube(sampleCount: max(1, min(10_000, $0)), rngSeed: seed) }
                            ), format: .number)
                            .textFieldStyle(.roundedBorder)
                            .controlSize(.small)
                            .frame(width: 80)
                        }
                    }

                    ForEach($scheme.sweep.axes) { $axis in
                        axisCard(axis: $axis)
                    }

                    Button {
                        let key = availableKeys.first ?? .seed
                        scheme.sweep.axes.append(SweepAxis(key: key, spec: .linearRange(min: 0.01, max: 0.10, count: 5)))
                    } label: {
                        Label("Add Sweep Axis", systemImage: "plus.circle.fill")
                            .font(.caption.weight(.semibold))
                    }
                    .buttonStyle(.borderless)
                }
                .proCard()

                VStack(alignment: .leading, spacing: 8) {
                    Text("COMPUTE & STORAGE")
                        .font(.system(size: 9.5, weight: .bold))
                        .foregroundColor(AppTheme.textSecondary)

                    Stepper("Workers: \(scheme.sweep.maxParallelWorkers)", value: $scheme.sweep.maxParallelWorkers, in: 1...max(1, ProcessInfo.processInfo.activeProcessorCount))
                        .font(.caption)
                    Stepper("OMP / Worker: \(scheme.sweep.ompThreadsPerWorker)", value: $scheme.sweep.ompThreadsPerWorker, in: 1...max(1, ProcessInfo.processInfo.activeProcessorCount))
                        .font(.caption)

                    let totalThreads = scheme.sweep.maxParallelWorkers * scheme.sweep.ompThreadsPerWorker
                    let cores = ProcessInfo.processInfo.activeProcessorCount
                    Text("Core budget: \(totalThreads) / \(cores) logical cores")
                        .font(.system(size: 10, design: .monospaced))
                        .foregroundColor(totalThreads > cores ? AppTheme.statusWarning : AppTheme.textSecondary)

                    Toggle("Compact Disk Mode (skip VTK & intermediate .chk)", isOn: $scheme.sweep.compactDiskMode)
                        .controlSize(.small)
                    Toggle("Cache Shared Prefix Stages", isOn: $scheme.sweep.reuseSharedPrefixStages)
                        .controlSize(.small)
                }
                .proCard()

                VStack(alignment: .leading, spacing: 8) {
                    HStack {
                        Text("Estimated Runs:")
                            .font(.caption.weight(.semibold))
                        Spacer()
                        Text("\(scheme.sweep.estimatedRunCount)")
                            .font(.system(size: 14, weight: .bold, design: .monospaced))
                            .foregroundColor(AppTheme.accent)
                    }

                    if sweepRunner.isRunning {
                        HStack {
                            Button(action: sweepRunner.pause) {
                                Label("Pause", systemImage: "pause.circle")
                            }
                            .controlSize(.small)
                            .disabled(sweepRunner.isPaused)

                            Button(action: sweepRunner.cancel) {
                                Label("Cancel", systemImage: "stop.fill")
                            }
                            .controlSize(.small)
                            .tint(AppTheme.statusError)
                        }
                    } else {
                        Button {
                            sweepRunner.startSweep(scheme: scheme)
                        } label: {
                            Label("Launch Batch Sweep", systemImage: "play.fill")
                                .frame(maxWidth: .infinity)
                        }
                        .buttonStyle(.borderedProminent)
                        .controlSize(.regular)
                        .disabled(scheme.sweep.estimatedRunCount == 0 || scheme.stages.filter(\.isEnabled).isEmpty)

                        HStack {
                            Button("Resume Folder…") { resumeFromFolder() }
                                .controlSize(.small)
                            Button("Retry Failed") { sweepRunner.retryFailed() }
                                .controlSize(.small)
                                .disabled(sweepRunner.failedRuns == 0)
                        }
                    }
                }
                .proCard()
            }
            .padding(12)
        }
        .background(AppTheme.sidebarBackground)
    }

    private func axisCard(axis: Binding<SweepAxis>) -> some View {
        let a = axis.wrappedValue
        return VStack(alignment: .leading, spacing: 6) {
            HStack {
                Toggle("", isOn: axis.isEnabled).labelsHidden().controlSize(.mini)
                Picker("", selection: axis.key) {
                    ForEach(availableKeys) { k in
                        Text(k.displayTitle).tag(k)
                    }
                }
                .labelsHidden()
                .controlSize(.mini)
                Button {
                    scheme.sweep.axes.removeAll { $0.id == a.id }
                } label: {
                    Image(systemName: "trash")
                        .font(.caption2)
                        .foregroundColor(AppTheme.statusError)
                }
                .buttonStyle(.borderless)
            }

            switch a.spec {
            case .intRange(let start, let end, let step):
                HStack(spacing: 4) {
                    miniInt("Start", value: Binding(get: { start }, set: { axis.spec.wrappedValue = .intRange(start: $0, end: end, step: step) }))
                    miniInt("End", value: Binding(get: { end }, set: { axis.spec.wrappedValue = .intRange(start: start, end: $0, step: step) }))
                    miniInt("Step", value: Binding(get: { step }, set: { axis.spec.wrappedValue = .intRange(start: start, end: end, step: max(1, $0)) }))
                }
            case .linearRange(let lo, let hi, let count):
                HStack(spacing: 4) {
                    miniDouble("Min", value: Binding(get: { lo }, set: { axis.spec.wrappedValue = .linearRange(min: $0, max: hi, count: count) }))
                    miniDouble("Max", value: Binding(get: { hi }, set: { axis.spec.wrappedValue = .linearRange(min: lo, max: $0, count: count) }))
                    miniInt("N", value: Binding(get: { count }, set: { axis.spec.wrappedValue = .linearRange(min: lo, max: hi, count: max(1, $0)) }))
                }
            case .explicitValues(let vals):
                TextField("1, 2, 5", text: Binding(
                    get: { vals.map { String(format: "%g", $0) }.joined(separator: ", ") },
                    set: { text in
                        let parsed = text.split(separator: ",").compactMap { Double($0.trimmingCharacters(in: .whitespaces)) }
                        axis.spec.wrappedValue = .explicitValues(parsed)
                    }
                ))
                .textFieldStyle(.roundedBorder)
                .controlSize(.mini)
            case .randomUniform(let lo, let hi, let count, let seed):
                HStack(spacing: 4) {
                    miniDouble("Min", value: Binding(get: { lo }, set: { axis.spec.wrappedValue = .randomUniform(min: $0, max: hi, count: count, rngSeed: seed) }))
                    miniDouble("Max", value: Binding(get: { hi }, set: { axis.spec.wrappedValue = .randomUniform(min: lo, max: $0, count: count, rngSeed: seed) }))
                    miniInt("N", value: Binding(get: { count }, set: { axis.spec.wrappedValue = .randomUniform(min: lo, max: hi, count: max(1, $0), rngSeed: seed) }))
                }
            }
        }
        .padding(7)
        .background(RoundedRectangle(cornerRadius: 6).fill(AppTheme.elevatedSurface.opacity(0.45)))
    }

    // MARK: Progress Header & Virtualized Table

    private var progressHeader: some View {
        VStack(spacing: 6) {
            HStack(spacing: 10) {
                Text(sweepRunner.statusMessage)
                    .font(.system(size: 11.5, weight: .semibold))
                Spacer()
                if sweepRunner.runsPerMinute > 0.01 {
                    Text(String(format: "%.1f runs/min", sweepRunner.runsPerMinute))
                        .font(.system(size: 10.5, design: .monospaced))
                        .foregroundColor(AppTheme.textSecondary)
                }
                if let eta = sweepRunner.etaSeconds {
                    Text(String(format: "ETA %.0fs", eta))
                        .font(.system(size: 10.5, design: .monospaced))
                        .foregroundColor(AppTheme.textSecondary)
                }
                Button("Export CSV…") { exportCSV() }
                    .controlSize(.small)
                    .disabled(sweepRunner.summaries.isEmpty)
                Button("Reveal Folder") {
                    if !sweepRunner.batchDirectory.isEmpty {
                        NSWorkspace.shared.open(URL(fileURLWithPath: sweepRunner.batchDirectory, isDirectory: true))
                    }
                }
                .controlSize(.small)
                .disabled(sweepRunner.batchDirectory.isEmpty)
            }

            if sweepRunner.totalRuns > 0 {
                ProgressView(value: Double(sweepRunner.completedRuns + sweepRunner.failedRuns), total: Double(max(1, sweepRunner.totalRuns)))
                    .progressViewStyle(.linear)
            }

            HStack(spacing: 8) {
                Picker("", selection: $statusFilter) {
                    ForEach(BatchStatusFilter.allCases) { f in
                        Text(f.rawValue).tag(f)
                    }
                }
                .pickerStyle(.segmented)
                .frame(maxWidth: 260)

                TextField("Search run ID…", text: $searchText)
                    .textFieldStyle(.roundedBorder)
                    .controlSize(.small)
                    .frame(maxWidth: 180)
                Spacer()
                Text("\(filteredSummaries.count) rows")
                    .font(.system(size: 10, design: .monospaced))
                    .foregroundColor(AppTheme.textSecondary)
            }
        }
        .padding(.horizontal, 12)
        .padding(.vertical, 8)
        .background(AppTheme.controlSurface)
    }

    // Keep <= 10 TableColumn entries for SwiftUI Table compatibility
    private var resultsTable: some View {
        Table(filteredSummaries, selection: $selectedRunIDs, sortOrder: $sortOrder) {
            TableColumn("Run", value: \.runID) { row in
                Text(row.runID).font(.system(size: 11, design: .monospaced))
            }
            .width(min: 80, ideal: 95)

            TableColumn("Status") { row in
                Text(row.status.rawValue.capitalized)
                    .font(.system(size: 10.5, weight: .semibold))
                    .foregroundColor(statusColor(row.status))
            }
            .width(min: 65, ideal: 80)

            TableColumn("Params") { row in
                Text(row.parameters.sorted { $0.key < $1.key }.map { "\($0.key)=\(String(format: "%.3g", $0.value))" }.joined(separator: ", "))
                    .font(.system(size: 10.5, design: .monospaced))
                    .lineLimit(1)
            }
            .width(min: 120, ideal: 180)

            TableColumn("Peak σ") { row in
                Text(row.peakStress.map { String(format: "%.4f", $0) } ?? "—")
                    .font(.system(size: 11, design: .monospaced))
            }

            TableColumn("Yield α") { row in
                Text(row.yieldStrain.map { String(format: "%.4f", $0) } ?? "—")
                    .font(.system(size: 11, design: .monospaced))
            }

            TableColumn("Avalanches", value: \.avalancheCount) { row in
                Text("\(row.avalancheCount)")
                    .font(.system(size: 11, design: .monospaced))
            }

            TableColumn("Final E") { row in
                Text(row.finalEnergy.map { String(format: "%.4f", $0) } ?? "—")
                    .font(.system(size: 11, design: .monospaced))
            }

            TableColumn("Min λ") { row in
                Text(row.minLambda.map { String(format: "%.2e", $0) } ?? "—")
                    .font(.system(size: 11, design: .monospaced))
            }

            TableColumn("Time (s)", value: \.durationSec) { row in
                Text(row.durationSec > 0 ? String(format: "%.1f", row.durationSec) : "—")
                    .font(.system(size: 11, design: .monospaced))
            }
        }
        .contextMenu(forSelectionType: String.self) { ids in
            if let first = ids.first, let row = sweepRunner.summaries.first(where: { $0.runID == first }) {
                Button("Reveal Run Folder in Finder") {
                    let full = (sweepRunner.batchDirectory as NSString).appendingPathComponent(row.relativeDirectory)
                    NSWorkspace.shared.open(URL(fileURLWithPath: full, isDirectory: true))
                }
            }
        }
    }

    // MARK: Helpers

    private var combinationBinding: Binding<Int> {
        Binding(
            get: {
                if case .cartesianGrid = scheme.sweep.combinationMode { return 0 }
                return 1
            },
            set: { idx in
                if idx == 0 {
                    scheme.sweep.combinationMode = .cartesianGrid
                } else {
                    scheme.sweep.combinationMode = .latinHypercube(sampleCount: max(20, min(200, scheme.sweep.estimatedRunCount)), rngSeed: 42)
                }
            }
        )
    }

    private func statusColor(_ status: BatchRunStatus) -> Color {
        switch status {
        case .pending: return AppTheme.statusReady
        case .running: return AppTheme.statusRunning
        case .completed: return AppTheme.statusDone
        case .failed: return AppTheme.statusError
        case .cancelled: return AppTheme.statusWarning
        }
    }

    private func miniInt(_ label: String, value: Binding<Int>) -> some View {
        VStack(alignment: .leading, spacing: 1) {
            Text(label).font(.system(size: 8.5)).foregroundColor(AppTheme.textSecondary)
            TextField("", value: value, format: .number)
                .textFieldStyle(.roundedBorder)
                .controlSize(.mini)
                .font(.system(size: 10, design: .monospaced))
        }
    }

    private func miniDouble(_ label: String, value: Binding<Double>) -> some View {
        VStack(alignment: .leading, spacing: 1) {
            Text(label).font(.system(size: 8.5)).foregroundColor(AppTheme.textSecondary)
            TextField("", value: value, format: .number)
                .textFieldStyle(.roundedBorder)
                .controlSize(.mini)
                .font(.system(size: 10, design: .monospaced))
        }
    }

    private func resumeFromFolder() {
        let panel = NSOpenPanel()
        panel.title = "Select Batch Sweep Folder to Resume"
        panel.canChooseFiles = false
        panel.canChooseDirectories = true
        panel.allowsMultipleSelection = false
        if panel.runModal() == .OK, let url = panel.url {
            sweepRunner.resume(batchFolder: url)
        }
    }

    private func exportCSV() {
        let panel = NSSavePanel()
        panel.title = "Export Sweep Summary CSV"
        panel.nameFieldStringValue = "sweep_summary.csv"
        if panel.runModal() == .OK, let url = panel.url {
            try? sweepRunner.exportSummaryCSV(to: url)
        }
    }
}
