import SwiftUI
import Charts
import AppKit

public enum StitchedSubTab: String, CaseIterable, Identifiable {
    case synced = "Curve + VTK"
    case curve = "Curves"
    case snapshots = "VTK Only"
    case studies = "Analysis"
    public var id: String { rawValue }
}

public enum StitchedMetric: String, CaseIterable, Identifiable {
    case stress = "Stress σ"
    case energy = "Energy E"
    case thermal = "Thermal"
    case eigenvalue = "λ_min"
    case rotation = "ω(α)"
    case dislocationCore = "Core E/σ"
    case gbEnergy = "γ_GB(Δθ)"
    public var id: String { rawValue }
}

public enum ThermalMetricType: String, CaseIterable, Identifiable {
    case energyQuenched = "Quenched Energy E_q"
    case dislocations = "Dislocations N_d"
    case meanMisorientation = "Mean |Δθ| (°)"
    case disorderFrac = "Disorder Fraction"
    case minDetF = "Min det(F)"
    case flips = "Edge Flips"
    public var id: String { rawValue }
}

public enum StitchedXAxis: String, CaseIterable, Identifiable {
    case signedAlpha = "α"
    case cumulativeAlpha = "Σ|Δα|"
    case effectiveStrain = "ε"
    case step = "Step"
    public var id: String { rawValue }
}

public enum AxisScaleMode: String, CaseIterable, Identifiable {
    case autoFit = "Auto-Fit"
    case schedule = "Schedule"
    case fromZero = "From 0"
    case custom = "Custom"
    public var id: String { rawValue }
}

public enum ChartDragMode: String, CaseIterable, Identifiable {
    case scrub = "Scrub"
    case zoomX = "Zoom X"
    public var id: String { rawValue }
}

public struct StitchedResultsView: View {
    let scheme: WorkflowScheme
    @ObservedObject var runner: WorkflowRunner
    let onOpenStiffnessTab: () -> Void
    let onOpenAcousticTab: () -> Void

    @State private var subTab: StitchedSubTab = .synced
    @State private var metric: StitchedMetric = .stress
    @State private var stressComponent: StressComponentType = .primary
    @State private var thermalComponent: ThermalMetricType = .energyQuenched
    @State private var showLiveThermalEnergy: Bool = true
    @State private var showElasticEnergy: Bool = false
    @State private var showBoxEigenvalue: Bool = false
    @State private var showLambda2: Bool = true
    @State private var useInteriorGBGauge: Bool = true
    @State private var xAxis: StitchedXAxis = .signedAlpha
    @State private var selectedVTKStageID: UUID? = nil
    @State private var selectedRotStageID: UUID? = nil
    @State private var showRemeshEvents: Bool = true

    // Full X/Y axis scale controls
    @State private var xScaleMode: AxisScaleMode = .autoFit
    @State private var yScaleMode: AxisScaleMode = .autoFit
    @State private var customXMin: Double = 0.0
    @State private var customXMax: Double = 1.0
    @State private var customYMin: Double = 0.0
    @State private var customYMax: Double = 1.0
    @State private var showAxesPopover: Bool = false

    // Non-conflicting Scrub vs Zoom X interaction
    @State private var dragMode: ChartDragMode = .scrub
    @State private var xZoomRange: ClosedRange<Double>? = nil
    @State private var zoomDragStartX: CGFloat? = nil
    @State private var zoomDragCurrentX: CGFloat? = nil

    // Synchronized playhead state between VTK viewer and curve
    @State private var activeVTKURL: URL? = nil
    @State private var activeVTKAlpha: Double? = nil
    @State private var isVTKPlaying: Bool = false
    @State private var requestedVTKURL: URL? = nil
    @State private var requestedJumpToken: Int = 0
    @State private var requestedAutoPlay: Bool = false
    @State private var externalPlayToggleToken: Int = 0

    private let playheadColor = Color(red: 0.96, green: 0.45, blue: 0.12)

    private let stagePalette: [Color] = [
        Color(red: 0.08, green: 0.56, blue: 0.85),
        Color(red: 0.85, green: 0.37, blue: 0.14),
        Color(red: 0.13, green: 0.64, blue: 0.38),
        Color(red: 0.55, green: 0.31, blue: 0.82),
        Color(red: 0.85, green: 0.58, blue: 0.08),
        Color(red: 0.78, green: 0.22, blue: 0.45)
    ]

    private var hasVolterraOrProfile: Bool {
        runner.latestDislocationProfile != nil || scheme.stages.contains {
            if case .volterraPeierls = $0.kind { return true }
            return false
        }
    }

    private var hasGBSweepOrData: Bool {
        !runner.stitchedGBEnergyPoints.isEmpty || scheme.stages.contains {
            if case .gbEnergySweep = $0.kind { return true }
            return false
        }
    }

    private var hasThermalOrData: Bool {
        runner.stitchedPoints.contains(where: \.isLangevin) || scheme.stages.contains {
            if case .thermalAnneal = $0.kind { return true }
            return false
        }
    }

    private var allPointsLangevin: Bool {
        !runner.stitchedPoints.isEmpty && runner.stitchedPoints.allSatisfy(\.isLangevin)
    }

    private var visibleMetrics: [StitchedMetric] {
        var list: [StitchedMetric] = [.stress, .energy]
        if hasThermalOrData || metric == .thermal { list.append(.thermal) }
        list.append(contentsOf: [.eigenvalue, .rotation])
        if hasVolterraOrProfile || metric == .dislocationCore { list.append(.dislocationCore) }
        if hasGBSweepOrData || metric == .gbEnergy { list.append(.gbEnergy) }
        return list
    }

    private var hasEffectiveStrain: Bool {
        runner.stitchedPoints.contains { abs($0.effectiveStrain - $0.alpha) > 1e-9 }
    }

    private var visibleXAxes: [StitchedXAxis] {
        var list: [StitchedXAxis] = [.signedAlpha, .cumulativeAlpha]
        if hasEffectiveStrain || xAxis == .effectiveStrain { list.append(.effectiveStrain) }
        list.append(.step)
        return list
    }

    private var totalRemeshCount: Int {
        runner.stitchedPoints.filter {
            guard $0.localIteration > 0 && $0.shouldRemesh else { return false }
            if metric == .thermal { return $0.isLangevin }
            if metric == .stress { return !$0.isLangevin }
            return true
        }.count
    }

    private var remeshEvents: [StitchedCurvePoint] {
        let events = runner.stitchedPoints.filter {
            guard $0.localIteration > 0 && $0.shouldRemesh else { return false }
            if metric == .thermal { return $0.isLangevin }
            if metric == .stress { return !$0.isLangevin }
            return true
        }
        guard events.count > 400 else { return events }
        let stride = max(1, events.count / 300)
        return Swift.stride(from: 0, to: events.count, by: stride).map { events[$0] }
    }

    private var savedSnapshotMarkers: [(frame: CrossStageVTKFrame, point: StitchedCurvePoint)] {
        runner.crossStageVTKFrames.compactMap { frame in
            guard let idx = frame.matchedPointIndex, runner.stitchedPoints.indices.contains(idx) else { return nil }
            return (frame, runner.stitchedPoints[idx])
        }
    }

    private var chosenVTKStageID: UUID? {
        let stagesWithDir = scheme.stages.filter { runner.stageWorkingDirectories[$0.id] != nil }
        return selectedVTKStageID ?? stagesWithDir.last(where: { s in
            runner.crossStageVTKFrames.contains(where: { $0.stageID == s.id })
        })?.id ?? stagesWithDir.first?.id
    }

    private var activeCurvePoint: (frameIndex: Int?, totalFrames: Int, point: StitchedCurvePoint)? {
        let frames = runner.crossStageVTKFrames
        if let url = activeVTKURL,
           let fIdx = frames.firstIndex(where: { $0.fileURL == url }),
           let pIdx = frames[fIdx].matchedPointIndex,
           runner.stitchedPoints.indices.contains(pIdx) {
            return (fIdx, frames.count, runner.stitchedPoints[pIdx])
        }
        if let a = activeVTKAlpha, !runner.stitchedPoints.isEmpty {
            let candidates: [StitchedCurvePoint]
            if let stageID = chosenVTKStageID {
                let inStage = runner.stitchedPoints.filter { $0.stageID == stageID }
                candidates = inStage.isEmpty ? runner.stitchedPoints : inStage
            } else {
                candidates = runner.stitchedPoints
            }
            if let nearest = candidates.min(by: { abs($0.alpha - a) < abs($1.alpha - a) }) {
                return (nil, frames.count, nearest)
            }
        }
        return nil
    }

    private var scheduleAlphaBounds: ClosedRange<Double>? {
        var lo: Double? = nil
        var hi: Double? = nil
        for st in scheme.stages where st.isEnabled {
            switch st.kind {
            case .strainLoad(let c):
                lo = min(lo ?? min(c.alphaStart, c.alphaEnd), min(c.alphaStart, c.alphaEnd))
                hi = max(hi ?? max(c.alphaStart, c.alphaEnd), max(c.alphaStart, c.alphaEnd))
            case .stressLoad(let c):
                lo = min(lo ?? min(c.stressStart, c.stressEnd), min(c.stressStart, c.stressEnd))
                hi = max(hi ?? max(c.stressStart, c.stressEnd), max(c.stressStart, c.stressEnd))
            case .volterraPeierls(let c) where c.loadMode != .none:
                lo = min(lo ?? min(c.alphaStart, c.alphaEnd), min(c.alphaStart, c.alphaEnd))
                hi = max(hi ?? max(c.alphaStart, c.alphaEnd), max(c.alphaStart, c.alphaEnd))
            case .thermalAnneal(let c):
                lo = min(lo ?? 0.0, 0.0)
                hi = max(hi ?? c.estimatedTau, c.estimatedTau)
            default:
                break
            }
        }
        if let lo, let hi, hi > lo { return lo...hi }
        return nil
    }

    public var body: some View {
        VStack(spacing: 0) {
            HStack(spacing: 10) {
                Picker("", selection: $subTab) {
                    ForEach(StitchedSubTab.allCases) { t in
                        if t == .synced && !runner.crossStageVTKFrames.isEmpty {
                            Text("Curve + VTK (\(runner.crossStageVTKFrames.count))").tag(t)
                        } else {
                            Text(t.rawValue).tag(t)
                        }
                    }
                }
                .pickerStyle(.segmented)
                .controlSize(.small)
                .frame(maxWidth: 380)
                .fixedSize()

                Spacer(minLength: 6)

                if !runner.gbSweepProgressText.isEmpty && runner.isRunning {
                    Text(runner.gbSweepProgressText)
                        .font(.system(size: 10, design: .monospaced))
                        .foregroundColor(AppTheme.accent)
                        .lineLimit(1)
                }

                Text(runner.statusMessage)
                    .font(.system(size: 10.5, design: .monospaced))
                    .foregroundColor(AppTheme.textSecondary)
                    .lineLimit(1)
                    .truncationMode(.tail)
                if runner.isRunning {
                    Text(String(format: "%.0fs", runner.elapsedTotal))
                        .font(.system(size: 10.5, weight: .semibold, design: .monospaced))
                        .foregroundColor(AppTheme.statusRunning)
                        .fixedSize()
                }
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 7)
            .background(AppTheme.controlSurface)

            Divider()

            switch subTab {
            case .synced:
                VSplitView {
                    vtkBrowserView
                        .frame(minHeight: 240)
                    diagnosticsPanel(compact: true)
                        .frame(minHeight: 215, idealHeight: 290)
                }
            case .curve:
                diagnosticsPanel(compact: false)
            case .snapshots:
                vtkBrowserView
            case .studies:
                analysisSummaryView
            }
        }
        .background(AppTheme.canvasBackground)
        .onChange(of: xAxis) { _, _ in xZoomRange = nil }
        .onChange(of: metric) { _, _ in xZoomRange = nil }
        .onChange(of: runner.stitchedPoints.count) { _, _ in
            if allPointsLangevin && metric == .stress {
                metric = .thermal
            }
        }
        .onChange(of: hasThermalOrData) { _, hasThermal in
            if !hasThermal && metric == .thermal {
                metric = .stress
            }
        }
        .onReceive(NotificationCenter.default.publisher(for: .focusWorkflowResultsTab)) { note in
            let kind = note.object as? String ?? "snapshots"
            if kind == "openVTK" {
                subTab = .snapshots
                DispatchQueue.main.asyncAfter(deadline: .now() + 0.25) {
                    NotificationCenter.default.post(name: .openVTKFilePanel, object: nil)
                }
            } else if kind == "snapshots" {
                subTab = .snapshots
            }
        }
    }

    // MARK: - Diagnostics Panel (2-Row Header + Active Chart)

    private func diagnosticsPanel(compact: Bool) -> some View {
        VStack(spacing: 0) {
            // Row 1: Primary controls
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 8) {
                    Button {
                        if subTab == .curve {
                            subTab = .synced
                            DispatchQueue.main.asyncAfter(deadline: .now() + 0.08) {
                                externalPlayToggleToken += 1
                            }
                        } else {
                            externalPlayToggleToken += 1
                        }
                    } label: {
                        Label(isVTKPlaying ? "Pause" : "Play", systemImage: isVTKPlaying ? "pause.fill" : "play.fill")
                            .font(.system(size: 10.5, weight: .semibold))
                    }
                    .controlSize(.small)
                    .modifier(CurvePlayButtonModifier(isPlaying: isVTKPlaying))
                    .fixedSize()
                    .disabled(runner.crossStageVTKFrames.isEmpty)
                    .help("Play saved configurations synchronized with the curve playhead")

                    if metric == .stress || metric == .energy || metric == .thermal {
                        Button {
                            showRemeshEvents.toggle()
                        } label: {
                            HStack(spacing: 4) {
                                Circle()
                                    .fill(showRemeshEvents ? Color.white : Color.red)
                                    .frame(width: 6, height: 6)
                                Text(metric == .thermal ? "Flips (\(totalRemeshCount))" : "Remesh (\(totalRemeshCount))")
                                    .font(.system(size: 10, weight: .semibold, design: .monospaced))
                            }
                            .padding(.horizontal, 8)
                            .padding(.vertical, 3.5)
                            .foregroundColor(showRemeshEvents ? .white : AppTheme.textPrimary)
                            .background(
                                Capsule().fill(showRemeshEvents ? Color(red: 0.78, green: 0.16, blue: 0.22) : AppTheme.elevatedSurface.opacity(0.75))
                            )
                            .overlay(
                                Capsule().strokeBorder(showRemeshEvents ? Color(red: 1.0, green: 0.45, blue: 0.48) : Color.secondary.opacity(0.3), lineWidth: 0.8)
                            )
                        }
                        .buttonStyle(.plain)
                        .fixedSize()
                        .help("Highlight Delaunay remeshing events on the curve")
                    }

                    Picker("", selection: $metric) {
                        ForEach(visibleMetrics) { m in
                            Text(m.rawValue).tag(m)
                        }
                    }
                    .pickerStyle(.segmented)
                    .controlSize(.small)
                    .fixedSize()

                    if metric == .stress {
                        Menu {
                            ForEach(StressComponentType.allCases) { comp in
                                Button {
                                    stressComponent = comp
                                } label: {
                                    if stressComponent == comp {
                                        Label(comp.rawValue, systemImage: "checkmark")
                                    } else {
                                        Text(comp.rawValue)
                                    }
                                }
                            }
                        } label: {
                            Text(stressComponent.shortLabel)
                                .font(.system(size: 10, weight: .medium))
                        }
                        .menuStyle(.borderedButton)
                        .controlSize(.small)
                        .fixedSize()
                    } else if metric == .thermal {
                        Menu {
                            ForEach(ThermalMetricType.allCases) { comp in
                                Button {
                                    thermalComponent = comp
                                } label: {
                                    if thermalComponent == comp {
                                        Label(comp.rawValue, systemImage: "checkmark")
                                    } else {
                                        Text(comp.rawValue)
                                    }
                                }
                            }
                        } label: {
                            Text(thermalComponent.rawValue)
                                .font(.system(size: 10, weight: .medium))
                        }
                        .menuStyle(.borderedButton)
                        .controlSize(.small)
                        .fixedSize()
                        if thermalComponent == .energyQuenched {
                            Toggle("Live E_live", isOn: $showLiveThermalEnergy)
                                .toggleStyle(.checkbox)
                                .controlSize(.small)
                                .fixedSize()
                        }
                    } else if metric == .energy && runner.stitchedPoints.contains(where: { $0.elasticEnergy != nil }) {
                        Toggle("Elastic E_el", isOn: $showElasticEnergy)
                            .toggleStyle(.checkbox)
                            .controlSize(.small)
                            .fixedSize()
                    } else if metric == .eigenvalue {
                        if runner.stitchedEigenPoints.contains(where: { $0.point.lambdaBox != nil }) {
                            Toggle("λ_box", isOn: $showBoxEigenvalue)
                                .toggleStyle(.checkbox)
                                .controlSize(.small)
                                .fixedSize()
                        }
                        Toggle("λ_2", isOn: $showLambda2)
                            .toggleStyle(.checkbox)
                            .controlSize(.small)
                            .fixedSize()
                    } else if metric == .gbEnergy {
                        Picker("", selection: $useInteriorGBGauge) {
                            Text("Interior Gauge").tag(true)
                            Text("Total E / L_GB").tag(false)
                        }
                        .pickerStyle(.segmented)
                        .controlSize(.small)
                        .fixedSize()
                    }

                    if metric == .stress || metric == .energy || metric == .thermal || metric == .eigenvalue {
                        Picker("", selection: $xAxis) {
                            ForEach(visibleXAxes) { x in
                                Text(x.rawValue).tag(x)
                            }
                        }
                        .pickerStyle(.segmented)
                        .controlSize(.small)
                        .fixedSize()

                        Button {
                            showAxesPopover.toggle()
                        } label: {
                            Label("Axes…", systemImage: "ruler")
                                .font(.system(size: 10, weight: .medium))
                        }
                        .controlSize(.small)
                        .fixedSize()
                        .popover(isPresented: $showAxesPopover, arrowEdge: .bottom) {
                            axesControlPopover
                        }
                    }

                    Menu {
                        Button {
                            exportCSVPanel(filename: "stitched_results.csv") { url in
                                try runner.exportStitchedCSV(to: url)
                            }
                        } label: {
                            Label("Export Stitched Curve CSV…", systemImage: "chart.xyaxis.line")
                        }
                        .disabled(runner.stitchedPoints.isEmpty)

                        Button {
                            exportCSVPanel(filename: "remesh_avalanches.csv") { url in
                                try runner.exportAvalanchesCSV(to: url)
                            }
                        } label: {
                            Label("Export Remesh / Avalanches CSV…", systemImage: "burst")
                        }
                        .disabled(totalRemeshCount == 0)

                        Divider()

                        Button {
                            NSPasteboard.general.clearContents()
                            NSPasteboard.general.setString(runner.stitchedCSVString(), forType: .string)
                        } label: {
                            Label("Copy Curve CSV to Clipboard", systemImage: "doc.on.doc")
                        }
                        .disabled(runner.stitchedPoints.isEmpty)
                    } label: {
                        Label("Export", systemImage: "square.and.arrow.up")
                            .font(.system(size: 10, weight: .medium))
                    }
                    .menuStyle(.borderedButton)
                    .controlSize(.small)
                    .fixedSize()
                }
                .padding(.horizontal, 12)
                .padding(.vertical, 5)
            }
            .background(AppTheme.controlSurface.opacity(0.85))

            // Row 2: Live KPI & Playhead readout + Scrub/Zoom X
            HStack(spacing: 8) {
                ScrollView(.horizontal, showsIndicators: false) {
                    HStack(spacing: 8) {
                        if let active = activeCurvePoint {
                            HStack(spacing: 5) {
                                Circle().fill(playheadColor).frame(width: 7, height: 7)
                                let prefix = active.frameIndex.map { "Frame \($0 + 1)/\(active.totalFrames) · " } ?? ""
                                if active.point.isLangevin {
                                    Text("\(prefix)τ = \(fmtDec(active.point.tau ?? active.point.alpha)) · E_q = \(fmtCompact(active.point.energyQuenched ?? active.point.postEnergy)) · N_d = \(active.point.dislocations ?? 0) · |Δθ| = \(fmtDec(active.point.meanAbsMisorientDeg ?? 0))° · Disord = \(fmtDec(active.point.disorderFrac ?? 0))")
                                } else {
                                    Text("\(prefix)α = \(fmtDec(active.point.alpha)) · σ = \(fmtDec(active.point.postStress)) · E = \(fmtCompact(active.point.postEnergy))")
                                }
                            }
                            .font(.system(size: 10, weight: .medium, design: .monospaced))
                            .foregroundColor(AppTheme.textPrimary)
                            .padding(.horizontal, 8)
                            .padding(.vertical, 2.5)
                            .background(Capsule().fill(playheadColor.opacity(0.14)))
                            .overlay(Capsule().strokeBorder(playheadColor.opacity(0.35), lineWidth: 0.8))
                            .fixedSize()
                        } else if let last = runner.stitchedPoints.last {
                            Group {
                                if last.isLangevin {
                                    Text("Step \(last.localIteration) · τ = \(fmtDec(last.tau ?? last.alpha)) · E_q = \(fmtCompact(last.energyQuenched ?? last.postEnergy)) · N_d = \(last.dislocations ?? 0) · |Δθ| = \(fmtDec(last.meanAbsMisorientDeg ?? 0))°")
                                } else {
                                    Text("Step \(last.localIteration) · α = \(fmtDec(last.alpha)) · σ = \(fmtDec(last.postStress)) · Remeshed: \(totalRemeshCount)")
                                }
                            }
                            .font(.system(size: 10, design: .monospaced))
                            .foregroundColor(AppTheme.textSecondary)
                            .fixedSize()
                        }

                        if let minLam = runner.stitchedEigenPoints.map(\.point.lambdaMin).min() {
                            Text(String(format: "λ_min = %.3e", locale: Locale(identifier: "en_US_POSIX"), minLam))
                                .font(.system(size: 10, weight: .semibold, design: .monospaced))
                                .foregroundColor(minLam <= 0 ? AppTheme.statusError : AppTheme.statusDone)
                                .fixedSize()
                        }
                    }
                }

                Spacer(minLength: 4)

                if metric == .stress || metric == .energy || metric == .thermal {
                    Picker("", selection: $dragMode) {
                        ForEach(ChartDragMode.allCases) { m in
                            Text(m.rawValue).tag(m)
                        }
                    }
                    .pickerStyle(.segmented)
                    .controlSize(.mini)
                    .frame(width: 118)
                    .fixedSize()

                    if xZoomRange != nil {
                        Button("Reset Zoom") { xZoomRange = nil }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                            .fixedSize()
                    }
                }
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 4)
            .background(AppTheme.controlSurface.opacity(0.55))

            Divider()

            // Active chart content
            switch metric {
            case .stress, .energy, .thermal:
                mainCurveChart(compact: compact)
            case .eigenvalue:
                eigenChart(compact: compact)
            case .rotation:
                rotationChartView
            case .dislocationCore:
                DislocationProfileChartView(externalData: runner.latestDislocationProfile)
            case .gbEnergy:
                gbEnergyChart(compact: compact)
            }
        }
    }

    // MARK: - Axes Popover

    private var axesControlPopover: some View {
        VStack(alignment: .leading, spacing: 10) {
            Text("Axis Scale Controls")
                .font(.system(size: 12, weight: .bold))

            VStack(alignment: .leading, spacing: 5) {
                Text("X AXIS (\(xAxisLabel))")
                    .font(.system(size: 9.5, weight: .bold))
                    .foregroundColor(AppTheme.textSecondary)
                Picker("", selection: $xScaleMode) {
                    ForEach(AxisScaleMode.allCases) { m in
                        Text(m.rawValue).tag(m)
                    }
                }
                .pickerStyle(.segmented)
                .controlSize(.small)
                if xScaleMode == .custom {
                    HStack {
                        VStack(alignment: .leading, spacing: 2) {
                            Text("X Min").font(.caption2).foregroundColor(AppTheme.textSecondary)
                            DoubleField(title: "", value: $customXMin, width: 110).controlSize(.small)
                        }
                        VStack(alignment: .leading, spacing: 2) {
                            Text("X Max").font(.caption2).foregroundColor(AppTheme.textSecondary)
                            DoubleField(title: "", value: $customXMax, width: 110).controlSize(.small)
                        }
                    }
                }
            }

            Divider()

            VStack(alignment: .leading, spacing: 5) {
                Text("Y AXIS (\(currentYLabel))")
                    .font(.system(size: 9.5, weight: .bold))
                    .foregroundColor(AppTheme.textSecondary)
                Picker("", selection: $yScaleMode) {
                    ForEach([AxisScaleMode.autoFit, .fromZero, .custom]) { m in
                        Text(m.rawValue).tag(m)
                    }
                }
                .pickerStyle(.segmented)
                .controlSize(.small)
                if yScaleMode == .custom {
                    HStack {
                        VStack(alignment: .leading, spacing: 2) {
                            Text("Y Min").font(.caption2).foregroundColor(AppTheme.textSecondary)
                            DoubleField(title: "", value: $customYMin, width: 110).controlSize(.small)
                        }
                        VStack(alignment: .leading, spacing: 2) {
                            Text("Y Max").font(.caption2).foregroundColor(AppTheme.textSecondary)
                            DoubleField(title: "", value: $customYMax, width: 110).controlSize(.small)
                        }
                    }
                }
            }

            HStack {
                Button("Reset to Auto-Fit") {
                    xScaleMode = .autoFit
                    yScaleMode = .autoFit
                    xZoomRange = nil
                }
                .controlSize(.small)
                Spacer()
                Button("Done") { showAxesPopover = false }
                    .buttonStyle(.borderedProminent)
                    .controlSize(.small)
            }
        }
        .padding(12)
        .frame(width: 280)
    }

    // MARK: - Stress & Energy Curve Chart

    private func computeXDomain(values: [Double]) -> ClosedRange<Double> {
        if let z = xZoomRange, z.upperBound > z.lowerBound {
            return z
        }
        guard let lo = values.min(), let hi = values.max() else { return 0...1 }
        switch xScaleMode {
        case .autoFit:
            let span = hi - lo
            let pad = span > 1e-12 ? span * 0.04 : max(1e-6, abs(lo) * 0.05)
            return (lo - pad)...(hi + pad)
        case .schedule:
            if xAxis == .signedAlpha, let sched = scheduleAlphaBounds {
                return sched
            }
            let span = hi - lo
            let pad = span > 1e-12 ? span * 0.04 : max(1e-6, abs(lo) * 0.05)
            return (lo - pad)...(hi + pad)
        case .fromZero:
            let upper = max(hi, 1e-6)
            return min(0.0, lo)...(upper * 1.04)
        case .custom:
            if customXMax > customXMin { return customXMin...customXMax }
            return lo...(max(hi, lo + 1e-6))
        }
    }

    private func computeYDomain(values: [Double]) -> ClosedRange<Double> {
        guard let lo = values.min(), let hi = values.max() else { return 0...1 }
        switch yScaleMode {
        case .autoFit, .schedule:
            let span = hi - lo
            let pad = span > 1e-12 ? span * 0.10 : max(1e-6, abs(lo) * 0.10)
            return (lo - pad)...(hi + pad)
        case .fromZero:
            let minBound = min(0.0, lo)
            let maxBound = max(0.0, hi)
            let span = max(1e-6, maxBound - minBound)
            return (minBound < 0 ? minBound - span * 0.06 : 0.0)...(maxBound + span * 0.08)
        case .custom:
            if customYMax > customYMin { return customYMin...customYMax }
            return lo...(max(hi, lo + 1e-6))
        }
    }

    private func mainCurveChart(compact: Bool) -> some View {
        VStack(alignment: .leading, spacing: 4) {
            if runner.stitchedPoints.isEmpty {
                VStack(spacing: 10) {
                    Image(systemName: "chart.xyaxis.line")
                        .font(.system(size: 32))
                        .foregroundColor(AppTheme.textSecondary.opacity(0.5))
                    Text(runner.isRunning ? "Waiting for first step output…" : "Run the workflow pipeline to inspect stitched multi-stage curves.")
                        .font(.callout)
                        .foregroundColor(AppTheme.textSecondary)
                }
                .frame(maxWidth: .infinity, maxHeight: .infinity)
            } else {
                let allPts = runner.stitchedPoints
                let rawChartPts = (metric == .thermal)
                    ? allPts.filter(\.isLangevin)
                    : ((metric == .stress) ? allPts.filter { !$0.isLangevin } : allPts)
                let chartPts = rawChartPts.isEmpty ? allPts : rawChartPts
                let xDomain = computeXDomain(values: chartPts.map { xValue($0) })
                let visiblePts = chartPts.filter { let x = xValue($0); return x >= xDomain.lowerBound && x <= xDomain.upperBound }
                let yValsBase = (visiblePts.isEmpty ? chartPts : visiblePts).map { yValue($0) }
                let yValsLive = (metric == .thermal && thermalComponent == .energyQuenched && showLiveThermalEnergy)
                    ? (visiblePts.isEmpty ? chartPts : visiblePts).compactMap(\.energyLive)
                    : []
                let yDomain = computeYDomain(values: yValsBase + yValsLive)
                let markers = savedSnapshotMarkers.filter {
                    if metric == .thermal && !$0.point.isLangevin { return false }
                    if metric == .stress && $0.point.isLangevin { return false }
                    let x = xValue($0.point)
                    return x >= xDomain.lowerBound && x <= xDomain.upperBound
                }
                let active = activeCurvePoint
                let visibleRemesh = remeshEvents.filter {
                    if metric == .thermal && !$0.isLangevin { return false }
                    if metric == .stress && $0.isLangevin { return false }
                    let x = xValue($0)
                    return x >= xDomain.lowerBound && x <= xDomain.upperBound
                }

                Chart {
                    ForEach(chartPts) { pt in
                        LineMark(
                            x: .value(xAxisLabel, xValue(pt)),
                            y: .value(currentYLabel, yValue(pt)),
                            series: .value("Stage", pt.stageName)
                        )
                        .foregroundStyle(stagePalette[pt.stageIndex % stagePalette.count])
                        .lineStyle(StrokeStyle(lineWidth: 2.0))
                    }

                    // Live thermal energy overlay alongside quenched energy
                    if metric == .thermal && thermalComponent == .energyQuenched && showLiveThermalEnergy {
                        ForEach(chartPts) { pt in
                            if let eLive = pt.energyLive {
                                LineMark(
                                    x: .value(xAxisLabel, xValue(pt)),
                                    y: .value(currentYLabel, eLive),
                                    series: .value("Stage", "Live E_live")
                                )
                                .foregroundStyle(Color.orange.opacity(0.72))
                                .lineStyle(StrokeStyle(lineWidth: 1.3, dash: [4, 3]))
                            }
                        }
                    }

                    // Volterra before-remesh overlay
                    if metric == .stress && stressComponent == .coreShift {
                        ForEach(allPts) { pt in
                            if let relaxed = pt.coreShiftRelaxed {
                                LineMark(
                                    x: .value(xAxisLabel, xValue(pt)),
                                    y: .value(currentYLabel, relaxed),
                                    series: .value("Stage", "Before Remesh")
                                )
                                .foregroundStyle(Color.orange)
                                .lineStyle(StrokeStyle(lineWidth: 1.2, dash: [4, 3]))
                            }
                        }
                    }

                    if xAxis != .signedAlpha && xAxis != .effectiveStrain {
                        ForEach(runner.stageBoundaries) { boundary in
                            if boundary.globalIndex > 0 {
                                let bx: Double = (xAxis == .step) ? Double(boundary.globalIndex) : boundary.cumulativeAlpha
                                if bx >= xDomain.lowerBound && bx <= xDomain.upperBound {
                                    RuleMark(x: .value("Stage Boundary", bx))
                                        .foregroundStyle(AppTheme.textSecondary.opacity(0.55))
                                        .lineStyle(StrokeStyle(lineWidth: 1, dash: [4, 3]))
                                        .annotation(position: .top, alignment: .leading) {
                                            Text("S\(boundary.stageIndex + 1)")
                                                .font(.system(size: 9, weight: .bold, design: .monospaced))
                                                .foregroundColor(AppTheme.textSecondary)
                                        }
                                }
                            }
                        }
                    }

                    // Saved VTK markers
                    ForEach(markers, id: \.frame.id) { item in
                        PointMark(
                            x: .value(xAxisLabel, xValue(item.point)),
                            y: .value(currentYLabel, yValue(item.point))
                        )
                        .foregroundStyle(AppTheme.accent.opacity(0.45))
                        .symbolSize(compact ? 18 : 22)
                    }

                    // Red dots for Delaunay remeshing events
                    if showRemeshEvents {
                        ForEach(visibleRemesh) { pt in
                            PointMark(
                                x: .value(xAxisLabel, xValue(pt)),
                                y: .value(currentYLabel, yValue(pt))
                            )
                            .symbol(Circle())
                            .symbolSize(compact ? 42 : 52)
                            .foregroundStyle(Color.red)

                            PointMark(
                                x: .value(xAxisLabel, xValue(pt)),
                                y: .value(currentYLabel, yValue(pt))
                            )
                            .symbol(Circle().strokeBorder(lineWidth: 1.4))
                            .symbolSize(compact ? 42 : 52)
                            .foregroundStyle(Color.white.opacity(0.9))
                        }
                    }

                    // Active VTK playhead cursor & glowing dot
                    if let active, (metric != .thermal || active.point.isLangevin) && (metric != .stress || !active.point.isLangevin) {
                        let ax = xValue(active.point)
                        let ay = yValue(active.point)
                        if ax >= xDomain.lowerBound && ax <= xDomain.upperBound {
                            RuleMark(x: .value("Active", ax))
                                .foregroundStyle(playheadColor.opacity(0.85))
                                .lineStyle(StrokeStyle(lineWidth: 1.5, dash: [4, 3]))

                            PointMark(
                                x: .value(xAxisLabel, ax),
                                y: .value(currentYLabel, ay)
                            )
                            .foregroundStyle(playheadColor.opacity(0.28))
                            .symbolSize(150)

                            PointMark(
                                x: .value(xAxisLabel, ax),
                                y: .value(currentYLabel, ay)
                            )
                            .foregroundStyle(playheadColor)
                            .symbolSize(64)
                        }
                    }
                }
                .chartXScale(domain: xDomain)
                .chartYScale(domain: yDomain)
                .chartXAxisLabel(xAxisLabel)
                .chartYAxisLabel(currentYLabel)
                .chartLegend(.hidden)
                .chartOverlay { proxy in
                    GeometryReader { geo in
                        ZStack(alignment: .topLeading) {
                            if let s = zoomDragStartX, let c = zoomDragCurrentX, let anchor = proxy.plotFrame {
                                let pf = geo[anchor]
                                let x0 = max(pf.minX, min(s, c))
                                let x1 = min(pf.maxX, max(s, c))
                                Rectangle()
                                    .fill(AppTheme.accent.opacity(0.18))
                                    .overlay(Rectangle().stroke(AppTheme.accent, lineWidth: 1))
                                    .frame(width: max(0, x1 - x0), height: pf.height)
                                    .position(x: (x0 + x1) * 0.5, y: pf.midY)
                                    .allowsHitTesting(false)
                            }
                            Rectangle()
                                .fill(.clear)
                                .contentShape(Rectangle())
                                .gesture(
                                    DragGesture(minimumDistance: 0)
                                        .onChanged { value in
                                            let shiftHeld = NSEvent.modifierFlags.contains(.shift)
                                            if dragMode == .zoomX || shiftHeld {
                                                if zoomDragStartX == nil { zoomDragStartX = value.startLocation.x }
                                                zoomDragCurrentX = value.location.x
                                            } else {
                                                scrubCurve(at: value.location, proxy: proxy, geo: geo, markers: markers)
                                            }
                                        }
                                        .onEnded { value in
                                            if let s = zoomDragStartX, let c = zoomDragCurrentX, let anchor = proxy.plotFrame {
                                                let pf = geo[anchor]
                                                let rx0 = min(s, c) - pf.origin.x
                                                let rx1 = max(s, c) - pf.origin.x
                                                if abs(rx1 - rx0) > 8,
                                                   let v0: Double = proxy.value(atX: rx0),
                                                   let v1: Double = proxy.value(atX: rx1),
                                                   v1 > v0 {
                                                    xZoomRange = v0...v1
                                                }
                                            }
                                            zoomDragStartX = nil
                                            zoomDragCurrentX = nil
                                        }
                                )
                        }
                    }
                }
                .clipped()
                .padding(.horizontal, compact ? 12 : 16)
                .padding(.top, compact ? 8 : 14)
                .padding(.bottom, compact ? 4 : 8)

                // Legend bar
                HStack(spacing: 8) {
                    ScrollView(.horizontal, showsIndicators: false) {
                        HStack(spacing: 8) {
                            ForEach(runner.stageBoundaries) { b in
                                HStack(spacing: 5) {
                                    Circle()
                                        .fill(stagePalette[b.stageIndex % stagePalette.count])
                                        .frame(width: 7, height: 7)
                                    Text("S\(b.stageIndex + 1): \(b.stageName)")
                                        .font(.system(size: 10))
                                        .foregroundColor(AppTheme.textPrimary)
                                }
                                .padding(.horizontal, 7)
                                .padding(.vertical, 3)
                                .background(Capsule().fill(AppTheme.elevatedSurface.opacity(0.6)))
                            }
                            if showRemeshEvents && totalRemeshCount > 0 {
                                HStack(spacing: 5) {
                                    Circle().fill(Color.red).frame(width: 7, height: 7)
                                    Text("Remeshed (\(totalRemeshCount))")
                                        .font(.system(size: 10))
                                        .foregroundColor(AppTheme.textPrimary)
                                }
                                .padding(.horizontal, 7)
                                .padding(.vertical, 3)
                                .background(Capsule().fill(Color.red.opacity(0.14)))
                            }
                        }
                    }
                    Text(dragMode == .zoomX ? "Drag to zoom X · Shift+Drag also zooms" : (markers.count > 1 ? "Click/drag to scrub \(markers.count) VTKs · Shift+Drag zooms" : "Shift+Drag to zoom X"))
                        .font(.system(size: 9.5))
                        .foregroundColor(AppTheme.textSecondary)
                        .fixedSize()
                }
                .padding(.horizontal, compact ? 12 : 16)
                .padding(.bottom, compact ? 6 : 10)
            }
        }
    }

    // MARK: - λ_min(α) Eigenvalue Trajectory

    private func eigenChart(compact: Bool) -> some View {
        let eigs = runner.stitchedEigenPoints
        return Group {
            if eigs.isEmpty {
                VStack(spacing: 8) {
                    Image(systemName: "waveform.path.ecg")
                        .font(.system(size: 30))
                        .foregroundColor(AppTheme.textSecondary.opacity(0.5))
                    Text("No eigenvalue telemetry yet. Set 'Eig Every N > 0' on a stage (or enable 'At Avalanches').")
                        .font(.callout)
                        .foregroundColor(AppTheme.textSecondary)
                        .multilineTextAlignment(.center)
                }
                .padding(24)
                .frame(maxWidth: .infinity, maxHeight: .infinity)
            } else {
                let useBox = showBoxEigenvalue && eigs.contains { $0.point.lambdaBox != nil }
                let xs = eigs.map { eigenX($0) }
                let ys = eigs.compactMap { useBox ? $0.point.lambdaBox : $0.point.lambdaMin } + (showLambda2 && !useBox ? eigs.compactMap { $0.point.lambda2 } : [])
                let xDom = computeXDomain(values: xs)
                let yDom = computeYDomain(values: ys)

                Chart {
                    RuleMark(y: .value("Stability Boundary", 0.0))
                        .foregroundStyle(Color.red.opacity(0.65))
                        .lineStyle(StrokeStyle(lineWidth: 1.2, dash: [4, 3]))

                    ForEach(eigs) { item in
                        if let yVal = useBox ? item.point.lambdaBox : item.point.lambdaMin {
                            LineMark(
                                x: .value(xAxisLabel, eigenX(item)),
                                y: .value("λ", yVal),
                                series: .value("Mode", useBox ? "λ_box" : "λ_min(K)")
                            )
                            .foregroundStyle(useBox ? Color.purple : AppTheme.accent)
                            .lineStyle(StrokeStyle(lineWidth: 2.0))

                            if yVal <= 0 {
                                PointMark(
                                    x: .value(xAxisLabel, eigenX(item)),
                                    y: .value("λ", yVal)
                                )
                                .foregroundStyle(Color.red)
                                .symbolSize(34)
                            }
                        }
                        if showLambda2 && !useBox, let l2 = item.point.lambda2 {
                            LineMark(
                                x: .value(xAxisLabel, eigenX(item)),
                                y: .value("λ", l2),
                                series: .value("Mode", "λ_2")
                            )
                            .foregroundStyle(Color.orange.opacity(0.75))
                            .lineStyle(StrokeStyle(lineWidth: 1.2, dash: [4, 3]))
                        }
                    }
                }
                .chartXScale(domain: xDom)
                .chartYScale(domain: yDom)
                .chartXAxisLabel(xAxisLabel)
                .chartYAxisLabel(useBox ? "Free-cell λ_box" : "Lowest Eigenvalue λ_min(K)")
                .padding(compact ? 12 : 16)
            }
        }
    }

    // MARK: - ω(α) Lattice Rotation

    private var rotationChartView: some View {
        let stagesWithRot = scheme.stages.filter { !(runner.stageRotationPoints[$0.id]?.isEmpty ?? true) }
        let activePts: [LatticeRotationPoint] = {
            if let sid = selectedRotStageID, let pts = runner.stageRotationPoints[sid] { return pts }
            return runner.stitchedRotationPoints
        }()
        return VStack(spacing: 0) {
            if stagesWithRot.count > 1 {
                HStack(spacing: 6) {
                    ForEach(stagesWithRot) { st in
                        let active = (selectedRotStageID ?? stagesWithRot.last?.id) == st.id
                        Button {
                            selectedRotStageID = st.id
                        } label: {
                            Text(st.name)
                                .font(.system(size: 10, weight: active ? .semibold : .regular))
                                .padding(.horizontal, 8)
                                .padding(.vertical, 3)
                                .background(Capsule().fill(active ? AppTheme.accent.opacity(0.22) : AppTheme.elevatedSurface.opacity(0.5)))
                        }
                        .buttonStyle(.plain)
                    }
                    Spacer()
                }
                .padding(.horizontal, 12)
                .padding(.vertical, 5)
                Divider()
            }
            if activePts.isEmpty {
                VStack(spacing: 8) {
                    Image(systemName: "arrow.triangle.2.circlepath")
                        .font(.system(size: 30))
                        .foregroundColor(AppTheme.textSecondary.opacity(0.5))
                    Text("No lattice_rotation_log.csv output yet.")
                        .font(.callout)
                        .foregroundColor(AppTheme.textSecondary)
                }
                .frame(maxWidth: .infinity, maxHeight: .infinity)
            } else {
                LatticeRotationChartView(points: activePts)
                    .padding(8)
            }
        }
    }

    // MARK: - γ_GB(Δθ) Misorientation Sweep Curve

    private func gbEnergyChart(compact: Bool) -> some View {
        let pts = runner.stitchedGBEnergyPoints
        return Group {
            if pts.isEmpty {
                VStack(spacing: 8) {
                    Image(systemName: "chart.xyaxis.line")
                        .font(.system(size: 30))
                        .foregroundColor(AppTheme.textSecondary.opacity(0.5))
                    Text("No GB energy sweep data yet. Add a 'GB Energy Sweep γ_GB(Δθ)' stage and run it.")
                        .font(.callout)
                        .foregroundColor(AppTheme.textSecondary)
                }
                .padding(24)
                .frame(maxWidth: .infinity, maxHeight: .infinity)
            } else {
                let yVals = pts.map { useInteriorGBGauge ? $0.gbEnergyInterior : $0.gbEnergyTotal }
                let xDom = computeXDomain(values: pts.map(\.misorientationDeg))
                let yDom = computeYDomain(values: yVals)
                Chart {
                    ForEach(pts) { pt in
                        let gy = useInteriorGBGauge ? pt.gbEnergyInterior : pt.gbEnergyTotal
                        LineMark(
                            x: .value("Δθ (°)", pt.misorientationDeg),
                            y: .value("γ_GB", gy)
                        )
                        .foregroundStyle(Color(red: 0.13, green: 0.64, blue: 0.38))
                        .lineStyle(StrokeStyle(lineWidth: 2.0))

                        PointMark(
                            x: .value("Δθ (°)", pt.misorientationDeg),
                            y: .value("γ_GB", gy)
                        )
                        .foregroundStyle(pt.sigma > 0 && pt.sigma <= 25 ? Color.orange : Color(red: 0.13, green: 0.64, blue: 0.38))
                        .symbolSize(pt.sigma > 0 && pt.sigma <= 25 ? 52 : 30)
                        .annotation(position: .top) {
                            if pt.sigma > 0 && pt.sigma <= 25 {
                                Text("Σ\(pt.sigma)")
                                    .font(.system(size: 8.5, weight: .bold, design: .monospaced))
                                    .foregroundColor(AppTheme.textSecondary)
                            }
                        }
                    }
                }
                .chartXScale(domain: xDom)
                .chartYScale(domain: yDom)
                .chartXAxisLabel("Misorientation Angle Δθ (°)")
                .chartYAxisLabel(useInteriorGBGauge ? "γ_GB (Interior Gauge)" : "γ_GB (Total E / L_GB)")
                .chartOverlay { proxy in
                    GeometryReader { geo in
                        Rectangle()
                            .fill(.clear)
                            .contentShape(Rectangle())
                            .onTapGesture { loc in
                                guard let anchor = proxy.plotFrame else { return }
                                let pf = geo[anchor]
                                guard let angle: Double = proxy.value(atX: loc.x - pf.origin.x),
                                      let nearest = pts.min(by: { abs($0.misorientationDeg - angle) < abs($1.misorientationDeg - angle) }),
                                      !nearest.relaxedVTKPath.isEmpty else { return }
                                let u = URL(fileURLWithPath: nearest.relaxedVTKPath)
                                requestedVTKURL = u
                                requestedAutoPlay = false
                                requestedJumpToken += 1
                            }
                    }
                }
                .padding(compact ? 12 : 16)
            }
        }
    }

    // MARK: - Scrubbing & VTK Browser

    private func scrubCurve(
        at location: CGPoint,
        proxy: ChartProxy,
        geo: GeometryProxy,
        markers: [(frame: CrossStageVTKFrame, point: StitchedCurvePoint)]
    ) {
        guard !markers.isEmpty, let plotFrameAnchor = proxy.plotFrame else { return }
        let plotFrame = geo[plotFrameAnchor]
        let rx = location.x - plotFrame.origin.x
        let ry = location.y - plotFrame.origin.y
        guard rx >= -8 && rx <= plotFrame.width + 8 && ry >= -8 && ry <= plotFrame.height + 8 else { return }
        guard let targetX: Double = proxy.value(atX: rx) else { return }

        let targetY: Double? = proxy.value(atY: ry)
        let nearest: (frame: CrossStageVTKFrame, point: StitchedCurvePoint)?

        if (xAxis == .signedAlpha || xAxis == .effectiveStrain), let ty = targetY {
            let xs = markers.map { xValue($0.point) }
            let ys = markers.map { yValue($0.point) }
            let spanX = max(1e-9, (xs.max() ?? 1) - (xs.min() ?? 0))
            let spanY = max(1e-9, (ys.max() ?? 1) - (ys.min() ?? 0))
            nearest = markers.min(by: { a, b in
                let dxa = (xValue(a.point) - targetX) / spanX
                let dya = (yValue(a.point) - ty) / spanY
                let dxb = (xValue(b.point) - targetX) / spanX
                let dyb = (yValue(b.point) - ty) / spanY
                return (dxa * dxa + dya * dya) < (dxb * dxb + dyb * dyb)
            })
        } else {
            nearest = markers.min(by: { abs(xValue($0.point) - targetX) < abs(xValue($1.point) - targetX) })
        }

        guard let pick = nearest else { return }
        if activeVTKURL != pick.frame.fileURL || selectedVTKStageID != pick.frame.stageID {
            selectedVTKStageID = pick.frame.stageID
            activeVTKURL = pick.frame.fileURL
            activeVTKAlpha = pick.point.alpha
            requestedVTKURL = pick.frame.fileURL
            requestedAutoPlay = false
            requestedJumpToken += 1
        }
    }

    private var vtkBrowserView: some View {
        let stagesWithDir = scheme.stages.filter { runner.stageWorkingDirectories[$0.id] != nil }
        let chosenID = chosenVTKStageID
        let runDir = chosenID.flatMap { runner.stageWorkingDirectories[$0] } ?? runner.runRootDirectory

        return VStack(spacing: 0) {
            if stagesWithDir.count > 1 {
                ScrollView(.horizontal, showsIndicators: false) {
                    HStack(spacing: 6) {
                        ForEach(stagesWithDir) { st in
                            let count = runner.crossStageVTKFrames.filter { $0.stageID == st.id }.count
                            let active = (chosenID == st.id)
                            Button {
                                selectedVTKStageID = st.id
                            } label: {
                                Text("\(st.name) (\(count))")
                                    .font(.system(size: 10.5, weight: active ? .semibold : .regular))
                                    .padding(.horizontal, 9)
                                    .padding(.vertical, 4)
                                    .background(Capsule().fill(active ? AppTheme.accent.opacity(0.22) : AppTheme.elevatedSurface.opacity(0.5)))
                            }
                            .buttonStyle(.plain)
                        }
                    }
                    .padding(.horizontal, 12)
                    .padding(.vertical, 6)
                }
                .background(AppTheme.controlSurface.opacity(0.6))
                Divider()
            }

            if !runDir.isEmpty {
                VTKSnapshotViewer(
                    runDirectory: runDir,
                    isRunning: runner.isRunning,
                    requestedURL: requestedVTKURL,
                    requestedJumpToken: requestedJumpToken,
                    requestedAutoPlay: requestedAutoPlay,
                    externalPlayToggleToken: externalPlayToggleToken,
                    onFrameStateChange: { url, alpha, playing in
                        if activeVTKURL != url { activeVTKURL = url }
                        if activeVTKAlpha != alpha { activeVTKAlpha = alpha }
                        if isVTKPlaying != playing { isVTKPlaying = playing }
                    },
                    onReachEndWhilePlaying: { loopEnabled in
                        let stagesWithFrames = scheme.stages.filter { st in
                            runner.crossStageVTKFrames.contains(where: { $0.stageID == st.id })
                        }
                        guard stagesWithFrames.count > 1,
                              let currentID = chosenID,
                              let curIdx = stagesWithFrames.firstIndex(where: { $0.id == currentID }) else {
                            return false
                        }
                        let nextStage: WorkflowStage
                        if curIdx + 1 < stagesWithFrames.count {
                            nextStage = stagesWithFrames[curIdx + 1]
                        } else if loopEnabled {
                            nextStage = stagesWithFrames[0]
                        } else {
                            return false
                        }
                        guard let firstFrame = runner.crossStageVTKFrames.first(where: { $0.stageID == nextStage.id }) else {
                            return false
                        }
                        selectedVTKStageID = nextStage.id
                        requestedVTKURL = firstFrame.fileURL
                        requestedAutoPlay = true
                        requestedJumpToken += 1
                        return true
                    }
                )
            } else {
                Text("No VTK snapshots yet. Run a stage with VTK output enabled.")
                    .font(.callout)
                    .foregroundColor(AppTheme.textSecondary)
                    .frame(maxWidth: .infinity, maxHeight: .infinity)
            }
        }
    }

    private var analysisSummaryView: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 10) {
                let analysisStages = scheme.stages.filter { $0.kind.isAnalysisOnly }
                if analysisStages.isEmpty {
                    Text("Add a Stiffness Eigenmodes or Acoustic Stability stage to see analysis outputs here.")
                        .font(.callout)
                        .foregroundColor(AppTheme.textSecondary)
                        .padding(20)
                } else {
                    ForEach(analysisStages) { st in
                        let dir = runner.stageWorkingDirectories[st.id] ?? ""
                        let minLam = dir.isEmpty ? nil : EnergyStressCSVParser.readMinLambda(inDirectory: dir)
                        HStack {
                            Image(systemName: st.kind.icon)
                                .foregroundColor(AppTheme.accent)
                            VStack(alignment: .leading, spacing: 2) {
                                Text(st.name)
                                    .font(.system(size: 12.5, weight: .semibold))
                                if let l = minLam {
                                    Text(String(format: "Lowest eigenvalue λ_min = %.4e", locale: Locale(identifier: "en_US_POSIX"), l))
                                        .font(.system(size: 11, design: .monospaced))
                                        .foregroundColor(l <= 0 ? AppTheme.statusError : AppTheme.statusDone)
                                } else {
                                    Text(dir.isEmpty ? "Not yet executed" : "Directory: \((dir as NSString).lastPathComponent)")
                                        .font(.caption)
                                        .foregroundColor(AppTheme.textSecondary)
                                }
                            }
                            Spacer()
                            if case .stiffnessSpectrum = st.kind {
                                Button("Open Stiffness Tab") { onOpenStiffnessTab() }
                                    .controlSize(.small)
                            } else {
                                Button("Open Acoustic Tab") { onOpenAcousticTab() }
                                    .controlSize(.small)
                            }
                        }
                        .proCard()
                    }
                }
            }
            .padding(16)
        }
    }

    // MARK: - Helpers

    private var xAxisLabel: String {
        switch xAxis {
        case .signedAlpha: return allPointsLangevin ? "Langevin Time τ" : "Loading Parameter α"
        case .cumulativeAlpha: return allPointsLangevin ? "Cumulative τ" : "Cumulative Path Σ|Δα|"
        case .effectiveStrain: return "Conjugate Strain ε"
        case .step: return "Global Step Index"
        }
    }

    private var currentYLabel: String {
        switch metric {
        case .stress: return stressComponent.shortLabel
        case .energy: return showElasticEnergy ? "Elastic Energy E_el" : "Total Energy E"
        case .thermal: return thermalComponent.rawValue
        case .eigenvalue: return showBoxEigenvalue ? "λ_box" : "λ_min(K)"
        case .rotation: return "Rotation ω (°)"
        case .dislocationCore: return "Core E / σ"
        case .gbEnergy: return "γ_GB"
        }
    }

    private func xValue(_ pt: StitchedCurvePoint) -> Double {
        switch xAxis {
        case .signedAlpha: return pt.alpha
        case .cumulativeAlpha: return pt.cumulativeAlpha
        case .effectiveStrain: return pt.effectiveStrain
        case .step: return Double(pt.globalIndex)
        }
    }

    private func eigenX(_ item: StitchedEigenPoint) -> Double {
        switch xAxis {
        case .signedAlpha: return item.point.alpha
        case .cumulativeAlpha: return item.cumulativeAlpha
        case .effectiveStrain: return item.point.strain ?? item.point.alpha
        case .step: return Double(item.point.iteration)
        }
    }

    private func yValue(_ pt: StitchedCurvePoint) -> Double {
        switch metric {
        case .stress: return pt.value(for: stressComponent)
        case .energy: return showElasticEnergy ? (pt.elasticEnergy ?? pt.postEnergy) : pt.postEnergy
        case .thermal:
            switch thermalComponent {
            case .energyQuenched: return pt.energyQuenched ?? pt.postEnergy
            case .dislocations: return Double(pt.dislocations ?? 0)
            case .meanMisorientation: return pt.meanAbsMisorientDeg ?? 0.0
            case .disorderFrac: return pt.disorderFrac ?? 0.0
            case .minDetF: return pt.minDetF ?? 1.0
            case .flips: return Double(pt.flips ?? 0)
            }
        default: return pt.postStress
        }
    }

    private func fmtDec(_ v: Double) -> String {
        DoubleField.formatDecimal(v)
    }

    private func fmtCompact(_ v: Double) -> String {
        abs(v) >= 100 ? String(format: "%.1f", locale: Locale(identifier: "en_US_POSIX"), v) : DoubleField.formatDecimal(v)
    }

    private func exportCSVPanel(filename: String, write: (URL) throws -> Void) {
        let panel = NSSavePanel()
        panel.nameFieldStringValue = filename
        if panel.runModal() == .OK, let url = panel.url {
            try? write(url)
        }
    }
}

private struct CurvePlayButtonModifier: ViewModifier {
    let isPlaying: Bool
    func body(content: Content) -> some View {
        if isPlaying {
            content
                .buttonStyle(.borderedProminent)
                .tint(AppTheme.accent)
        } else {
            content
                .buttonStyle(.bordered)
                .tint(AppTheme.accent)
        }
    }
}
