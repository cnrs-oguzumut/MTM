import SwiftUI
import Charts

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
    case indenterLoad = "Indenter Load"
    public var id: String { rawValue }
}

public enum StitchedXAxis: String, CaseIterable, Identifiable {
    case cumulativeAlpha = "Σ|Δα|"
    case signedAlpha = "Signed α"
    case step = "Step"
    public var id: String { rawValue }
}

public struct StitchedResultsView: View {
    let scheme: WorkflowScheme
    @ObservedObject var runner: WorkflowRunner
    let onOpenStiffnessTab: () -> Void
    let onOpenAcousticTab: () -> Void

    @State private var subTab: StitchedSubTab = .synced
    @State private var metric: StitchedMetric = .stress
    @State private var xAxis: StitchedXAxis = .cumulativeAlpha
    @State private var selectedVTKStageID: UUID? = nil
    @State private var showRemeshEvents: Bool = true

    // Synchronized playhead state between VTK viewer and stress–strain curve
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

    private var totalRemeshCount: Int {
        runner.stitchedPoints.filter { $0.localIteration > 0 && $0.shouldRemesh }.count
    }

    private var remeshEvents: [StitchedCurvePoint] {
        let events = runner.stitchedPoints.filter { $0.localIteration > 0 && $0.shouldRemesh }
        guard events.count > 400 else { return events }
        let stride = max(1, events.count / 300)
        var sampled: [StitchedCurvePoint] = []
        for i in Swift.stride(from: 0, to: events.count, by: stride) {
            sampled.append(events[i])
        }
        return sampled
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
                .frame(maxWidth: 370)
                .fixedSize()

                Spacer(minLength: 6)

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
                        .frame(minHeight: 250)
                    stitchedChartView(compact: true)
                        .frame(minHeight: 195, idealHeight: 260)
                }
            case .curve:
                stitchedChartView(compact: false)
            case .snapshots:
                vtkBrowserView
            case .studies:
                analysisSummaryView
            }
        }
        .background(AppTheme.canvasBackground)
    }

    private func stitchedChartView(compact: Bool) -> some View {
        VStack(spacing: 0) {
            // Curve header strip: Play/Pause + live playhead readout + metric/X-axis controls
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

                Button {
                    showRemeshEvents.toggle()
                } label: {
                    HStack(spacing: 4) {
                        Circle()
                            .fill(showRemeshEvents ? Color.white : Color.red)
                            .frame(width: 6, height: 6)
                        Text("Remesh (\(totalRemeshCount))")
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

                if let active = activeCurvePoint {
                    HStack(spacing: 5) {
                        Circle()
                            .fill(playheadColor)
                            .frame(width: 7, height: 7)
                        if let fIdx = active.frameIndex {
                            Text("Frame \(fIdx + 1)/\(active.totalFrames) · α = \(fmt(active.point.alpha, 3)) · σ = \(fmt(active.point.postStress, 3)) · E = \(fmt(active.point.postEnergy, 1))")
                        } else {
                            Text("α = \(fmt(active.point.alpha, 3)) · σ = \(fmt(active.point.postStress, 3)) · E = \(fmt(active.point.postEnergy, 1))")
                        }
                    }
                    .font(.system(size: 10, weight: .medium, design: .monospaced))
                    .foregroundColor(AppTheme.textPrimary)
                    .padding(.horizontal, 8)
                    .padding(.vertical, 3)
                    .background(Capsule().fill(playheadColor.opacity(0.14)))
                    .overlay(Capsule().strokeBorder(playheadColor.opacity(0.35), lineWidth: 0.8))
                    .lineLimit(1)
                }

                Spacer(minLength: 4)

                Picker("", selection: $metric) {
                    ForEach(StitchedMetric.allCases) { m in
                        Text(m.rawValue).tag(m)
                    }
                }
                .pickerStyle(.segmented)
                .controlSize(.small)
                .frame(maxWidth: 220)
                .fixedSize()

                Picker("", selection: $xAxis) {
                    ForEach(StitchedXAxis.allCases) { x in
                        Text(x.rawValue).tag(x)
                    }
                }
                .pickerStyle(.segmented)
                .controlSize(.small)
                .frame(maxWidth: 180)
                .fixedSize()
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 6)
            .background(AppTheme.controlSurface.opacity(0.75))

            Divider()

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
                let markers = savedSnapshotMarkers
                let active = activeCurvePoint

                Chart {
                    ForEach(runner.stitchedPoints) { pt in
                        LineMark(
                            x: .value(xAxisLabel, xValue(pt)),
                            y: .value(metric.rawValue, yValue(pt)),
                            series: .value("Stage", pt.stageName)
                        )
                        .foregroundStyle(stagePalette[pt.stageIndex % stagePalette.count])
                        .lineStyle(StrokeStyle(lineWidth: 2.0))
                    }
                    if xAxis != .signedAlpha {
                        ForEach(runner.stageBoundaries) { boundary in
                            if boundary.globalIndex > 0 {
                                let bx: Double = (xAxis == .step) ? Double(boundary.globalIndex) : boundary.cumulativeAlpha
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

                    // Dots marking every saved VTK configuration along the curve
                    ForEach(markers, id: \.frame.id) { item in
                        PointMark(
                            x: .value(xAxisLabel, xValue(item.point)),
                            y: .value(metric.rawValue, yValue(item.point))
                        )
                        .foregroundStyle(AppTheme.accent.opacity(0.45))
                        .symbolSize(compact ? 18 : 22)
                    }

                    // Red dots marking Delaunay remeshing events (excluding initial step 0)
                    if showRemeshEvents {
                        ForEach(remeshEvents) { pt in
                            PointMark(
                                x: .value(xAxisLabel, xValue(pt)),
                                y: .value(metric.rawValue, yValue(pt))
                            )
                            .symbol(Circle())
                            .symbolSize(compact ? 42 : 52)
                            .foregroundStyle(Color.red)

                            PointMark(
                                x: .value(xAxisLabel, xValue(pt)),
                                y: .value(metric.rawValue, yValue(pt))
                            )
                            .symbol(Circle().strokeBorder(lineWidth: 1.4))
                            .symbolSize(compact ? 42 : 52)
                            .foregroundStyle(Color.white.opacity(0.9))
                        }
                    }

                    // Synchronized active playhead vertical line & highlighted dot
                    if let active {
                        let ax = xValue(active.point)
                        let ay = yValue(active.point)
                        RuleMark(x: .value("Active", ax))
                            .foregroundStyle(playheadColor.opacity(0.85))
                            .lineStyle(StrokeStyle(lineWidth: 1.5, dash: [4, 3]))

                        PointMark(
                            x: .value(xAxisLabel, ax),
                            y: .value(metric.rawValue, ay)
                        )
                        .foregroundStyle(playheadColor.opacity(0.28))
                        .symbolSize(150)

                        PointMark(
                            x: .value(xAxisLabel, ax),
                            y: .value(metric.rawValue, ay)
                        )
                        .foregroundStyle(playheadColor)
                        .symbolSize(64)
                    }
                }
                .chartXAxisLabel(xAxisLabel)
                .chartYAxisLabel(metric.rawValue)
                .chartLegend(compact ? .hidden : .visible)
                .chartOverlay { proxy in
                    GeometryReader { geo in
                        Rectangle()
                            .fill(.clear)
                            .contentShape(Rectangle())
                            .gesture(
                                DragGesture(minimumDistance: 0)
                                    .onChanged { value in
                                        scrubCurve(at: value.location, proxy: proxy, geo: geo, markers: markers)
                                    }
                            )
                    }
                }
                .padding(.horizontal, compact ? 12 : 16)
                .padding(.top, compact ? 8 : 14)
                .padding(.bottom, compact ? 4 : 8)
                .help("Click or drag along the curve to jump to the nearest saved configuration")

                // Compact stage legend chips + subtle scrub hint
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
                                    Circle()
                                        .fill(Color.red)
                                        .frame(width: 7, height: 7)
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
                    if markers.count > 1 {
                        Text("Click/drag curve to scrub \(markers.count) VTKs")
                            .font(.system(size: 9.5))
                            .foregroundColor(AppTheme.textSecondary)
                            .fixedSize()
                    }
                }
                .padding(.horizontal, compact ? 12 : 16)
                .padding(.bottom, compact ? 6 : 10)
            }
        }
    }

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

        if xAxis == .signedAlpha, let ty = targetY {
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

    private func fmt(_ v: Double, _ decimals: Int) -> String {
        String(format: "%.\(decimals)f", locale: Locale(identifier: "en_US_POSIX"), v)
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
                                    Text(String(format: "Lowest eigenvalue λ_min = %.4e", l))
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

    private var xAxisLabel: String {
        switch xAxis {
        case .cumulativeAlpha: return "Cumulative Loading Path Σ|Δα|"
        case .signedAlpha: return "Signed Loading Parameter α"
        case .step: return "Global Step Index"
        }
    }

    private func xValue(_ pt: StitchedCurvePoint) -> Double {
        switch xAxis {
        case .cumulativeAlpha: return pt.cumulativeAlpha
        case .signedAlpha: return pt.alpha
        case .step: return Double(pt.globalIndex)
        }
    }

    private func yValue(_ pt: StitchedCurvePoint) -> Double {
        switch metric {
        case .stress: return pt.postStress
        case .energy: return pt.postEnergy
        case .indenterLoad: return pt.indenterLoad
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
