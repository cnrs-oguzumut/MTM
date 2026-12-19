import SwiftUI
import Charts

public enum StitchedSubTab: String, CaseIterable, Identifiable {
    case curve = "Curves"
    case snapshots = "VTK Snapshots"
    case studies = "Analysis Files"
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

    @State private var subTab: StitchedSubTab = .curve
    @State private var metric: StitchedMetric = .stress
    @State private var xAxis: StitchedXAxis = .cumulativeAlpha
    @State private var selectedVTKStageID: UUID? = nil

    private let stagePalette: [Color] = [
        Color(red: 0.08, green: 0.56, blue: 0.85),
        Color(red: 0.85, green: 0.37, blue: 0.14),
        Color(red: 0.13, green: 0.64, blue: 0.38),
        Color(red: 0.55, green: 0.31, blue: 0.82),
        Color(red: 0.85, green: 0.58, blue: 0.08),
        Color(red: 0.78, green: 0.22, blue: 0.45)
    ]

    public var body: some View {
        VStack(spacing: 0) {
            HStack(spacing: 10) {
                Picker("", selection: $subTab) {
                    ForEach(StitchedSubTab.allCases) { t in
                        if t == .snapshots && !runner.crossStageVTKFrames.isEmpty {
                            Text("VTK Snapshots (\(runner.crossStageVTKFrames.count))").tag(t)
                        } else {
                            Text(t.rawValue).tag(t)
                        }
                    }
                }
                .pickerStyle(.segmented)
                .controlSize(.small)
                .frame(maxWidth: 300)

                if subTab == .curve {
                    Picker("", selection: $metric) {
                        ForEach(StitchedMetric.allCases) { m in
                            Text(m.rawValue).tag(m)
                        }
                    }
                    .pickerStyle(.segmented)
                    .controlSize(.small)
                    .frame(maxWidth: 220)

                    Picker("", selection: $xAxis) {
                        ForEach(StitchedXAxis.allCases) { x in
                            Text(x.rawValue).tag(x)
                        }
                    }
                    .pickerStyle(.segmented)
                    .controlSize(.small)
                    .frame(maxWidth: 180)
                }

                Spacer()

                Text(runner.statusMessage)
                    .font(.system(size: 10.5, design: .monospaced))
                    .foregroundColor(AppTheme.textSecondary)
                if runner.isRunning {
                    Text(String(format: "%.0fs", runner.elapsedTotal))
                        .font(.system(size: 10.5, weight: .semibold, design: .monospaced))
                        .foregroundColor(AppTheme.statusRunning)
                }
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 8)
            .background(AppTheme.controlSurface)

            Divider()

            switch subTab {
            case .curve:
                stitchedChartView
            case .snapshots:
                vtkBrowserView
            case .studies:
                analysisSummaryView
            }
        }
        .background(AppTheme.canvasBackground)
    }

    private var stitchedChartView: some View {
        VStack(alignment: .leading, spacing: 10) {
            if runner.stitchedPoints.isEmpty {
                VStack(spacing: 10) {
                    Image(systemName: "chart.xyaxis.line")
                        .font(.system(size: 36))
                        .foregroundColor(AppTheme.textSecondary.opacity(0.5))
                    Text(runner.isRunning ? "Waiting for first step output…" : "Run the workflow pipeline to inspect stitched multi-stage curves.")
                        .font(.callout)
                        .foregroundColor(AppTheme.textSecondary)
                }
                .frame(maxWidth: .infinity, maxHeight: .infinity)
            } else {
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
                }
                .chartXAxisLabel(xAxisLabel)
                .chartYAxisLabel(metric.rawValue)
                .chartLegend(position: .bottom)
                .padding(16)

                // Compact stage legend chips
                ScrollView(.horizontal, showsIndicators: false) {
                    HStack(spacing: 8) {
                        ForEach(runner.stageBoundaries) { b in
                            HStack(spacing: 5) {
                                Circle()
                                    .fill(stagePalette[b.stageIndex % stagePalette.count])
                                    .frame(width: 8, height: 8)
                                Text("S\(b.stageIndex + 1): \(b.stageName)")
                                    .font(.system(size: 10.5))
                                    .foregroundColor(AppTheme.textPrimary)
                            }
                            .padding(.horizontal, 8)
                            .padding(.vertical, 4)
                            .background(Capsule().fill(AppTheme.elevatedSurface.opacity(0.6)))
                        }
                    }
                    .padding(.horizontal, 16)
                    .padding(.bottom, 10)
                }
            }
        }
    }

    private var vtkBrowserView: some View {
        let stagesWithDir = scheme.stages.filter { runner.stageWorkingDirectories[$0.id] != nil }
        let chosenID = selectedVTKStageID ?? stagesWithDir.last(where: { s in
            runner.crossStageVTKFrames.contains(where: { $0.stageID == s.id })
        })?.id ?? stagesWithDir.first?.id
        let runDir = chosenID.flatMap { runner.stageWorkingDirectories[$0] } ?? runner.runRootDirectory

        return VStack(spacing: 0) {
            if !stagesWithDir.isEmpty {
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
                VTKSnapshotViewer(runDirectory: runDir, isRunning: runner.isRunning)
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
