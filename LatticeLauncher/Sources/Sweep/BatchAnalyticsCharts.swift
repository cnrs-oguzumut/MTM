import SwiftUI
import Charts

public enum BatchChartMode: String, CaseIterable, Identifiable {
    case scaling1D = "1D Scaling"
    case distribution = "Histogram / CCDF"
    case heatmap2D = "2D Heatmap"
    case overlay = "Curve Overlay"
    public var id: String { rawValue }
}

public struct BatchAnalyticsCharts: View {
    let summaries: [BatchRunSummary]
    let parameterKeys: [SweepParameterKey]
    let batchDirectory: String
    let selectedRunIDs: Set<String>

    @State private var mode: BatchChartMode = .scaling1D
    @State private var metric: BatchMetricKind = .peakStress
    @State private var xKey: String = ""
    @State private var yKey: String = ""
    @State private var showCCDF: Bool = false

    private var completed: [BatchRunSummary] {
        summaries.filter { $0.status == .completed }
    }

    private var effectiveXKey: String {
        if !xKey.isEmpty && parameterKeys.contains(where: { $0.stableKey == xKey }) { return xKey }
        return parameterKeys.first?.stableKey ?? "seed"
    }

    private var effectiveYKey: String {
        if !yKey.isEmpty && parameterKeys.contains(where: { $0.stableKey == yKey }) { return yKey }
        if parameterKeys.count > 1 { return parameterKeys[1].stableKey }
        return parameterKeys.first?.stableKey ?? "seed"
    }

    public var body: some View {
        VStack(spacing: 0) {
            HStack(spacing: 8) {
                Picker("", selection: $mode) {
                    ForEach(BatchChartMode.allCases) { m in
                        Text(m.rawValue).tag(m)
                    }
                }
                .pickerStyle(.segmented)
                .frame(maxWidth: 370)

                if mode != .overlay {
                    Picker("Metric", selection: $metric) {
                        ForEach(BatchMetricKind.allCases) { m in
                            Text(m.rawValue).tag(m)
                        }
                    }
                    .controlSize(.small)
                    .frame(maxWidth: 180)
                }

                if mode == .scaling1D || mode == .heatmap2D {
                    Picker("X", selection: $xKey) {
                        ForEach(parameterKeys) { k in
                            Text(k.shortColumnName).tag(k.stableKey)
                        }
                    }
                    .controlSize(.small)
                    .frame(maxWidth: 120)
                }

                if mode == .heatmap2D && parameterKeys.count > 1 {
                    Picker("Y", selection: $yKey) {
                        ForEach(parameterKeys) { k in
                            Text(k.shortColumnName).tag(k.stableKey)
                        }
                    }
                    .controlSize(.small)
                    .frame(maxWidth: 120)
                }

                if mode == .distribution {
                    Toggle("CCDF P(X ≥ x)", isOn: $showCCDF)
                        .controlSize(.small)
                }

                Spacer()
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 8)
            .background(AppTheme.controlSurface)

            Divider()

            Group {
                if completed.isEmpty {
                    Text("Completed sweep runs will populate analytics charts automatically.")
                        .font(.callout)
                        .foregroundColor(AppTheme.textSecondary)
                        .frame(maxWidth: .infinity, maxHeight: .infinity)
                } else {
                    switch mode {
                    case .scaling1D:
                        scalingChart
                    case .distribution:
                        distributionChart
                    case .heatmap2D:
                        heatmapChart
                    case .overlay:
                        overlayChart
                    }
                }
            }
            .padding(14)
        }
        .background(AppTheme.canvasBackground)
    }

    // MARK: 1D Scaling Plot (scatter + mean ± 1σ)

    private struct BinnedStat: Identifiable {
        let id: Double
        let x: Double
        let mean: Double
        let std: Double
    }

    private var scalingChart: some View {
        let xk = effectiveXKey
        let pts: [(String, Double, Double)] = completed.compactMap { s in
            guard let x = s.parameters[xk], let y = s.metricValue(for: metric), y.isFinite else { return nil }
            return (s.runID, x, y)
        }
        let grouped = Dictionary(grouping: pts, by: { $0.1 })
        let stats: [BinnedStat] = grouped.keys.sorted().compactMap { xv in
            let ys = (grouped[xv] ?? []).map(\.2)
            guard !ys.isEmpty else { return nil }
            let mean = ys.reduce(0, +) / Double(ys.count)
            let varSum = ys.reduce(0) { $0 + ($1 - mean) * ($1 - mean) }
            let std = ys.count > 1 ? sqrt(varSum / Double(ys.count - 1)) : 0
            return BinnedStat(id: xv, x: xv, mean: mean, std: std)
        }

        return Chart {
            ForEach(stats) { b in
                AreaMark(
                    x: .value(xk, b.x),
                    yStart: .value("Low", b.mean - b.std),
                    yEnd: .value("High", b.mean + b.std)
                )
                .foregroundStyle(AppTheme.accent.opacity(0.18))
            }
            ForEach(stats) { b in
                LineMark(x: .value(xk, b.x), y: .value(metric.rawValue, b.mean))
                    .foregroundStyle(AppTheme.accent)
                    .lineStyle(StrokeStyle(lineWidth: 2))
            }
            ForEach(Array(pts.prefix(2000)), id: \.0) { item in
                PointMark(x: .value(xk, item.1), y: .value(metric.rawValue, item.2))
                    .symbolSize(16)
                    .foregroundStyle(AppTheme.accent.opacity(0.55))
            }
        }
        .chartXAxisLabel(xk)
        .chartYAxisLabel(metric.rawValue)
    }

    // MARK: Distribution / Empirical CCDF

    private struct BinCount: Identifiable {
        let id: Int
        let center: Double
        let count: Int
    }

    private struct CCDFPoint: Identifiable {
        let id: Int
        let x: Double
        let p: Double
    }

    @ViewBuilder
    private var distributionChart: some View {
        let vals = completed.compactMap { $0.metricValue(for: metric) }.filter(\.isFinite).sorted()
        if vals.isEmpty {
            Text("No finite values for \(metric.rawValue).")
                .foregroundColor(AppTheme.textSecondary)
        } else if showCCDF {
            let n = Double(vals.count)
            let ccdf = vals.enumerated().map { i, v in
                CCDFPoint(id: i, x: v, p: max(1.0 / n, Double(vals.count - i) / n))
            }
            Chart(ccdf) { pt in
                LineMark(x: .value(metric.rawValue, pt.x), y: .value("P(X ≥ x)", pt.p))
                    .foregroundStyle(AppTheme.accent)
                    .lineStyle(StrokeStyle(lineWidth: 2))
            }
            .chartYScale(type: .log)
            .chartXAxisLabel(metric.rawValue)
            .chartYAxisLabel("P(X ≥ x)")
        } else {
            let lo = vals.first!
            let hi = vals.last!
            let bins = 16
            let width = max(1e-12, (hi - lo) / Double(bins))
            let hist: [BinCount] = (0..<bins).map { b in
                let a = lo + Double(b) * width
                let c = (b == bins - 1) ? hi + width : (a + width)
                let cnt = vals.filter { $0 >= a && $0 < c }.count
                return BinCount(id: b, center: a + 0.5 * width, count: cnt)
            }
            Chart(hist) { h in
                BarMark(x: .value(metric.rawValue, h.center), y: .value("Count", h.count))
                    .foregroundStyle(AppTheme.accent.gradient)
            }
            .chartXAxisLabel(metric.rawValue)
            .chartYAxisLabel("Runs")
        }
    }

    // MARK: 2D Heatmap

    private struct HeatCell: Identifiable {
        let id: String
        let x: Double
        let y: Double
        let value: Double
    }

    @ViewBuilder
    private var heatmapChart: some View {
        let xk = effectiveXKey
        let yk = effectiveYKey
        let grouped = Dictionary(grouping: completed.compactMap { s -> (Double, Double, Double)? in
            guard let xv = s.parameters[xk], let yv = s.parameters[yk],
                  let m = s.metricValue(for: metric), m.isFinite else { return nil }
            return (xv, yv, m)
        }, by: { "\($0.0)|\($0.1)" })
        let cells: [HeatCell] = grouped.compactMap { key, items in
            guard let first = items.first else { return nil }
            let mean = items.map(\.2).reduce(0, +) / Double(items.count)
            return HeatCell(id: key, x: first.0, y: first.1, value: mean)
        }
        if parameterKeys.count < 2 || cells.isEmpty {
            Text("Add at least two sweep axes to view a 2D heatmap.")
                .foregroundColor(AppTheme.textSecondary)
                .frame(maxWidth: .infinity, maxHeight: .infinity)
        } else {
            let posix = Locale(identifier: "en_US_POSIX")
            Chart(cells) { cell in
                RectangleMark(
                    x: .value(xk, String(format: "%.3g", locale: posix, cell.x)),
                    y: .value(yk, String(format: "%.3g", locale: posix, cell.y))
                )
                .foregroundStyle(by: .value(metric.rawValue, cell.value))
            }
            .chartXAxisLabel(xk)
            .chartYAxisLabel(yk)
        }
    }

    // MARK: Multi-Run Curve Overlay (loads on demand for ≤12 runs)

    private struct OverlayPoint: Identifiable {
        let id: String
        let runID: String
        let alpha: Double
        let stress: Double
    }

    @ViewBuilder
    private var overlayChart: some View {
        let targets: [BatchRunSummary] = {
            if !selectedRunIDs.isEmpty {
                return Array(completed.filter { selectedRunIDs.contains($0.runID) }.prefix(12))
            }
            return Array(completed.prefix(6))
        }()
        let useDislocY = (metric == .finalDislocations)
        var anyLangevin = false
        let overlayPts: [OverlayPoint] = targets.flatMap { run -> [OverlayPoint] in
            let runDir = (batchDirectory as NSString).appendingPathComponent(run.relativeDirectory)
            guard let subs = try? FileManager.default.contentsOfDirectory(atPath: runDir) else { return [] }
            let stageDir = subs.filter { $0.hasPrefix("stage_") }.sorted().last.map { (runDir as NSString).appendingPathComponent($0) } ?? runDir
            let rows = EnergyStressCSVParser.parse(fileAt: (stageDir as NSString).appendingPathComponent("energy_stress_log.csv"))
            if !rows.isEmpty {
                return rows.map { r in
                    OverlayPoint(id: "\(run.runID)-\(r.iteration)", runID: run.runID, alpha: r.alpha, stress: r.postStress)
                }
            }
            let langRows = LangevinLogCSVParser.parse(fileAt: (stageDir as NSString).appendingPathComponent("langevin_log.csv"))
            if !langRows.isEmpty {
                anyLangevin = true
                return langRows.map { r in
                    OverlayPoint(id: "\(run.runID)-L\(r.step)", runID: run.runID, alpha: r.tau, stress: useDislocY ? Double(r.dislocations) : r.energyQuenched)
                }
            }
            return []
        }

        if overlayPts.isEmpty {
            Text("Select up to 12 completed runs in the table to overlay their curves.")
                .foregroundColor(AppTheme.textSecondary)
                .frame(maxWidth: .infinity, maxHeight: .infinity)
        } else {
            let xLbl = anyLangevin ? "Langevin Time τ" : "Strain / Load α"
            let yLbl = anyLangevin ? (useDislocY ? "Dislocations N_d" : "Quenched Energy E_q") : "Stress σ"
            Chart(overlayPts) { pt in
                LineMark(
                    x: .value(xLbl, pt.alpha),
                    y: .value(yLbl, pt.stress),
                    series: .value("Run", pt.runID)
                )
                .foregroundStyle(by: .value("Run", pt.runID))
                .lineStyle(StrokeStyle(lineWidth: 1.5))
            }
            .chartXAxisLabel(xLbl)
            .chartYAxisLabel(yLbl)
        }
    }
}
