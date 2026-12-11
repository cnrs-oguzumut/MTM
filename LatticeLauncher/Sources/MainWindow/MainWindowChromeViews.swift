import SwiftUI
import AppKit

// MARK: - Unified Live Status & View Switcher Header
struct LiveStatusHeaderView: View {
    @ObservedObject var config: SimulationConfig
    @EnvironmentObject var runner: ProcessRunner
    
    var body: some View {
        HStack(spacing: 10) {
            // 1. Concise Status Pill
            HStack(spacing: 5) {
                Circle()
                    .fill(statusColor)
                    .frame(width: 8, height: 8)
                Text(shortStatusLabel)
                    .font(.system(size: 11, weight: .semibold))
                    .foregroundColor(BlueHour.ice)
                    .lineLimit(1)
            }
            .padding(.horizontal, 8)
            .padding(.vertical, 5)
            .background(BlueHour.pillSurface)
            .overlay(RoundedRectangle(cornerRadius: 6).strokeBorder(BlueHour.border, lineWidth: 1))
            .cornerRadius(6)
            .fixedSize()
            .help(runner.status.label)
            
            Divider()
                .frame(height: 18)
            
            // 3. Horizontally scrollable Live Metrics Pills so they never push or clip the header
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 6) {
                    if config.mode == .volterra, let root = runner.dislocationData {
                        let activeState = root.relaxed ?? root.unrelaxed
                        let maxMacroStress: Double = {
                            if let ms = root.finalMacroStress {
                                return max(abs(ms.xx), max(abs(ms.yy), abs(ms.xy)))
                            }
                            return abs(activeState.totalStress)
                        }()
                        MetricPill(
                            label: "State",
                            value: root.relaxed != nil ? "Relaxed" : "Unrelaxed",
                            valueColor: root.relaxed != nil ? .green : .orange
                        )
                        MetricPill(
                            label: "Total E",
                            value: String(format: "%.4f", activeState.totalEnergy)
                        )
                        MetricPill(
                            label: "E_core",
                            value: String(format: "%.4f", activeState.coreFit.coreEnergy)
                        )
                        MetricPill(
                            label: "max |σ|",
                            value: String(format: "%.2e", maxMacroStress),
                            valueColor: root.macroStressRelaxed ? .green : .primary
                        )
                    } else {
                        if !runner.currentStageLabel.isEmpty {
                            MetricPill(
                                label: "Protocol Stage",
                                value: runner.currentStageLabel,
                                valueColor: runner.currentStageLabel.contains("Stage 1") || runner.currentStageLabel.contains("Sweep") ? .green : .cyan
                            )
                        }
                        MetricPill(label: "Step", value: "\(runner.currentStep)")
                        if let eps = runner.currentConjugateStrain {
                            MetricPill(label: "Strain ε", value: String(format: "%.4f", eps))
                        } else {
                            MetricPill(label: config.mode == .shift ? "Shift (u/a₀)" : "Strain |α|", value: String(format: "%.4f", runner.currentAlpha))
                        }
                        MetricPill(label: "Stress σ", value: String(format: "%.4f", runner.currentStress))
                    }
                    if let lmin = runner.currentLambdaMin ?? runner.dislocationData?.lambdaMin {
                        MetricPill(
                            label: "λ_min",
                            value: String(format: "%.2e", lmin),
                            valueColor: lmin <= 0 ? .red : .teal
                        )
                    }
                    if config.mode != .volterra {
                        MetricPill(label: "Avalanches", value: "\(runner.avalancheCount)")
                    }
                    MetricPill(label: "Elapsed", value: formatTime(runner.elapsedTime))
                }
                .padding(.vertical, 1)
            }
            .frame(height: 34)
            .frame(maxWidth: .infinity, alignment: .leading)
        }
        .frame(height: 34)
        .frame(maxWidth: .infinity, alignment: .leading)
        .onAppear {
            runner.loadExistingIfAvailable(dir: config.targetDirectory)
        }
        .onChange(of: config.targetDirectory) { newDir in
            if !runner.status.isRunning {
                runner.loadExistingIfAvailable(dir: newDir)
            }
        }
    }
    
    private var shortStatusLabel: String {
        switch runner.status {
        case .idle: return "Ready"
        case .running: return "Running"
        case .completed(let code, _): return code == 0 ? "Completed" : "Exit \(code)"
        case .failed: return "Failed"
        case .terminated: return "Stopped"
        }
    }
    
    private var statusColor: Color {
        switch runner.status {
        case .idle: return .gray
        case .running: return .green
        case .completed(let code, _): return code == 0 ? .blue : .orange
        case .failed, .terminated: return .red
        }
    }
    
    private func formatTime(_ sec: TimeInterval) -> String {
        let m = Int(sec) / 60
        let s = Int(sec) % 60
        return String(format: "%02d:%02d", m, s)
    }
}

struct MetricPill: View {
    let label: String
    let value: String
    var valueColor: Color = BlueHour.ice
    
    var body: some View {
        VStack(spacing: 1) {
            Text(label)
                .font(.system(size: 9, weight: .semibold))
                .foregroundColor(BlueHour.mist)
            Text(value)
                .font(.system(size: 11.5, weight: .bold, design: .monospaced))
                .monospacedDigit()
                .foregroundColor(valueColor)
        }
        .frame(minWidth: 56, minHeight: 26, maxHeight: 26)
        .padding(.horizontal, 8)
        .padding(.vertical, 3)
        .background(BlueHour.pillSurface)
        .overlay(RoundedRectangle(cornerRadius: 6).strokeBorder(BlueHour.border, lineWidth: 1))
        .cornerRadius(6)
        .lineLimit(1)
        .fixedSize(horizontal: true, vertical: false)
    }
}

// MARK: - Terminal View
struct TerminalView: View {
    @EnvironmentObject var runner: ProcessRunner
    @Binding var filterText: String
    @Binding var autoScroll: Bool
    
    var filteredLines: [LogMessage] {
        if filterText.isEmpty { return runner.logLines }
        return runner.logLines.filter { $0.text.localizedCaseInsensitiveContains(filterText) }
    }
    
    private func colorForLine(_ msg: LogMessage) -> Color {
        if msg.isError { return Color.red }
        let t = msg.text
        if t.contains("[AVALANCHE") || t.contains("⚡") {
            return Color.orange
        }
        if t.contains("[Remesh") || t.contains("↻") || t.contains("mesh: remeshed") {
            return Color.cyan
        }
        if t.contains("[VTK Snapshot]") || t.contains("💾") {
            return Color.green
        }
        if t.contains("[Triangulation]") || t.contains("[MacroscopicGeometry]") || t.contains("[POTENTIAL]") || t.contains("[Setup]") {
            return Color.yellow.opacity(0.9)
        }
        return BlueHour.ice
    }

    var body: some View {
        VStack(spacing: 0) {
            // Search & Tools Bar
            HStack {
                Image(systemName: "magnifyingglass")
                    .foregroundColor(BlueHour.mist)
                TextField("Filter output...", text: $filterText)
                    .textFieldStyle(.plain)
                    .frame(maxWidth: 220)
                
                Spacer()
                
                Toggle("Auto-scroll", isOn: $autoScroll)
                    .toggleStyle(.checkbox)
                    .controlSize(.small)
                
                Text("\(runner.logLines.count) lines")
                    .font(.caption2)
                    .foregroundColor(BlueHour.mist)
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 6)
            .background(BlueHour.controlSurface)
            
            Divider()
            
            // Console Log ScrollView
            ScrollViewReader { proxy in
                ScrollView {
                    LazyVStack(alignment: .leading, spacing: 2) {
                        ForEach(filteredLines) { msg in
                            Text(msg.text)
                                .font(.system(size: 11, weight: (msg.text.contains("[AVALANCHE") || msg.text.contains("[Triangulation]")) ? .semibold : .regular, design: .monospaced))
                                .foregroundColor(colorForLine(msg))
                                .textSelection(.enabled)
                                .id(msg.id)
                        }
                    }
                    .padding(8)
                }
                .background(BlueHour.canvasBackground)
                .onChange(of: runner.logLines.count) { _ in
                    if autoScroll, let last = filteredLines.last {
                        proxy.scrollTo(last.id, anchor: .bottom)
                    }
                }
            }
        }
    }
}

// MARK: - Bottom Action Bar
struct BottomActionBar: View {
    @ObservedObject var config: SimulationConfig
    @Binding var showConsole: Bool
    var onLaunch: () -> Void
    @EnvironmentObject var runner: ProcessRunner
    @State private var copiedCLI: Bool = false
    
    private var tickerText: String {
        if runner.status.isRunning, let last = runner.logLines.last?.text.trimmingCharacters(in: .whitespacesAndNewlines), !last.isEmpty {
            return last
        }
        return "▶ \(config.activePhysicsSummaryBadge)"
    }
    
    private var tickerColor: Color {
        switch runner.status {
        case .running: return .green
        case .failed, .terminated: return .red
        case .completed(let code, _): return code == 0 ? .blue : .orange
        case .idle: return Color(red: 0.45, green: 0.90, blue: 0.62)
        }
    }
    
    var body: some View {
        HStack(spacing: 10) {
            // Console drawer toggle
            Button(action: { withAnimation(.easeInOut(duration: 0.15)) { showConsole.toggle() } }) {
                HStack(spacing: 5) {
                    Image(systemName: "terminal")
                    Text("Console")
                    if !runner.logLines.isEmpty {
                        Text("\(runner.logLines.count)")
                            .font(.system(size: 9.5, weight: .bold, design: .monospaced))
                            .padding(.horizontal, 5)
                            .padding(.vertical, 1)
                            .background(BlueHour.pillSurface, in: Capsule())
                    }
                    Image(systemName: showConsole ? "chevron.down" : "chevron.up")
                        .font(.system(size: 9, weight: .bold))
                }
            }
            .controlSize(.regular)
            .help("Show / hide the solver console (⌘J)")
            
            // Live one-line status ticker
            HStack(spacing: 6) {
                Circle().fill(tickerColor).frame(width: 7, height: 7)
                Text(tickerText)
                    .font(.system(size: 10.5, design: .monospaced))
                    .foregroundColor(BlueHour.mist)
                    .lineLimit(1)
                    .truncationMode(.tail)
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .help(tickerText)
            
            // Reveal in Finder
            Button(action: { runner.openOutputFolder(fallbackDirectory: config.targetDirectory) }) {
                Label("Output", systemImage: "folder")
            }
            .controlSize(.regular)
            .help("Open output folder in Finder")

            // Open in ParaView
            Button(action: {
                _ = runner.openInParaView(fallbackDirectory: config.targetDirectory)
            }) {
                Label("ParaView", systemImage: "arrow.up.forward.app")
            }
            .controlSize(.regular)
            .help("Launch ParaView with the latest VTK snapshot from the output directory")
            
            // Copy CLI Command
            Button(action: {
                NSPasteboard.general.clearContents()
                NSPasteboard.general.setString(config.fullCommandLine(), forType: .string)
                copiedCLI = true
                DispatchQueue.main.asyncAfter(deadline: .now() + 1.5) {
                    copiedCLI = false
                }
            }) {
                Label(copiedCLI ? "Copied!" : "CLI", systemImage: copiedCLI ? "checkmark" : "doc.on.doc")
            }
            .controlSize(.regular)
            .help("Copy the equivalent command line:\n" + config.fullCommandLine())
            
            if runner.status.isRunning {
                Button(role: .destructive, action: { runner.stop() }) {
                    Label(runner.isSweepRunning ? "Stop CSL Sweep" : "Stop Simulation", systemImage: "stop.fill")
                        .font(.headline)
                        .padding(.horizontal, 8)
                }
                .buttonStyle(.borderedProminent)
                .tint(.red)
                .controlSize(.large)
            } else {
                let tractionIssue = config.geometryConfig.enabled ? config.tractionBalanceIssue : nil
                Button(action: onLaunch) {
                    let btnTitle: String = config.launchButtonSummaryTitle
                    Label(btnTitle, systemImage: "play.fill")
                        .font(.headline)
                        .padding(.horizontal, 12)
                }
                .disabled(tractionIssue != nil)
                .help(tractionIssue ?? "")
                .buttonStyle(.borderedProminent)
                .tint(config.protocolMode == .sweepMisorientation ? .orange : .accentColor)
                .controlSize(.large)
            }
        }
    }
}
