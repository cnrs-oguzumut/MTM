import SwiftUI

// MARK: - Selection Model for the 3-Pane Scheme Outline

public enum SchemeOutlineSelection: Hashable {
    case specimen
    case stage(UUID)
    case results
}

// MARK: - Left Sidebar Outline View

public struct SchemeOutlineView: View {
    @Binding var scheme: WorkflowScheme
    @Binding var selection: SchemeOutlineSelection
    @ObservedObject var runner: WorkflowRunner
    let validationIssues: [StageValidationIssue]
    let onRunFromStage: (UUID) -> Void

    private var specimenIssues: [StageValidationIssue] {
        validationIssues.filter { $0.stageID == nil }
    }

    private func issues(for stageID: UUID) -> [StageValidationIssue] {
        validationIssues.filter { $0.stageID == stageID }
    }

    public var body: some View {
        VStack(spacing: 0) {
            // Header
            HStack(spacing: 6) {
                Text("SCHEME")
                    .font(.system(size: 10, weight: .bold))
                    .foregroundColor(AppTheme.textSecondary)
                Spacer()
                addStageMenu
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 8)
            .background(AppTheme.sidebarBackground)

            Divider()

            List(selection: $selection) {
                Section("Initial State") {
                    specimenRow(isSelected: selection == .specimen)
                        .tag(SchemeOutlineSelection.specimen)
                }

                Section("Operations Pipeline (\(scheme.stages.count))") {
                    if scheme.stages.isEmpty {
                        Text("No operations yet. Click + to add a stage.")
                            .font(.caption)
                            .foregroundColor(AppTheme.textSecondary)
                            .padding(.vertical, 4)
                    } else {
                        ForEach($scheme.stages) { $stage in
                            stageRow(stage: $stage, isSelected: selection == .stage(stage.id))
                                .tag(SchemeOutlineSelection.stage(stage.id))
                        }
                        .onMove(perform: moveStages)
                    }
                }

                Section("Output") {
                    resultsRow(isSelected: selection == .results)
                        .tag(SchemeOutlineSelection.results)
                }
            }
            .listStyle(.sidebar)
            .scrollContentBackground(.hidden)
            .background(AppTheme.sidebarBackground)

            Divider()

            // Quick add bar at bottom
            HStack {
                addStageButton
                Spacer()
                Text("\(scheme.stages.filter(\.isEnabled).count) active")
                    .font(.system(size: 10, design: .monospaced))
                    .foregroundColor(AppTheme.textSecondary)
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 8)
            .background(AppTheme.sidebarBackground)
        }
    }

    private func specimenRow(isSelected: Bool) -> some View {
        HStack(spacing: 8) {
            Image(systemName: "atom")
                .font(.system(size: 13, weight: .semibold))
                .foregroundColor(isSelected ? .white : AppTheme.accent)
                .frame(width: 20)
            VStack(alignment: .leading, spacing: 2) {
                Text("Initial Specimen")
                    .font(.system(size: 12, weight: .semibold))
                    .foregroundColor(isSelected ? .white : AppTheme.textPrimary)
                Text("\(scheme.specimen.nx)×\(scheme.specimen.ny) \(scheme.specimen.latticeSymmetry.rawValue) · \(scheme.specimen.isPeriodicBase ? "PBC" : "Finite")")
                    .font(.system(size: 10, design: .monospaced))
                    .foregroundColor(isSelected ? Color.white.opacity(0.84) : AppTheme.textSecondary)
            }
            Spacer()
            if !specimenIssues.isEmpty {
                issueBadge(specimenIssues)
            }
        }
        .padding(.vertical, 2)
    }

    private func stageRow(stage: Binding<WorkflowStage>, isSelected: Bool) -> some View {
        let s = stage.wrappedValue
        let idx = scheme.stages.firstIndex(where: { $0.id == s.id }) ?? 0
        let state = runner.stageStates[s.id] ?? .pending
        let stageIssues = issues(for: s.id)

        return HStack(spacing: 7) {
            // Live status indicator
            stageStatusIndicator(state: state, enabled: s.isEnabled)
                .frame(width: 14)

            Image(systemName: s.kind.icon)
                .font(.system(size: 11.5, weight: .medium))
                .foregroundColor(isSelected ? .white : (s.isEnabled ? AppTheme.accent : AppTheme.textSecondary.opacity(0.6)))
                .frame(width: 16)

            VStack(alignment: .leading, spacing: 2) {
                HStack(spacing: 4) {
                    Text("\(idx + 1).")
                        .font(.system(size: 10.5, weight: .bold, design: .monospaced))
                        .foregroundColor(isSelected ? Color.white.opacity(0.84) : AppTheme.textSecondary)
                    Text(s.name)
                        .font(.system(size: 11.5, weight: .medium))
                        .foregroundColor(isSelected ? .white : (s.isEnabled ? AppTheme.textPrimary : AppTheme.textSecondary))
                        .lineLimit(1)
                }
                Text(stageSubtitle(s, state: state))
                    .font(.system(size: 9.5, design: .monospaced))
                    .foregroundColor(isSelected ? (state.isRunning ? Color.white.opacity(0.95) : Color.white.opacity(0.84)) : (state.isRunning ? AppTheme.statusRunning : AppTheme.textSecondary))
                    .lineLimit(1)
            }

            Spacer(minLength: 2)

            if !stageIssues.isEmpty {
                issueBadge(stageIssues)
            }

            Toggle("", isOn: stage.isEnabled)
                .labelsHidden()
                .toggleStyle(.checkbox)
                .controlSize(.mini)
                .help("Enable or skip this operation")
        }
        .padding(.vertical, 2)
        .opacity(s.isEnabled ? 1.0 : 0.65)
        .contextMenu {
            Button {
                onRunFromStage(s.id)
            } label: {
                Label("Run from Here", systemImage: "play.circle")
            }
            .disabled(runner.isRunning || !s.isEnabled)

            Button {
                duplicateStage(s)
            } label: {
                Label("Duplicate", systemImage: "plus.square.on.square")
            }

            Button {
                stage.isEnabled.wrappedValue.toggle()
            } label: {
                Label(s.isEnabled ? "Disable Stage" : "Enable Stage", systemImage: s.isEnabled ? "eye.slash" : "eye")
            }

            Divider()

            Button(role: .destructive) {
                deleteStage(id: s.id)
            } label: {
                Label("Delete Stage", systemImage: "trash")
            }
        }
    }

    private func resultsRow(isSelected: Bool) -> some View {
        HStack(spacing: 8) {
            Image(systemName: "chart.xyaxis.line")
                .font(.system(size: 13, weight: .semibold))
                .foregroundColor(isSelected ? .white : AppTheme.statusDone)
                .frame(width: 20)
            VStack(alignment: .leading, spacing: 2) {
                Text("Combined Results")
                    .font(.system(size: 12, weight: .semibold))
                    .foregroundColor(isSelected ? .white : AppTheme.textPrimary)
                Text("\(runner.stitchedPoints.count) pts · \(runner.crossStageVTKFrames.count) VTK")
                    .font(.system(size: 10, design: .monospaced))
                    .foregroundColor(isSelected ? Color.white.opacity(0.84) : AppTheme.textSecondary)
            }
            Spacer()
        }
        .padding(.vertical, 2)
    }

    @ViewBuilder
    private func stageStatusIndicator(state: WorkflowStageRunState, enabled: Bool) -> some View {
        if !enabled {
            Image(systemName: "minus.circle")
                .font(.system(size: 10))
                .foregroundColor(AppTheme.textSecondary.opacity(0.6))
        } else {
            switch state {
            case .pending:
                Circle()
                    .fill(AppTheme.statusReady.opacity(0.45))
                    .frame(width: 7, height: 7)
            case .running:
                ProgressView()
                    .controlSize(.mini)
                    .scaleEffect(0.65)
            case .completed:
                Image(systemName: "checkmark.circle.fill")
                    .font(.system(size: 11))
                    .foregroundColor(AppTheme.statusDone)
            case .failed:
                Image(systemName: "xmark.octagon.fill")
                    .font(.system(size: 11))
                    .foregroundColor(AppTheme.statusError)
            case .stopped:
                Image(systemName: "stop.circle.fill")
                    .font(.system(size: 11))
                    .foregroundColor(AppTheme.statusWarning)
            case .skipped:
                Image(systemName: "forward.circle")
                    .font(.system(size: 11))
                    .foregroundColor(AppTheme.statusWarning)
            }
        }
    }

    private func issueBadge(_ issues: [StageValidationIssue]) -> some View {
        let hasError = issues.contains(where: { $0.severity == .error })
        return Image(systemName: hasError ? "exclamationmark.octagon.fill" : "exclamationmark.triangle.fill")
            .font(.system(size: 10.5))
            .foregroundColor(hasError ? AppTheme.statusError : AppTheme.statusWarning)
            .help(issues.map(\.message).joined(separator: "\n"))
    }

    private func stageSubtitle(_ stage: WorkflowStage, state: WorkflowStageRunState) -> String {
        if case .running(let step, let alpha, _, _, _) = state {
            if case .thermalAnneal = stage.kind {
                return "Step \(step) · τ=\(DoubleField.formatDecimal(alpha))"
            }
            return state.statusLabel
        }
        if case .completed = state { return state.statusLabel }
        if case .failed = state { return state.statusLabel }
        if case .stopped = state { return state.statusLabel }
        switch stage.kind {
        case .equilibrateRelax:
            return "Equilibrate at α = 0"
        case .strainLoad(let c):
            let base = String(format: "α: %.3f → %.3f", locale: Locale(identifier: "en_US_POSIX"), c.alphaStart, c.alphaEnd)
            return c.langevinStepsPerLoad > 0 ? "\(base) · +kBT=\(DoubleField.formatDecimal(c.langevinKBT))" : base
        case .stressLoad(let c):
            let base = String(format: "%@: %.3f → %.3f", locale: Locale(identifier: "en_US_POSIX"), c.preset, c.stressStart, c.stressEnd)
            return c.langevinStepsPerLoad > 0 ? "\(base) · +kBT=\(DoubleField.formatDecimal(c.langevinKBT))" : base
        case .thermalAnneal(let c):
            return "kBT=\(DoubleField.formatDecimal(c.kBT)) · \(c.numSteps) steps (τ=\(DoubleField.formatDecimal(c.estimatedTau)))"
        case .nanoindentation(let c):
            return String(format: "d: %.1f→%.1f a₀, Δx=%.1f", c.startDepthA0, c.endDepthA0, c.lateralStrokeA0)
        case .staircaseShift(let c):
            return "amp \(DoubleField.formatDecimal(c.amplitude)) a₀ · \(c.estimatedTotalSteps) steps"
        case .volterraPeierls(let c):
            return String(format: "R=%.0f a₀ · %@", c.rFreeA0, c.loadMode.rawValue)
        case .geometrySurgery(let c):
            return "Carve \(c.cutout.type.rawValue)"
        case .gbEnergySweep(let c):
            return "\(c.candidates(for: scheme.specimen.latticeSymmetry).count) angles · \(DoubleField.formatDecimal(c.thetaMinDeg))–\(DoubleField.formatDecimal(c.thetaMaxDeg))°"
        case .stiffnessSpectrum(let c):
            return c.evaluateOnUpstreamCheckpoint ? "From checkpoint" : "α sweep"
        case .acousticStudy(let c):
            return c.pathType
        }
    }

    private var addStageMenu: some View {
        Menu {
            addStageMenuItems
        } label: {
            Image(systemName: "plus")
                .font(.system(size: 11, weight: .bold))
        }
        .menuStyle(.borderlessButton)
        .frame(width: 20, height: 20)
        .help("Add an operation to the pipeline")
    }

    private var addStageButton: some View {
        Menu {
            addStageMenuItems
        } label: {
            Label("Add Operation", systemImage: "plus.circle.fill")
                .font(.system(size: 11.5, weight: .semibold))
        }
        .menuStyle(.borderlessButton)
    }

    @ViewBuilder
    private var addStageMenuItems: some View {
        Section("Preparation") {
            Button { appendStage("relax") } label: { Label("Equilibrate / Relax", systemImage: "waveform.path.ecg.rectangle") }
            Button { appendStage("surgery") } label: { Label("Geometry Surgery (Cutout)", systemImage: "scissors") }
        }
        Section("Loading & Contact") {
            Button { appendStage("strain") } label: { Label("Strain Load (incl. Bending / K-Field)", systemImage: "arrow.left.and.right.righttriangle.left.righttriangle.right") }
            Button { appendStage("stress") } label: { Label("Stress / Force Control", systemImage: "arrow.up.and.down.and.arrow.left.and.right") }
            Button { appendStage("anneal") } label: { Label("Thermal Anneal (Langevin)", systemImage: "flame.fill") }
            Button { appendStage("indent") } label: { Label("Nanoindentation (Load / Scratch / Unload)", systemImage: "arrow.down.to.line.compact") }
            Button { appendStage("shift") } label: { Label("Staircase Shift (--shift)", systemImage: "stairs") }
            Button { appendStage("peierls") } label: { Label("Volterra Dislocation / Peierls", systemImage: "circle.dotted") }
        }
        Section("Analysis & Studies") {
            Button { appendStage("gb_sweep") } label: { Label("GB Energy Sweep γ_GB(Δθ)", systemImage: "chart.xyaxis.line") }
            Button { appendStage("stiffness") } label: { Label("Stiffness Eigenmodes K(α)", systemImage: "point.3.filled.connected.trianglepath.dotted") }
            Button { appendStage("acoustic") } label: { Label("Acoustic Stability Analysis", systemImage: "waveform.path.ecg") }
        }
    }

    private func appendStage(_ key: String) {
        let newStage = WorkflowStageKind.defaultStage(for: key)
        scheme.stages.append(newStage)
        selection = .stage(newStage.id)
    }

    private func duplicateStage(_ stage: WorkflowStage) {
        var copy = stage
        copy.id = UUID()
        copy.name = "\(stage.name) Copy"
        if let idx = scheme.stages.firstIndex(where: { $0.id == stage.id }) {
            scheme.stages.insert(copy, at: idx + 1)
        } else {
            scheme.stages.append(copy)
        }
        selection = .stage(copy.id)
    }

    private func deleteStage(id: UUID) {
        scheme.stages.removeAll { $0.id == id }
        if selection == .stage(id) {
            selection = scheme.stages.first.map { .stage($0.id) } ?? .specimen
        }
    }

    private func moveStages(from source: IndexSet, to destination: Int) {
        scheme.stages.move(fromOffsets: source, toOffset: destination)
    }
}
