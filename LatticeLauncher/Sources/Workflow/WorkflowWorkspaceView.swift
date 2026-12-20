import SwiftUI
import AppKit

// MARK: - 3-Pane Native macOS Workflow Workstation

public struct WorkflowWorkspaceView: View {
    @Binding var scheme: WorkflowScheme
    @ObservedObject var workflowRunner: WorkflowRunner
    @ObservedObject var legacyConfig: SimulationConfig
    @ObservedObject var previewManager: StiffnessStudyManager
    @Binding var showConsole: Bool
    let onOpenStiffnessTab: () -> Void
    let onOpenAcousticTab: () -> Void
    let onOpenDocs: (DocumentationTopic) -> Void

    @State private var selection: SchemeOutlineSelection = .specimen
    @State private var centerMode: WorkflowCenterMode = .preview
    @State private var specimenViewKind: SpecimenSubView = .blueprint
    @AppStorage("viewportCanvasAppearance") private var canvasPrefRaw: String = ViewportCanvasAppearance.auto.rawValue
    @State private var logFilter: String = ""
    @State private var showCLIPopover: Bool = false

    // Snapshot guards preventing infinite SwiftUI update loops during bidirectional sync
    @State private var lastPushedGeometry: MacroscopicGeometryConfigModel? = nil
    @State private var lastPushedNx: Int? = nil
    @State private var lastPushedNy: Int? = nil
    @State private var lastPushedBC: BoundaryConditionMode? = nil

    private enum WorkflowCenterMode: String, CaseIterable, Identifiable {
        case preview = "Preview"
        case results = "Results"
        case split = "Split"
        var id: String { rawValue }
    }

    private var validationIssues: [StageValidationIssue] {
        StageValidationEngine.validate(scheme)
    }

    private var hasErrors: Bool {
        validationIssues.contains(where: { $0.severity == .error })
    }

    private var canvasPref: ViewportCanvasAppearance {
        ViewportCanvasAppearance(rawValue: canvasPrefRaw) ?? .auto
    }

    public var body: some View {
        VStack(spacing: 0) {
            workflowActionBar
            Divider()

            HSplitView {
                SchemeOutlineView(
                    scheme: $scheme,
                    selection: $selection,
                    runner: workflowRunner,
                    validationIssues: validationIssues,
                    onRunFromStage: { sid in
                        syncPreviewConfig()
                        centerMode = .results
                        let baseDir = scheme.solverDefaults.customBaseOutputDirectory
                        workflowRunner.runFromStage(stageID: sid, scheme: scheme, baseDirectory: baseDir.isEmpty ? nil : baseDir)
                    }
                )
                .frame(minWidth: 205, idealWidth: 245, maxWidth: 320)

                VStack(spacing: 0) {
                    if showConsole {
                        VSplitView {
                            centerViewport.frame(minHeight: 280)
                            consolePanel.frame(minHeight: 130, idealHeight: 190, maxHeight: 360)
                        }
                    } else {
                        centerViewport
                    }
                }
                .frame(minWidth: 360)

                StageInspectorView(
                    scheme: $scheme,
                    selection: selection,
                    runner: workflowRunner,
                    legacyConfig: legacyConfig,
                    previewManager: previewManager,
                    validationIssues: validationIssues,
                    onRevealRunFolder: revealRunFolder,
                    onExportStitchedCSV: exportStitchedCSV,
                    onOpenStiffnessTab: onOpenStiffnessTab,
                    onOpenAcousticTab: onOpenAcousticTab,
                    onSwitchToFEMMesh: {
                        flushLegacyEditsToScheme()
                        specimenViewKind = .femMesh
                        if !previewManager.isGeneratingPreview {
                            refreshMeshPreview()
                        }
                    },
                    onOpenDocs: onOpenDocs
                )
                .frame(minWidth: 260, idealWidth: 305, maxWidth: 380)
            }
        }
        .onAppear {
            syncPreviewConfig()
            if let first = scheme.stages.first {
                selection = .specimen
                _ = first
            }
        }
        .onChange(of: scheme) { _, _ in syncPreviewConfig() }
        .onChange(of: scheme.specimen.isPeriodicBase) { _, _ in
            syncPreviewConfig()
            if specimenViewKind == .femMesh { refreshMeshPreview() }
        }
        .onChange(of: scheme.specimen.geometry.enabled) { _, _ in
            syncPreviewConfig()
            if specimenViewKind == .femMesh { refreshMeshPreview() }
        }
        .onChange(of: legacyConfig.geometryConfig) { _, newGeom in
            guard selection == .specimen, let last = lastPushedGeometry, newGeom != last else { return }
            lastPushedGeometry = newGeom
            scheme.specimen.geometry = newGeom
            let isPeriodicMicro = newGeom.microstructure.isPeriodicVoronoi || newGeom.microstructure.mode == .periodicDislocations
            if newGeom.enabled && !isPeriodicMicro && scheme.specimen.boundaryRegime == .periodic {
                scheme.specimen.boundaryRegime = .finite
            } else if isPeriodicMicro && newGeom.enabled && scheme.specimen.boundaryRegime != .periodic {
                scheme.specimen.boundaryRegime = .periodic
            }
        }
        .onChange(of: legacyConfig.nx) { _, newNx in
            guard selection == .specimen, let last = lastPushedNx, newNx != last else { return }
            lastPushedNx = newNx
            scheme.specimen.nx = newNx
        }
        .onChange(of: legacyConfig.ny) { _, newNy in
            guard selection == .specimen, let last = lastPushedNy, newNy != last else { return }
            lastPushedNy = newNy
            scheme.specimen.ny = newNy
        }
        .onChange(of: legacyConfig.boundaryCondition) { _, newBC in
            guard selection == .specimen, let last = lastPushedBC, newBC != last else { return }
            lastPushedBC = newBC
            scheme.specimen.boundaryRegime = (newBC == .periodic) ? .periodic : .finite
        }
        .onChange(of: selection) { _, newSel in
            if newSel == .results {
                centerMode = .results
            } else if newSel == .specimen && !workflowRunner.isRunning && centerMode == .results {
                centerMode = .preview
            }
            syncPreviewConfig()
        }
        .onChange(of: workflowRunner.isRunning) { _, running in
            if running && centerMode == .preview {
                centerMode = .results
            }
        }
        .onReceive(NotificationCenter.default.publisher(for: .runSimulationCommand)) { _ in
            if !workflowRunner.isRunning && !hasErrors {
                launchAll()
            }
        }
        .onReceive(NotificationCenter.default.publisher(for: .stopSimulationCommand)) { _ in
            if workflowRunner.isRunning {
                workflowRunner.stop()
            }
        }
        .onReceive(NotificationCenter.default.publisher(for: .openWorkflowOutputFolder)) { _ in
            revealRunFolder()
        }
        .onReceive(NotificationCenter.default.publisher(for: .focusWorkflowResultsTab)) { _ in
            selection = .results
            centerMode = .results
        }
        .onReceive(NotificationCenter.default.publisher(for: .applyWorkflowPresetSelection)) { note in
            let mode = note.object as? String ?? "preview"
            if mode == "results" {
                selection = scheme.stages.first.map { .stage($0.id) } ?? .results
                centerMode = .results
            } else {
                selection = .specimen
                centerMode = .preview
                specimenViewKind = .blueprint
            }
            syncPreviewConfig()
        }
    }

    // MARK: Workflow Toolbar Strip

    private var workflowActionBar: some View {
        HStack(spacing: 10) {
            TextField("Scheme Name", text: $scheme.name)
                .textFieldStyle(.roundedBorder)
                .controlSize(.small)
                .frame(minWidth: 110, idealWidth: 185, maxWidth: 250)

            Menu {
                ForEach(SchemeTemplates.allTemplates) { tpl in
                    Button(tpl.name) {
                        scheme = tpl
                        selection = tpl.stages.first.map { .stage($0.id) } ?? .specimen
                        syncPreviewConfig()
                    }
                }
            } label: {
                Label("Templates", systemImage: "square.stack.3d.up")
            }
            .menuStyle(.borderedButton)
            .controlSize(.small)
            .fixedSize()

            Button(action: openSchemeFile) {
                Label("Open…", systemImage: "folder")
            }
            .controlSize(.small)
            .fixedSize()
            .keyboardShortcut("o", modifiers: [.command])

            Button(action: saveSchemeFile) {
                Label("Save…", systemImage: "square.and.arrow.down")
            }
            .controlSize(.small)
            .fixedSize()
            .keyboardShortcut("s", modifiers: [.command])

            Spacer(minLength: 6)

            Picker("", selection: $centerMode) {
                ForEach(WorkflowCenterMode.allCases) { m in
                    Text(m.rawValue).tag(m)
                }
            }
            .pickerStyle(.segmented)
            .controlSize(.small)
            .frame(maxWidth: 195)
            .fixedSize()

            Spacer(minLength: 6)

            Button {
                showCLIPopover.toggle()
            } label: {
                Label("CLI", systemImage: "chevron.left.forwardslash.chevron.right")
            }
            .controlSize(.small)
            .fixedSize()
            .help("Inspect & copy compiled solver CLI commands")
            .popover(isPresented: $showCLIPopover, arrowEdge: .bottom) {
                cliPreviewPopover
            }

            Button {
                showConsole.toggle()
            } label: {
                Label("Log", systemImage: "terminal")
            }
            .controlSize(.small)
            .fixedSize()

            if workflowRunner.isRunning {
                Button(action: workflowRunner.pauseAfterCurrent) {
                    Label("Pause", systemImage: "pause.circle")
                }
                .controlSize(.small)
                .fixedSize()
                .disabled(workflowRunner.pauseAfterCurrentStage)

                Button(action: workflowRunner.stop) {
                    Label("Stop", systemImage: "stop.fill")
                }
                .controlSize(.small)
                .fixedSize()
                .tint(AppTheme.statusError)
            } else {
                Button(action: launchAll) {
                    Label("Run Scheme", systemImage: "play.fill")
                }
                .buttonStyle(.borderedProminent)
                .controlSize(.small)
                .fixedSize()
                .disabled(hasErrors || scheme.stages.filter(\.isEnabled).isEmpty)
            }
        }
        .padding(.horizontal, 12)
        .padding(.vertical, 7)
        .background(AppTheme.controlSurface)
    }

    // MARK: Center Context Viewport

    @ViewBuilder
    private var centerViewport: some View {
        switch centerMode {
        case .preview:
            previewPane
        case .results:
            StitchedResultsView(
                scheme: scheme,
                runner: workflowRunner,
                onOpenStiffnessTab: onOpenStiffnessTab,
                onOpenAcousticTab: onOpenAcousticTab
            )
        case .split:
            HSplitView {
                previewPane.frame(minWidth: 220)
                StitchedResultsView(
                    scheme: scheme,
                    runner: workflowRunner,
                    onOpenStiffnessTab: onOpenStiffnessTab,
                    onOpenAcousticTab: onOpenAcousticTab
                )
                .frame(minWidth: 220)
            }
        }
    }

    private var previewPane: some View {
        VStack(spacing: 0) {
            HStack(spacing: 10) {
                Picker("", selection: $specimenViewKind) {
                    ForEach(SpecimenSubView.allCases) { s in
                        Text(s.rawValue).tag(s)
                    }
                }
                .pickerStyle(.segmented)
                .frame(maxWidth: 190)

                if specimenViewKind == .femMesh {
                    Button(action: refreshMeshPreview) {
                        if previewManager.isGeneratingPreview {
                            ProgressView().controlSize(.mini).scaleEffect(0.6)
                        } else {
                            Label("Remesh", systemImage: "arrow.clockwise")
                        }
                    }
                    .controlSize(.small)
                }

                Spacer()

                Picker("Canvas", selection: $canvasPrefRaw) {
                    ForEach(ViewportCanvasAppearance.allCases) { p in
                        Text(p.title).tag(p.rawValue)
                    }
                }
                .pickerStyle(.menu)
                .controlSize(.mini)
                .frame(maxWidth: 120)
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 6)
            .background(AppTheme.controlSurface)

            Divider()

            Group {
                if specimenViewKind == .blueprint {
                    GeometryBuilderView(
                        config: legacyConfig,
                        previewManager: previewManager,
                        displayMode: .canvasOnly,
                        onSwitchToCarvedMesh: {
                            flushLegacyEditsToScheme()
                            specimenViewKind = .femMesh
                            if !previewManager.isGeneratingPreview {
                                refreshMeshPreview()
                            }
                        },
                        onOpenDocs: onOpenDocs
                    )
                } else {
                    InitialLatticeVisualizerView(manager: previewManager)
                }
            }
            .environment(\.colorScheme, canvasPref == .alwaysDark ? .dark : (NSApp.effectiveAppearance.bestMatch(from: [.aqua, .darkAqua]) == .darkAqua ? .dark : .light))
        }
    }

    private var consolePanel: some View {
        let selectedStageID: UUID? = {
            if case .stage(let id) = selection { return id }
            return workflowRunner.activeStageID
        }()
        let entries = workflowRunner.logs(for: selectedStageID).filter {
            logFilter.isEmpty || $0.text.localizedCaseInsensitiveContains(logFilter)
        }
        return VStack(spacing: 0) {
            HStack(spacing: 8) {
                Image(systemName: "terminal").foregroundColor(AppTheme.textSecondary)
                Text(selectedStageID.flatMap { id in scheme.stages.first(where: { $0.id == id })?.name } ?? "Pipeline Log")
                    .font(.system(size: 11, weight: .semibold))
                Spacer()
                TextField("Filter…", text: $logFilter)
                    .textFieldStyle(.roundedBorder)
                    .controlSize(.mini)
                    .frame(width: 150)
                Button("Clear") { workflowRunner.clearLogs(for: selectedStageID) }
                    .controlSize(.mini)
                Button { showConsole = false } label: {
                    Image(systemName: "chevron.down")
                }
                .buttonStyle(.borderless)
            }
            .padding(.horizontal, 10)
            .padding(.vertical, 5)
            .background(AppTheme.controlSurface)
            Divider()
            ScrollView {
                LazyVStack(alignment: .leading, spacing: 2) {
                    ForEach(entries) { msg in
                        Text(msg.text)
                            .font(.system(size: 10.5, design: .monospaced))
                            .foregroundColor(msg.isError ? AppTheme.statusError : AppTheme.textPrimary)
                            .textSelection(.enabled)
                            .frame(maxWidth: .infinity, alignment: .leading)
                    }
                }
                .padding(8)
            }
            .background(AppTheme.canvasBackground)
        }
    }

    // MARK: Actions & Projection to Existing Preview Components

    private func launchAll() {
        syncPreviewConfig()
        centerMode = .results
        let baseDir = scheme.solverDefaults.customBaseOutputDirectory
        workflowRunner.runAll(scheme: scheme, baseDirectory: baseDir.isEmpty ? nil : baseDir)
    }

    private func flushLegacyEditsToScheme() {
        guard selection == .specimen else { return }
        if let last = lastPushedGeometry, legacyConfig.geometryConfig != last {
            lastPushedGeometry = legacyConfig.geometryConfig
            scheme.specimen.geometry = legacyConfig.geometryConfig
        }
        if let last = lastPushedNx, legacyConfig.nx != last {
            lastPushedNx = legacyConfig.nx
            scheme.specimen.nx = legacyConfig.nx
        }
        if let last = lastPushedNy, legacyConfig.ny != last {
            lastPushedNy = legacyConfig.ny
            scheme.specimen.ny = legacyConfig.ny
        }
    }

    private var cliPreviewPopover: some View {
        let cmdText = SchemeCompiler.cliPreviewText(scheme: scheme, binaryPath: WorkflowRunner.defaultBinaryPath())
        return VStack(alignment: .leading, spacing: 8) {
            HStack {
                Label("Compiled Solver CLI Commands", systemImage: "terminal")
                    .font(.system(size: 12, weight: .bold))
                Spacer()
                Button {
                    NSPasteboard.general.clearContents()
                    NSPasteboard.general.setString(cmdText, forType: .string)
                } label: {
                    Label("Copy All", systemImage: "doc.on.doc")
                }
                .controlSize(.small)
            }
            ScrollView([.vertical, .horizontal]) {
                Text(cmdText)
                    .font(.system(size: 10.5, design: .monospaced))
                    .textSelection(.enabled)
                    .padding(10)
                    .frame(maxWidth: .infinity, alignment: .leading)
            }
            .background(AppTheme.canvasBackground)
            .clipShape(RoundedRectangle(cornerRadius: 6))
        }
        .padding(12)
        .frame(width: 620, height: 320)
    }

    private func syncPreviewConfig() {
        let sp = scheme.specimen
        legacyConfig.nx = sp.nx
        legacyConfig.ny = sp.ny
        legacyConfig.latticeSymmetry = sp.latticeSymmetry
        legacyConfig.potentialMode = sp.potentialMode
        legacyConfig.triangularReference = sp.triangularReference
        legacyConfig.beta = sp.beta
        legacyConfig.bulkK = sp.bulkK
        legacyConfig.seed = sp.seed
        legacyConfig.useRotation = sp.useRotation
        legacyConfig.rotationAngle = sp.rotationAngle
        legacyConfig.cslM = sp.cslM
        legacyConfig.cslN = sp.cslN
        legacyConfig.cslKx = sp.cslKx
        legacyConfig.cslKy = sp.cslKy
        legacyConfig.boundaryCondition = sp.isPeriodicBase ? .periodic : .fixed
        var g = sp.geometry
        let isPeriodicMicro = g.microstructure.isPeriodicVoronoi || g.microstructure.mode == .periodicDislocations
        if sp.isPeriodicBase && !isPeriodicMicro {
            g.enabled = false
        }

        if case .stage(let id) = selection, let stage = scheme.stages.first(where: { $0.id == id }) {
            switch stage.kind {
            case .nanoindentation(let ind):
                g.enabled = true
                g.indenter.enabled = true
                g.indenter.shape = ind.shape
                g.indenter.contact_mode = ind.contactMode
                g.indenter.cx = ind.cx
                g.indenter.radius_a0 = ind.radiusA0
                g.indenter.max_depth_a0 = ind.endDepthA0
                g.indenter.start_depth_a0 = ind.startDepthA0
                g.indenter.lateral_stroke_a0 = ind.lateralStrokeA0
                if ind.useCustomBoundaryRules && !ind.boundaryRules.isEmpty {
                    g.boundary_rules = ind.boundaryRules
                }
            case .geometrySurgery(let surg):
                g.enabled = true
                g.outer_shape = surg.outerShape
                g.cutouts.append(surg.cutout)
                g.boundary_rules = surg.boundaryRules
            case .strainLoad(let st) where st.useCustomBCs:
                g.enabled = true
                if !st.boundaryRules.isEmpty {
                    g.boundary_rules = st.boundaryRules
                } else if st.affineMode == "bending" || st.affineMode == "bending_finite" {
                    g.boundary_rules = [
                        BoundaryZoneRuleModel(
                            region: .left,
                            kind: .affine,
                            thickness_a0: 2.0,
                            affine_mode: st.affineMode,
                            normal_ratio: st.normalRatio
                        ),
                        BoundaryZoneRuleModel(
                            region: .right,
                            kind: .affine,
                            thickness_a0: 2.0,
                            affine_mode: st.affineMode,
                            normal_ratio: st.normalRatio
                        )
                    ]
                } else if st.affineMode.hasPrefix("k_field") {
                    g.boundary_rules = [
                        BoundaryZoneRuleModel(
                            region: .outerPerimeter,
                            kind: .affine,
                            thickness_a0: 2.0,
                            affine_mode: st.affineMode,
                            normal_ratio: st.normalRatio
                        )
                    ]
                } else {
                    g.boundary_rules = [
                        BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                        BoundaryZoneRuleModel(
                            region: .top,
                            kind: .affine,
                            thickness_a0: 2.0,
                            affine_mode: st.affineMode,
                            normal_ratio: st.normalRatio
                        )
                    ]
                }
            default:
                break
            }
        }
        legacyConfig.geometryConfig = g
        lastPushedGeometry = g
        lastPushedNx = legacyConfig.nx
        lastPushedNy = legacyConfig.ny
        lastPushedBC = legacyConfig.boundaryCondition
    }

    private func refreshMeshPreview() {
        syncPreviewConfig()
        previewManager.nx = legacyConfig.nx
        previewManager.ny = legacyConfig.ny
        previewManager.latticeSymmetry = legacyConfig.latticeSymmetry
        previewManager.potentialMode = legacyConfig.potentialMode
        previewManager.triangularReference = legacyConfig.triangularReference
        previewManager.boundaryCondition = legacyConfig.geometryConfig.enabled ? .fixed : legacyConfig.boundaryCondition
        previewManager.beta = legacyConfig.beta
        previewManager.bulkK = legacyConfig.bulkK
        previewManager.useRotation = legacyConfig.useRotation
        previewManager.rotationAngle = legacyConfig.rotationAngle
        if legacyConfig.geometryConfig.enabled {
            let root = SimulationConfig.detectProjectRoot()
            let scratchDir = "\(root)/scratch"
            try? FileManager.default.createDirectory(atPath: scratchDir, withIntermediateDirectories: true)
            let geomPath = "\(scratchDir)/workflow_preview_geometry.json"
            try? legacyConfig.geometryConfig.writeJSON(to: geomPath)
            previewManager.geometryJSONPath = geomPath
        } else {
            previewManager.geometryJSONPath = ""
        }
        previewManager.generateInitialMeshPreview()
    }

    private func openSchemeFile() {
        let panel = NSOpenPanel()
        panel.title = "Open Workflow Scheme (.mtmscheme.json)"
        panel.canChooseFiles = true
        panel.canChooseDirectories = false
        panel.allowsMultipleSelection = false
        if panel.runModal() == .OK, let url = panel.url,
           let loaded = try? WorkflowScheme.loadJSON(from: url) {
            scheme = loaded
            selection = loaded.stages.first.map { .stage($0.id) } ?? .specimen
        }
    }

    private func saveSchemeFile() {
        let panel = NSSavePanel()
        panel.title = "Save Workflow Scheme"
        panel.nameFieldStringValue = "\(scheme.name.replacingOccurrences(of: " ", with: "_")).mtmscheme.json"
        if panel.runModal() == .OK, let url = panel.url {
            try? scheme.writeJSON(to: url)
        }
    }

    private func revealRunFolder() {
        guard !workflowRunner.runRootDirectory.isEmpty else { return }
        NSWorkspace.shared.open(URL(fileURLWithPath: workflowRunner.runRootDirectory, isDirectory: true))
    }

    private func exportStitchedCSV() {
        let panel = NSSavePanel()
        panel.title = "Export Stitched Workflow CSV"
        panel.nameFieldStringValue = "stitched_results.csv"
        if panel.runModal() == .OK, let url = panel.url {
            try? workflowRunner.exportStitchedCSV(to: url)
        }
    }
}
