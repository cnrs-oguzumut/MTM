import SwiftUI
import AppKit

enum AppNavigationTab: String, CaseIterable, Identifiable {
    case simulation = "Lattice Simulation"
    case acousticStudy = "Parametric Acoustic Study"
    case stiffnessStudy = "Stiffness Spectrum K(α)"
    
    var id: String { rawValue }
    var icon: String {
        switch self {
        case .simulation: return "square.grid.3x3.fill"
        case .acousticStudy: return "waveform.path.ecg"
        case .stiffnessStudy: return "point.3.filled.connected.trianglepath.dotted"
        }
    }
}

/// Navigation intents used by the sidebar ("show me the blueprint / the mesh / the results").
/// The actual on-screen layout is driven by `WorkspaceMode` + `SpecimenSubView`.
enum MainDisplayTab: String, CaseIterable, Identifiable {
    case geometryStudio = "blueprint"
    case initialMesh = "femMesh"
    case curve = "results"
    
    var id: String { rawValue }
}

/// The three top-level workspaces of the main viewport.
enum WorkspaceMode: String, CaseIterable, Identifiable {
    case specimen = "Specimen & Mesh"
    case results = "Results & Plots"
    case split = "Split View"
    
    var id: String { rawValue }
    var icon: String {
        switch self {
        case .specimen: return "square.on.square.dashed"
        case .results: return "chart.xyaxis.line"
        case .split: return "rectangle.split.2x1"
        }
    }
}

/// Two views of the same initial specimen.
enum SpecimenSubView: String, CaseIterable, Identifiable {
    case blueprint = "Blueprint"
    case femMesh = "FEM Mesh"
    
    var id: String { rawValue }
    var icon: String {
        switch self {
        case .blueprint: return "hand.draw"
        case .femMesh: return "triangle"
        }
    }
}

/// Results workspace: live curves or the built-in VTK snapshot viewer.
enum ResultsSubView: String { case curves, snapshots }

/// The four steps of the unified left setup inspector.
enum SetupInspectorStep: String, CaseIterable, Identifiable {
    case crystal
    case protocolAndSchedule
    case shapeAndBCs
    case solver
    
    var id: String { rawValue }
    var shortTitle: String {
        switch self {
        case .crystal: return "1 Crystal"
        case .protocolAndSchedule: return "2 Protocol"
        case .shapeAndBCs: return "3 Shape & BCs"
        case .solver: return "4 Solver"
        }
    }
    var icon: String {
        switch self {
        case .crystal: return "atom"
        case .protocolAndSchedule: return "slider.horizontal.below.square.filled.and.square"
        case .shapeAndBCs: return "skew"
        case .solver: return "gearshape.2"
        }
    }
    var helpText: String {
        switch self {
        case .crystal: return "Size, lattice, potential, grains & dislocations"
        case .protocolAndSchedule: return "Loading mode, noise, remeshing & strain schedule"
        case .shapeAndBCs: return "Specimen shape, holes, boundary conditions & indenter"
        case .solver: return "Preconditioner, eigenvalues, output & threads"
        }
    }
}

struct ContentView: View {
    @ObservedObject var config: SimulationConfig
    @EnvironmentObject var runner: ProcessRunner
    @StateObject private var previewManager = StiffnessStudyManager()
    @State private var appTab: AppNavigationTab = .simulation
    @State private var filterText: String = ""
    @State private var autoScroll: Bool = true
    
    // Layout state (one sidebar, one viewport, one console drawer)
    @State private var workspace: WorkspaceMode = .specimen
    @State private var specimenSub: SpecimenSubView = .blueprint
    @State private var resultsSub: ResultsSubView = .curves
    @State private var snapshotFileCount: Int = 0
    /// Volterra load runs: show the α curves (core glide, stress) instead of the core profiles
    @State private var volterraShowsLoadCurve: Bool = true
    @State private var inspectorStep: SetupInspectorStep = .crystal
    @AppStorage("showConsoleDrawer") private var showConsole: Bool = false
    @AppStorage("geometryBCPreviewStage") private var geometryBCPreviewStageRaw: String = "Loading Step BCs & Indenter"
    
    // Onboarding & Help
    @AppStorage("uiComplexityMode") private var uiComplexityModeRaw: String = UIComplexityMode.guided.rawValue
    @AppStorage("showWelcomeOnStartup_v2") private var showWelcomeOnStartup: Bool = true
    @State private var didCheckStartupWelcome: Bool = false
    @State private var showWelcomeSheet: Bool = false
    @State private var showDocsSheet: Bool = false
    @State private var selectedDocTopic: DocumentationTopic = .quickStart
    
    private var uiComplexityMode: UIComplexityMode {
        UIComplexityMode(rawValue: uiComplexityModeRaw) ?? .guided
    }
    
    // MARK: Navigation
    
    /// Sidebar-facing binding: maps "show blueprint / mesh / results" intents onto the workspace layout.
    private var displayTabBinding: Binding<MainDisplayTab> {
        Binding(
            get: {
                if workspace == .results { return .curve }
                return specimenSub == .femMesh ? .initialMesh : .geometryStudio
            },
            set: { navigate(to: $0) }
        )
    }
    
    private func navigate(to tab: MainDisplayTab) {
        appTab = .simulation
        switch tab {
        case .geometryStudio:
            specimenSub = .blueprint
            if workspace == .results { workspace = .specimen }
        case .initialMesh:
            specimenSub = .femMesh
            if workspace == .results { workspace = .specimen }
        case .curve:
            if workspace == .specimen { workspace = .results }
        }
    }
    
    private func applyPreset(_ preset: SampleExperimentPreset, runNow: Bool = false) {
        appTab = .simulation
        let openStudio = preset.apply(to: config)
        inspectorStep = .crystal
        navigate(to: openStudio ? .geometryStudio : .curve)
        if runNow && !runner.status.isRunning {
            navigate(to: .curve)
            launchRun()
        }
    }
    
    private func launchRun() {
        guard !runner.status.isRunning else { return }
        // The solver refuses unbalanced dead loads on an unsupported specimen; don't start such a run
        if config.geometryConfig.enabled, config.tractionBalanceIssue != nil { return }
        if config.mode != .volterra && config.mode != .shift && config.protocolMode == .sweepMisorientation {
            runner.startCSLSweep(config: config, candidates: config.sweepCSLCandidates)
        } else {
            runner.start(config: config)
        }
    }
    
    /// Syncs the preview manager with the current configuration and regenerates the FEM mesh.
    private func refreshMeshPreview() {
        previewManager.nx = config.nx
        previewManager.ny = config.ny
        previewManager.latticeSymmetry = config.latticeSymmetry
        previewManager.potentialMode = config.potentialMode
        previewManager.triangularReference = config.triangularReference
        previewManager.boundaryCondition = (config.mode == .shift || config.geometryConfig.enabled) ? .fixed : config.boundaryCondition
        previewManager.beta = config.beta
        previewManager.bulkK = config.bulkK
        previewManager.useRotation = config.useRotation
        previewManager.rotationAngle = config.rotationAngle
        previewManager.cslM = config.cslM
        previewManager.cslN = config.cslN
        previewManager.cslKx = config.cslKx
        previewManager.cslKy = config.cslKy
        if config.geometryConfig.enabled {
            let root = SimulationConfig.detectProjectRoot()
            let scratchDir = "\(root)/scratch"
            try? FileManager.default.createDirectory(atPath: scratchDir, withIntermediateDirectories: true)
            let geomPath = "\(scratchDir)/geometry_config.json"
            try? config.geometryConfig.writeJSON(to: geomPath)
            previewManager.geometryJSONPath = geomPath
        } else {
            previewManager.geometryJSONPath = ""
        }
        previewManager.generateInitialMeshPreview()
    }
    
    private func refreshSnapshotCount() {
        let baseDir = (!runner.outputDirectory.isEmpty && FileManager.default.fileExists(atPath: runner.outputDirectory))
            ? runner.outputDirectory
            : config.targetDirectory
        let vtkDir = (baseDir as NSString).appendingPathComponent("vtk_output")
        guard let names = try? FileManager.default.contentsOfDirectory(atPath: vtkDir) else {
            snapshotFileCount = 0
            return
        }
        snapshotFileCount = names.filter { $0.hasPrefix("configuration_") && $0.lowercased().hasSuffix(".vtk") }.count
    }

    // MARK: Top Bar
    
    private var globalTopHeaderBar: some View {
        HStack(spacing: 12) {
            // Left: module selector styled as a clear interactive pill menu
            Menu {
                ForEach(AppNavigationTab.allCases) { tab in
                    Button(action: { appTab = tab }) {
                        Label(tab.rawValue, systemImage: tab.icon)
                    }
                }
            } label: {
                HStack(spacing: 6) {
                    Image(systemName: appTab.icon)
                        .font(.system(size: 11.5, weight: .bold))
                        .foregroundColor(BlueHour.activeTabBorder)
                    Text(appTab.rawValue)
                        .font(.system(size: 12, weight: .bold))
                        .foregroundColor(BlueHour.ice)
                    Image(systemName: "chevron.down")
                        .font(.system(size: 9, weight: .bold))
                        .foregroundColor(BlueHour.mist)
                }
                .padding(.horizontal, 10)
                .padding(.vertical, 5)
                .background(
                    RoundedRectangle(cornerRadius: 8, style: .continuous)
                        .fill(BlueHour.controlSurface)
                )
                .overlay(
                    RoundedRectangle(cornerRadius: 8, style: .continuous)
                        .strokeBorder(BlueHour.steel.opacity(0.55), lineWidth: 1)
                )
            }
            .menuStyle(.borderlessButton)
            .fixedSize()
            .help("Switch active module: Lattice Simulation, Parametric Acoustic Study, or Stiffness Spectrum K(α)")
            
            Spacer(minLength: 8)
            
            // Center: high-contrast primary workspace switcher
            if appTab == .simulation {
                BlueHourSegmentedPicker(
                    selection: $workspace,
                    items: WorkspaceMode.allCases.map { mode in
                        let hasResultsDot: Color? = {
                            guard mode == .results else { return nil }
                            if runner.status.isRunning { return .green }
                            if !runner.curvePoints.isEmpty || !runner.gbEnergyPoints.isEmpty {
                                return BlueHour.activeTabBorder
                            }
                            return nil
                        }()
                        return BlueHourTabItem(
                            mode,
                            title: mode.rawValue,
                            icon: mode.icon,
                            liveDotColor: hasResultsDot,
                            helpText: "Switch viewport to \(mode.rawValue)"
                        )
                    },
                    scale: .prominent
                )
            }
            
            Spacer(minLength: 8)
            
            // Right: examples & help
            Menu {
                Section("1-Click Sample Experiments") {
                    ForEach(SampleExperimentPreset.allCases) { preset in
                        Button(action: { applyPreset(preset) }) {
                            Label(preset.title, systemImage: preset.icon)
                        }
                    }
                }
                Divider()
                Button(action: { showWelcomeSheet = true }) {
                    Label("Browse Visual Experiment Gallery…", systemImage: "sparkles.rectangle.stack")
                }
            } label: {
                Label("Examples", systemImage: "flask")
                    .font(.system(size: 11, weight: .semibold))
            }
            .menuStyle(.borderedButton)
            .controlSize(.small)
            .fixedSize()
            
            Button(action: { showWelcomeSheet = true }) {
                Label("Tour", systemImage: "sparkles")
            }
            .buttonStyle(.bordered)
            .controlSize(.small)
            .help("Welcome tour & sample gallery")
            
            Button(action: { showDocsSheet = true }) {
                Label("Help", systemImage: "questionmark.circle")
            }
            .buttonStyle(.bordered)
            .controlSize(.small)
            .help("Physics & user guide (⌘?)")
        }
        .padding(.horizontal, 14)
        .frame(height: 44)
        .background(BlueHour.windowBackground)
    }
    
    // MARK: Viewport Panes
    
    private var specimenPane: some View {
        VStack(spacing: 0) {
            HStack(spacing: 10) {
                Text("Specimen")
                    .font(.system(size: 11.5, weight: .bold))
                    .foregroundColor(BlueHour.ice)
                BlueHourSegmentedPicker(
                    selection: $specimenSub,
                    items: SpecimenSubView.allCases.map { sub in
                        BlueHourTabItem(sub, title: sub.rawValue, icon: sub.icon)
                    },
                    scale: .compact
                )
                
                if specimenSub == .femMesh {
                    Button(action: refreshMeshPreview) {
                        if previewManager.isGeneratingPreview {
                            ProgressView().scaleEffect(0.5).frame(width: 14, height: 14)
                        } else {
                            Label("Regenerate Mesh", systemImage: "arrow.clockwise")
                        }
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.small)
                    .help("Re-mesh using the current crystal, shape and BC settings")
                }
                Spacer()
                Text("\(config.nx)×\(config.ny) \(config.latticeSymmetry == .square ? "square" : "triangular") lattice")
                    .font(.system(size: 10, design: .monospaced))
                    .foregroundColor(BlueHour.mist)
            }
            .padding(.horizontal, 12)
            .frame(height: 36)
            .background(BlueHour.controlSurface)
            
            Divider()
            
            if specimenSub == .blueprint {
                GeometryBuilderView(
                    config: config,
                    previewManager: previewManager,
                    displayMode: .canvasOnly,
                    onSwitchToCarvedMesh: { specimenSub = .femMesh },
                    onOpenDocs: { topic in
                        selectedDocTopic = topic
                        showDocsSheet = true
                    }
                )
            } else {
                InitialLatticeVisualizerView(manager: previewManager)
            }
        }
        .onChange(of: specimenSub) { sub in
            if sub == .femMesh { refreshMeshPreview() }
        }
    }
    
    private var resultsPane: some View {
        VStack(spacing: 0) {
            HStack(spacing: 10) {
                Text("Results")
                    .font(.system(size: 11.5, weight: .bold))
                    .foregroundColor(BlueHour.ice)
                BlueHourSegmentedPicker(
                    selection: $resultsSub,
                    items: [
                        BlueHourTabItem(.curves, title: "Curves", icon: "chart.xyaxis.line", helpText: "Live mechanical & stability curves"),
                        BlueHourTabItem(
                            .snapshots,
                            title: "Snapshots",
                            icon: "cube.transparent",
                            badge: snapshotFileCount > 0 ? "\(snapshotFileCount)" : nil,
                            helpText: "Built-in VTK mesh & field snapshot viewer"
                        )
                    ],
                    scale: .compact
                )
                Divider().frame(height: 18)
                LiveStatusHeaderView(config: config)
            }
            .padding(.horizontal, 12)
            .frame(height: 44)
            .background(BlueHour.controlSurface)
            .onAppear { refreshSnapshotCount() }
            .onChange(of: runner.outputDirectory) { _, _ in refreshSnapshotCount() }
            .onChange(of: runner.status.isRunning) { _, _ in refreshSnapshotCount() }
            .onChange(of: resultsSub) { _, _ in refreshSnapshotCount() }
            Divider()
            if resultsSub == .snapshots {
                let effectiveSnapDir = (!runner.outputDirectory.isEmpty && FileManager.default.fileExists(atPath: runner.outputDirectory))
                    ? runner.outputDirectory
                    : config.targetDirectory
                VTKSnapshotViewer(runDirectory: effectiveSnapDir, isRunning: runner.status.isRunning)
            } else if config.mode == .volterra {
                if config.cylinderLoadMode != .none || runner.curvePoints.contains(where: { $0.coreShift != nil }) {
                    HStack {
                        BlueHourSegmentedPicker(
                            selection: $volterraShowsLoadCurve,
                            items: [
                                BlueHourTabItem(true, title: "Load Curve: Core Glide / σ vs α", icon: "chart.xyaxis.line"),
                                BlueHourTabItem(false, title: "Core Profiles E(r), σ(r)", icon: "waveform.path.ecg")
                            ],
                            scale: .compact
                        )
                        Spacer()
                    }
                    .padding(.horizontal, 12)
                    .padding(.vertical, 6)
                    .background(BlueHour.controlSurface.opacity(0.65))
                    Divider()
                    if volterraShowsLoadCurve {
                        StressStrainChartView()
                    } else {
                        DislocationProfileChartView()
                    }
                } else {
                    DislocationProfileChartView()
                }
            } else {
                StressStrainChartView()
            }
        }
    }
    
    @ViewBuilder
    private var viewport: some View {
        switch workspace {
        case .specimen:
            specimenPane
        case .results:
            resultsPane
        case .split:
            HSplitView {
                specimenPane.frame(minWidth: 360)
                resultsPane.frame(minWidth: 360)
            }
        }
    }
    
    private var consoleDrawer: some View {
        VStack(spacing: 0) {
            HStack(spacing: 8) {
                Image(systemName: "terminal")
                    .foregroundColor(BlueHour.ice)
                Text("Console")
                    .font(.system(size: 11, weight: .bold))
                    .foregroundColor(BlueHour.ice)
                Spacer()
                Button(action: { runner.clearLogs() }) {
                    Label("Clear", systemImage: "trash")
                }
                .controlSize(.small)
                Button(action: { withAnimation(.easeInOut(duration: 0.15)) { showConsole = false } }) {
                    Image(systemName: "chevron.down")
                }
                .buttonStyle(.borderless)
                .help("Hide console (⌘J)")
            }
            .padding(.horizontal, 12)
            .frame(height: 28)
            .background(BlueHour.controlSurface)
            Divider()
            TerminalView(filterText: $filterText, autoScroll: $autoScroll)
        }
        .frame(minHeight: 140, idealHeight: 220, maxHeight: 420)
    }
    
    // MARK: Body
    
    var body: some View {
        VStack(spacing: 0) {
            globalTopHeaderBar
            Divider()
            
            if appTab == .simulation {
                HSplitView {
                    SidebarControlsView(
                        config: config,
                        previewManager: previewManager,
                        displayTab: displayTabBinding,
                        inspectorStep: $inspectorStep,
                        uiComplexityMode: uiComplexityMode,
                        onOpenWelcomeGallery: { showWelcomeSheet = true },
                        onOpenDocs: { topic in
                            selectedDocTopic = topic
                            showDocsSheet = true
                        }
                    )
                    .frame(minWidth: 360, idealWidth: 410, maxWidth: 480)
                    
                    VStack(spacing: 0) {
                        if showConsole {
                            VSplitView {
                                viewport.frame(minHeight: 260)
                                consoleDrawer
                            }
                        } else {
                            viewport
                        }
                        Divider()
                        BottomActionBar(config: config, showConsole: $showConsole, onLaunch: launchRun)
                            .padding(.horizontal, 14)
                            .padding(.vertical, 8)
                            .background(BlueHour.windowBackground)
                    }
                    .frame(minWidth: 580)
                }
            } else if appTab == .acousticStudy {
                AcousticStudyView()
            } else if appTab == .stiffnessStudy {
                StiffnessStudyView()
            }
        }
        .onAppear {
            if !didCheckStartupWelcome {
                didCheckStartupWelcome = true
                if showWelcomeOnStartup {
                    DispatchQueue.main.asyncAfter(deadline: .now() + 0.35) {
                        showWelcomeSheet = true
                    }
                }
            }
        }
        // When a run starts, bring the results into view.
        .onChange(of: runner.status.isRunning) { running in
            if running && workspace == .specimen { workspace = .results }
        }
        // Editing the crystal or the shape? Show the specimen.
        .onChange(of: inspectorStep) { step in
            if (step == .crystal || step == .shapeAndBCs) && workspace == .results && !runner.status.isRunning {
                workspace = .specimen
            }
        }
        .sheet(isPresented: $showWelcomeSheet) {
            WelcomeOnboardingSheet(
                config: config,
                isPresented: $showWelcomeSheet,
                onSelectExperiment: { preset, runImmediately in
                    applyPreset(preset, runNow: runImmediately)
                },
                onOpenDocs: { topic in
                    showWelcomeSheet = false
                    selectedDocTopic = topic
                    DispatchQueue.main.asyncAfter(deadline: .now() + 0.2) {
                        showDocsSheet = true
                    }
                }
            )
        }
        .sheet(isPresented: $showDocsSheet) {
            DocumentationCenterSheet(isPresented: $showDocsSheet, selectedTopic: $selectedDocTopic)
        }
        .onReceive(NotificationCenter.default.publisher(for: .showWelcomeTour)) { _ in
            showWelcomeSheet = true
        }
        .onReceive(NotificationCenter.default.publisher(for: .showDocumentationCenter)) { note in
            if let raw = note.object as? String, let topic = DocumentationTopic(rawValue: raw) {
                selectedDocTopic = topic
            }
            showDocsSheet = true
        }
        .onReceive(NotificationCenter.default.publisher(for: .applySampleExperiment)) { note in
            if let raw = note.object as? String, let preset = SampleExperimentPreset(rawValue: raw) {
                applyPreset(preset)
            }
        }
        .onReceive(NotificationCenter.default.publisher(for: .switchMainDisplayTab)) { note in
            guard let raw = note.object as? String else { return }
            appTab = .simulation
            switch raw {
            case "blueprint": workspace = .specimen; specimenSub = .blueprint
            case "femMesh": workspace = .specimen; specimenSub = .femMesh
            case "results": workspace = .results; resultsSub = .curves
            case "split": workspace = .split
            case "snapshots":
                if workspace == .specimen { workspace = .results }
                resultsSub = .snapshots
            default: break
            }
        }
        .onReceive(NotificationCenter.default.publisher(for: .openVTKFile)) { _ in
            appTab = .simulation
            if workspace == .specimen { workspace = .results }
            resultsSub = .snapshots
            // Give the viewer a moment to appear, then ask it to show the open panel
            DispatchQueue.main.asyncAfter(deadline: .now() + 0.25) {
                NotificationCenter.default.post(name: .openVTKFilePanel, object: nil)
            }
        }
        .onReceive(NotificationCenter.default.publisher(for: .toggleConsoleDrawer)) { _ in
            withAnimation(.easeInOut(duration: 0.15)) { showConsole.toggle() }
        }
        .onReceive(NotificationCenter.default.publisher(for: .toggleComplexityMode)) { _ in
            uiComplexityModeRaw = (uiComplexityMode == .guided)
                ? UIComplexityMode.expert.rawValue
                : UIComplexityMode.guided.rawValue
        }
        .onReceive(NotificationCenter.default.publisher(for: .runSimulationCommand)) { _ in
            appTab = .simulation
            launchRun()
        }
        .onReceive(NotificationCenter.default.publisher(for: .stopSimulationCommand)) { _ in
            if runner.status.isRunning {
                runner.stop()
            }
        }
    }
}

