import SwiftUI

// MARK: - Sidebar Controls
struct SidebarControlsView: View {
    @ObservedObject var config: SimulationConfig
    @ObservedObject var previewManager: StiffnessStudyManager
    @Binding var displayTab: MainDisplayTab
    @Binding var inspectorStep: SetupInspectorStep
    var uiComplexityMode: UIComplexityMode = .guided
    var onOpenWelcomeGallery: () -> Void = {}
    var onOpenDocs: (DocumentationTopic) -> Void = { _ in }
    @EnvironmentObject var runner: ProcessRunner
    @AppStorage("geometryBCPreviewStage") var geometryBCPreviewStageRaw: String = "Loading Step BCs & Indenter"
    
    @ViewBuilder
    var quickStartExperimentBanner: some View {
        VStack(alignment: .leading, spacing: 8) {
            HStack(spacing: 8) {
                Image(systemName: "flask.fill")
                    .font(.system(size: 13, weight: .bold))
                    .foregroundColor(Color(red: 0.31, green: 0.85, blue: 0.78))
                VStack(alignment: .leading, spacing: 1) {
                    Text("Quick-Start Sample Experiments")
                        .font(.system(size: 12, weight: .bold))
                        .foregroundColor(BlueHour.ice)
                    Text("New to Lattice Launcher? Load a ready-to-run crystal or defect setup.")
                        .font(.system(size: 10))
                        .foregroundColor(BlueHour.mist)
                }
                Spacer()
                Button(action: onOpenWelcomeGallery) {
                    Text("Gallery…")
                        .font(.system(size: 10, weight: .bold))
                }
                .buttonStyle(.borderedProminent)
                .tint(Color(red: 0.14, green: 0.62, blue: 0.56))
                .controlSize(.mini)
            }
            
            Menu {
                ForEach(SampleExperimentPreset.allCases) { preset in
                    Button(action: {
                        let openStudio = preset.apply(to: config)
                        displayTab = openStudio ? .geometryStudio : .curve
                    }) {
                        Label(preset.title, systemImage: preset.icon)
                    }
                }
            } label: {
                HStack {
                    Image(systemName: "sparkles")
                    Text("Choose a 1-Click Sample Experiment…")
                        .font(.system(size: 11, weight: .semibold))
                    Spacer()
                }
                .frame(maxWidth: .infinity)
            }
            .menuStyle(.borderedButton)
            .controlSize(.small)
        }
        .padding(10)
        .background(
            LinearGradient(
                colors: [Color(red: 0.10, green: 0.25, blue: 0.34).opacity(0.65), BlueHour.pillSurface.opacity(0.85)],
                startPoint: .topLeading,
                endPoint: .bottomTrailing
            ),
            in: RoundedRectangle(cornerRadius: 9)
        )
        .overlay(
            RoundedRectangle(cornerRadius: 9)
                .strokeBorder(Color(red: 0.31, green: 0.85, blue: 0.78).opacity(0.45), lineWidth: 1)
        )
    }
    
    var body: some View {
        VStack(spacing: 0) {
            setupStepTabStrip
            Divider()
            ScrollView {
                VStack(alignment: .leading, spacing: 16) {
                    switch inspectorStep {
                    case .crystal:
                        quickStartExperimentBanner
                        systemGeometryCard
                        latticePotentialCard
                        if config.mode != .volterra && config.mode != .shift {
                            GeometryBuilderView(
                                config: config,
                                previewManager: previewManager,
                                displayMode: .inspectorMicrostructure,
                                onSwitchToCarvedMesh: { displayTab = .initialMesh },
                                onOpenDocs: onOpenDocs
                            )
                        }
                        crystalOrientationCard
                    case .protocolAndSchedule:
                        loadingModeCard
                        protocolScheduleCard
                    case .shapeAndBCs:
                        if config.mode == .volterra {
                            stepNotApplicableNote(
                                "Shape & boundary conditions are fixed by the selected loading mode (\(config.mode.displayName)). Switch the loading mode in 2 Protocol to carve a custom specimen."
                            )
                        } else if config.mode == .shift {
                            staircaseShiftBCCard
                        } else {
                            boundaryAndLoadingSelectorCard
                            specimenShapeCard
                            if config.geometryConfig.enabled && !config.isEffectivePeriodicPBC {
                                GeometryBuilderView(
                                    config: config,
                                    previewManager: previewManager,
                                    displayMode: .inspectorShapeAndBCs,
                                    onSwitchToCarvedMesh: { displayTab = .initialMesh },
                                    onOpenDocs: onOpenDocs
                                )
                            }
                        }
                    case .solver:
                        if uiComplexityMode == .guided {
                            stepNotApplicableNote(
                                "These solver settings already have sensible defaults. You only need to change them for very large crystals or for stability (eigenvalue) studies."
                            )
                        }
                        preconditionerCard
                        solverAndOutputCards
                    }
                }
                .frame(maxWidth: .infinity, alignment: .leading)
                .padding(14)
            }
            
            Divider()
            stepFooterNavigation
        }
        .background(BlueHour.sidebarBackground)
    }
    
    // MARK: Step Tab Strip
    var setupStepTabStrip: some View {
        HStack(spacing: 4) {
            ForEach(SetupInspectorStep.allCases) { step in
                let isSel = (inspectorStep == step)
                Button(action: { inspectorStep = step }) {
                    VStack(spacing: 2) {
                        Image(systemName: step.icon)
                            .font(.system(size: 13, weight: .semibold))
                        Text(step.shortTitle)
                            .font(.system(size: 10, weight: isSel ? .bold : .medium))
                            .lineLimit(1)
                    }
                    .foregroundColor(isSel ? .white : BlueHour.ice.opacity(0.8))
                    .frame(maxWidth: .infinity, minHeight: 40)
                    .background(
                        isSel ? Color(red: 0.12, green: 0.64, blue: 0.54) : BlueHour.midnight.opacity(0.55),
                        in: RoundedRectangle(cornerRadius: 7)
                    )
                    .overlay(
                        RoundedRectangle(cornerRadius: 7)
                            .strokeBorder(isSel ? Color(red: 0.42, green: 0.96, blue: 0.84) : BlueHour.steel.opacity(0.4), lineWidth: isSel ? 1.2 : 0.8)
                    )
                    .contentShape(Rectangle())
                }
                .buttonStyle(.plain)
                .help(step.helpText)
            }
        }
        .padding(.horizontal, 10)
        .padding(.vertical, 8)
        .background(BlueHour.controlSurface)
    }
    
    // MARK: Back / Next footer
    var stepFooterNavigation: some View {
        let all = SetupInspectorStep.allCases
        let idx = all.firstIndex(of: inspectorStep) ?? 0
        return HStack {
            if idx > 0 {
                Button(action: { inspectorStep = all[idx - 1] }) {
                    Label(all[idx - 1].shortTitle, systemImage: "chevron.left")
                }
                .controlSize(.small)
            }
            Spacer()
            Text("Step \(idx + 1) of \(all.count)")
                .font(.system(size: 10))
                .foregroundColor(BlueHour.mist)
            Spacer()
            if idx < all.count - 1 {
                Button(action: { inspectorStep = all[idx + 1] }) {
                    HStack(spacing: 4) {
                        Text("Next: \(all[idx + 1].shortTitle)")
                        Image(systemName: "chevron.right")
                    }
                }
                .buttonStyle(.borderedProminent)
                .controlSize(.small)
            }
        }
        .padding(.horizontal, 12)
        .padding(.vertical, 8)
        .background(BlueHour.controlSurface)
    }
    
    func stepNotApplicableNote(_ text: String) -> some View {
        HStack(alignment: .top, spacing: 8) {
            Image(systemName: "info.circle.fill")
                .foregroundColor(BlueHour.ice)
            Text(text)
                .font(.system(size: 11))
                .foregroundColor(BlueHour.mist)
                .fixedSize(horizontal: false, vertical: true)
        }
        .padding(10)
        .frame(maxWidth: .infinity, alignment: .leading)
        .background(BlueHour.pillSurface, in: RoundedRectangle(cornerRadius: 8))
    }

    @ViewBuilder
    var staircaseShiftBCCard: some View {
        GroupBox(label: Label("Staircase Shift Boundary Conditions", systemImage: "stairs")) {
            VStack(alignment: .leading, spacing: 10) {
                HStack(spacing: 6) {
                    Image(systemName: "checkmark.seal.fill")
                        .foregroundColor(BlueHour.activeTabBorder)
                        .font(.caption)
                    Text("Dedicated Block-Shift Kinematics Active")
                        .font(.caption.bold())
                        .foregroundColor(BlueHour.ice)
                }

                VStack(alignment: .leading, spacing: 6) {
                    Label("Left & bottom outer edges are supported (fixed anchor walls).", systemImage: "pin.fill")
                        .font(.caption)
                        .foregroundColor(BlueHour.mist)
                    Label("Upper-left window shifts horizontally (+du_x) and lower-right window pushes vertically (+du_y) in alternating steps.", systemImage: "arrow.up.and.right")
                        .font(.caption)
                        .foregroundColor(BlueHour.mist)
                        .fixedSize(horizontal: false, vertical: true)
                    Label("Active schedule: \(config.shiftTotalSteps) steps up to \(String(format: "%g", config.shiftAmplitude)) a₀ (|du| = \(String(format: "%g", abs(config.shiftStepSize))) a₀).", systemImage: "clock.arrow.2.circlepath")
                        .font(.caption)
                        .foregroundColor(BlueHour.ice)
                }
                .padding(8)
                .frame(maxWidth: .infinity, alignment: .leading)
                .background(BlueHour.tabTrack.opacity(0.75), in: RoundedRectangle(cornerRadius: 7))

                HStack(spacing: 8) {
                    Button {
                        inspectorStep = .protocolAndSchedule
                    } label: {
                        Label("Edit Shift Schedule (2 Protocol)", systemImage: "slider.horizontal.3")
                            .frame(maxWidth: .infinity)
                    }
                    .buttonStyle(.borderedProminent)
                    .controlSize(.small)
                }

                Divider()

                HStack {
                    Text("Want 2D Periodic or custom surface grips instead?")
                        .font(.caption2)
                        .foregroundColor(.secondary)
                    Spacer()
                    Button("Switch Mode") {
                        config.mode = .positive
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.mini)
                }
            }
            .padding(8)
        }
    }
    
    @ViewBuilder
    var systemGeometryCard: some View {
                // 1. System Size
                GroupBox(label: HStack {
                    Label("System Size", systemImage: "grid")
                    Spacer()
                    HelpPopoverButton(
                        title: "System Size (NX × NY)",
                        summary: "Sets the number of discrete crystal unit cells along X (columns) and Y (rows). Each node represents a discrete atom or lattice site.",
                        formulaOrTip: "• 100×100 (10,000 atoms): Fast interactive runs (< 1 min).\n• 200×200 to 400×400: High-resolution dislocation ensembles & multi-plane DDD.",
                        docTopic: .quickStart,
                        onOpenDocs: onOpenDocs
                    )
                }) {
                    VStack(alignment: .leading, spacing: 10) {
                        HStack {
                            VStack(alignment: .leading, spacing: 4) {
                                Text("NX (Cols)")
                                    .font(.caption)
                                    .foregroundColor(.secondary)
                                IntField(title: "100", value: $config.nx, width: 80)
                            }
                            VStack(alignment: .leading, spacing: 4) {
                                Text("NY (Rows)")
                                    .font(.caption)
                                    .foregroundColor(.secondary)
                                IntField(title: "100", value: $config.ny, width: 80)
                            }
                            Spacer()
                        }
                        
                        // Preset buttons
                        ScrollView(.horizontal, showsIndicators: false) {
                            HStack(spacing: 6) {
                                Text("Presets:")
                                    .font(.caption2)
                                    .foregroundColor(.secondary)
                                ForEach([(50, 50), (100, 100), (150, 150), (200, 200), (300, 300), (400, 400)], id: \.0) { size in
                                    let isSelected = (config.nx == size.0 && config.ny == size.1)
                                    Button(action: {
                                        config.setSize(nx: size.0, ny: size.1)
                                    }) {
                                        HStack(spacing: 3) {
                                            if isSelected {
                                                Image(systemName: "checkmark.circle.fill")
                                                    .font(.system(size: 8.5, weight: .bold))
                                            }
                                            Text("\(size.0)×\(size.1)")
                                                .font(.system(size: 10, weight: isSelected ? .bold : .medium, design: .monospaced))
                                        }
                                        .foregroundColor(isSelected ? .white : BlueHour.ice.opacity(0.88))
                                        .padding(.horizontal, 7)
                                        .padding(.vertical, 3.5)
                                        .background(
                                            isSelected
                                                ? Color(red: 0.12, green: 0.64, blue: 0.54)
                                                : BlueHour.midnight.opacity(0.85),
                                            in: RoundedRectangle(cornerRadius: 5)
                                        )
                                        .overlay(
                                            RoundedRectangle(cornerRadius: 5)
                                                .strokeBorder(
                                                    isSelected
                                                        ? Color(red: 0.42, green: 0.96, blue: 0.84)
                                                        : BlueHour.steel.opacity(0.55),
                                                    lineWidth: isSelected ? 1.3 : 1.0
                                                )
                                        )
                                    }
                                    .buttonStyle(.plain)
                                }
                            }
                        }
                    }
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .padding(8)
                }
    }
    

    @ViewBuilder
    var specimenShapeCard: some View {
                if config.mode != .volterra && config.mode != .shift {
                    // 2b. Macroscopic Geometry & Regional Boundary Conditions Studio
                    GroupBox(label: HStack {
                        Label("Specimen Shape & Custom BCs", systemImage: "skew")
                        Spacer()
                        HelpPopoverButton(
                            title: "Macroscopic Geometry, Dislocations & BCs",
                            summary: "Enables custom specimen shapes (notches, holes, pillars), polycrystals (Bicrystal, Tri-Crystal, Voronoi), Periodic Dislocations, and regional boundary conditions.",
                            formulaOrTip: "• Click 'Open Geometry Studio' to visually edit grain boundaries, seed up to 100 edge dislocations, or configure Nanoindentation.",
                            docTopic: .geometryAndBCs,
                            onOpenDocs: onOpenDocs
                        )
                    }) {
                        VStack(alignment: .leading, spacing: 10) {
                            // The boundary regime above decides whether there is a specimen to carve
                            if config.isEffectivePeriodicPBC {
                                Text("Periodic cell: the specimen is the periodic box, with no surfaces to carve. Choose 'Surface Grips / Custom BCs' above to carve a shape and set boundary rules.")
                                    .font(.caption)
                                    .foregroundColor(.secondary)
                                    .fixedSize(horizontal: false, vertical: true)
                            }
                            
                            if config.geometryConfig.enabled && !config.isEffectivePeriodicPBC {
                                // Preset quick-selector
                                VStack(alignment: .leading, spacing: 4) {
                                    Text("Engineering Specimen Presets:")
                                        .font(.caption2)
                                        .foregroundColor(.secondary)
                                    ScrollView(.horizontal, showsIndicators: false) {
                                        HStack(spacing: 5) {
                                            ForEach(GeometryEngineeringPreset.allCases) { preset in
                                                let isSel = (config.geometryConfig.preset_name == preset.rawValue)
                                                Button(action: {
                                                    config.geometryConfig.applyPreset(preset)
                                                }) {
                                                    Text(preset.title)
                                                        .font(.system(size: 10, weight: isSel ? .bold : .medium))
                                                }
                                                .buttonStyle(.bordered)
                                                .tint(isSel ? BlueHour.accent : nil)
                                                .controlSize(.mini)
                                            }
                                        }
                                    }
                                }
                                
                                HStack(spacing: 8) {
                                    Label(config.geometryConfig.outer_shape.displayName, systemImage: config.geometryConfig.outer_shape.icon)
                                        .font(.system(size: 10, weight: .semibold))
                                        .foregroundColor(BlueHour.ice)
                                    Text("• \(config.geometryConfig.cutouts.count) cutout(s)")
                                        .font(.system(size: 10))
                                        .foregroundColor(BlueHour.mist)
                                    Text("• \(config.geometryConfig.boundary_rules.count) BC rule(s)")
                                        .font(.system(size: 10))
                                        .foregroundColor(BlueHour.mist)
                                }
                                
                                Text("Discrete \(config.latticeSymmetry.displayName) unit cell size a₀ is strictly preserved.")
                                    .font(.caption2)
                                    .foregroundColor(.secondary)
                            }
                            
                            HStack(spacing: 8) {
                                Button(action: {
                                    displayTab = .geometryStudio
                                }) {
                                    Label("Show Specimen on Canvas", systemImage: "slider.horizontal.below.square.and.square.filled")
                                        .frame(maxWidth: .infinity)
                                }
                                .buttonStyle(.borderedProminent)
                                .controlSize(.small)
                                
                                if config.geometryConfig.enabled && !config.isEffectivePeriodicPBC {
                                    Button(action: {
                                        let root = SimulationConfig.detectProjectRoot()
                                        let scratchDir = "\(root)/scratch"
                                        try? FileManager.default.createDirectory(atPath: scratchDir, withIntermediateDirectories: true)
                                        let geomPath = "\(scratchDir)/geometry_config.json"
                                        try? config.geometryConfig.writeJSON(to: geomPath)
                                        
                                        previewManager.nx = config.nx
                                        previewManager.ny = config.ny
                                        previewManager.latticeSymmetry = config.latticeSymmetry
                                        previewManager.potentialMode = config.potentialMode
                                        previewManager.triangularReference = config.triangularReference
                                        previewManager.boundaryCondition = .fixed
                                        previewManager.beta = config.beta
                                        previewManager.bulkK = config.bulkK
                                        previewManager.useRotation = config.useRotation
                                        previewManager.rotationAngle = config.rotationAngle
                                        previewManager.geometryJSONPath = geomPath
                                        previewManager.generateInitialMeshPreview()
                                        displayTab = .initialMesh
                                    }) {
                                        Label("Carved Mesh", systemImage: "eye.fill")
                                    }
                                    .buttonStyle(.bordered)
                                    .controlSize(.small)
                                }
                            }
                        }
                        .frame(maxWidth: .infinity, alignment: .leading)
                        .padding(8)
                    }
                }
    }
    
    @ViewBuilder
    var latticePotentialCard: some View {
                // 3. Lattice & Potential Model
                GroupBox(label: HStack {
                    Label("Lattice & Potential", systemImage: "atom")
                    Spacer()
                    HelpPopoverButton(
                        title: "Lattice Symmetry & Interatomic Potential",
                        summary: "Selects the Bravais lattice symmetry (Square or Hexagonal/Triangular) and the strain-energy density W(C).",
                        formulaOrTip: "• Zanzotto GL Strain Energy: Exact invariant polynomial with GL3 reduction.\n  – Square preset: β = -0.25, K = 5.0\n  – Triangular preset: β = 4.0, K = 5.0\n• Lennard-Jones v2/v3: Pairwise potentials coarse-grained via Cauchy-Born.",
                        docTopic: .potentialsAndRemeshing,
                        onOpenDocs: onOpenDocs
                    )
                }) {
                    VStack(alignment: .leading, spacing: 10) {
                        Picker("Potential", selection: $config.potentialMode) {
                            ForEach(PotentialMode.allCases) { pot in
                                Text(pot.displayName).tag(pot)
                            }
                        }
                        
                        VStack(alignment: .leading, spacing: 4) {
                            Text("Lattice Symmetry")
                                .font(.caption)
                                .foregroundColor(BlueHour.mist)
                            BlueHourSegmentedPicker(
                                selection: $config.latticeSymmetry,
                                items: LatticeSymmetry.allCases.map { sym in
                                    BlueHourTabItem(sym, title: sym.displayName, icon: sym == .square ? "square.grid.2x2" : "triangle")
                                },
                                scale: .compact,
                                expandEqually: true
                            )
                        }
                        
                        if config.potentialMode == .zanzotto {
                            HStack {
                                Text("Potential β:")
                                    .font(.subheadline)
                                Spacer()
                                DoubleField(title: "β", value: $config.beta, width: 80)
                            }
                            
                            HStack {
                                Text("Bulk Modulus K:")
                                    .font(.subheadline)
                                Spacer()
                                DoubleField(title: "K", value: $config.bulkK, width: 80)
                            }
                            
                            // Presets
                            HStack(spacing: 6) {
                                Text("Presets:")
                                    .font(.caption2)
                                    .foregroundColor(.secondary)
                                Button("Square (β=-0.25)") {
                                    config.latticeSymmetry = .square
                                    config.beta = -0.25
                                    config.bulkK = 5.0
                                }
                                .buttonStyle(.bordered)
                                .controlSize(.mini)
                                
                                Button("Triangular (β=4.0)") {
                                    config.latticeSymmetry = .triangular
                                    config.beta = 4.0
                                    config.bulkK = 5.0
                                }
                                .buttonStyle(.bordered)
                                .controlSize(.mini)
                            }
                            
                            Text("Reference element remains strictly square; deformation gradient F is measured relative to square reference.")
                                .font(.caption2)
                                .foregroundColor(.secondary)
                        } else {
                            VStack(alignment: .leading, spacing: 4) {
                                if config.potentialMode == .ljV2 {
                                    Text("Lennard-Jones v2: V(r) = 4[(1/r)¹² - (1/r)⁶], r_cut = 2.50")
                                        .font(.caption)
                                        .foregroundColor(.primary)
                                    Text("Ground state: b = 0.6872, mesh size h = b.")
                                        .font(.caption2)
                                        .foregroundColor(.secondary)
                                } else {
                                    Text("Lennard-Jones v3: V(r) = (1/r)¹² - 2(1/r)⁶, r_cut = 1.866")
                                        .font(.caption)
                                        .foregroundColor(.primary)
                                    Text("Ground state: b = 0.9964, mesh size h = b.")
                                        .font(.caption2)
                                        .foregroundColor(.secondary)
                                }
                                Text(config.usesTriangularReference
                                     ? "Coarse-grained via Cauchy-Born without Lagrange reduction (triangular reference)."
                                     : "Coarse-grained via Cauchy-Born with Lagrange reduction.")
                                    .font(.caption2)
                                    .foregroundColor(.secondary)
                            }
                            .padding(.vertical, 2)

                            // Triangular reference: physical triangular lattice as reference (C = I undeformed),
                            // Lagrange reduction never applied. Atomistic potentials on triangular lattices only.
                            Toggle("Triangular reference (no Lagrange reduction)", isOn: $config.triangularReference)
                                .font(.caption)
                                .disabled(config.latticeSymmetry != .triangular || config.potentialMode == .zanzotto)
                                .help(config.latticeSymmetry != .triangular
                                      ? "Only for the triangular lattice. Square lattices always use the Z² reference with Lagrange reduction."
                                      : "Use the undeformed triangular lattice as reference (C = I) and never apply Lagrange reduction.")
                        }
                    }
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .padding(8)
                    // The simulator rejects --triangular-reference on square lattices and Zanzotto: clear it there
                    .onChange(of: config.latticeSymmetry) { sym in
                        if sym != .triangular { config.triangularReference = false }
                    }
                    .onChange(of: config.potentialMode) { pot in
                        if pot == .zanzotto { config.triangularReference = false }
                    }
                }
    }
    
    @ViewBuilder
    var crystalOrientationCard: some View {
                if config.mode != .volterra {
                    // 3b. Rotated Crystal Orientation / CSL
                    GroupBox(label: HStack {
                        Label("Crystal Orientation & Mesh Preview", systemImage: "rotate.right")
                        Spacer()
                        HelpPopoverButton(
                            title: "Rotated Crystal & Initial Mesh Preview",
                            summary: "Optionally rotates the reference crystal lattice by an angle θ (or a discrete Coincident Site Lattice Σ angle under PBC) and previews the discrete finite-element triangulation.",
                            formulaOrTip: "• Click 'Preview Initial Mesh' at any time to inspect the discrete lattice before launching the C++ solver.",
                            docTopic: .grainBoundaries,
                            onOpenDocs: onOpenDocs
                        )
                    }) {
                        VStack(alignment: .leading, spacing: 10) {
                            Toggle(isOn: $config.useRotation) {
                                Text("Enable Rotated Lattice")
                                    .font(.caption.bold())
                            }
                            .toggleStyle(.checkbox)
                            
                            if config.useRotation {
                                if config.boundaryCondition == .fixed || config.geometryConfig.enabled || config.mode == .shift {
                                    VStack(alignment: .leading, spacing: 6) {
                                        Text(config.geometryConfig.enabled
                                             ? "Arbitrary Continuous Rotation (Finite Specimen in Geometry Studio):"
                                             : (config.mode == .shift ? "Arbitrary Continuous Rotation (Staircase BC):" : "Arbitrary Continuous Rotation (Fixed BC):"))
                                            .font(.caption2)
                                            .foregroundColor(.secondary)
                                        HStack {
                                            Text("Angle θ:")
                                                .font(.caption2.bold())
                                            Spacer()
                                            DoubleField(title: "0.0", value: $config.rotationAngle, width: 65, minValue: 0.0, maxValue: 360.0)
                                            Text("°").font(.caption2)
                                        }
                                        Slider(value: $config.rotationAngle, in: 0.0...360.0, step: 0.5)
                                        Text("The finite crystal block can be rotated to any continuous angle θ ∈ [0, 360°].")
                                            .font(.caption2)
                                            .foregroundColor(.secondary)
                                    }
                                } else {
                                    // Periodic BC: CSL Discrete Angles
                                    VStack(alignment: .leading, spacing: 8) {
                                        Text("Coincident Site Lattice (CSL) for PBC:")
                                            .font(.caption2)
                                            .foregroundColor(.secondary)
                                        
                                        // CSL Presets Picker
                                        let allowedCSL = CSLAngleOption.allowedAngles(for: config.latticeSymmetry)
                                        Picker("CSL Angle", selection: Binding(
                                            get: {
                                                allowedCSL.first(where: { $0.m == config.cslM && $0.n == config.cslN }) ?? allowedCSL[0]
                                            },
                                            set: { opt in
                                                config.cslM = opt.m
                                                config.cslN = opt.n
                                                config.rotationAngle = opt.theta_deg
                                                config.updateCSLSupercellAuto()
                                            }
                                        )) {
                                            ForEach(allowedCSL) { opt in
                                                Text(opt.displayName).tag(opt)
                                            }
                                        }
                                        .pickerStyle(.menu)
                                        .controlSize(.small)
                                        
                                        // Coprime (m, n) manual overrides
                                        HStack(spacing: 12) {
                                            HStack {
                                                Text("m:")
                                                    .font(.caption2.bold())
                                                IntField(title: "m", value: $config.cslM, width: 40)
                                                Stepper("", value: Binding(
                                                    get: { config.cslM },
                                                    set: { config.cslM = $0; config.updateCSLSupercellAuto() }
                                                ), in: -20...20)
                                                    .labelsHidden()
                                            }
                                            HStack {
                                                Text("n:")
                                                    .font(.caption2.bold())
                                                IntField(title: "n", value: $config.cslN, width: 40)
                                                Stepper("", value: Binding(
                                                    get: { config.cslN },
                                                    set: { config.cslN = $0; config.updateCSLSupercellAuto() }
                                                ), in: 0...20)
                                                    .labelsHidden()
                                            }
                                        }
                                        
                                        // Supercell Auto-scaling to Nx x Ny
                                        Toggle("Auto-scale Supercell to match \(config.nx)×\(config.ny)", isOn: $config.autoScaleSupercell)
                                            .font(.caption2)
                                            .onChange(of: config.autoScaleSupercell) { auto in
                                                if auto { config.updateCSLSupercellAuto() }
                                            }
                                        
                                        HStack {
                                            Text("Supercell: \(config.cslKx) × \(config.cslKy)")
                                                .font(.caption2.bold())
                                            Spacer()
                                            Text("~\(config.cslEstimatedAtoms) atoms")
                                                .font(.caption2)
                                                .foregroundColor(.accentColor)
                                        }
                                        
                                        if !config.autoScaleSupercell {
                                            // Manual Supercell Multipliers (Kx, Ky)
                                            HStack(spacing: 12) {
                                                HStack {
                                                    Text("Kx:")
                                                        .font(.caption2.bold())
                                                    IntField(title: "Kx", value: $config.cslKx, width: 40)
                                                    Stepper("", value: $config.cslKx, in: 1...100)
                                                        .labelsHidden()
                                                }
                                                HStack {
                                                    Text("Ky:")
                                                        .font(.caption2.bold())
                                                    IntField(title: "Ky", value: $config.cslKy, width: 40)
                                                    Stepper("", value: $config.cslKy, in: 1...100)
                                                        .labelsHidden()
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            
                            Button(action: {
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
                                displayTab = .initialMesh
                            }) {
                                HStack {
                                    if previewManager.isGeneratingPreview {
                                        ProgressView().scaleEffect(0.6).frame(width: 14, height: 14)
                                    } else {
                                        Image(systemName: "eye.fill")
                                    }
                                    Text("Preview Initial Mesh")
                                }
                                .frame(maxWidth: .infinity)
                            }
                            .buttonStyle(.borderedProminent)
                            .controlSize(.small)
                            .padding(.top, 2)
                        }
                        .frame(maxWidth: .infinity, alignment: .leading)
                        .padding(8)
                    }
                }
    }
    
}
