import SwiftUI
import AppKit

// MARK: - Right Inspector for Selected Outline Node

public struct StageInspectorView: View {
    @Binding var scheme: WorkflowScheme
    let selection: SchemeOutlineSelection
    @ObservedObject var runner: WorkflowRunner
    @ObservedObject var legacyConfig: SimulationConfig
    @ObservedObject var previewManager: StiffnessStudyManager
    let validationIssues: [StageValidationIssue]
    let onRevealRunFolder: () -> Void
    let onExportStitchedCSV: () -> Void
    let onOpenStiffnessTab: () -> Void
    let onOpenAcousticTab: () -> Void
    let onSwitchToFEMMesh: () -> Void

    @State private var expandedRuleIDs: Set<String> = []

    public var body: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 12) {
                switch selection {
                case .specimen:
                    specimenInspector
                case .stage(let id):
                    if let idx = scheme.stages.firstIndex(where: { $0.id == id }) {
                        stageInspector(index: idx)
                    } else {
                        Text("Select a stage or specimen from the left outline.")
                            .font(.caption)
                            .foregroundColor(AppTheme.textSecondary)
                    }
                case .results:
                    resultsInspector
                }
            }
            .padding(12)
        }
        .background(AppTheme.windowBackground)
    }

    // MARK: Specimen Inspector

    private var specimenInspector: some View {
        VStack(alignment: .leading, spacing: 12) {
            inspectorHeader(title: "Initial Specimen", subtitle: "Crystal, potential, microstructure & defaults", icon: "atom")

            issueBanners(validationIssues.filter { $0.stageID == nil })

            VStack(alignment: .leading, spacing: 8) {
                sectionTitle("Lattice & Potential")
                Picker("Lattice", selection: $scheme.specimen.latticeSymmetry) {
                    ForEach(LatticeSymmetry.allCases) { sym in
                        Text(sym.displayName).tag(sym)
                    }
                }
                .controlSize(.small)

                HStack {
                    intField("Nx", value: $scheme.specimen.nx, range: 4...2000)
                    intField("Ny", value: $scheme.specimen.ny, range: 4...2000)
                }

                Picker("Potential", selection: $scheme.specimen.potentialMode) {
                    ForEach(PotentialMode.allCases) { p in
                        Text(p.displayName).tag(p)
                    }
                }
                .controlSize(.small)

                if scheme.specimen.potentialMode == .zanzotto {
                    HStack {
                        doubleField("β", value: $scheme.specimen.beta)
                        doubleField("Bulk K", value: $scheme.specimen.bulkK)
                    }
                    HStack(spacing: 6) {
                        Button("Square (β=-0.25)") {
                            scheme.specimen.latticeSymmetry = .square
                            scheme.specimen.beta = -0.25
                        }
                        .buttonStyle(.bordered)
                        .controlSize(.mini)
                        Button("Triangular (β=4.0)") {
                            scheme.specimen.latticeSymmetry = .triangular
                            scheme.specimen.beta = 4.0
                        }
                        .buttonStyle(.bordered)
                        .controlSize(.mini)
                    }
                }
                if scheme.specimen.latticeSymmetry == .triangular && scheme.specimen.potentialMode != .zanzotto {
                    Toggle("Triangular Reference Frame", isOn: $scheme.specimen.triangularReference)
                        .controlSize(.small)
                }

                HStack(alignment: .bottom, spacing: 6) {
                    intField("Random Seed", value: $scheme.specimen.seed, range: 0...999_999)
                    Button {
                        scheme.specimen.seed = Int.random(in: 1...999_999)
                    } label: {
                        Label("Random", systemImage: "dice")
                    }
                    .controlSize(.small)
                    .help("Pick a random seed")
                }
            }
            .proCard()

            VStack(alignment: .leading, spacing: 8) {
                sectionTitle("Boundary Regime & Orientation")
                Picker("Base Regime", selection: $scheme.specimen.boundaryRegime) {
                    ForEach(SpecimenRegime.allCases) { r in
                        Label(r.title, systemImage: r.icon).tag(r)
                    }
                }
                .controlSize(.small)
                .onChange(of: scheme.specimen.boundaryRegime) { _, newRegime in
                    if newRegime == .periodic {
                        let micro = scheme.specimen.geometry.microstructure
                        let isPeriodicMicro = micro.isPeriodicVoronoi || micro.mode == .periodicDislocations
                        if scheme.specimen.geometry.enabled && !isPeriodicMicro {
                            scheme.specimen.geometry.enabled = false
                        }
                    }
                }

                if scheme.specimen.isPeriodicBase {
                    Text("Periodic torus (T²): all atoms free, loaded via box F_ext.")
                        .font(.caption2)
                        .foregroundColor(AppTheme.textSecondary)
                }

                Toggle("Custom Macroscopic Geometry", isOn: $scheme.specimen.geometry.enabled)
                    .controlSize(.small)
                    .onChange(of: scheme.specimen.geometry.enabled) { _, enabled in
                        let micro = scheme.specimen.geometry.microstructure
                        let isPeriodicMicro = micro.isPeriodicVoronoi || micro.mode == .periodicDislocations
                        if enabled && !isPeriodicMicro {
                            scheme.specimen.boundaryRegime = .finite
                        }
                    }

                if scheme.specimen.geometry.enabled {
                    Picker("Outer Shape", selection: $scheme.specimen.geometry.outer_shape) {
                        ForEach(OuterDomainShape.allCases) { sh in
                            Text(sh.displayName).tag(sh)
                        }
                    }
                    .controlSize(.small)

                    Picker("Microstructure", selection: $scheme.specimen.geometry.microstructure.mode) {
                        ForEach(MicrostructureModeModel.allCases) { m in
                            Text(m.displayName).tag(m)
                        }
                    }
                    .controlSize(.small)
                    .onChange(of: scheme.specimen.geometry.microstructure.mode) { _, newMode in
                        if newMode == .periodicDislocations {
                            scheme.specimen.boundaryRegime = .periodic
                        } else if scheme.specimen.geometry.enabled && (newMode == .singleCrystal || newMode == .bicrystal) {
                            scheme.specimen.boundaryRegime = .finite
                        }
                    }

                    if scheme.specimen.geometry.microstructure.mode == .bicrystal {
                        HStack {
                            doubleField("θ₁ (°)", value: $scheme.specimen.geometry.microstructure.theta1_deg)
                            doubleField("θ₂ (°)", value: $scheme.specimen.geometry.microstructure.theta2_deg)
                        }
                        doubleField("GB Angle (°)", value: $scheme.specimen.geometry.microstructure.gb_angle_deg)
                    } else if scheme.specimen.geometry.microstructure.mode == .voronoi {
                        intField("Grains", value: $scheme.specimen.geometry.microstructure.num_grains, range: 2...200)
                    }
                }

                Toggle("Rotate Lattice", isOn: $scheme.specimen.useRotation)
                    .controlSize(.small)
                if scheme.specimen.useRotation {
                    if scheme.specimen.isPeriodicBase {
                        let cslOptions = CSLAngleOption.allowedAngles(for: scheme.specimen.latticeSymmetry)
                        let selectedID = "\(scheme.specimen.cslM)_\(scheme.specimen.cslN)"
                        Picker("CSL Angle", selection: Binding(
                            get: { cslOptions.contains(where: { $0.id == selectedID }) ? selectedID : (cslOptions.first?.id ?? selectedID) },
                            set: { newID in
                                if let opt = cslOptions.first(where: { $0.id == newID }) {
                                    scheme.specimen.cslM = opt.m
                                    scheme.specimen.cslN = opt.n
                                    scheme.specimen.rotationAngle = opt.theta_deg
                                    updateSpecimenCSLSupercell()
                                }
                            }
                        )) {
                            ForEach(cslOptions) { opt in
                                Text(opt.displayName).tag(opt.id)
                            }
                        }
                        .controlSize(.small)

                        Toggle("Auto-scale Supercell", isOn: $scheme.specimen.autoScaleSupercell)
                            .controlSize(.small)
                            .onChange(of: scheme.specimen.autoScaleSupercell) { _, on in
                                if on { updateSpecimenCSLSupercell() }
                            }

                        if !scheme.specimen.autoScaleSupercell {
                            HStack {
                                intField("m", value: $scheme.specimen.cslM, range: 1...40)
                                intField("n", value: $scheme.specimen.cslN, range: 0...40)
                            }
                            HStack {
                                intField("kx", value: $scheme.specimen.cslKx, range: 1...40)
                                intField("ky", value: $scheme.specimen.cslKy, range: 1...40)
                            }
                        }
                        let activeOpt = cslOptions.first(where: { $0.m == scheme.specimen.cslM && $0.n == scheme.specimen.cslN }) ?? cslOptions.first
                        if let opt = activeOpt {
                            Text("≈ \(scheme.specimen.cslKx * scheme.specimen.cslKy * opt.atoms_cell) atoms (K = \(scheme.specimen.cslKx)×\(scheme.specimen.cslKy))")
                                .font(.caption2.monospaced())
                                .foregroundColor(AppTheme.textSecondary)
                        }
                    } else {
                        doubleField("Rotation (°)", value: $scheme.specimen.rotationAngle)
                    }
                }
            }
            .proCard()

            DisclosureGroup("Shape, Cutouts & Presets") {
                GeometryBuilderView(
                    config: legacyConfig,
                    previewManager: previewManager,
                    displayMode: .inspectorShapeAndCutouts,
                    onSwitchToCarvedMesh: onSwitchToFEMMesh
                )
                .padding(.top, 8)
            }
            .font(.system(size: 11.5, weight: .semibold))
            .proCard()

            DisclosureGroup("Microstructure & Grain Boundaries") {
                GeometryBuilderView(
                    config: legacyConfig,
                    previewManager: previewManager,
                    displayMode: .inspectorMicrostructure,
                    onSwitchToCarvedMesh: onSwitchToFEMMesh
                )
                .padding(.top, 8)
            }
            .font(.system(size: 11.5, weight: .semibold))
            .proCard()

            DisclosureGroup("Default Specimen Boundary Rules (\(scheme.specimen.geometry.boundary_rules.count))") {
                boundaryRulesEditor(rules: $scheme.specimen.geometry.boundary_rules)
                    .padding(.top, 8)
            }
            .font(.system(size: 11.5, weight: .semibold))
            .proCard()

            VStack(alignment: .leading, spacing: 8) {
                sectionTitle("Initial Checkpoint (Optional)")
                HStack(spacing: 6) {
                    TextField("Path to .chk file", text: $scheme.specimen.initialCheckpointPath)
                        .textFieldStyle(.roundedBorder)
                        .controlSize(.small)
                    Button("Browse…") { pickCheckpointFile() }
                        .controlSize(.small)
                }
                if !scheme.specimen.initialCheckpointPath.isEmpty {
                    Button("Clear Checkpoint") { scheme.specimen.initialCheckpointPath = "" }
                        .controlSize(.mini)
                        .foregroundColor(AppTheme.statusWarning)
                }
            }
            .proCard()

            DisclosureGroup("Solver & Output Defaults") {
                solverDefaultsEditor
                    .padding(.top, 8)
            }
            .font(.system(size: 11.5, weight: .semibold))
            .proCard()
        }
    }

    private var solverDefaultsEditor: some View {
        VStack(alignment: .leading, spacing: 8) {
            Picker("Preconditioner", selection: $scheme.solverDefaults.preconditioner) {
                ForEach(PreconditionerType.allCases) { p in
                    Text(p.displayName).tag(p)
                }
            }
            .controlSize(.small)

            doubleField("Grad Tol", value: $scheme.solverDefaults.gradTol)
            HStack {
                intField("Refresh N", value: $scheme.solverDefaults.precondRefreshEvery, range: 0...1000)
                intField("From Step", value: $scheme.solverDefaults.precondFromStep, range: 0...10000)
            }
            Picker("Eigen Solver", selection: $scheme.solverDefaults.eigenSolver) {
                ForEach(EigenSolverType.allCases) { e in
                    Text(e.displayName).tag(e)
                }
            }
            .controlSize(.small)
            HStack {
                intField("Eig Modes", value: $scheme.solverDefaults.eigModes, range: 1...20)
                intField("Eig Vectors", value: $scheme.solverDefaults.eigVectors, range: 0...10)
            }
            HStack {
                intField("OMP Threads", value: $scheme.solverDefaults.ompThreads, range: 1...128)
                intField("BLAS Threads", value: $scheme.solverDefaults.blasThreads, range: 1...128)
            }
            HStack {
                intField("Checkpoint / N", value: $scheme.solverDefaults.checkpointInterval, range: 0...10000)
                intField("VTK Every N", value: $scheme.solverDefaults.saveVTKEvery, range: 0...10000)
            }
            doubleField("Drop Threshold", value: $scheme.solverDefaults.stressDropThreshold)
            Toggle("Save Triangle Data", isOn: $scheme.solverDefaults.saveTriangleData).controlSize(.small)
            Toggle("Save Surgery VTK", isOn: $scheme.solverDefaults.saveSurgeryVTK).controlSize(.small)
            Toggle("Trace Avalanches", isOn: $scheme.solverDefaults.traceAvalanche).controlSize(.small)
            Toggle("Compact Disk Output", isOn: $scheme.solverDefaults.compactOutput).controlSize(.small)
            Divider()
            VStack(alignment: .leading, spacing: 4) {
                Text("Base Output Directory (Optional)")
                    .font(.system(size: 10, weight: .medium))
                    .foregroundColor(AppTheme.textSecondary)
                HStack(spacing: 6) {
                    TextField("Default: workflow_runs/", text: $scheme.solverDefaults.customBaseOutputDirectory)
                        .textFieldStyle(.roundedBorder)
                        .controlSize(.small)
                    Button("Browse…") { pickBaseOutputDirectory() }
                        .controlSize(.small)
                }
                if !scheme.solverDefaults.customBaseOutputDirectory.isEmpty {
                    Button("Reset to Default") { scheme.solverDefaults.customBaseOutputDirectory = "" }
                        .controlSize(.mini)
                        .foregroundColor(AppTheme.textSecondary)
                }
            }
        }
    }

    // MARK: Stage Inspector

    private func stageInspector(index idx: Int) -> some View {
        let stageID = scheme.stages[idx].id
        let stageIssues = validationIssues.filter { $0.stageID == stageID }

        return VStack(alignment: .leading, spacing: 12) {
            inspectorHeader(
                title: "Stage \(idx + 1): \(scheme.stages[idx].kind.displayTitle)",
                subtitle: scheme.stages[idx].name,
                icon: scheme.stages[idx].kind.icon
            )

            VStack(alignment: .leading, spacing: 8) {
                TextField("Stage Name", text: $scheme.stages[idx].name)
                    .textFieldStyle(.roundedBorder)
                    .controlSize(.small)
                Toggle("Stage Enabled", isOn: $scheme.stages[idx].isEnabled)
                    .controlSize(.small)
            }
            .proCard()

            issueBanners(stageIssues)

            stageKindEditor(index: idx)
                .id(stageID)

            if !scheme.stages[idx].kind.isAnalysisOnly {
                VStack(alignment: .leading, spacing: 6) {
                    sectionTitle("Snapshots & Output")
                    intField("Save VTK Every N Steps", value: $scheme.solverDefaults.saveVTKEvery, range: 0...10000)
                    HStack(spacing: 4) {
                        ForEach([0, 5, 10, 25], id: \.self) { preset in
                            let isActive = (scheme.solverDefaults.saveVTKEvery == preset)
                            Button {
                                scheme.solverDefaults.saveVTKEvery = preset
                            } label: {
                                Text(preset == 0 ? "Auto (0)" : "\(preset)")
                                    .font(.system(size: 10, weight: isActive ? .semibold : .regular, design: .monospaced))
                                    .padding(.horizontal, 8)
                                    .padding(.vertical, 3)
                                    .foregroundColor(isActive ? .white : AppTheme.textPrimary)
                                    .background(
                                        Capsule()
                                            .fill(isActive ? AppTheme.accent : AppTheme.elevatedSurface.opacity(0.6))
                                    )
                            }
                            .buttonStyle(.plain)
                        }
                        Spacer()
                    }
                    Text("0 = avalanches & final step only · applies across pipeline")
                        .font(.caption2)
                        .foregroundColor(AppTheme.textSecondary)
                }
                .proCard()
            }

            if idx > 0 || !scheme.specimen.initialCheckpointPath.isEmpty {
                stageHandoffCard(index: idx)
            }
        }
    }

    @ViewBuilder
    private func stageKindEditor(index idx: Int) -> some View {
        switch scheme.stages[idx].kind {
        case .equilibrateRelax(let cfg):
            relaxEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .equilibrateRelax(updated)
            }
        case .strainLoad(let cfg):
            strainEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .strainLoad(updated)
            }
        case .stressLoad(let cfg):
            stressEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .stressLoad(updated)
            }
        case .nanoindentation(let cfg):
            indenterEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .nanoindentation(updated)
            }
        case .staircaseShift(let cfg):
            shiftEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .staircaseShift(updated)
            }
        case .volterraPeierls(let cfg):
            volterraEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .volterraPeierls(updated)
            }
        case .geometrySurgery(let cfg):
            surgeryEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .geometrySurgery(updated)
            }
        case .gbEnergySweep(let cfg):
            gbSweepEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .gbEnergySweep(updated)
            }
        case .stiffnessSpectrum(let cfg):
            stiffnessEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .stiffnessSpectrum(updated)
            }
        case .acousticStudy(let cfg):
            acousticEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .acousticStudy(updated)
            }
        }
    }

    private func relaxEditor(cfg: RelaxStageConfig, onUpdate: @escaping (RelaxStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Equilibration Settings")
            Toggle("Zero-Stress PBC Relaxation", isOn: b.useZeroStressPBC).controlSize(.small)
            Toggle("Enable Adaptive Remeshing", isOn: b.enableRemeshing).controlSize(.small)
            intField("Max Remesh Passes", value: b.maxRemeshPasses, range: 1...50)
            Toggle("Custom Boundary Rules", isOn: b.useCustomBoundaryRules).controlSize(.small)
            if cfg.useCustomBoundaryRules {
                boundaryRulesEditor(rules: b.boundaryRules)
            }
        }
        .proCard()
    }

    private func strainEditor(cfg: StrainLoadStageConfig, onUpdate: @escaping (StrainLoadStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Strain Ramp Schedule")
            HStack {
                doubleField("α Start", value: b.alphaStart)
                doubleField("α End", value: b.alphaEnd)
            }
            HStack {
                doubleField("Step Δα", value: b.stepSize)
                doubleField("Noise", value: b.noiseLevel)
            }
            HStack {
                intField("Max Avalanches", value: b.maxAvalanches, range: 0...10000)
                intField("Eig Every N", value: b.eigEvery, range: 0...1000)
            }
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing).controlSize(.small)
            Toggle("Eigenvalues at Avalanches", isOn: b.eigAtAvalanche).controlSize(.small)

            Divider()
            sectionTitle("Boundary Conditions")
            Toggle("Override Specimen BCs", isOn: b.useCustomBCs).controlSize(.small)
            if cfg.useCustomBCs {
                Picker("Affine Mode", selection: b.affineMode) {
                    Text("Simple Shear X").tag("simple_shear_x")
                    Text("Uniaxial Y").tag("uniaxial_y")
                    Text("Uniaxial X").tag("uniaxial_x")
                    Text("Pure Bending").tag("bending")
                    Text("LEFM Crack K-Field (Mode I)").tag("k_field_mode1")
                    Text("LEFM Crack K-Field (Mode II)").tag("k_field_mode2")
                    Text("Combined Shear + Normal").tag("combined_shear_normal")
                }
                .controlSize(.small)

                if cfg.affineMode == "combined_shear_normal" {
                    doubleField("Normal / Shear Ratio", value: b.normalRatio)
                }

                DisclosureGroup("Explicit Boundary Rules (\(cfg.boundaryRules.count))") {
                    boundaryRulesEditor(rules: b.boundaryRules)
                        .padding(.top, 6)
                }
                .font(.caption.weight(.semibold))
            }
        }
        .proCard()
    }

    private func stressEditor(cfg: StressLoadStageConfig, onUpdate: @escaping (StressLoadStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Stress / Force Control")
            Toggle("Use Specimen Tractions / Dead Load", isOn: b.useSpecimenTractions).controlSize(.small)
            if !cfg.useSpecimenTractions {
                Picker("PBC Preset", selection: b.preset) {
                    Text("Nominal Shear (P₁₂)").tag("shear")
                    Text("Nominal Uniaxial Y (P₂₂)").tag("uniaxial_y")
                    Text("Nominal Uniaxial X (P₁₁)").tag("uniaxial_x")
                    Text("Cauchy Shear (σ_xy)").tag("cauchy_shear")
                    Text("Cauchy Uniaxial Y (σ_yy)").tag("cauchy_uniaxial_y")
                    Text("Cauchy Uniaxial X (σ_xx)").tag("cauchy_uniaxial_x")
                    Text("Shear + Zero Normal").tag("relax_normal")
                }
                .controlSize(.small)
                Toggle("Zero-Stress Relax First", isOn: b.relaxStressFirst).controlSize(.small)
                doubleField("Pre-Shear Strain", value: b.relaxStrain)
            } else {
                boundaryRulesEditor(rules: b.boundaryRules)
            }
            HStack {
                doubleField("σ Start", value: b.stressStart)
                doubleField("σ End", value: b.stressEnd)
            }
            HStack {
                doubleField("Step Δσ", value: b.stressStep)
                doubleField("Noise", value: b.noiseLevel)
            }
            intField("Eig Every N", value: b.eigEvery, range: 0...1000)
            Toggle("Eigenvalues at Avalanches", isOn: b.eigAtAvalanche).controlSize(.small)
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing).controlSize(.small)
        }
        .proCard()
    }

    private func shiftEditor(cfg: ShiftStageConfig, onUpdate: @escaping (ShiftStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Staircase Shift Protocol (--shift)")
            HStack {
                doubleField("Amplitude (a₀)", value: b.amplitude)
                doubleField("Step Δu (a₀)", value: b.stepSize)
            }
            Toggle("Perturb Initial Diagonal (-1e-7)", isOn: b.perturbMesh).controlSize(.small)
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing).controlSize(.small)
            Text("Estimated schedule: \(cfg.estimatedTotalSteps) steps")
                .font(.caption2.monospaced())
                .foregroundColor(AppTheme.textSecondary)
        }
        .proCard()
    }

    private func gbSweepEditor(cfg: GBSweepStageConfig, onUpdate: @escaping (GBSweepStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        let count = cfg.candidates(for: scheme.specimen.latticeSymmetry).count
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Bicrystal GB Energy Sweep γ_GB(Δθ)")
            Toggle("Continuous Sweep (Read–Shockley)", isOn: b.continuousMode).controlSize(.small)
            HStack {
                doubleField("θ Min (°)", value: b.thetaMinDeg)
                doubleField("θ Max (°)", value: b.thetaMaxDeg)
            }
            if cfg.continuousMode {
                doubleField("Step Δθ (°)", value: b.deltaThetaStepDeg)
                Toggle("Include Exact Low-Σ Cusps", isOn: b.includeExactCusps).controlSize(.small)
            } else {
                Toggle("Curated CSL Catalog Only", isOn: b.useCuratedCSLOnly).controlSize(.small)
            }
            Toggle("Auto Commensurate Box", isOn: b.autoCommensurateBox).controlSize(.small)
            Toggle("Auto-scan Parallel Shift δ_∥", isOn: b.autoScanGBShift).controlSize(.small)
            if cfg.autoScanGBShift {
                intField("Shift Scan Steps", value: b.gbShiftScanSteps, range: 3...51)
            }
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing).controlSize(.small)
            Text("\(count) misorientation candidates scheduled")
                .font(.caption2.monospaced())
                .foregroundColor(AppTheme.textSecondary)
        }
        .proCard()
    }

    private func indenterEditor(cfg: IndenterStageConfig, onUpdate: @escaping (IndenterStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Indenter Load / Scratch / Unload")
            Picker("Tip Shape", selection: b.shape) {
                ForEach(IndenterShapeModel.allCases) { sh in
                    Text(sh.displayName).tag(sh)
                }
            }
            .controlSize(.small)
            Picker("Contact Mode", selection: b.contactMode) {
                ForEach(IndenterContactModeModel.allCases) { cm in
                    Text(cm.displayName).tag(cm)
                }
            }
            .controlSize(.small)
            HStack {
                doubleField("Center cx", value: b.cx)
                doubleField("Radius (a₀)", value: b.radiusA0)
            }
            HStack {
                doubleField("Start Depth", value: b.startDepthA0)
                doubleField("End Depth", value: b.endDepthA0)
            }
            HStack {
                doubleField("Lateral Δx (a₀)", value: b.lateralStrokeA0)
                intField("Steps", value: b.steps, range: 1...500)
            }
            HStack {
                doubleField("Bottom Clamp", value: b.bottomClampThicknessA0)
                doubleField("Penalty k", value: b.penaltyStiffness)
            }
            if cfg.shape == .wedge {
                doubleField("Half-Angle (°)", value: b.wedgeHalfAngleDeg)
            }
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing).controlSize(.small)
            Toggle("Subsurface Cushion", isOn: b.cushionSubsurface).controlSize(.small)
        }
        .proCard()
    }

    private func volterraEditor(cfg: VolterraStageConfig, onUpdate: @escaping (VolterraStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Volterra Cylinder / Peierls Study")
            HStack {
                doubleField("R_free (a₀)", value: b.rFreeA0)
                Picker("Load Mode", selection: b.loadMode) {
                    ForEach(CylinderLoadMode.allCases) { m in
                        Text(m.displayName).tag(m)
                    }
                }
                .controlSize(.small)
            }
            if cfg.loadMode != .none {
                HStack {
                    doubleField("α Start", value: b.alphaStart)
                    doubleField("α End", value: b.alphaEnd)
                }
                HStack {
                    doubleField("Step", value: b.stepSize)
                    doubleField("Core Shift (b)", value: b.coreShiftB)
                }
                doubleField("Cycle Amp (b)", value: b.cycleAmplitudeB)
                HStack {
                    doubleField("σ_xx", value: b.cylinderSigmaXX)
                    doubleField("σ_yy", value: b.cylinderSigmaYY)
                }
                Toggle("Step Remesh", isOn: b.stepRemesh).controlSize(.small)
                Toggle("Average Stress Inside R_free", isOn: b.averageStress).controlSize(.small)
            } else if cfg.relaxMacroStress {
                HStack {
                    doubleField("Stress Tol", value: b.stressTol)
                    intField("Max Macro Iters", value: b.maxMacroIters, range: 1...200)
                }
            }
            Toggle("Export Full Mesh", isOn: b.exportFullMesh).controlSize(.small)
            Toggle("Relax Macro Stress", isOn: b.relaxMacroStress).controlSize(.small)
            Toggle("Enable Remeshing", isOn: b.enableRemeshing).controlSize(.small)
            HStack {
                intField("Core Eig Every N", value: b.eigEvery, range: 0...1000)
                Toggle("At Avalanches", isOn: b.eigAtAvalanche).controlSize(.small)
            }
            Toggle("Dislocation Dipole", isOn: b.dipoleEnabled).controlSize(.small)
            if cfg.dipoleEnabled {
                HStack {
                    intField("dx", value: b.dipoleDx, range: 1...200)
                    intField("dy", value: b.dipoleDy, range: 1...200)
                }
            }
        }
        .proCard()
    }

    private func surgeryEditor(cfg: SurgeryStageConfig, onUpdate: @escaping (SurgeryStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Mid-Pipeline Geometry Surgery")
            Picker("Outer Shape", selection: b.outerShape) {
                ForEach(OuterDomainShape.allCases) { sh in
                    Text(sh.displayName).tag(sh)
                }
            }
            .controlSize(.small)
            Picker("Cutout Type", selection: b.cutout.type) {
                ForEach(CutoutPrimitiveType.allCases) { ct in
                    Text(ct.displayName).tag(ct)
                }
            }
            .controlSize(.small)
            HStack {
                doubleField("cx", value: b.cutout.cx)
                doubleField("cy", value: b.cutout.cy)
            }
            HStack {
                doubleField("rx / w", value: b.cutout.rx)
                doubleField("ry / h", value: b.cutout.ry)
            }
            doubleField("angle (°)", value: b.cutout.rotation_deg)
            Toggle("Relax After Carving", isOn: b.relaxAfterCarve).controlSize(.small)
            Divider()
            boundaryRulesEditor(rules: b.boundaryRules)
        }
        .proCard()
    }

    private func stiffnessEditor(cfg: StiffnessStageConfig, onUpdate: @escaping (StiffnessStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Tangent Stiffness Eigenmodes")
            Toggle("Evaluate on Upstream Checkpoint", isOn: b.evaluateOnUpstreamCheckpoint).controlSize(.small)
            Toggle("Single α Snapshot", isOn: b.singleAlphaOnly).controlSize(.small)
            Toggle("Unique Levels Only", isOn: b.uniqueLevelsOnly).controlSize(.small)
            if !cfg.singleAlphaOnly && !cfg.evaluateOnUpstreamCheckpoint {
                HStack {
                    doubleField("α Min", value: b.alphaMin)
                    doubleField("α Max", value: b.alphaMax)
                }
                doubleField("Δα", value: b.dalpha)
            }
            Button("Open Standalone Stiffness Study") { onOpenStiffnessTab() }
                .controlSize(.small)
        }
        .proCard()
    }

    private func acousticEditor(cfg: AcousticStageConfig, onUpdate: @escaping (AcousticStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionTitle("Acoustic Stability Analysis")
            Picker("Path Type", selection: b.pathType) {
                Text("Simple Shear").tag("simple_shear")
                Text("Pure Shear").tag("pure_shear")
                Text("Rotated Shear").tag("rotated_shear")
                Text("Uniaxial").tag("uniaxial")
            }
            .controlSize(.small)
            HStack {
                doubleField("α Min", value: b.alphaMin)
                doubleField("α Max", value: b.alphaMax)
            }
            HStack {
                doubleField("Δα", value: b.dalpha)
                doubleField("Shear θ (°)", value: b.shearThetaDeg)
            }
            Toggle("Elastic Constants Only", isOn: b.onlyElasticConstants).controlSize(.small)
            Button("Open Standalone Acoustic Study") { onOpenAcousticTab() }
                .controlSize(.small)
        }
        .proCard()
    }

    private func stageHandoffCard(index idx: Int) -> some View {
        VStack(alignment: .leading, spacing: 7) {
            sectionTitle("Stage Handoff Policy")
            Toggle("Continue from Previous Checkpoint", isOn: $scheme.stages[idx].handoff.usePreviousCheckpoint)
                .controlSize(.small)
            if scheme.stages[idx].handoff.usePreviousCheckpoint {
                Toggle("Re-anchor Reference X₀ to Deformed State", isOn: $scheme.stages[idx].handoff.reanchorReference)
                    .controlSize(.small)
                Toggle("Reset Plastic Memory (Bauschinger Off)", isOn: $scheme.stages[idx].handoff.resetPlasticMemory)
                    .controlSize(.small)
            }
            Toggle("Save final.chk on Exit", isOn: $scheme.stages[idx].handoff.saveFinalCheckpoint)
                .controlSize(.small)
        }
        .proCard()
    }

    private func boundaryRulesEditor(rules: Binding<[BoundaryZoneRuleModel]>) -> some View {
        VStack(alignment: .leading, spacing: 6) {
            // 1-Click BC templates
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 4) {
                    bcTemplateButton("Simple Shear") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .affine, thickness_a0: 2.0, affine_mode: "simple_shear_x")
                        ]
                    }
                    bcTemplateButton("Uniaxial Y") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .affine, thickness_a0: 2.0, affine_mode: "uniaxial_y")
                        ]
                    }
                    bcTemplateButton("Pure Bending") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .outerPerimeter, kind: .affine, thickness_a0: 2.0, affine_mode: "bending", normal_ratio: 0.3)
                        ]
                    }
                    bcTemplateButton("LEFM Mode I") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .outerPerimeter, kind: .affine, thickness_a0: 2.0, affine_mode: "k_field_mode1", normal_ratio: 0.3)
                        ]
                    }
                    bcTemplateButton("Dead Load") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .traction, thickness_a0: 2.0, tx: 1.0, ty: 0.0)
                        ]
                    }
                }
            }

            ForEach(rules) { $rule in
                let isExpanded = expandedRuleIDs.contains(rule.id)
                VStack(alignment: .leading, spacing: 5) {
                    HStack(spacing: 5) {
                        Toggle("", isOn: $rule.enabled)
                            .labelsHidden()
                            .toggleStyle(.checkbox)
                            .controlSize(.mini)
                        Picker("", selection: $rule.region) {
                            ForEach(BoundaryRegionSelector.allCases) { reg in
                                Text(reg.rawValue).tag(reg)
                            }
                        }
                        .labelsHidden()
                        .controlSize(.mini)
                        Picker("", selection: $rule.kind) {
                            ForEach(BoundaryConditionKindModel.allCases) { k in
                                Text(k.shortBadge).tag(k)
                            }
                        }
                        .labelsHidden()
                        .controlSize(.mini)
                        Button {
                            if isExpanded { expandedRuleIDs.remove(rule.id) } else { expandedRuleIDs.insert(rule.id) }
                        } label: {
                            Image(systemName: isExpanded ? "chevron.down" : "slider.horizontal.3")
                                .font(.system(size: 10))
                        }
                        .buttonStyle(.borderless)
                        .help("Edit rule parameters")
                        Button {
                            rules.wrappedValue.removeAll { $0.id == rule.id }
                            expandedRuleIDs.remove(rule.id)
                        } label: {
                            Image(systemName: "minus.circle")
                                .foregroundColor(AppTheme.statusError)
                        }
                        .buttonStyle(.borderless)
                    }

                    if isExpanded {
                        VStack(alignment: .leading, spacing: 5) {
                            if rule.region == .customBox {
                                HStack {
                                    doubleField("x min", value: $rule.box_x_min)
                                    doubleField("x max", value: $rule.box_x_max)
                                }
                                HStack {
                                    doubleField("y min", value: $rule.box_y_min)
                                    doubleField("y max", value: $rule.box_y_max)
                                }
                            } else {
                                doubleField("Strip Thickness (a₀)", value: $rule.thickness_a0)
                            }

                            switch rule.kind {
                            case .fixed:
                                HStack {
                                    Toggle("Lock ux", isOn: $rule.lock_x).controlSize(.mini)
                                    Toggle("Lock uy", isOn: $rule.lock_y).controlSize(.mini)
                                }
                            case .prescribed:
                                HStack {
                                    Toggle("Lock ux", isOn: $rule.lock_x).controlSize(.mini)
                                    Toggle("Lock uy", isOn: $rule.lock_y).controlSize(.mini)
                                }
                                HStack {
                                    doubleField("ux / Ly", value: $rule.ux)
                                    doubleField("uy / Ly", value: $rule.uy)
                                }
                            case .traction:
                                Picker("Dead Load", selection: $rule.traction_mode) {
                                    Text("Cartesian t = α·(tx, ty)").tag("cartesian")
                                    Text("Pressure Pull (+α·n)").tag("radial_outward")
                                    Text("Pressure Push (−α·n)").tag("radial_inward")
                                    Text("Rim Shear (α·θ̂)").tag("circumferential_shear")
                                }
                                .controlSize(.mini)
                                if rule.traction_mode == "cartesian" {
                                    HStack {
                                        doubleField("tx", value: $rule.tx)
                                        doubleField("ty", value: $rule.ty)
                                    }
                                }
                            case .forceGrip:
                                HStack {
                                    doubleField("tx", value: $rule.tx)
                                    doubleField("ty", value: $rule.ty)
                                }
                                HStack {
                                    Toggle("Hold ux", isOn: $rule.lock_x).controlSize(.mini)
                                    Toggle("Hold uy", isOn: $rule.lock_y).controlSize(.mini)
                                }
                            case .affine:
                                Picker("Affine Mode", selection: $rule.affine_mode) {
                                    Text("Simple Shear X").tag("simple_shear_x")
                                    Text("Simple Shear Y").tag("simple_shear_y")
                                    Text("Uniaxial Y").tag("uniaxial_y")
                                    Text("Uniaxial X").tag("uniaxial_x")
                                    Text("Pure Shear").tag("pure_shear")
                                    Text("Radial Outward (+ε_r)").tag("radial_outward")
                                    Text("Radial Inward (−ε_r)").tag("radial_inward")
                                    Text("Circumferential Shear").tag("circumferential_shear")
                                    Text("Biaxial").tag("biaxial")
                                    Text("Torsion").tag("torsion")
                                    Text("Pure Bending").tag("bending")
                                    Text("LEFM Mode I").tag("k_field_mode1")
                                    Text("LEFM Mode II").tag("k_field_mode2")
                                    Text("Combined Shear+Normal").tag("combined_shear_normal")
                                }
                                .controlSize(.mini)
                                doubleField("Normal Ratio / ν", value: $rule.normal_ratio)
                            case .free, .rollerX, .rollerY:
                                EmptyView()
                            }
                        }
                        .padding(6)
                        .background(RoundedRectangle(cornerRadius: 5).fill(AppTheme.elevatedSurface.opacity(0.45)))
                    }
                }
            }
            Button {
                let r = BoundaryZoneRuleModel(region: .top, kind: .affine, thickness_a0: 2.0)
                rules.wrappedValue.append(r)
                expandedRuleIDs.insert(r.id)
            } label: {
                Label("Add Rule", systemImage: "plus.circle")
                    .font(.caption)
            }
            .buttonStyle(.borderless)
        }
    }

    private func bcTemplateButton(_ title: String, action: @escaping () -> Void) -> some View {
        Button(title, action: action)
            .buttonStyle(.bordered)
            .controlSize(.mini)
            .fixedSize()
    }

    // MARK: Results Inspector

    private var resultsInspector: some View {
        VStack(alignment: .leading, spacing: 12) {
            inspectorHeader(title: "Combined Results", subtitle: "Stitched telemetry & outputs", icon: "chart.xyaxis.line")

            VStack(alignment: .leading, spacing: 8) {
                sectionTitle("Output Actions")
                Button(action: onRevealRunFolder) {
                    Label("Reveal Run Folder in Finder", systemImage: "folder")
                        .frame(maxWidth: .infinity, alignment: .leading)
                }
                .controlSize(.small)
                .disabled(runner.runRootDirectory.isEmpty)

                Button(action: onExportStitchedCSV) {
                    Label("Export Stitched Curve CSV…", systemImage: "square.and.arrow.up")
                        .frame(maxWidth: .infinity, alignment: .leading)
                }
                .controlSize(.small)
                .disabled(runner.stitchedPoints.isEmpty)
            }
            .proCard()

            VStack(alignment: .leading, spacing: 6) {
                sectionTitle("Stage Execution Summary")
                if scheme.stages.isEmpty {
                    Text("No stages defined.")
                        .font(.caption)
                        .foregroundColor(AppTheme.textSecondary)
                } else {
                    ForEach(Array(scheme.stages.enumerated()), id: \.element.id) { idx, st in
                        let state = runner.stageStates[st.id] ?? .pending
                        HStack {
                            Circle().fill(state.color).frame(width: 7, height: 7)
                            Text("\(idx + 1). \(st.name)")
                                .font(.caption)
                                .lineLimit(1)
                            Spacer()
                            Text(state.statusLabel)
                                .font(.system(size: 10, design: .monospaced))
                                .foregroundColor(AppTheme.textSecondary)
                        }
                    }
                }
            }
            .proCard()
        }
    }

    // MARK: Small Helpers

    private func inspectorHeader(title: String, subtitle: String, icon: String) -> some View {
        HStack(spacing: 10) {
            Image(systemName: icon)
                .font(.system(size: 18, weight: .semibold))
                .foregroundColor(AppTheme.accent)
                .frame(width: 28, height: 28)
                .background(RoundedRectangle(cornerRadius: 7).fill(AppTheme.elevatedSurface.opacity(0.6)))
            VStack(alignment: .leading, spacing: 1) {
                Text(title)
                    .font(.system(size: 13, weight: .bold))
                    .foregroundColor(AppTheme.textPrimary)
                Text(subtitle)
                    .font(.system(size: 10.5))
                    .foregroundColor(AppTheme.textSecondary)
                    .lineLimit(1)
            }
            Spacer()
        }
    }

    private func sectionTitle(_ title: String) -> some View {
        Text(title.uppercased())
            .font(.system(size: 9.5, weight: .bold))
            .foregroundColor(AppTheme.textSecondary)
    }

    @ViewBuilder
    private func issueBanners(_ issues: [StageValidationIssue]) -> some View {
        ForEach(issues) { issue in
            HStack(alignment: .top, spacing: 6) {
                Image(systemName: issue.severity == .error ? "exclamationmark.octagon.fill" : "exclamationmark.triangle.fill")
                    .foregroundColor(issue.severity == .error ? AppTheme.statusError : AppTheme.statusWarning)
                    .font(.caption)
                VStack(alignment: .leading, spacing: 4) {
                    Text(issue.message)
                        .font(.caption.weight(.medium))
                        .foregroundColor(AppTheme.textPrimary)
                    if let hint = issue.suggestion {
                        Text(hint)
                            .font(.caption2)
                            .foregroundColor(AppTheme.textSecondary)
                    }
                    if let fix = issue.quickFix {
                        switch fix {
                        case .switchToFiniteSpecimen:
                            Button("Switch to Finite Specimen") {
                                scheme.specimen.boundaryRegime = .finite
                                scheme.specimen.geometry.enabled = true
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        case .enableSpecimenTractions(let sid):
                            Button("Enable Specimen Tractions") {
                                if let sIdx = scheme.stages.firstIndex(where: { $0.id == sid }),
                                   case .stressLoad(var cfg) = scheme.stages[sIdx].kind {
                                    cfg.useSpecimenTractions = true
                                    scheme.stages[sIdx].kind = .stressLoad(cfg)
                                }
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                    }
                }
            }
            .padding(8)
            .frame(maxWidth: .infinity, alignment: .leading)
            .background(
                RoundedRectangle(cornerRadius: 7)
                    .fill((issue.severity == .error ? AppTheme.statusError : AppTheme.statusWarning).opacity(0.12))
            )
        }
    }

    private func doubleField(_ label: String, value: Binding<Double>) -> some View {
        VStack(alignment: .leading, spacing: 2) {
            Text(label)
                .font(.system(size: 10, weight: .medium))
                .foregroundColor(AppTheme.textSecondary)
            DoubleField(title: "", value: value, width: nil)
                .controlSize(.small)
                .font(.system(size: 11, design: .monospaced))
        }
    }

    private func intField(_ label: String, value: Binding<Int>, range: ClosedRange<Int>) -> some View {
        VStack(alignment: .leading, spacing: 2) {
            Text(label)
                .font(.system(size: 10, weight: .medium))
                .foregroundColor(AppTheme.textSecondary)
            IntField(title: "", value: value, width: nil, minValue: range.lowerBound, maxValue: range.upperBound)
                .controlSize(.small)
                .font(.system(size: 11, design: .monospaced))
        }
    }

    private func pickCheckpointFile() {
        let panel = NSOpenPanel()
        panel.title = "Select Initial Checkpoint (.chk)"
        panel.canChooseFiles = true
        panel.canChooseDirectories = false
        panel.allowsMultipleSelection = false
        if panel.runModal() == .OK, let url = panel.url {
            scheme.specimen.initialCheckpointPath = url.path
        }
    }

    private func pickBaseOutputDirectory() {
        let panel = NSOpenPanel()
        panel.title = "Select Base Output Folder for Workflow Runs"
        panel.canChooseFiles = false
        panel.canChooseDirectories = true
        panel.canCreateDirectories = true
        panel.allowsMultipleSelection = false
        if panel.runModal() == .OK, let url = panel.url {
            scheme.solverDefaults.customBaseOutputDirectory = url.path
        }
    }

    private func updateSpecimenCSLSupercell() {
        guard scheme.specimen.autoScaleSupercell else { return }
        let allowed = CSLAngleOption.allowedAngles(for: scheme.specimen.latticeSymmetry)
        let opt = allowed.first(where: { $0.m == scheme.specimen.cslM && $0.n == scheme.specimen.cslN }) ?? allowed[0]
        scheme.specimen.cslKx = max(1, Int(round(Double(scheme.specimen.nx) / opt.Lx_ratio)))
        scheme.specimen.cslKy = max(1, Int(round(Double(scheme.specimen.ny) / opt.Ly_ratio)))
    }
}
