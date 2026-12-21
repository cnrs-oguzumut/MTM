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
    var onOpenDocs: ((DocumentationTopic) -> Void)? = nil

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
                sectionHeader(
                    "Lattice & Potential",
                    helpTitle: "Lattice & Interatomic Potential",
                    summary: "Defines the 2D Bravais crystal grid, the discrete number of unit cells along X and Y, and the energy density Φ(C) or pair potential V(r) governing atomic bonding.",
                    tip: "• Zanzotto β = −0.25 (square) or β = 4.0 (triangular).\n• Triangular PBC rounds odd Ny to an even row count.\n• Random Seed controls initial symmetry-breaking noise.",
                    topic: .parameterGlossary
                )
                Picker("Lattice", selection: $scheme.specimen.latticeSymmetry) {
                    ForEach(LatticeSymmetry.allCases) { sym in
                        Text(sym.displayName).tag(sym)
                    }
                }
                .controlSize(.small)
                .help("Crystal Bravais symmetry: Square (90° four-fold) or Triangular / Hexagonal (60° close-packed).")

                HStack {
                    intField("Nx", value: $scheme.specimen.nx, range: 4...2000, help: "Number of lattice unit cells along X. Each vertex is one discrete atom.")
                    intField("Ny", value: $scheme.specimen.ny, range: 4...2000, help: "Number of lattice unit cells along Y. Triangular PBC automatically rounds odd Ny to an even count for periodic stacking.")
                }

                Picker("Potential", selection: $scheme.specimen.potentialMode) {
                    ForEach(PotentialMode.allCases) { p in
                        Text(p.displayName).tag(p)
                    }
                }
                .controlSize(.small)
                .help("Constitutive energy law: continuum Cauchy–Born Zanzotto Φ(C) or discrete pair potentials (Lennard-Jones / Square Gaussian).")

                if scheme.specimen.potentialMode == .zanzotto {
                    HStack {
                        doubleField("β", value: $scheme.specimen.beta, help: "Zanzotto shear-anisotropy coefficient β (controls crystal well depth and yield stress; −0.25 for square, 4.0 for triangular).")
                        doubleField("Bulk K", value: $scheme.specimen.bulkK, help: "Bulk modulus penalty K controlling volumetric compressibility (det F ≈ 1 for large K).")
                    }
                    HStack(spacing: 6) {
                        Button("Square (β=-0.25)") {
                            scheme.specimen.latticeSymmetry = .square
                            scheme.specimen.beta = -0.25
                        }
                        .buttonStyle(.bordered)
                        .controlSize(.mini)
                        .help("Apply standard square-lattice Zanzotto preset (β = −0.25).")
                        Button("Triangular (β=4.0)") {
                            scheme.specimen.latticeSymmetry = .triangular
                            scheme.specimen.beta = 4.0
                        }
                        .buttonStyle(.bordered)
                        .controlSize(.mini)
                        .help("Apply standard triangular-lattice Zanzotto preset (β = 4.0).")
                    }
                }
                if scheme.specimen.latticeSymmetry == .triangular && scheme.specimen.potentialMode != .zanzotto {
                    Toggle("Triangular Reference Frame", isOn: $scheme.specimen.triangularReference)
                        .controlSize(.small)
                        .help("Build pair-potential bonds in the close-packed triangular reference configuration rather than a sheared square frame.")
                }

                HStack(alignment: .bottom, spacing: 6) {
                    intField("Random Seed", value: $scheme.specimen.seed, range: 0...999_999, help: "Deterministic RNG seed for initial atomic perturbation noise (when Noise > 0) and random microstructures. Same seed reproduces identical avalanches.")
                    Button {
                        scheme.specimen.seed = Int.random(in: 1...999_999)
                    } label: {
                        Label("Random", systemImage: "dice")
                    }
                    .controlSize(.small)
                    .help("Pick a new random seed (1–999,999).")
                }
            }
            .proCard()

            VStack(alignment: .leading, spacing: 8) {
                sectionHeader(
                    "Boundary Regime & Orientation",
                    helpTitle: "Boundary Regime, Shape & Orientation",
                    summary: "Chooses between an infinite periodic torus (PBC, no free surfaces) and a finite specimen with physical boundaries, cutouts, or crystal orientation.",
                    tip: "• Periodic (PBC): all atoms free; deformed via box gradient F_ext.\n• Finite: enables surface grips, notches, holes, and nanoindentation.\n• CSL Angles: commensurate periodic crystal rotations.",
                    topic: .geometryAndBCs
                )
                Picker("Base Regime", selection: $scheme.specimen.boundaryRegime) {
                    ForEach(SpecimenRegime.allCases) { r in
                        Label(r.title, systemImage: r.icon).tag(r)
                    }
                }
                .controlSize(.small)
                .help("Periodic Box (T²) eliminates free surfaces and drives the cell homogeneously. Finite Specimen allows clamped grips, dead loads, cutouts, and contact.")
                .onChange(of: scheme.specimen.boundaryRegime) { _, newRegime in
                    if newRegime == .periodic {
                        let micro = scheme.specimen.geometry.microstructure
                        if scheme.specimen.geometry.enabled && !micro.isPeriodic {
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
                    .help("Enable custom outer shapes, cutouts, bicrystals, Voronoi polycrystals, or seeded periodic dislocations (switches non-periodic shapes to Finite mode).")
                    .onChange(of: scheme.specimen.geometry.enabled) { _, enabled in
                        let micro = scheme.specimen.geometry.microstructure
                        if enabled && !micro.isPeriodic {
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
                    .help("Macroscopic outer silhouette carved from the discrete atomic lattice.")

                    Picker("Microstructure", selection: $scheme.specimen.geometry.microstructure.mode) {
                        ForEach(MicrostructureModeModel.allCases) { m in
                            Text(m.displayName).tag(m)
                        }
                    }
                    .controlSize(.small)
                    .help("Internal grain/defect layout: single crystal, bicrystal tilt GB, Voronoi polycrystal, periodic dislocation dipole array, or CSL subgrain network.")
                    .onChange(of: scheme.specimen.geometry.microstructure.mode) { _, newMode in
                        if newMode == .periodicDislocations || newMode == .subgrainNetwork {
                            scheme.specimen.boundaryRegime = .periodic
                        } else if scheme.specimen.geometry.enabled && (newMode == .singleCrystal || newMode == .bicrystal) {
                            scheme.specimen.boundaryRegime = .finite
                        }
                    }

                    if scheme.specimen.geometry.microstructure.mode == .bicrystal {
                        HStack {
                            doubleField("θ₁ (°)", value: $scheme.specimen.geometry.microstructure.theta1_deg, help: "Lattice orientation angle θ₁ of Grain 1 in degrees.")
                            doubleField("θ₂ (°)", value: $scheme.specimen.geometry.microstructure.theta2_deg, help: "Lattice orientation angle θ₂ of Grain 2 in degrees.")
                        }
                        doubleField("GB Angle (°)", value: $scheme.specimen.geometry.microstructure.gb_angle_deg, help: "Inclination angle of the planar grain boundary separating Grain 1 and Grain 2 (0° = vertical seam).")
                    } else if scheme.specimen.geometry.microstructure.mode == .voronoi {
                        intField("Grains", value: $scheme.specimen.geometry.microstructure.num_grains, range: 2...200, help: "Number of Voronoi grains filling the specimen.")
                    } else if scheme.specimen.geometry.microstructure.mode == .subgrainNetwork {
                        Toggle("Include Σ13 HAGB Frame (Fig. 1a)", isOn: $scheme.specimen.geometry.microstructure.subgrain_with_hagb)
                            .controlSize(.small)
                            .help("ON = Fig. 1a (Σ13 high-angle framing band around subgrain window). OFF = Fig. 1b (LAGB-only control with identical interior subgrains and patches).")
                        HStack {
                            intField("Hex Nx", value: $scheme.specimen.geometry.microstructure.subgrain_hex_nx, range: 1...20, help: "Number of hexagonal subgrain columns inside the central window.")
                            intField("Hex Ny", value: $scheme.specimen.geometry.microstructure.subgrain_hex_ny, range: 1...20, help: "Number of hexagonal subgrain rows inside the central window.")
                        }
                        HStack {
                            doubleField("Subgrain ±Δθ (°)", value: $scheme.specimen.geometry.microstructure.subgrain_misorientation_deg, help: "Random misorientation amplitude (±Δθ) of subgrains relative to the host Grain 2 orientation.")
                            intField("Patches / Sub", value: $scheme.specimen.geometry.microstructure.subgrain_interior_patches, range: 0...40, help: "Number of rotated circular interior dislocation patches seeded inside each subgrain.")
                        }
                        Text("Open 'Microstructure & Grain Boundaries' below for CSL (m, n), frame fractions, and patch geometry.")
                            .font(.caption2)
                            .foregroundColor(AppTheme.textSecondary)
                    }
                }

                Toggle("Rotate Lattice", isOn: $scheme.specimen.useRotation)
                    .controlSize(.small)
                    .help("Rotate the crystal orientation relative to the loading axes. Periodic mode restricts rotations to commensurate CSL angles.")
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
                        .help("Exact Coincident Site Lattice (CSL) angle that tiles seamlessly across periodic boundaries without seam mismatch.")

                        Toggle("Auto-scale Supercell", isOn: $scheme.specimen.autoScaleSupercell)
                            .controlSize(.small)
                            .help("Automatically choose integer CSL repetitions (kx, ky) so the supercell stays closest to your target Nx × Ny size.")
                            .onChange(of: scheme.specimen.autoScaleSupercell) { _, on in
                                if on { updateSpecimenCSLSupercell() }
                            }

                        if !scheme.specimen.autoScaleSupercell {
                            HStack {
                                intField("m", value: $scheme.specimen.cslM, range: 1...40, help: "First integer CSL generator index m (defines rotation vector (m, n)).")
                                intField("n", value: $scheme.specimen.cslN, range: 0...40, help: "Second integer CSL generator index n (defines rotation vector (m, n)).")
                            }
                            HStack {
                                intField("kx", value: $scheme.specimen.cslKx, range: 1...40, help: "Number of CSL repeat cells along X.")
                                intField("ky", value: $scheme.specimen.cslKy, range: 1...40, help: "Number of CSL repeat cells along Y.")
                            }
                        }
                        let activeOpt = cslOptions.first(where: { $0.m == scheme.specimen.cslM && $0.n == scheme.specimen.cslN }) ?? cslOptions.first
                        if let opt = activeOpt {
                            Text("≈ \(scheme.specimen.cslKx * scheme.specimen.cslKy * opt.atoms_cell) atoms (K = \(scheme.specimen.cslKx)×\(scheme.specimen.cslKy))")
                                .font(.caption2.monospaced())
                                .foregroundColor(AppTheme.textSecondary)
                        }
                    } else {
                        doubleField("Rotation (°)", value: $scheme.specimen.rotationAngle, help: "Arbitrary lattice rotation angle in degrees relative to the finite specimen axes.")
                    }
                }
            }
            .proCard()

            DisclosureGroup {
                GeometryBuilderView(
                    config: legacyConfig,
                    previewManager: previewManager,
                    displayMode: .inspectorShapeAndCutouts,
                    onSwitchToCarvedMesh: onSwitchToFEMMesh
                )
                .padding(.top, 8)
            } label: {
                HStack(spacing: 6) {
                    Text("Shape, Cutouts & Presets")
                        .font(.system(size: 11.5, weight: .semibold))
                    Spacer(minLength: 4)
                    HelpPopoverButton(
                        title: "Shape, Cutouts & Presets",
                        summary: "Carve holes, edge notches, cracks, dogbones, or disks out of the lattice using quick presets or custom cutout primitives.",
                        formulaOrTip: "• Switch to Blueprint in the center viewport to drag cutouts interactively.",
                        docTopic: .geometryAndBCs,
                        arrowEdge: .leading,
                        onOpenDocs: onOpenDocs
                    )
                }
            }
            .proCard()

            DisclosureGroup {
                GeometryBuilderView(
                    config: legacyConfig,
                    previewManager: previewManager,
                    displayMode: .inspectorMicrostructure,
                    onSwitchToCarvedMesh: onSwitchToFEMMesh
                )
                .padding(.top, 8)
            } label: {
                HStack(spacing: 6) {
                    Text("Microstructure & Grain Boundaries")
                        .font(.system(size: 11.5, weight: .semibold))
                    Spacer(minLength: 4)
                    HelpPopoverButton(
                        title: "Microstructure & Grain Boundaries",
                        summary: "Configure single crystals, symmetric/asymmetric tilt bicrystals, Voronoi polycrystals, or multi-plane periodic edge-dislocation arrays (2M active glide planes, net b = 0).",
                        formulaOrTip: "• Periodic dislocations automatically enforce --bc=periodic.\n• Bicrystals use CSL-aware seam gap & minimum atom distance.",
                        docTopic: .grainBoundariesCSL,
                        arrowEdge: .leading,
                        onOpenDocs: onOpenDocs
                    )
                }
            }
            .proCard()

            DisclosureGroup {
                boundaryRulesEditor(rules: $scheme.specimen.geometry.boundary_rules)
                    .padding(.top, 8)
            } label: {
                HStack(spacing: 6) {
                    Text("Default Specimen Boundary Rules (\(scheme.specimen.geometry.boundary_rules.count))")
                        .font(.system(size: 11.5, weight: .semibold))
                    Spacer(minLength: 4)
                    HelpPopoverButton(
                        title: "Default Specimen Boundary Rules",
                        summary: "Baseline surface grips, rollers, affine fields, or dead-load tractions attached to finite specimens. Individual stages can inherit or override these rules.",
                        formulaOrTip: "• Use 1-click templates (Simple Shear, Uniaxial Y, Bending, LEFM, Dead Load) as starting points.",
                        docTopic: .geometryAndBCs,
                        arrowEdge: .leading,
                        onOpenDocs: onOpenDocs
                    )
                }
            }
            .proCard()

            VStack(alignment: .leading, spacing: 8) {
                sectionHeader(
                    "Initial Checkpoint (Optional)",
                    helpTitle: "Starting from a Saved Checkpoint",
                    summary: "Load an existing binary .chk state (deformed positions, triangulation, reference X₀, and fixed-node masks) as the input to Stage 1 instead of generating a pristine lattice.",
                    tip: "• Leave blank to build a fresh crystal from Nx × Ny.\n• Stage 1 handoff settings control whether X₀ is re-anchored.",
                    topic: .workflowSchemes
                )
                HStack(spacing: 6) {
                    TextField("Path to .chk file", text: $scheme.specimen.initialCheckpointPath)
                        .textFieldStyle(.roundedBorder)
                        .controlSize(.small)
                        .help("Absolute path to a saved MTM checkpoint (.chk) file used as Stage 1's initial configuration.")
                    Button("Browse…") { pickCheckpointFile() }
                        .controlSize(.small)
                        .help("Choose a saved .chk checkpoint file from disk.")
                }
                if !scheme.specimen.initialCheckpointPath.isEmpty {
                    Button("Clear Checkpoint") { scheme.specimen.initialCheckpointPath = "" }
                        .controlSize(.mini)
                        .foregroundColor(AppTheme.statusWarning)
                        .help("Remove the initial checkpoint and start Stage 1 from a freshly generated lattice.")
                }
            }
            .proCard()

            DisclosureGroup {
                solverDefaultsEditor
                    .padding(.top, 8)
            } label: {
                HStack(spacing: 6) {
                    Text("Solver & Output Defaults")
                        .font(.system(size: 11.5, weight: .semibold))
                    Spacer(minLength: 4)
                    HelpPopoverButton(
                        title: "Solver, Eigenvalue & Output Defaults",
                        summary: "Global minimizer, preconditioner, eigensolver, threading, and disk-output options shared across all stages of the pipeline.",
                        formulaOrTip: "• 0=auto: Refresh adapts automatically; VTK writes avalanches & final step.\n• 0=off: Periodic checkpoints disabled.\n• Drop Threshold = relative Δσ/σ fraction (0.1 = 10%).",
                        docTopic: .solverAndEigenvalues,
                        arrowEdge: .leading,
                        onOpenDocs: onOpenDocs
                    )
                }
            }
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
            .help("Hessian preconditioning strategy for L-BFGS energy minimization. Stiffness (CHOLMOD) drastically speeds up large or soft meshes.")

            doubleField("Grad Tol", value: $scheme.solverDefaults.gradTol, help: "L-BFGS force-norm convergence tolerance (--precond-tol) when the preconditioner is active.")
            HStack {
                intField("Refresh N", value: $scheme.solverDefaults.precondRefreshEvery, range: 0...1000, hint: "0=auto", help: "Re-factorize the stiffness preconditioner every N minimization iterations (--precond-refresh). 0 = adaptive refresh (recommended).")
                intField("From Step", value: $scheme.solverDefaults.precondFromStep, range: 0...10000, hint: "0=step 0", help: "First loading step at which preconditioning activates (--precond-from-step). 0 = active from step 0.")
            }
            Picker("Eigen Solver", selection: $scheme.solverDefaults.eigenSolver) {
                ForEach(EigenSolverType.allCases) { e in
                    Text(e.displayName).tag(e)
                }
            }
            .controlSize(.small)
            .help("Sparse eigensolver backend used to compute the lowest tangent stiffness eigenvalues λ₁, λ₂,… (--eig-solver).")
            HStack {
                intField("Eig Modes", value: $scheme.solverDefaults.eigModes, range: 1...20, help: "Number of lowest stiffness eigenvalues requested per solve (--eig-modes).")
                intField("Eig Vectors", value: $scheme.solverDefaults.eigVectors, range: 0...10, help: "Number of lowest eigenvectors exported as soft-mode VTK overlays (--eig-vectors). 0 = eigenvalues only.")
            }
            HStack {
                intField("OMP Threads", value: $scheme.solverDefaults.ompThreads, range: 1...128, help: "OpenMP threads used by parallel FEM energy, force, and assembly loops (OMP_NUM_THREADS).")
                intField("BLAS Threads", value: $scheme.solverDefaults.blasThreads, range: 1...128, help: "BLAS / CHOLMOD threads for sparse factorizations (OPENBLAS_NUM_THREADS).")
            }
            HStack {
                intField("Checkpoint / N", value: $scheme.solverDefaults.checkpointInterval, range: 0...10000, hint: "0=off", help: "Save a restartable binary checkpoint every N loading steps (--checkpoint-interval). 0 = disable periodic checkpoints (final.chk can still save via Stage Handoff).")
                intField("VTK Every N", value: $scheme.solverDefaults.saveVTKEvery, range: 0...10000, hint: "0=auto", help: "Write deformed mesh VTK snapshots every N steps (--save-vtk-every). 0 = avalanches & final step only.")
            }
            doubleField("Drop Threshold", value: $scheme.solverDefaults.stressDropThreshold, help: "Relative stress drop fraction Δσ/σ that flags a plastic avalanche (--stress-drop-threshold). Example: 0.1 = 10% drop.")
            Toggle("Save Triangle Data", isOn: $scheme.solverDefaults.saveTriangleData)
                .controlSize(.small)
                .help("Write legacy per-triangle CSV tables (--save-triangle-data). Large on big meshes; keep off unless needed.")
            Toggle("Save Surgery VTK", isOn: $scheme.solverDefaults.saveSurgeryVTK)
                .controlSize(.small)
                .help("Write extra VTK frames before/after each Delaunay topological remesh event (--save-surgery-vtk=1).")
            Toggle("Trace Avalanches", isOn: $scheme.solverDefaults.traceAvalanche)
                .controlSize(.small)
                .help("Print detailed inner L-BFGS and remesh diagnostics during stress-drop avalanches (--trace-avalanche=1).")
            Toggle("Compact Disk Output", isOn: $scheme.solverDefaults.compactOutput)
                .controlSize(.small)
                .help("Suppress periodic/avalanche VTKs, triangle data, and intermediate checkpoints (--compact-output=1) to save disk space in large sweeps.")
            Divider()
            VStack(alignment: .leading, spacing: 4) {
                Text("Base Output Directory (Optional)")
                    .font(.system(size: 10, weight: .medium))
                    .foregroundColor(AppTheme.textSecondary)
                HStack(spacing: 6) {
                    TextField("Default: workflow_runs/", text: $scheme.solverDefaults.customBaseOutputDirectory)
                        .textFieldStyle(.roundedBorder)
                        .controlSize(.small)
                        .help("Custom parent folder where timestamped run directories are created. Leave blank to use workflow_runs/.")
                    Button("Browse…") { pickBaseOutputDirectory() }
                        .controlSize(.small)
                        .help("Pick a custom parent folder for simulation outputs.")
                }
                if !scheme.solverDefaults.customBaseOutputDirectory.isEmpty {
                    Button("Reset to Default") { scheme.solverDefaults.customBaseOutputDirectory = "" }
                        .controlSize(.mini)
                        .foregroundColor(AppTheme.textSecondary)
                        .help("Revert output storage back to workflow_runs/.")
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
                    .help("Custom label shown in the pipeline outline and stitched results legend.")
                Toggle("Stage Enabled", isOn: $scheme.stages[idx].isEnabled)
                    .controlSize(.small)
                    .help("Disable to skip this stage during execution without deleting it from the pipeline.")
            }
            .proCard()

            issueBanners(stageIssues)

            stageKindEditor(index: idx)
                .id(stageID)

            if !scheme.stages[idx].kind.isAnalysisOnly && !isThermalAnnealStage(scheme.stages[idx].kind) {
                VStack(alignment: .leading, spacing: 6) {
                    sectionHeader(
                        "Snapshots & Output",
                        helpTitle: "VTK Snapshot Frequency",
                        summary: "Controls how often full deformed mesh snapshots (.vtk) are saved for playback in Curve + VTK and ParaView. This setting applies across the whole pipeline.",
                        tip: "• Auto (0): saves only avalanche & final-step frames (small disk usage).\n• 5 / 10 / 25: saves periodic frames plus avalanches & final step.",
                        topic: .solverAndEigenvalues
                    )
                    intField("Save VTK Every N Steps", value: $scheme.solverDefaults.saveVTKEvery, range: 0...10000, hint: "0=auto", help: "Write a VTK mesh snapshot every N loading steps (--save-vtk-every). 0 = save only avalanches & final step.")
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
                            .help(preset == 0 ? "Save VTK only at avalanches and the final step." : "Save a VTK snapshot every \(preset) loading steps (plus avalanches & final step).")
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
        case .thermalAnneal(let cfg):
            thermalAnnealEditor(cfg: cfg) { updated in
                scheme.stages[idx].kind = .thermalAnneal(updated)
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
            sectionHeader(
                "Equilibration Settings",
                helpTitle: "Equilibration / Relaxation Stage",
                summary: "Minimizes internal energy at zero applied load (α = 0) before loading begins—essential for bicrystals, Voronoi polycrystals, cutouts, and seeded dislocation arrays.",
                tip: "• Zero-Stress PBC relaxes the simulation box matrix alongside atoms.\n• Max Remesh Passes caps repeated Delaunay flip + re-relax cycles.",
                topic: .workflowSchemes
            )
            Toggle("Zero-Stress PBC Relaxation", isOn: b.useZeroStressPBC)
                .controlSize(.small)
                .help("Relax periodic cell dimensions (box F) together with atomic positions to eliminate residual Cauchy stress at α = 0.")
            Toggle("Enable Adaptive Remeshing", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Allow Delaunay edge flips (topological surgery) while relaxing defects and grain boundaries.")
            intField("Max Remesh Passes", value: b.maxRemeshPasses, range: 1...50, help: "Maximum number of sequential Delaunay remesh + re-equilibration passes allowed during relaxation.")
            Toggle("Custom Boundary Rules", isOn: b.useCustomBoundaryRules)
                .controlSize(.small)
                .help("Override the specimen's default boundary rules with relaxation-specific grips/rollers (e.g. hold bottom, free top).")
            if cfg.useCustomBoundaryRules {
                boundaryRulesEditor(rules: b.boundaryRules)
            }
        }
        .proCard()
    }

    private func strainEditor(cfg: StrainLoadStageConfig, onUpdate: @escaping (StrainLoadStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Strain Ramp Schedule",
                helpTitle: "Strain-Controlled Loading Schedule",
                summary: "Steps the macroscopic deformation parameter α from α Start to α End in increments of Step Δα, minimizing energy after each step.",
                tip: "• Max Avalanches: 0 = unlimited (run full α range).\n• Eig Every N: 0 = off (periodic λ₁ solves can be slow on large meshes).\n• Noise: 0 = off (random initial atomic jitter in a₀).",
                topic: .workflowSchemes
            )
            HStack {
                doubleField("α Start", value: b.alphaStart, help: "Starting load parameter α (strain or displacement multiplier). May be positive, zero, or negative.")
                doubleField("α End", value: b.alphaEnd, help: "Target final load parameter α. Set α End < α Start for unloading or reverse (Bauschinger) shear.")
            }
            HStack {
                doubleField("Step Δα", value: b.stepSize, help: "Step magnitude between consecutive equilibrium solves (direction is inferred from α Start → α End). Smaller values resolve sharper avalanches.")
                doubleField("Noise", value: b.noiseLevel, hint: "0=off", help: "Amplitude (in a₀) of initial random atomic perturbation (--noise-level) to break crystal symmetry before loading. 0 = perfectly ordered start.")
            }
            HStack {
                intField("Max Avalanches", value: b.maxAvalanches, range: 0...10000, hint: "0=∞", help: "Stop this stage early after N plastic stress-drop avalanches (--max-avalanches). 0 = no limit (run to α End).")
                intField("Eig Every N", value: b.eigEvery, range: 0...1000, hint: "0=off", help: "Compute lowest tangent stiffness eigenvalues λ₁, λ₂ every N loading steps (--eig-every). Expensive on large grids; 0 = disabled.")
            }
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Enable Delaunay edge flips (topological surgery) for plastic slip and dislocation nucleation. Turn off for purely elastic response.")
            Toggle("Eigenvalues at Avalanches", isOn: b.eigAtAvalanche)
                .controlSize(.small)
                .help("Run a stiffness eigenvalue solve immediately when a stress-drop avalanche is detected (--eig-at-avalanche=1).")

            Divider()
            thermalAssistDisclosure(
                stepsPerLoad: b.langevinStepsPerLoad,
                kBT: b.langevinKBT,
                dt: b.langevinDt,
                precond: b.langevinPreconditioner,
                useMALA: b.langevinUseMALA,
                remeshEvery: b.langevinRemeshEvery
            )

            Divider()
            sectionHeader(
                "Boundary Conditions",
                helpTitle: "Stage Boundary Condition Override",
                summary: "By default, this stage inherits the Initial Specimen's regime (PBC or finite rules). Enable Override to apply a stage-specific affine field (bending, K-field, uniaxial) or custom grip rules.",
                tip: "• Useful for chaining e.g. PBC shear → finite bending or tension.",
                topic: .boundaryConditionsIndenter
            )
            Toggle("Override Specimen BCs", isOn: b.useCustomBCs)
                .controlSize(.small)
                .help("Replace the specimen's default loading BCs for this stage only (e.g. switch to Pure Bending, Uniaxial Y, or LEFM K-Field).")
            if cfg.useCustomBCs {
                if cfg.boundaryRules.isEmpty {
                    Picker("Affine Mode", selection: b.affineMode) {
                        Text("Simple Shear X").tag("simple_shear_x")
                        Text("Uniaxial Y").tag("uniaxial_y")
                        Text("Uniaxial X").tag("uniaxial_x")
                        Text("Pure Bending (Finite Arc)").tag("bending_finite")
                        Text("Pure Bending (Small-Strain)").tag("bending")
                        Text("LEFM Crack K-Field (Mode I)").tag("k_field_mode1")
                        Text("LEFM Crack K-Field (Mode II)").tag("k_field_mode2")
                        Text("Combined Shear + Normal").tag("combined_shear_normal")
                    }
                    .controlSize(.small)
                    .help("Quick macroscopic displacement gradient shortcut used when Explicit Boundary Rules is empty.")

                    if cfg.affineMode == "combined_shear_normal" {
                        doubleField("Normal / Shear Ratio", value: b.normalRatio, help: "Ratio of normal strain ε_yy to shear strain γ_xy for combined shear + normal loading.")
                    }

                    DisclosureGroup("Explicit Boundary Rules (0)") {
                        boundaryRulesEditor(rules: b.boundaryRules)
                            .padding(.top, 6)
                    }
                    .font(.caption.weight(.semibold))
                } else {
                    HStack(spacing: 6) {
                        Text("Using \(cfg.boundaryRules.count) explicit boundary \(cfg.boundaryRules.count == 1 ? "rule" : "rules")")
                            .font(.caption.weight(.semibold))
                            .foregroundColor(AppTheme.textSecondary)
                        Spacer()
                        Button("Clear") {
                            var updated = cfg
                            updated.boundaryRules.removeAll()
                            onUpdate(updated)
                        }
                        .buttonStyle(.borderless)
                        .controlSize(.mini)
                        .foregroundColor(AppTheme.accent)
                        .help("Remove all explicit boundary rules and revert to the quick Affine Mode shortcut.")
                    }
                    boundaryRulesEditor(rules: b.boundaryRules)
                }
            }
        }
        .proCard()
    }

    private func stressEditor(cfg: StressLoadStageConfig, onUpdate: @escaping (StressLoadStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Stress / Force Control",
                helpTitle: "Stress- & Dead-Load Control",
                summary: "Controls applied stress σ (or first Piola–Kirchhoff nominal stress P) instead of displacement α. Supports both periodic stress servos and finite dead-load tractions / rigid force grips.",
                tip: "• PBC mode relaxes the periodic cell to match target stress.\n• Dead Load keeps surface atoms free while pulling with t = α·t₀.\n• Eig Every N: 0 = off.",
                topic: .boundaryConditionsIndenter
            )
            Toggle("Use Specimen Tractions / Dead Load", isOn: b.useSpecimenTractions)
                .controlSize(.small)
                .help("Use finite-specimen dead-load traction or rigid force-grip boundary rules instead of a periodic box stress servo.")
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
                .help("Periodic cell stress component controlled by the stress servo (nominal P vs true Cauchy σ, or shear with traction-free normal).")
                Toggle("Zero-Stress Relax First", isOn: b.relaxStressFirst)
                    .controlSize(.small)
                    .help("Relax the periodic cell to zero stress before ramping the target stress component.")
                doubleField("Pre-Shear Strain", value: b.relaxStrain, help: "Optional shear strain offset applied during initial stress relaxation (--relax-strain).")
            } else {
                boundaryRulesEditor(rules: b.boundaryRules)
            }
            HStack {
                doubleField("σ Start", value: b.stressStart, help: "Starting applied nominal/Cauchy stress value.")
                doubleField("σ End", value: b.stressEnd, help: "Target ending applied stress value.")
            }
            HStack {
                doubleField("Step Δσ", value: b.stressStep, help: "Stress increment magnitude per step.")
                doubleField("Noise", value: b.noiseLevel, hint: "0=off", help: "Amplitude (in a₀) of initial random atomic perturbation (--noise-level). 0 = off.")
            }
            intField("Eig Every N", value: b.eigEvery, range: 0...1000, hint: "0=off", help: "Compute lowest tangent stiffness eigenvalues every N stress steps (--eig-every). 0 = disabled.")
            Toggle("Eigenvalues at Avalanches", isOn: b.eigAtAvalanche)
                .controlSize(.small)
                .help("Run a stiffness eigenvalue solve whenever a stress-drop or strain-burst avalanche occurs (--eig-at-avalanche=1).")
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Allow Delaunay edge flips (topological surgery) for plastic yielding under stress control.")

            Divider()
            thermalAssistDisclosure(
                stepsPerLoad: b.langevinStepsPerLoad,
                kBT: b.langevinKBT,
                dt: b.langevinDt,
                precond: b.langevinPreconditioner,
                useMALA: b.langevinUseMALA,
                remeshEvery: b.langevinRemeshEvery
            )
        }
        .proCard()
    }

    private func isThermalAnnealStage(_ kind: WorkflowStageKind) -> Bool {
        if case .thermalAnneal = kind { return true }
        return false
    }

    private func thermalAssistDisclosure(
        stepsPerLoad: Binding<Int>,
        kBT: Binding<Double>,
        dt: Binding<Double>,
        precond: Binding<LangevinPrecondMode>,
        useMALA: Binding<Bool>,
        remeshEvery: Binding<Int>
    ) -> some View {
        DisclosureGroup {
            VStack(alignment: .leading, spacing: 6) {
                intField("Steps / Load", value: stepsPerLoad, range: 0...50_000, hint: "0=off", help: "Run N overdamped Langevin thermal steps after each mechanical load increment (--langevin-steps-per-load). 0 = purely athermal quasistatic loading.")
                if stepsPerLoad.wrappedValue > 0 {
                    HStack {
                        doubleField("k_B T", value: kBT, help: "Reduced thermal energy k_B T during each operator-split Langevin burst.")
                        doubleField("Step Δτ", value: dt, help: "Overdamped Langevin time step Δτ for the thermal burst.")
                    }
                    Picker("Mobility", selection: precond) {
                        ForEach(LangevinPrecondMode.allCases) { p in
                            Text(p.displayName).tag(p)
                        }
                    }
                    .controlSize(.small)
                    .help("Laplacian mobility accelerates collective dislocation/GB motion while preserving the exact Boltzmann distribution.")
                    HStack {
                        intField("Lawson Flip / N", value: remeshEvery, range: 0...1000, hint: "0=off", help: "In-place periodic Lawson edge-flip check cadence inside the burst.")
                        Toggle("Exact MALA", isOn: useMALA)
                            .controlSize(.small)
                            .help("Enable Metropolis-Hastings acceptance correction during thermal bursts.")
                    }
                }
            }
            .padding(.top, 6)
        } label: {
            HStack(spacing: 6) {
                Label("Thermal Assist (Langevin Burst)", systemImage: "flame")
                    .font(.caption.weight(.semibold))
                Spacer()
                if stepsPerLoad.wrappedValue > 0 {
                    Text("\(stepsPerLoad.wrappedValue)/load · kBT=\(DoubleField.formatDecimal(kBT.wrappedValue))")
                        .font(.system(size: 9.5, weight: .semibold, design: .monospaced))
                        .foregroundColor(Color.orange)
                }
            }
        }
    }

    private func thermalAnnealEditor(cfg: LangevinAnnealStageConfig, onUpdate: @escaping (LangevinAnnealStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Overdamped Langevin Annealing",
                helpTitle: "Overdamped Langevin Dynamics (PBC)",
                summary: "Integrates thermally activated microstructure evolution (climb, annihilation, subgrain recovery, grain growth) on the periodic torus T² using exact FDT noise and optional Laplacian preconditioning.",
                tip: "• Total time τ = Steps × Δτ.\n• Triangular Zanzotto needs β ≥ 3.5 (or LJ Mode 1) so the crystal stays triangular.\n• Quenched VTKs apply an L-BFGS deep-copy quench before logging so defects stand out cleanly.",
                topic: .thermalLangevin
            )
            HStack {
                doubleField("k_B T", value: b.kBT, help: "Reduced thermal energy k_B T (--kbt). Use 0.02–0.05 for dislocation recovery, 0.05–0.08 for grain boundary migration, 0 for pure gradient flow.")
                doubleField("Step Δτ", value: b.dt, help: "Overdamped Langevin integration step Δτ (--langevin-dt). Typical: 0.002 (unadjusted) or 0.00025–0.0005 (MALA).")
            }
            HStack(spacing: 4) {
                Text("T presets:")
                    .font(.system(size: 9.5, weight: .medium))
                    .foregroundColor(AppTheme.textSecondary)
                ForEach([0.02, 0.05, 0.08, 0.12], id: \.self) { tVal in
                    let active = abs(cfg.kBT - tVal) < 1e-6
                    Button {
                        var copy = cfg
                        copy.kBT = tVal
                        onUpdate(copy)
                    } label: {
                        Text(DoubleField.formatDecimal(tVal))
                            .font(.system(size: 9.5, weight: active ? .semibold : .regular, design: .monospaced))
                            .padding(.horizontal, 6)
                            .padding(.vertical, 2.5)
                            .foregroundColor(active ? .white : AppTheme.textPrimary)
                            .background(Capsule().fill(active ? Color.orange : AppTheme.elevatedSurface.opacity(0.6)))
                    }
                    .buttonStyle(.plain)
                }
                Spacer()
            }
            intField("Total Steps", value: b.numSteps, range: 0...2_000_000, help: "Number of overdamped Langevin steps to execute (--langevin-steps).")
            Text(String(format: "Total dimensionless time τ = %.3f", locale: Locale(identifier: "en_US_POSIX"), cfg.estimatedTau))
                .font(.caption2.monospaced())
                .foregroundColor(AppTheme.textSecondary)

            Divider()
            Picker("Mobility Preconditioner", selection: b.preconditioner) {
                ForEach(LangevinPrecondMode.allCases) { p in
                    Text(p.displayName).tag(p)
                }
            }
            .controlSize(.small)
            .help("Laplacian mobility M = d̄(L + λI)⁻¹ speeds up collective elastic relaxation by ~8× while preserving exact FDT.")
            if cfg.preconditioner == .laplacian {
                doubleField("Shift λ_rel", value: b.precondShiftRel, help: "Relative Tikhonov regularization shift for the Laplacian mobility matrix (--langevin-shift).")
            }
            Toggle("Exact MALA Acceptance", isOn: b.useMALA)
                .controlSize(.small)
                .help("Metropolis-Adjusted Langevin Algorithm (--langevin-mala=1) removes time-step bias; use small Δτ (≤ 0.0005).")

            Divider()
            Toggle("Adaptive Remeshing (Lawson + CGAL)", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Enable in-place periodic Lawson edge flips and periodic full CGAL Delaunay synchronization during annealing.")
            HStack {
                intField("Lawson Flip / N", value: b.remeshCheckEvery, range: 0...10_000, hint: "0=off", help: "Fast O(N) in-place periodic Lawson edge-flip check cadence (--langevin-remesh-every).")
                intField("CGAL Sync / N", value: b.fullRemeshEvery, range: 0...100_000, hint: "0=off", help: "Full CGAL Delaunay re-triangulation cadence (--langevin-full-remesh-every).")
            }
            intField("Pre-Relax Passes", value: b.preRelaxPasses, range: 0...50, hint: "0=off", help: "Athermal L-BFGS + remesh passes run before step 0 (--langevin-pre-relax). Set 0 when resuming a pre-deformed checkpoint.")

            Divider()
            HStack {
                intField("Log Every N", value: b.logEvery, range: 1...100_000, help: "Append one row to langevin_log.csv every N steps (--langevin-log-every).")
                intField("VTK Every N", value: b.saveVTKEvery, range: 0...200_000, hint: "0=end", help: "Write vtk_output/configuration_XXXXX.vtk every N steps (--langevin-vtk-every). 0 = step 0 & final step only.")
            }
            HStack(spacing: 4) {
                ForEach([0, 100, 250, 500, 1000], id: \.self) { preset in
                    let isActive = (cfg.saveVTKEvery == preset)
                    Button {
                        var copy = cfg
                        copy.saveVTKEvery = preset
                        onUpdate(copy)
                    } label: {
                        Text(preset == 0 ? "End (0)" : "\(preset)")
                            .font(.system(size: 9.5, weight: isActive ? .semibold : .regular, design: .monospaced))
                            .padding(.horizontal, 6)
                            .padding(.vertical, 2.5)
                            .foregroundColor(isActive ? .white : AppTheme.textPrimary)
                            .background(Capsule().fill(isActive ? AppTheme.accent : AppTheme.elevatedSurface.opacity(0.6)))
                    }
                    .buttonStyle(.plain)
                }
                Spacer()
            }
            Toggle("L-BFGS Quench VTK & Metrics", isOn: b.quenchSnapshots)
                .controlSize(.small)
                .help("Deep-copy and quench each snapshot via L-BFGS before computing Burgers count, |Δθ|, disorder fraction, and writing VTK (--langevin-quench-vtk=1).")
        }
        .proCard()
    }

    private func shiftEditor(cfg: ShiftStageConfig, onUpdate: @escaping (ShiftStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Staircase Shift Protocol (--shift)",
                helpTitle: "Staircase Shift Protocol",
                summary: "Executes the classic MTM vertical/horizontal boundary shift path to nucleate slip and test discrete lattice-level hysteresis without periodic wrapping.",
                tip: "• Does not write final.chk (terminal/standalone stage).\n• Perturb diagonal (-1e-7) breaks exact square-mesh triangulation ties.",
                topic: .parameterGlossary
            )
            HStack {
                doubleField("Amplitude (a₀)", value: b.amplitude, help: "Maximum shift displacement amplitude in lattice spacings a₀ (--shift-amplitude).")
                doubleField("Step Δu (a₀)", value: b.stepSize, help: "Displacement step size Δu per iteration in lattice spacings a₀ (--shift-step-size).")
            }
            Toggle("Perturb Initial Diagonal (-1e-7)", isOn: b.perturbMesh)
                .controlSize(.small)
                .help("Apply a tiny −1e-7 triangulation bias (--shift-perturb) to break exact symmetric square-diagonal degeneracy.")
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Enable Delaunay edge flips along the staircase shift trajectory.")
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
            sectionHeader(
                "Bicrystal GB Energy Sweep γ_GB(Δθ)",
                helpTitle: "Grain Boundary Energy Sweep γ_GB(Δθ)",
                summary: "Automates a series of symmetric tilt bicrystal relaxations across misorientation angles Δθ to construct the Read–Shockley & CSL cusp curve γ_GB(Δθ).",
                tip: "• Auto-scan δ_∥ searches tangential shifts at α = 0 for the lowest-energy microscopic GB structure.\n• Results appear in the γ_GB(Δθ) tab with clickable relaxed VTKs.",
                topic: .grainBoundariesCSL
            )
            Toggle("Continuous Sweep (Read–Shockley)", isOn: b.continuousMode)
                .controlSize(.small)
                .help("Sample uniform misorientation increments Δθ between θ Min and θ Max instead of only discrete low-Σ CSL entries.")
            HStack {
                doubleField("θ Min (°)", value: b.thetaMinDeg, help: "Minimum full misorientation angle Δθ in degrees.")
                doubleField("θ Max (°)", value: b.thetaMaxDeg, help: "Maximum full misorientation angle Δθ in degrees.")
            }
            if cfg.continuousMode {
                doubleField("Step Δθ (°)", value: b.deltaThetaStepDeg, help: "Angular spacing between consecutive bicrystal candidates in degrees.")
                Toggle("Include Exact Low-Σ Cusps", isOn: b.includeExactCusps)
                    .controlSize(.small)
                    .help("Insert exact low-Σ CSL angles (e.g. Σ5, Σ13, Σ17) into the sweep so sharp energy cusps are resolved.")
            } else {
                Toggle("Curated CSL Catalog Only", isOn: b.useCuratedCSLOnly)
                    .controlSize(.small)
                    .help("Restrict the discrete sweep to the curated catalog of well-conditioned low-Σ tilt boundaries.")
            }
            Toggle("Auto Commensurate Box", isOn: b.autoCommensurateBox)
                .controlSize(.small)
                .help("Scale each candidate's box size to an integer multiple of its CSL period closest to Nx × Ny.")
            Toggle("Auto-scan Parallel Shift δ_∥", isOn: b.autoScanGBShift)
                .controlSize(.small)
                .help("Test multiple rigid parallel translations δ_∥ along the GB plane at α = 0 and keep the lowest interior GB energy (Coffman–Sethna γ-surface scan).")
            if cfg.autoScanGBShift {
                intField("Shift Scan Steps", value: b.gbShiftScanSteps, range: 3...51, help: "Number of tangential shifts δ_∥ sampled across one CSL repeat period.")
            }
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Allow Delaunay edge flips while relaxing each candidate grain boundary core.")
            Text("\(count) misorientation candidates scheduled")
                .font(.caption2.monospaced())
                .foregroundColor(AppTheme.textSecondary)
        }
        .proCard()
    }

    private func indenterEditor(cfg: IndenterStageConfig, onUpdate: @escaping (IndenterStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Indenter Load / Scratch / Unload",
                helpTitle: "Nanoindentation & Scratch Stage",
                summary: "Drives a rigid tip (cylindrical, flat punch, wedge, etc.) vertically into the top surface and/or laterally across it. Chain Load → Scratch → Unload stages to study contact hysteresis.",
                tip: "• Keep 'Re-anchor Reference X₀' OFF on Scratch/Unload stages so contact stays referenced to the original surface.\n• Center cx is normalized in [0, 1] across the specimen width.",
                topic: .boundaryConditionsIndenter
            )
            Picker("Tip Shape", selection: b.shape) {
                ForEach(IndenterShapeModel.allCases) { sh in
                    Text(sh.displayName).tag(sh)
                }
            }
            .controlSize(.small)
            .help("Geometric profile of the rigid indenter tip.")
            Picker("Contact Mode", selection: b.contactMode) {
                ForEach(IndenterContactModeModel.allCases) { cm in
                    Text(cm.displayName).tag(cm)
                }
            }
            .controlSize(.small)
            .help("Frictionless sliding vs sticky/no-slip contact constraint under the indenter tip.")
            HStack {
                doubleField("Center cx", value: b.cx, help: "Normalized horizontal center position of the tip along the top surface (0 = left edge, 0.5 = center, 1 = right edge).")
                doubleField("Radius (a₀)", value: b.radiusA0, help: "Indenter tip radius (or half-width for flat punch) in lattice spacings a₀.")
            }
            HStack {
                doubleField("Start Depth", value: b.startDepthA0, help: "Initial indentation depth below the surface in a₀ (negative = above surface, 0 = touching).")
                doubleField("End Depth", value: b.endDepthA0, help: "Final indentation depth in a₀. Set End < Start to retract / unload.")
            }
            HStack {
                doubleField("Lateral Δx (a₀)", value: b.lateralStrokeA0, help: "Horizontal scratch travel distance in a₀ across this stage (0 = pure vertical indentation).")
                intField("Steps", value: b.steps, range: 1...500, help: "Number of discrete depth/scratch steps in this stage.")
            }
            HStack {
                doubleField("Bottom Clamp", value: b.bottomClampThicknessA0, help: "Thickness (in a₀) of the fixed substrate layer clamped at the bottom of the indented block.")
                doubleField("Penalty k", value: b.penaltyStiffness, help: "Contact penalty stiffness resisting atomic penetration into the rigid tip.")
            }
            if cfg.shape == .wedge {
                doubleField("Half-Angle (°)", value: b.wedgeHalfAngleDeg, help: "Included half-angle of the wedge tip in degrees.")
            }
            Toggle("Adaptive Remeshing", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Allow Delaunay edge flips beneath the indenter for subsurface dislocation nucleation.")
            Toggle("Subsurface Cushion", isOn: b.cushionSubsurface)
                .controlSize(.small)
                .help("Add a softer/protected subsurface damping layer to suppress spurious boundary reflections near the bottom clamp.")
            Divider()
            Toggle("Custom Supports (e.g. 3-Point Bending)", isOn: b.useCustomBoundaryRules)
                .controlSize(.small)
                .help("Override the default clamped substrate base with custom pin/roller supports (such as 3-point beam bending).")
            if cfg.useCustomBoundaryRules {
                Button("3-Point Bending Supports") {
                    var updated = cfg
                    updated.boundaryRules = [
                        BoundaryZoneRuleModel(region: .customBox, kind: .fixed, thickness_a0: 1.5,
                                              box_x_min: 0.04, box_y_min: 0.0, box_x_max: 0.12, box_y_max: 0.10),
                        BoundaryZoneRuleModel(region: .customBox, kind: .rollerX, thickness_a0: 1.5,
                                              box_x_min: 0.88, box_y_min: 0.0, box_x_max: 0.96, box_y_max: 0.10)
                    ]
                    onUpdate(updated)
                }
                .buttonStyle(.bordered)
                .controlSize(.mini)
                .help("Populate a bottom-left pin (fixed) and bottom-right roller (uy = 0, ux free) under the beam for 3-point bending with the top punch.")
                boundaryRulesEditor(rules: b.boundaryRules)
            }
        }
        .proCard()
    }

    private func volterraEditor(cfg: VolterraStageConfig, onUpdate: @escaping (VolterraStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Volterra Cylinder / Peierls Study",
                helpTitle: "Volterra Dislocation & Peierls Stress",
                summary: "Embeds an isolated edge dislocation (or dipole) inside a circular free core of radius R_free surrounded by a frozen elastic ring, and optionally loads it to measure the Peierls stress and core profile E(r), σ(r).",
                tip: "• Core Shift = 0 (box center) vs 0.5 b (valley/hill site).\n• Cycle Amp: 0 = monotonic ramp; > 0 = glide +A → −A → 0.\n• Core Eig Every N: 0 = off.",
                topic: .installingDislocations
            )
            HStack {
                doubleField("R_free (a₀)", value: b.rFreeA0, help: "Radius (in a₀) of the relaxed inner cylinder centered on the dislocation core. Atoms outside R_free are frozen or follow the far-field F̄.")
                Picker("Load Mode", selection: b.loadMode) {
                    ForEach(CylinderLoadMode.allCases) { m in
                        Text(m.displayName).tag(m)
                    }
                }
                .controlSize(.small)
                .help("Choose relaxation only (None) or far-field shear stress/strain loading to drive dislocation glide and measure Peierls stress.")
            }
            if cfg.loadMode != .none {
                HStack {
                    doubleField("α Start", value: b.alphaStart, help: "Starting far-field load parameter α (shear stress τ or shear strain γ depending on Load Mode).")
                    doubleField("α End", value: b.alphaEnd, help: "Ending far-field load parameter α (caps |α| when Cycle Amp > 0).")
                }
                HStack {
                    doubleField("Step", value: b.stepSize, help: "Load increment Δα between equilibrium solves.")
                    doubleField("Core Shift (b)", value: b.coreShiftB, help: "Shifts the core along the glide plane by this many Burgers vectors b (0 = box center, 0.5 = half-period; switches between Peierls hill and valley).")
                }
                doubleField("Cycle Amp (b)", value: b.cycleAmplitudeB, hint: "0=off", help: "Peierls glide-cycle amplitude A in Burgers vectors: loads until core glides +A, reverses to −A, then returns to 0. 0 = monotonic ramp.")
                HStack {
                    doubleField("σ_xx", value: b.cylinderSigmaXX, help: "Target far-field normal stress σ_xx (--cyl-sxx) held during loading.")
                    doubleField("σ_yy", value: b.cylinderSigmaYY, help: "Target far-field normal stress σ_yy (--cyl-syy) held during loading (e.g. −0.1 for core compression).")
                }
                Toggle("Step Remesh", isOn: b.stepRemesh)
                    .controlSize(.small)
                    .help("Perform Delaunay remeshing at each loading step so the dislocation core glides smoothly.")
                Toggle("Average Stress Inside R_free", isOn: b.averageStress)
                    .controlSize(.small)
                    .help("Iteratively adjust the ring deformation F̄ until the volume-averaged stress inside R_free matches (σ_xx, τ, σ_yy). Off = single-pass Cauchy–Born far-field.")
            } else if cfg.relaxMacroStress {
                HStack {
                    doubleField("Stress Tol", value: b.stressTol, help: "Convergence tolerance on the average stress inside R_free (--stress-tol).")
                    intField("Max Macro Iters", value: b.maxMacroIters, range: 1...200, help: "Maximum outer macro-stress servo iterations (--max-macro-iters).")
                }
            }
            Toggle("Export Full Mesh", isOn: b.exportFullMesh)
                .controlSize(.small)
                .help("Include frozen outer-ring elements in exported VTK snapshots instead of only the free core.")
            Toggle("Relax Macro Stress", isOn: b.relaxMacroStress)
                .controlSize(.small)
                .help("Adjust far-field deformation F̄ during zero-load relaxation to zero out residual average stress inside R_free.")
            Toggle("Enable Remeshing", isOn: b.enableRemeshing)
                .controlSize(.small)
                .help("Allow Delaunay edge flips inside the free core during Volterra relaxation.")
            HStack {
                intField("Core Eig Every N", value: b.eigEvery, range: 0...1000, hint: "0=off", help: "Compute lowest stiffness eigenvalues of the free dislocation core every N steps (--eig-every). 0 = disabled.")
                Toggle("At Avalanches", isOn: b.eigAtAvalanche)
                    .controlSize(.small)
                    .help("Compute core stiffness eigenvalues immediately when a glide/depinning jump occurs.")
            }
            Toggle("Dislocation Dipole", isOn: b.dipoleEnabled)
                .controlSize(.small)
                .help("Insert an opposite-sign ±b edge dislocation dipole separated by (dx, dy) instead of a single dislocation.")
            if cfg.dipoleEnabled {
                HStack {
                    intField("dx", value: b.dipoleDx, range: 1...200, help: "Horizontal separation between the +b and −b cores in lattice spacings a₀.")
                    intField("dy", value: b.dipoleDy, range: 1...200, help: "Vertical slip-plane separation between the +b and −b cores in lattice spacings a₀.")
                }
            }
        }
        .proCard()
    }

    private func surgeryEditor(cfg: SurgeryStageConfig, onUpdate: @escaping (SurgeryStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Mid-Pipeline Geometry Surgery",
                helpTitle: "Mid-Pipeline Geometry Surgery",
                summary: "Carves a new hole, notch, crack, or outer contour out of the deformed/pre-stressed checkpoint from the previous stage while keeping locked-in residual stress and dislocations.",
                tip: "• Cutout center (cx, cy) and radii (rx, ry) are normalized fractions of the box dimensions.",
                topic: .workflowSchemes
            )
            Picker("Outer Shape", selection: b.outerShape) {
                ForEach(OuterDomainShape.allCases) { sh in
                    Text(sh.displayName).tag(sh)
                }
            }
            .controlSize(.small)
            .help("Target outer boundary shape applied when re-carving the specimen.")
            Picker("Cutout Type", selection: b.cutout.type) {
                ForEach(CutoutPrimitiveType.allCases) { ct in
                    Text(ct.displayName).tag(ct)
                }
            }
            .controlSize(.small)
            .help("Void, elliptical hole, edge notch, or crack primitive removed from the interior.")
            HStack {
                doubleField("cx", value: b.cutout.cx, help: "Normalized horizontal center of the cutout (0–1).")
                doubleField("cy", value: b.cutout.cy, help: "Normalized vertical center of the cutout (0–1).")
            }
            HStack {
                doubleField("rx / w", value: b.cutout.rx, help: "Normalized horizontal radius or half-width of the cutout.")
                doubleField("ry / h", value: b.cutout.ry, help: "Normalized vertical radius or half-height of the cutout.")
            }
            doubleField("angle (°)", value: b.cutout.rotation_deg, help: "In-plane rotation angle of the cutout in degrees.")
            Toggle("Relax After Carving", isOn: b.relaxAfterCarve)
                .controlSize(.small)
                .help("Re-equilibrate atoms immediately after creating the new free surfaces.")
            Divider()
            boundaryRulesEditor(rules: b.boundaryRules)
        }
        .proCard()
    }

    private func stiffnessEditor(cfg: StiffnessStageConfig, onUpdate: @escaping (StiffnessStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Tangent Stiffness Eigenmodes",
                helpTitle: "Tangent Stiffness Spectrum K(α)",
                summary: "Computes the lowest eigenvalues λ₁, λ₂,… and soft-mode eigenvectors of the full Hessian stiffness matrix K = ∇²E—either directly on the upstream checkpoint or along a uniform α sweep.",
                tip: "• λ₁ → 0 signals an elastic bifurcation or impending avalanche.\n• Respects FIXED_NODES masks from Volterra checkpoints.",
                topic: .acousticAndStiffness
            )
            Toggle("Evaluate on Upstream Checkpoint", isOn: b.evaluateOnUpstreamCheckpoint)
                .controlSize(.small)
                .help("Run the eigensolver directly on the previous stage's final.chk (preserving dislocations and fixed-node masks).")
            Toggle("Single α Snapshot", isOn: b.singleAlphaOnly)
                .controlSize(.small)
                .help("Compute the spectrum only at a single strain state rather than sweeping across [α Min, α Max].")
            Toggle("Unique Levels Only", isOn: b.uniqueLevelsOnly)
                .controlSize(.small)
                .help("Deduplicate degenerate eigenvalue levels in the summary report.")
            if !cfg.singleAlphaOnly && !cfg.evaluateOnUpstreamCheckpoint {
                HStack {
                    doubleField("α Min", value: b.alphaMin, help: "Starting strain α for the standalone stiffness sweep.")
                    doubleField("α Max", value: b.alphaMax, help: "Ending strain α for the standalone stiffness sweep.")
                }
                doubleField("Δα", value: b.dalpha, help: "Strain step between consecutive eigenvalue solves.")
            }
            Button("Open Standalone Stiffness Study") { onOpenStiffnessTab() }
                .controlSize(.small)
                .help("Jump to the interactive Stiffness Study workspace (⌘4) for live mode inspection.")
        }
        .proCard()
    }

    private func acousticEditor(cfg: AcousticStageConfig, onUpdate: @escaping (AcousticStageConfig) -> Void) -> some View {
        let b = Binding(get: { cfg }, set: onUpdate)
        return VStack(alignment: .leading, spacing: 8) {
            sectionHeader(
                "Acoustic Stability Analysis",
                helpTitle: "Acoustic Tensor & Ellipticity Analysis",
                summary: "Evaluates the homogeneous Cauchy–Born acoustic tensor Q(n) = n·C·n along a deformation path to locate loss of ellipticity (min det Q(n) → 0) and soft wave directions.",
                tip: "• Fast analytical pre-check before running large FEM simulations.\n• Open the Acoustic Study tab (⌘3) for the interactive Poincaré disk.",
                topic: .acousticAndStiffness
            )
            Picker("Path Type", selection: b.pathType) {
                Text("Simple Shear").tag("simple_shear")
                Text("Pure Shear").tag("pure_shear")
                Text("Rotated Shear").tag("rotated_shear")
                Text("Uniaxial").tag("uniaxial")
            }
            .controlSize(.small)
            .help("Homogeneous deformation path F(α) evaluated for acoustic stability.")
            HStack {
                doubleField("α Min", value: b.alphaMin, help: "Minimum path parameter α.")
                doubleField("α Max", value: b.alphaMax, help: "Maximum path parameter α.")
            }
            HStack {
                doubleField("Δα", value: b.dalpha, help: "Step increment along the deformation path.")
                doubleField("Shear θ (°)", value: b.shearThetaDeg, help: "Slip-plane rotation angle θ in degrees (used for Rotated Shear).")
            }
            Toggle("Elastic Constants Only", isOn: b.onlyElasticConstants)
                .controlSize(.small)
                .help("Compute only tangent elastic moduli C_ijkl at α = 0 without scanning the full stability path.")
            Button("Open Standalone Acoustic Study") { onOpenAcousticTab() }
                .controlSize(.small)
                .help("Jump to the interactive Acoustic Study workspace (⌘3) with Poincaré stability disk.")
        }
        .proCard()
    }

    private func stageHandoffCard(index idx: Int) -> some View {
        VStack(alignment: .leading, spacing: 7) {
            sectionHeader(
                "Stage Handoff Policy",
                helpTitle: "Checkpoint Handoff Between Stages",
                summary: "Controls how this stage inherits geometry, reference configuration X₀, and plastic memory from the preceding stage's final.chk.",
                tip: "• Re-anchor X₀ = ON for Relax → Load.\n• Re-anchor X₀ = OFF for cyclic hysteresis or Nanoindentation Load → Scratch → Unload.\n• Save final.chk = ON if another stage follows.",
                topic: .boundaryConditionsIndenter
            )
            Toggle("Continue from Previous Checkpoint", isOn: $scheme.stages[idx].handoff.usePreviousCheckpoint)
                .controlSize(.small)
                .help("Initialize this stage from the previous stage's final.chk (deformed positions, triangulation, and internal state) instead of a pristine lattice.")
            if scheme.stages[idx].handoff.usePreviousCheckpoint {
                Toggle("Re-anchor Reference X₀ to Deformed State", isOn: $scheme.stages[idx].handoff.reanchorReference)
                    .controlSize(.small)
                    .help("Reset boundary-displacement and contact reference X₀ to the incoming relaxed positions (--reanchor-reference=1). Turn OFF for cyclic reversals and indenter Scratch/Unload.")
                Toggle("Reset Plastic Memory (Bauschinger Off)", isOn: $scheme.stages[idx].handoff.resetPlasticMemory)
                    .controlSize(.small)
                    .help("Clear accumulated plastic slip/reference memory on entry (--reset-plastic-memory=1), disabling Bauschinger history carryover.")
            }
            Toggle("Save final.chk on Exit", isOn: $scheme.stages[idx].handoff.saveFinalCheckpoint)
                .controlSize(.small)
                .help("Write a binary final.chk when this stage finishes (--save-final-checkpoint=1) so downstream stages or future runs can resume from it.")
        }
        .proCard()
    }

    private func boundaryRulesEditor(rules: Binding<[BoundaryZoneRuleModel]>) -> some View {
        VStack(alignment: .leading, spacing: 6) {
            // 1-Click BC templates
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 4) {
                    bcTemplateButton("Simple Shear", help: "Bottom clamped (u = 0), top driven by simple shear X affine field.") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .affine, thickness_a0: 2.0, affine_mode: "simple_shear_x")
                        ]
                    }
                    bcTemplateButton("Uniaxial Y", help: "Bottom clamped (u = 0), top stretched/compressed along Y.") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .top, kind: .affine, thickness_a0: 2.0, affine_mode: "uniaxial_y")
                        ]
                    }
                    bcTemplateButton("Pure Bending (Arc)", help: "Left & Right ends driven on exact finite-rotation circular arc (bending_finite), top & bottom free.") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .left, kind: .affine, thickness_a0: 2.0, affine_mode: "bending_finite"),
                            BoundaryZoneRuleModel(region: .right, kind: .affine, thickness_a0: 2.0, affine_mode: "bending_finite")
                        ]
                    }
                    bcTemplateButton("Pure Bending (Small)", help: "Left & Right ends driven by small-strain Euler–Bernoulli field (bending, ν = 0.3), top & bottom free.") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .left, kind: .affine, thickness_a0: 2.0, affine_mode: "bending", normal_ratio: 0.3),
                            BoundaryZoneRuleModel(region: .right, kind: .affine, thickness_a0: 2.0, affine_mode: "bending", normal_ratio: 0.3)
                        ]
                    }
                    bcTemplateButton("Cantilever", help: "Left end clamped (u = 0), Right end deflected downward (uy = −α·Ly, ux free).") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .left, kind: .fixed, thickness_a0: 2.0),
                            BoundaryZoneRuleModel(region: .right, kind: .prescribed, thickness_a0: 2.0, ux: 0.0, uy: -1.0, lock_x: false, lock_y: true)
                        ]
                    }
                    bcTemplateButton("Moment Load", help: "Self-equilibrated linear bending-moment dead load on Left & Right ends (top & bottom free).") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .left, kind: .traction, thickness_a0: 2.0, traction_mode: "bending_moment", tx: 0.0, ty: 0.0),
                            BoundaryZoneRuleModel(region: .right, kind: .traction, thickness_a0: 2.0, traction_mode: "bending_moment", tx: 0.0, ty: 0.0)
                        ]
                    }
                    bcTemplateButton("LEFM Mode I", help: "Outer perimeter driven by asymptotic Mode I crack-tip K-field (normal_ratio = ν = 0.3).") {
                        rules.wrappedValue = [
                            BoundaryZoneRuleModel(region: .outerPerimeter, kind: .affine, thickness_a0: 2.0, affine_mode: "k_field_mode1", normal_ratio: 0.3)
                        ]
                    }
                    bcTemplateButton("Dead Load", help: "Bottom clamped, top pulled by uniform dead-load shear traction t = α·(1, 0) with free top atoms.") {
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
                            .help("Enable or temporarily disable this boundary zone rule.")
                        Picker("", selection: $rule.region) {
                            ForEach(BoundaryRegionSelector.allCases) { reg in
                                Text(reg.rawValue).tag(reg)
                            }
                        }
                        .labelsHidden()
                        .controlSize(.mini)
                        .help("Surface strip, perimeter, hole rim, or custom normalized box to which this BC applies.")
                        Picker("", selection: $rule.kind) {
                            ForEach(BoundaryConditionKindModel.allCases) { k in
                                Text(k.shortBadge).tag(k)
                            }
                        }
                        .labelsHidden()
                        .controlSize(.mini)
                        .help("Boundary condition type: free, fixed, roller, prescribed Δu, affine F(α), dead-load traction, or rigid force grip.")
                        Button {
                            if isExpanded { expandedRuleIDs.remove(rule.id) } else { expandedRuleIDs.insert(rule.id) }
                        } label: {
                            Image(systemName: isExpanded ? "chevron.down" : "slider.horizontal.3")
                                .font(.system(size: 10))
                        }
                        .buttonStyle(.borderless)
                        .help("Expand or collapse detailed rule parameters.")
                        Button {
                            rules.wrappedValue.removeAll { $0.id == rule.id }
                            expandedRuleIDs.remove(rule.id)
                        } label: {
                            Image(systemName: "minus.circle")
                                .foregroundColor(AppTheme.statusError)
                        }
                        .buttonStyle(.borderless)
                        .help("Delete this boundary rule.")
                    }

                    if isExpanded {
                        VStack(alignment: .leading, spacing: 5) {
                            if rule.region == .customBox {
                                HStack {
                                    doubleField("x min", value: $rule.box_x_min, help: "Normalized left edge of custom box zone (0–1).")
                                    doubleField("x max", value: $rule.box_x_max, help: "Normalized right edge of custom box zone (0–1).")
                                }
                                HStack {
                                    doubleField("y min", value: $rule.box_y_min, help: "Normalized bottom edge of custom box zone (0–1).")
                                    doubleField("y max", value: $rule.box_y_max, help: "Normalized top edge of custom box zone (0–1).")
                                }
                            } else {
                                doubleField("Strip Thickness (a₀)", value: $rule.thickness_a0, help: "Depth of the boundary strip inward from the surface in lattice spacings a₀.")
                            }

                            switch rule.kind {
                            case .fixed:
                                HStack {
                                    Toggle("Lock ux", isOn: $rule.lock_x).controlSize(.mini).help("Clamp horizontal displacement ux = 0.")
                                    Toggle("Lock uy", isOn: $rule.lock_y).controlSize(.mini).help("Clamp vertical displacement uy = 0.")
                                }
                            case .prescribed:
                                HStack {
                                    Toggle("Lock ux", isOn: $rule.lock_x).controlSize(.mini).help("Constrain horizontal displacement ux to α·ux·Ly.")
                                    Toggle("Lock uy", isOn: $rule.lock_y).controlSize(.mini).help("Constrain vertical displacement uy to α·uy·Ly.")
                                }
                                HStack {
                                    doubleField("ux / Ly", value: $rule.ux, help: "Horizontal grip displacement coefficient per unit α (scaled by Ly).")
                                    doubleField("uy / Ly", value: $rule.uy, help: "Vertical grip displacement coefficient per unit α (scaled by Ly).")
                                }
                            case .traction:
                                Picker("Dead Load", selection: $rule.traction_mode) {
                                    Text("Cartesian t = α·(tx, ty)").tag("cartesian")
                                    Text("Pressure Pull (+α·n)").tag("radial_outward")
                                    Text("Pressure Push (−α·n)").tag("radial_inward")
                                    Text("Rim Shear (α·θ̂)").tag("circumferential_shear")
                                    Text("Bending Moment M(α)").tag("bending_moment")
                                }
                                .controlSize(.mini)
                                .help("Direction law for dead-load force control (α is nominal stress; atoms stay free).")
                                if rule.traction_mode == "cartesian" {
                                    HStack {
                                        doubleField("tx", value: $rule.tx, help: "X traction vector component per unit α.")
                                        doubleField("ty", value: $rule.ty, help: "Y traction vector component per unit α.")
                                    }
                                }
                            case .forceGrip:
                                HStack {
                                    doubleField("tx", value: $rule.tx, help: "X total-force direction coefficient on the rigid flat grip.")
                                    doubleField("ty", value: $rule.ty, help: "Y total-force direction coefficient on the rigid flat grip.")
                                }
                                HStack {
                                    Toggle("Hold ux", isOn: $rule.lock_x).controlSize(.mini).help("Prevent horizontal drift of the rigid force grip.")
                                    Toggle("Hold uy", isOn: $rule.lock_y).controlSize(.mini).help("Prevent vertical drift of the rigid force grip.")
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
                                    Text("Pure Bending (Finite Arc)").tag("bending_finite")
                                    Text("Pure Bending (Small-Strain)").tag("bending")
                                    Text("LEFM Mode I").tag("k_field_mode1")
                                    Text("LEFM Mode II").tag("k_field_mode2")
                                    Text("Combined Shear+Normal").tag("combined_shear_normal")
                                }
                                .controlSize(.mini)
                                .help("Displacement gradient field applied to atoms inside this boundary strip.")
                                doubleField("Normal Ratio / ν", value: $rule.normal_ratio, help: "Poisson ratio ν (for bending / LEFM K-fields) or normal-to-shear ratio (for combined shear + normal).")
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
            .help("Append a new custom boundary zone rule.")
        }
    }

    private func bcTemplateButton(_ title: String, help: String, action: @escaping () -> Void) -> some View {
        Button(title, action: action)
            .buttonStyle(.bordered)
            .controlSize(.mini)
            .fixedSize()
            .help(help)
    }

    // MARK: Results Inspector

    private var resultsInspector: some View {
        VStack(alignment: .leading, spacing: 12) {
            inspectorHeader(title: "Combined Results", subtitle: "Stitched telemetry & outputs", icon: "chart.xyaxis.line")

            VStack(alignment: .leading, spacing: 8) {
                sectionHeader(
                    "Output Actions",
                    helpTitle: "Run Folder & Export",
                    summary: "Open the timestamped run directory containing per-stage CSV logs, VTK snapshots, and checkpoints, or export the stitched multi-stage curve.",
                    topic: .workflowSchemes
                )
                Button(action: onRevealRunFolder) {
                    Label("Reveal Run Folder in Finder", systemImage: "folder")
                        .frame(maxWidth: .infinity, alignment: .leading)
                }
                .controlSize(.small)
                .disabled(runner.runRootDirectory.isEmpty)
                .help("Open the current workflow run directory in Finder (⌘⇧O).")

                Button(action: onExportStitchedCSV) {
                    Label("Export Stitched Curve CSV…", systemImage: "square.and.arrow.up")
                        .frame(maxWidth: .infinity, alignment: .leading)
                }
                .controlSize(.small)
                .disabled(runner.stitchedPoints.isEmpty)
                .help("Save the combined multi-stage stress, energy, and eigenvalue telemetry as a single CSV file.")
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

    private func sectionHeader(
        _ title: String,
        helpTitle: String,
        summary: String,
        tip: String? = nil,
        topic: DocumentationTopic? = nil
    ) -> some View {
        HStack(spacing: 6) {
            sectionTitle(title)
            Spacer(minLength: 4)
            HelpPopoverButton(
                title: helpTitle,
                summary: summary,
                formulaOrTip: tip,
                docTopic: topic,
                arrowEdge: .leading,
                onOpenDocs: onOpenDocs
            )
        }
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
                        case .switchToPeriodicSpecimen:
                            Button("Switch to Periodic Box (PBC)") {
                                scheme.specimen.boundaryRegime = .periodic
                                if !scheme.specimen.geometry.microstructure.isPeriodic {
                                    scheme.specimen.geometry.enabled = false
                                }
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        case .setTriangularZanzottoBeta:
                            Button("Set β = 3.5 (Triangular)") {
                                scheme.specimen.beta = 3.5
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

    private func doubleField(
        _ label: String,
        value: Binding<Double>,
        hint: String? = nil,
        help: String? = nil
    ) -> some View {
        VStack(alignment: .leading, spacing: 2) {
            HStack(spacing: 4) {
                Text(label)
                    .font(.system(size: 10, weight: .medium))
                    .foregroundColor(AppTheme.textSecondary)
                    .lineLimit(1)
                    .minimumScaleFactor(0.85)
                if let hint, !hint.isEmpty {
                    Spacer(minLength: 2)
                    Text(hint)
                        .font(.system(size: 8.5, weight: .medium, design: .monospaced))
                        .foregroundColor(AppTheme.textSecondary.opacity(0.85))
                        .fixedSize()
                }
            }
            DoubleField(title: "", value: value, width: nil)
                .controlSize(.small)
                .font(.system(size: 11, design: .monospaced))
        }
        .help(help ?? "")
    }

    private func intField(
        _ label: String,
        value: Binding<Int>,
        range: ClosedRange<Int>,
        hint: String? = nil,
        help: String? = nil
    ) -> some View {
        VStack(alignment: .leading, spacing: 2) {
            HStack(spacing: 4) {
                Text(label)
                    .font(.system(size: 10, weight: .medium))
                    .foregroundColor(AppTheme.textSecondary)
                    .lineLimit(1)
                    .minimumScaleFactor(0.85)
                if let hint, !hint.isEmpty {
                    Spacer(minLength: 2)
                    Text(hint)
                        .font(.system(size: 8.5, weight: .medium, design: .monospaced))
                        .foregroundColor(AppTheme.textSecondary.opacity(0.85))
                        .fixedSize()
                }
            }
            IntField(title: "", value: value, width: nil, minValue: range.lowerBound, maxValue: range.upperBound)
                .controlSize(.small)
                .font(.system(size: 11, design: .monospaced))
        }
        .help(help ?? "")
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
