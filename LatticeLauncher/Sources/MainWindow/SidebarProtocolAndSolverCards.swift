import SwiftUI

extension SidebarControlsView {
    // MARK: - Unified Boundary Regime & Loading Selector Card
    @ViewBuilder
    var boundaryAndLoadingSelectorCard: some View {
        GroupBox(label: HStack {
            Label("Boundary Regime & Mechanical Loading", systemImage: "arrow.triangle.swap")
            Spacer()
            HelpPopoverButton(
                title: "Boundary Conditions & Loading Mode",
                summary: "Controls whether the crystal is wrapped as a continuous 2D periodic torus (PBC) or treated as a finite specimen with surface grips/rollers.\n\n• Full 2D Periodic (PBC): Enforces periodic boundary conditions across X and Y. Deforms via macroscopic simple shear (F_xy = ±α).\n• Surface Grips / Custom BCs: Fixes or pulls specific specimen surfaces (e.g. top edge, bottom edge, indenter).",
                formulaOrTip: "• For pure shear on an infinite crystal: Select 'Full 2D Periodic (PBC)'.\n• For tension/compression or cutouts: Select 'Surface Grips / Custom BCs'.",
                docTopic: .geometryAndBCs,
                onOpenDocs: onOpenDocs
            )
        }) {
            VStack(alignment: .leading, spacing: 12) {
                // 1. Boundary Regime Selector
                VStack(alignment: .leading, spacing: 5) {
                    Text("Boundary Condition Regime:")
                        .font(.caption.bold())
                        .foregroundColor(BlueHour.ice)
                    
                    HStack(spacing: 6) {
                        ForEach(ActiveBoundaryRegime.allCases) { regime in
                            let isSel = (config.activeBoundaryRegime == regime)
                            Button(action: {
                                config.setBoundaryRegime(regime)
                            }) {
                                HStack(spacing: 5) {
                                    Image(systemName: isSel ? "checkmark.circle.fill" : regime.icon)
                                        .font(.system(size: 11, weight: .bold))
                                    Text(regime.title)
                                        .font(.system(size: 11, weight: isSel ? .bold : .medium))
                                }
                                .foregroundColor(isSel ? .white : BlueHour.ice.opacity(0.85))
                                .frame(maxWidth: .infinity)
                                .padding(.vertical, 6)
                                .background(
                                    isSel
                                        ? (regime == .periodicPBC ? Color(red: 0.12, green: 0.64, blue: 0.54) : Color(red: 0.20, green: 0.50, blue: 0.85))
                                        : BlueHour.midnight.opacity(0.75),
                                    in: RoundedRectangle(cornerRadius: 6)
                                )
                                .overlay(
                                    RoundedRectangle(cornerRadius: 6)
                                        .strokeBorder(
                                            isSel
                                                ? (regime == .periodicPBC ? Color(red: 0.45, green: 0.95, blue: 0.80) : Color(red: 0.50, green: 0.80, blue: 1.0))
                                                : BlueHour.steel.opacity(0.55),
                                            lineWidth: isSel ? 1.4 : 0.9
                                        )
                                )
                            }
                            .buttonStyle(.plain)
                        }
                    }
                    
                    Text(config.isEffectivePeriodicPBC
                         ? "✓ Full 2D Periodic (T² torus): X ∈ [0, Lx) and Y ∈ [0, Ly). No artificial surfaces. Driven by macroscopic simple shear F_xy = ±α."
                         : "Specimen has physical outer surfaces (clamped bottom, driven top, or traction-free sides/cutouts).")
                        .font(.caption2)
                        .foregroundColor(config.isEffectivePeriodicPBC ? Color(red: 0.45, green: 0.90, blue: 0.62) : .secondary)
                }
                
                Divider()
                
                // 2. Mechanical Loading Type Selector
                VStack(alignment: .leading, spacing: 6) {
                    HStack {
                        Text("Mechanical Deformation / Loading:")
                            .font(.caption.bold())
                            .foregroundColor(BlueHour.ice)
                        Spacer()
                        Text("Measures: \(config.activeStressComponentLabel)")
                            .font(.system(size: 10, weight: .semibold, design: .monospaced))
                            .foregroundColor(Color(red: 1.0, green: 0.82, blue: 0.35))
                    }
                    
                    let active = config.activeMechanicalLoading
                    LazyVGrid(columns: [GridItem(.flexible()), GridItem(.flexible())], spacing: 6) {
                        ForEach(ActiveMechanicalLoading.primaryGridModes) { load in
                            let isSel = (active == load)
                            Button(action: {
                                config.applyMechanicalLoading(load)
                            }) {
                                HStack(spacing: 5) {
                                    Image(systemName: isSel ? "checkmark.circle.fill" : load.sfSymbol)
                                        .font(.system(size: 11, weight: .bold))
                                        .foregroundColor(isSel ? .white : Color(red: 0.31, green: 0.85, blue: 0.78))
                                    VStack(alignment: .leading, spacing: 1) {
                                        Text(load.shortTitle)
                                            .font(.system(size: 10.5, weight: isSel ? .bold : .medium))
                                            .lineLimit(1)
                                        Text(load.supportsPeriodicPBC ? "PBC or Surface" : "Surface BCs")
                                            .font(.system(size: 8.5))
                                            .foregroundColor(isSel ? .white.opacity(0.85) : BlueHour.mist)
                                    }
                                    Spacer(minLength: 0)
                                }
                                .foregroundColor(isSel ? .white : BlueHour.ice.opacity(0.90))
                                .padding(.horizontal, 7)
                                .padding(.vertical, 5)
                                .background(
                                    isSel ? Color(red: 0.14, green: 0.58, blue: 0.52) : BlueHour.midnight.opacity(0.80),
                                    in: RoundedRectangle(cornerRadius: 6)
                                )
                                .overlay(
                                    RoundedRectangle(cornerRadius: 6)
                                        .strokeBorder(
                                            isSel ? Color(red: 0.45, green: 0.95, blue: 0.80) : BlueHour.steel.opacity(0.50),
                                            lineWidth: isSel ? 1.3 : 0.8
                                        )
                                )
                            }
                            .buttonStyle(.plain)
                            .help(load.detailSubtitle)
                        }
                    }
                }
                
                // 3. Prominent Live Confirmation Banner
                HStack(alignment: .center, spacing: 8) {
                    Circle()
                        .fill(config.isEffectivePeriodicPBC ? Color(red: 0.45, green: 0.90, blue: 0.62) : Color(red: 0.31, green: 0.85, blue: 0.78))
                        .frame(width: 8, height: 8)
                    
                    VStack(alignment: .leading, spacing: 2) {
                        HStack(spacing: 6) {
                            Text("Active Physics:")
                                .font(.system(size: 9.5, weight: .bold))
                                .foregroundColor(BlueHour.mist)
                            Text(config.activePhysicsSummaryBadge)
                                .font(.system(size: 10.5, weight: .bold, design: .monospaced))
                                .foregroundColor(BlueHour.ice)
                        }
                        Text(config.activeMechanicalLoading.detailSubtitle)
                            .font(.system(size: 9))
                            .foregroundColor(BlueHour.mist)
                            .lineLimit(1)
                    }
                    Spacer()
                }
                .padding(8)
                .background(
                    (config.isEffectivePeriodicPBC
                        ? Color(red: 0.12, green: 0.64, blue: 0.54).opacity(0.25)
                        : Color(red: 0.20, green: 0.50, blue: 0.85).opacity(0.25)),
                    in: RoundedRectangle(cornerRadius: 6)
                )
                .overlay(
                    RoundedRectangle(cornerRadius: 6)
                        .strokeBorder(
                            (config.isEffectivePeriodicPBC
                                ? Color(red: 0.45, green: 0.90, blue: 0.62).opacity(0.55)
                                : Color(red: 0.40, green: 0.75, blue: 1.0).opacity(0.55)),
                            lineWidth: 1
                        )
                )
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .padding(8)
        }
    }
    
    @ViewBuilder
    var loadingModeCard: some View {
                // 2. Loading Mode & Remeshing
                GroupBox(label: HStack {
                    Label("Loading Mode & Remeshing", systemImage: "arrow.triangle.swap")
                    Spacer()
                    HelpPopoverButton(
                        title: "Loading Mode & Delaunay Remeshing",
                        summary: "Selects how the crystal is deformed and whether topological Delaunay flips (surgery) are active.",
                        formulaOrTip: "• Adaptive Remeshing (Delaunay Surgery) MUST be ON for plastic slip and dislocation nucleation.\n• Turn it OFF only to study purely hyperelastic (fixed-connectivity) response.",
                        docTopic: .potentialsAndRemeshing,
                        onOpenDocs: onOpenDocs
                    )
                }) {
                    VStack(alignment: .leading, spacing: 10) {
                        Picker("Loading Mode", selection: $config.mode) {
                            ForEach(LoadingMode.allCases) { m in
                                Text(m.displayName).tag(m)
                            }
                        }
                        
                        if config.mode == .volterra {
                            Divider()
                            HStack {
                                Text("Free Core Radius R_free:")
                                    .font(.subheadline)
                                Spacer()
                                DoubleField(title: "35.0", value: $config.rFree, width: 75)
                            }
                            Toggle("Export Full Mesh (Unclipped VTK)", isOn: $config.exportFullMesh)
                                .font(.caption)
                            
                            // Acts only on the unloaded cylinder; under a load the simulator ignores it (the
                            // average-stress control below takes that role)
                            Toggle("Relax Macroscopic Stress to Zero (Full Cauchy)", isOn: $config.relaxMacroStress)
                                .font(.caption)
                                .disabled(config.cylinderLoadMode != .none)
                                .help(config.cylinderLoadMode != .none
                                      ? "Only for Load = None. Under a load, use \"Control average stress inside R_free\"."
                                      : "Relax the average stress inside R_free to zero after the core relaxation.")
                            
                            if config.relaxMacroStress && config.cylinderLoadMode == .none {
                                HStack {
                                    Text("Stress Tolerance (max |σ|):")
                                        .font(.caption)
                                    Spacer()
                                    DoubleField(title: "1e-5", value: $config.stressTol, width: 75)
                                }
                                HStack {
                                    Text("Max Macro Iterations:")
                                        .font(.caption)
                                    Spacer()
                                    IntField(title: "30", value: $config.maxMacroIters, width: 75)
                                }
                            }

                            HStack {
                                Text("Core start shift (b):")
                                    .font(.caption)
                                Spacer()
                                DoubleField(title: "0", value: $config.cylinderCoreShiftB, width: 60)
                            }
                            .help("Moves the inserted dislocation core, and the cylinder centred on it, along the glide direction by this many Burgers vectors from the centre of the crystal. Each Peierls period has two mirror-symmetric sites: the box centre (0) and 0.5 b. One is a Peierls valley, the other a hill; on the triangular lattice the box centre is the hill, so 0.5 starts the core in a valley (as needed to compare with molecular statics from the same site).")
                            Text(config.cylinderCoreShiftB == 0
                                 ? "Core at the box centre (a Peierls hill on the triangular lattice; the relaxation moves it into the next valley). 0.5 starts it in the valley."
                                 : String(format: "Core inserted %g b from the box centre along the glide direction; the run log reports where it settles after the relaxation.", config.cylinderCoreShiftB))
                                .font(.caption2)
                                .foregroundColor(.secondary)
                                .fixedSize(horizontal: false, vertical: true)

                            Divider()
                            HStack {
                                Text("Load:")
                                    .font(.subheadline)
                                BlueHourSegmentedPicker(
                                    selection: $config.cylinderLoadMode,
                                    items: CylinderLoadMode.allCases.map { m in
                                        BlueHourTabItem(m, title: m.displayName)
                                    },
                                    scale: .compact
                                )
                                Spacer()
                            }
                            if config.cylinderLoadMode != .none {
                                HStack {
                                    Text(config.cylinderLoadMode == .strain ? "End γ:" : "End τ:")
                                        .font(.caption)
                                    DoubleField(title: "0.01", value: $config.cylinderLoadEnd, width: 75)
                                    Spacer()
                                    Text("Step:")
                                        .font(.caption)
                                    DoubleField(title: "1e-4", value: $config.cylinderLoadStep, width: 75, minValue: 1e-8)
                                }
                                HStack {
                                    Text("Cycle amplitude ±A (b, 0 = off):")
                                        .font(.caption)
                                    Spacer()
                                    DoubleField(title: "2", value: $config.cylinderCycleB, width: 60)
                                }
                                .help("Peierls cycle of amplitude A, glide measured from where the core starts its load curve (not from the box centre): load until the dislocation has glided +A Burgers vectors, reverse until it is at −A, then load forward again until it is back at its start. End then only caps |α|.")
                                if config.cylinderCycleB > 0 {
                                    Text(String(format: "Glide from the core's start: 0 → +%g b → −%g b → 0 (on the x_d axis, which is measured from the box centre, the cycle is centred on the start).", config.cylinderCycleB, config.cylinderCycleB))
                                        .font(.caption2)
                                        .foregroundColor(.secondary)
                                        .fixedSize(horizontal: false, vertical: true)
                                }
                                HStack {
                                    Text("Normal stress σ_xx:")
                                        .font(.caption)
                                    DoubleField(title: "0", value: $config.cylinderSigmaXX, width: 60)
                                    Spacer()
                                    Text("σ_yy:")
                                        .font(.caption)
                                    DoubleField(title: "0", value: $config.cylinderSigmaYY, width: 60)
                                }
                                .help("Target normal stresses (σ_xx, σ_yy) at every step (and at zero load when average-stress control is on), e.g. σ_yy = −0.1 for the hard-core case of Fig. 8e.")
                                Toggle("Control average stress inside R_free", isOn: $config.cylinderAverageStress)
                                    .font(.caption)
                                    .help("On (as in the MTM cylinder paper): each step adjusts the ring deformation F̄ and re-relaxes until the average stress inside R_free matches the targets — (σ̄_xx, σ̄_xy, σ̄_yy) = (σ_xx, τ, σ_yy) in stress mode, or F̄₁₂ = γ with (σ̄_xx, σ̄_yy) = (σ_xx, σ_yy) in strain mode — including the zero-load starting state. Off: applies the Cauchy–Born far-field stress on the frozen ring in a single pass.")
                                Text(config.cylinderLoadMode == .strain
                                     ? (config.cylinderAverageStress
                                         ? "Strain control prescribes F̄₁₂ = γ = α on the ring while adjusting (F̄₁₁, F̄₂₂) at each step so the average normal stresses (σ̄_xx, σ̄_yy) inside R_free match their targets (including at γ = 0). A negative End loads in reverse."
                                         : "Strain control shears the frozen ring by γ = α from 0 to End (Cauchy–Born normal stress on the ring); the core relaxes at each step and the first core jump gives the critical stress. A negative End loads in reverse.")
                                     : (config.cylinderAverageStress
                                         ? "Stress control adjusts the ring deformation F̄ at each step (and at τ = 0) so the average Cauchy stress inside R_free equals (σ_xx, τ, σ_yy), removing the core's initial residual stress as in the paper. A negative End loads in reverse."
                                         : "Stress control applies a far-field Cauchy–Born stress (σ_xx, τ, σ_yy) on the frozen ring, τ = α from 0 to End. A negative End loads in reverse."))
                                    .font(.caption2)
                                    .foregroundColor(.secondary)
                                    .fixedSize(horizontal: false, vertical: true)
                            }

                            Toggle("Dipole (+b / −b)", isOn: $config.dipoleEnabled)
                                .font(.caption)
                            if config.dipoleEnabled {
                                HStack {
                                    Text("Separation dx:")
                                        .font(.caption)
                                    IntField(title: "10", value: $config.dipoleDx, width: 55)
                                    Spacer()
                                    Text("dy:")
                                        .font(.caption)
                                    IntField(title: "0", value: $config.dipoleDy, width: 55)
                                }
                                Text("Second dislocation of opposite Burgers vector at (dx, dy) lattice steps from the first; a cross-check on the single-dislocation result. On one glide plane (dy = 0) the cores attract and may annihilate during the initial relaxation; dy > 0 (e.g. 4) gives a bound dipole. dx = dy = 0 is a single dislocation.")
                                    .font(.caption2)
                                    .foregroundColor(.secondary)
                                    .fixedSize(horizontal: false, vertical: true)
                            }

                            Text(config.latticeSymmetry == .triangular ?
                                 "Uses Isotropic 2D Volterra solution (Eq. 15) with ν = C₁₂/C₁₁ and equilibrium spacing a₀ computed from active potential." :
                                 "Uses Anisotropic Stroh solution (Eqs. A5–A16) with (κ, ξ, ζ, g₁, g₂, g₃) and equilibrium spacing a₀ computed from active potential.")
                                .font(.caption2)
                                .foregroundColor(.accentColor)
                        }
                        
                        if config.mode != .volterra && config.mode != .shift {
                            HStack {
                                Text("Random Seed:")
                                    .font(.subheadline)
                                IntField(title: "Seed", value: $config.seed, width: 90)
                                Button(action: { config.randomizeSeed() }) {
                                    Label("Random", systemImage: "dice")
                                }
                                .buttonStyle(.bordered)
                                .controlSize(.small)
                            }
                            
                            VStack(alignment: .leading, spacing: 4) {
                                HStack {
                                    Text("Initial Noise (σ):")
                                        .font(.subheadline)
                                    Spacer()
                                    DoubleField(title: "0.04", value: $config.noiseLevel, width: 75, minValue: 0.0, maxValue: 1.0)
                                }
                                Slider(value: Binding(
                                    get: { config.noiseLevel },
                                    set: { config.noiseLevel = (round($0 * 1000) / 1000) }
                                ), in: 0.0...0.20)
                            }
                        }
                        
                        HStack(spacing: 8) {
                            Toggle(isOn: $config.enableRemeshing) {
                                VStack(alignment: .leading, spacing: 2) {
                                    Text("Adaptive Remeshing (Delaunay Surgery)")
                                        .font(.system(size: 12, weight: .semibold))
                                        .foregroundColor(BlueHour.ice)
                                    HStack(spacing: 4) {
                                        Circle()
                                            .fill(config.enableRemeshing ? Color.green : Color.orange)
                                            .frame(width: 6, height: 6)
                                        Text(config.enableRemeshing ? "Plasticity ON (Edge Flips Active)" : "Elastic Only (Fixed Connectivity — No Slip)")
                                            .font(.system(size: 9.5, weight: .bold))
                                            .foregroundColor(config.enableRemeshing ? Color(red: 0.43, green: 0.91, blue: 0.61) : .orange)
                                    }
                                }
                            }
                            .toggleStyle(.switch)
                        }
                        
                        if config.mode == .shift {
                            Toggle("Perturb Initial Mesh Diagonal (-1e-7)", isOn: $config.shiftPerturbMesh)
                                .font(.caption)
                            Text("Special staircase boundary conditions: Left & bottom edges are supported; upper-left window is shifted horizontally and lower-right window is pushed vertically in alternating steps.")
                                .font(.caption2)
                                .foregroundColor(.accentColor)
                        } else if config.mode != .volterra {
                            Divider().padding(.vertical, 2)
                            
                            HStack {
                                Text("Active Boundary Regime:")
                                    .font(.caption)
                                    .foregroundColor(.secondary)
                                Spacer()
                                HStack(spacing: 4) {
                                    Circle()
                                        .fill(config.isEffectivePeriodicPBC ? Color(red: 0.45, green: 0.90, blue: 0.62) : Color(red: 0.31, green: 0.85, blue: 0.78))
                                        .frame(width: 6, height: 6)
                                    Text(config.isEffectivePeriodicPBC ? "2D Periodic (PBC)" : "Surface Grips / Custom BCs")
                                        .font(.system(size: 10, weight: .bold))
                                        .foregroundColor(config.isEffectivePeriodicPBC ? Color(red: 0.45, green: 0.90, blue: 0.62) : BlueHour.ice)
                                }
                                .padding(.horizontal, 7)
                                .padding(.vertical, 3)
                                .background(BlueHour.pillSurface, in: RoundedRectangle(cornerRadius: 5))
                            }
                        }
                    }
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .padding(8)
                }
    }
    

    @ViewBuilder
    var preconditionerCard: some View {
                // 4. Preconditioning & Energy Relaxation
                VStack(alignment: .leading, spacing: 16) {
                    GroupBox(label: HStack {
                        Label("L-BFGS Preconditioner", systemImage: "bolt.fill")
                        Spacer()
                        HelpPopoverButton(
                            title: "L-BFGS Metric Preconditioner",
                            summary: "Accelerates energy minimization by preconditioning the L-BFGS search direction with a sparse Cholesky factorization (CHOLMOD).",
                            formulaOrTip: "• 'Laplacian (Graph)' or 'Elastic Tangent' dramatically reduces iterations for large crystals (N ≥ 150).\n• Refresh = 0 re-factorizes adaptively when convergence slows.\n• PBC stress control: 'Stiffness' also preconditions the box components (bordered Cholesky); the other metrics run plain L-BFGS there.",
                            docTopic: .solverAndEigenvalues,
                            onOpenDocs: onOpenDocs
                        )
                    }) {
                        VStack(alignment: .leading, spacing: 10) {
                            Picker("Metric", selection: $config.preconditioner) {
                                ForEach(PreconditionerType.allCases) { p in
                                    Text(p.displayName).tag(p)
                                }
                            }
                            
                            if config.preconditioner != .none {
                                HStack {
                                    Text("Active from step:")
                                        .font(.subheadline)
                                    Spacer()
                                    IntField(title: "1", value: $config.precondFromStep, width: 70)
                                }
                                HStack {
                                    Text("Refresh every N steps (0=adaptive):")
                                        .font(.subheadline)
                                    Spacer()
                                    IntField(title: "0", value: $config.precondRefresh, width: 70)
                                }
                            }
                        }
                        .padding(8)
                    }
                }
    }
    
    var stage1RelaxationBCPresetSummary: (title: String, icon: String) {
        if config.isEffectivePeriodicPBC {
            return ("2D Periodic Torus (T² at α = 0)", "repeat.circle.fill")
        }
        if !config.geometryConfig.enabled {
            return ("Standard Fixed Box (α = 0)", "rectangle.inset.filled")
        }
        let s1 = config.geometryConfig.stage1_boundary_rules.filter(\.enabled)
        func kindOf(_ reg: BoundaryRegionSelector) -> BoundaryConditionKindModel? {
            s1.first(where: { $0.region == reg })?.kind
        }
        if config.geometryConfig.isStage1LinkedToLoading {
            return ("Same as Loading Step BCs (α = 0, \(s1.count) active)", "link.circle.fill")
        }
        let isGBRoller = (kindOf(.top) == .rollerX && kindOf(.bottom) == .rollerX && kindOf(.left) == .rollerY && kindOf(.right) == .free)
            || (kindOf(.left) == .rollerY && kindOf(.right) == .rollerY && kindOf(.bottom) == .rollerX && kindOf(.top) == .free)
        if isGBRoller {
            return ("GB Roller BCs (Top/Bot Roller, Left Roller, Right Free)", "arrow.left.and.right")
        }
        let is4Roller = (kindOf(.top) == .rollerX && kindOf(.bottom) == .rollerX && kindOf(.left) == .rollerX && kindOf(.right) == .rollerX)
            || (kindOf(.top) == .rollerY && kindOf(.bottom) == .rollerY && kindOf(.left) == .rollerY && kindOf(.right) == .rollerY)
        if is4Roller {
            return ("4-Edge Roller BCs (\(s1.count) active)", "arrow.up.and.down.and.arrow.left.and.right")
        }
        let isIndentBase = kindOf(.bottom) == .fixed && kindOf(.left) == .rollerY && kindOf(.right) == .rollerY && kindOf(.top) == .free
        if isIndentBase {
            return ("Indent Base BCs (Bot Fixed, Sides RollerY, Top Free)", "pin.circle.fill")
        }
        let isAllFree = kindOf(.bottom) == .free && kindOf(.top) == .free && kindOf(.left) == .free && kindOf(.right) == .free
        if isAllFree {
            return ("All 4 Walls Free Surface (Traction-Free)", "square.dashed")
        }
        return ("Custom Relaxation BCs (\(s1.count) active rules)", "slider.horizontal.3")
    }

    @ViewBuilder
    var stage1RelaxationBCSummaryRow: some View {
        let info = stage1RelaxationBCPresetSummary
        VStack(alignment: .leading, spacing: 4) {
            HStack(spacing: 5) {
                Image(systemName: "checkmark.seal.fill")
                    .foregroundColor(Color(red: 0.45, green: 0.92, blue: 0.62))
                    .font(.caption2)
                if config.geometryConfig.enabled && !config.isEffectivePeriodicPBC {
                    Menu {
                        Section("Stage 1 Relaxation Boundary Conditions (α = 0)") {
                            Button {
                                config.geometryConfig.resetStage1ToGBFrameRollerBCs(forAngleDeg: config.geometryConfig.microstructure.gb_angle_deg)
                            } label: {
                                Label("GB Roller (Default — Top/Bot Roller, Left Roller, Right Free)", systemImage: "checkmark.seal.fill")
                            }
                            Button {
                                config.geometryConfig.relinkStage1ToLoading()
                            } label: {
                                Label("Same as Loading Step BCs (evaluated at α = 0)", systemImage: "link.circle.fill")
                            }
                            Button {
                                let phiRad = config.geometryConfig.microstructure.gb_angle_deg * .pi / 180.0
                                let isVert = abs(cos(phiRad)) >= abs(sin(phiRad))
                                let rk: BoundaryConditionKindModel = isVert ? .rollerX : .rollerY
                                config.geometryConfig.stage1_boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert),
                                    BoundaryZoneRuleModel(region: .top, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert),
                                    BoundaryZoneRuleModel(region: .left, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert),
                                    BoundaryZoneRuleModel(region: .right, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert)
                                ]
                            } label: {
                                Label("4-Edge Roller (Auto X/Y)", systemImage: "arrow.up.and.down.and.arrow.left.and.right")
                            }
                            Button {
                                config.geometryConfig.stage1_boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .left, kind: .rollerY, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .right, kind: .rollerY, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5)
                                ]
                            } label: {
                                Label("Indent Base (Bottom Fixed, Sides RollerY, Top Free)", systemImage: "pin.circle.fill")
                            }
                            Button {
                                config.geometryConfig.stage1_boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .left, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .right, kind: .free, thickness_a0: 1.5)
                                ]
                            } label: {
                                Label("All Free Surface (4 Traction-Free Walls)", systemImage: "square.dashed")
                            }
                        }
                        Divider()
                        Button {
                            geometryBCPreviewStageRaw = "Relaxation Step BCs"
                            inspectorStep = .shapeAndBCs
                            displayTab = .geometryStudio
                        } label: {
                            Label("View & Edit Relaxation BCs on Specimen Canvas →", systemImage: "hand.draw.fill")
                        }
                    } label: {
                        HStack(spacing: 4) {
                            Text(info.title)
                                .font(.caption2.bold())
                            Image(systemName: "chevron.up.chevron.down")
                                .font(.system(size: 8, weight: .bold))
                        }
                        .foregroundColor(Color(red: 0.45, green: 0.92, blue: 0.62))
                    }
                    .menuStyle(.borderlessButton)
                    .fixedSize()
                    .help("Click to change Stage 1 Relaxation BCs or preview them on the Specimen Canvas")
                } else {
                    Text(info.title)
                        .font(.caption2)
                        .foregroundColor(Color(red: 0.45, green: 0.92, blue: 0.62))
                }
            }
            if config.geometryConfig.enabled && !config.isEffectivePeriodicPBC {
                HStack(spacing: 6) {
                    let linked = config.geometryConfig.isStage1LinkedToLoading
                    Label(linked ? "Linked to Loading BCs" : "Custom",
                          systemImage: linked ? "link" : "slider.horizontal.3")
                        .font(.system(size: 10, weight: .semibold))
                        .foregroundColor(linked ? Color(red: 0.45, green: 0.92, blue: 0.62) : .orange)
                        .help(linked
                              ? "Stage 1 follows every change to the Loading BCs."
                              : "Stage 1 has its own rules; edits to the Loading BCs don't change them.")
                    if !linked {
                        Button("Re-link") {
                            config.geometryConfig.relinkStage1ToLoading()
                        }
                        .controlSize(.mini)
                        .help("Copy the Loading BCs into Stage 1 and keep them in sync from now on.")
                    }
                }
            }
            Text("Indenter OFF • Thermal noise OFF during relaxation")
                .font(.system(size: 10))
                .foregroundColor(.secondary)
        }
    }

    @ViewBuilder
    var protocolScheduleCard: some View {
                // 5. Loading Schedule
                if config.mode == .shift {
                    GroupBox(label: Label("Loading Schedule", systemImage: "stairs")) {
                        VStack(alignment: .leading, spacing: 8) {
                            HStack {
                                Text("End shift (in a₀):")
                                    .font(.subheadline)
                                Spacer()
                                DoubleField(title: "2.0", value: $config.shiftAmplitude, width: 80, minValue: 0.001, maxValue: 50.0)
                            }
                            HStack {
                                Text("Step size |du| (in a₀):")
                                    .font(.subheadline)
                                Spacer()
                                DoubleField(title: "0.02", value: $config.shiftStepSize, width: 80, minValue: 0.0001, maxValue: 5.0)
                            }
                            Divider()
                            HStack {
                                Text("Save VTK every N steps:")
                                    .font(.subheadline)
                                Spacer()
                                IntField(title: "50", value: $config.saveVTKInterval, width: 70)
                            }
                            Text("Shifts horizontally then vertically in steps of \(String(format: "%g", abs(config.shiftStepSize))) a₀ (\(config.shiftTotalSteps) steps total).")
                                .font(.caption2)
                                .foregroundColor(.secondary)
                                .fixedSize(horizontal: false, vertical: true)
                        }
                        .padding(8)
                    }
                } else if config.mode != .volterra {
                    GroupBox(label: HStack {
                        Label("Simulation Protocol & Schedule", systemImage: "slider.horizontal.below.square.filled.and.square")
                        Spacer()
                        HelpPopoverButton(
                            title: "Simulation Protocol & Loading Schedule",
                            summary: "Choose between 3 protocols:\n1. Relax Only (α = 0): Equilibrates defects or grain boundaries with zero external load.\n2. Relax → Load: Two-stage handover (equilibrates at α = 0, then shears/loads from α_start to α_end).\n3. Sweep Δθ: Automated multi-angle grain boundary energy curve builder γ_GB(Δθ).",
                            formulaOrTip: "• Step size |dα| = 0.0005–0.001 captures sharp plastic avalanches.\n• Re-anchor reference frame (X₀ ← x_eq) prevents boundary snap at Stage 1 → Stage 2 handover.",
                            docTopic: .quickStart,
                            onOpenDocs: onOpenDocs
                        )
                    }) {
                        VStack(alignment: .leading, spacing: 10) {
                            // 3-Mode Protocol Switcher: 1. Relax Only | 2. Relax -> Load | 3. Sweep Δθ
                            BlueHourSegmentedPicker(
                                selection: $config.protocolMode,
                                items: SimulationProtocolMode.allCases.map { mode in
                                    let (fill, border): (Color, Color) = {
                                        switch mode {
                                        case .relaxOnly:          return (BlueHour.gbTabFill, BlueHour.gbTabBorder)
                                        case .relaxThenLoad:      return (BlueHour.activeTabFill, BlueHour.activeTabBorder)
                                        case .sweepMisorientation: return (Color(red: 0.58, green: 0.34, blue: 0.08), Color.orange)
                                        }
                                    }()
                                    return BlueHourTabItem(
                                        mode,
                                        title: mode.shortTitle,
                                        activeFill: fill,
                                        activeBorder: border
                                    )
                                },
                                scale: .compact,
                                expandEqually: true
                            )
                            .onChange(of: config.protocolMode) { newMode in
                                config.geometryConfig.microstructure.relax_only = (newMode != .relaxThenLoad)
                                if newMode == .relaxThenLoad {
                                    config.geometryConfig.microstructure.pre_relax_gb = true
                                } else {
                                    runner.requestedChartMode = .gbEnergy
                                    displayTab = .curve
                                }
                            }
                            
                            if config.protocolMode == .relaxOnly {
                                // MODE 1: RELAX ONLY
                                VStack(alignment: .leading, spacing: 8) {
                                    HStack(spacing: 6) {
                                        Image(systemName: "checkmark.seal.fill")
                                            .foregroundColor(.green)
                                            .font(.caption)
                                        Text("Relaxation Step (α = 0, Noise OFF)")
                                            .font(.caption.bold())
                                        Spacer()
                                        Button("Relaxation BCs →") {
                                            geometryBCPreviewStageRaw = "Relaxation Step BCs"
                                            inspectorStep = .shapeAndBCs
                                            displayTab = .geometryStudio
                                        }
                                        .buttonStyle(.bordered)
                                        .controlSize(.mini)
                                    }
                                    stage1RelaxationBCSummaryRow
                                    Text("Relaxes the grain boundary / crystal under the Relaxation Step BCs, performs Delaunay core reconstruction until ΔE converges, saves the equilibrium VTK, and records γ_GB(Δθ).")
                                        .font(.caption2)
                                        .foregroundColor(.secondary)
                                }
                                .padding(8)
                                .background(Color.green.opacity(0.08), in: RoundedRectangle(cornerRadius: 6))
                                
                            } else if config.protocolMode == .relaxThenLoad {
                                // MODE 2: RELAX -> LOAD (Two-Stage Handover)
                                VStack(alignment: .leading, spacing: 7) {
                                    HStack(spacing: 5) {
                                        Circle().fill(Color.green).frame(width: 7, height: 7)
                                        Text(config.pbcRelaxStrainApplies && config.pbcRelaxStrain != 0
                                             ? "1. Relaxation Step (F₁₂ = \(String(format: "%g", config.pbcRelaxStrain)), strain control, Noise ON)"
                                             : "1. Relaxation Step (α = 0, Noise OFF)")
                                            .font(.caption.bold())
                                        Spacer()
                                        Button("Relaxation BCs →") {
                                            geometryBCPreviewStageRaw = "Relaxation Step BCs"
                                            inspectorStep = .shapeAndBCs
                                            displayTab = .geometryStudio
                                        }
                                        .buttonStyle(.bordered)
                                        .controlSize(.mini)
                                    }
                                    Toggle("Equilibrate crystal / GB before loading", isOn: $config.geometryConfig.microstructure.pre_relax_gb)
                                        .font(.caption)
                                    if config.pbcRelaxStrainApplies {
                                        HStack {
                                            Text("Relax at shear strain F₁₂ (0 = off):")
                                                .font(.caption)
                                            Spacer()
                                            DoubleField(title: "0.0", value: $config.pbcRelaxStrain, width: 70)
                                        }
                                        Text(config.pbcRelaxBoxStress
     ? "Holds the periodic box at F₁₂ under strain control with the initial noise, so dislocations nucleate on the unstable branch (e.g. 0.14 in a large box). The cell is then relaxed to σ = 0, and stress loading rises from 0; α_start is not used."
     : "Holds the periodic box at F₁₂ under strain control with the initial noise, so dislocations nucleate on the unstable branch (e.g. 0.14 in a large box). Stress loading then rises from the relaxed stress; α_start is not used.")
                                            .font(.caption2)
                                            .foregroundColor(.secondary)
                                            .fixedSize(horizontal: false, vertical: true)
                                    }
                                    if config.geometryConfig.microstructure.pre_relax_gb {
                                        stage1RelaxationBCSummaryRow
                                        Toggle("Re-anchor reference frame (X₀ ← x_eq)", isOn: $config.geometryConfig.microstructure.reanchor_ref_after_relax)
                                            .font(.caption)
                                            .help("Prevents boundary snap by measuring Loading Step boundary displacements and indenter surface contact from the relaxed positions.")
                                    }
                                    
                                    Divider().padding(.vertical, 2)
                                    
                                    HStack(spacing: 5) {
                                        Circle().fill(Color.blue).frame(width: 7, height: 7)
                                        Text("2. Loading Step (Affine to α_start, Noise ON)")
                                            .font(.caption.bold())
                                        Spacer()
                                        Button("BCs & Indenter →") {
                                            geometryBCPreviewStageRaw = "Loading Step BCs & Indenter"
                                            inspectorStep = .shapeAndBCs
                                            displayTab = .geometryStudio
                                        }
                                        .buttonStyle(.bordered)
                                        .controlSize(.mini)
                                    }
                                    
                                    let indenterActive = config.geometryConfig.indenter.enabled
                                    let hasDrivenBC = config.geometryConfig.boundary_rules.contains {
                                        $0.enabled && ($0.kind == .prescribed || $0.kind == .affine || $0.kind.isForceControl)
                                    }
                                    let isForceControl = config.pbcForceControlPreset != nil || (config.geometryConfig.enabled &&
                                        config.geometryConfig.boundary_rules.contains { $0.enabled && $0.kind.isForceControl })
                                    if indenterActive {
                                        HStack(spacing: 5) {
                                            Image(systemName: "arrow.down.to.line.compact")
                                                .foregroundColor(.yellow)
                                                .font(.caption2)
                                            Text("Nanoindenter (\(config.geometryConfig.indenter.shape.displayName), δ_max = \(String(format: "%.1f", config.geometryConfig.indenter.max_depth_a0))a₀) + \(config.geometryConfig.boundary_rules.filter(\.enabled).count) BCs")
                                                .font(.caption2)
                                                .foregroundColor(BlueHour.ice)
                                        }
                                    } else if hasDrivenBC {
                                        HStack(spacing: 5) {
                                            Image(systemName: "arrow.up.and.down.and.sparkles")
                                                .foregroundColor(BlueHour.ice)
                                                .font(.caption2)
                                            Text("Using BCs & Indenter rules (\(config.geometryConfig.boundary_rules.filter(\.enabled).count) active, \(config.geometryConfig.primary_stress_component))")
                                                .font(.caption2)
                                                .foregroundColor(BlueHour.ice)
                                        }
                                    } else {
                                        HStack(spacing: 5) {
                                            Image(systemName: "exclamationmark.triangle.fill")
                                                .foregroundColor(.orange)
                                                .font(.caption2)
                                            Text("No driven load or Indenter enabled in BCs & Indenter")
                                                .font(.caption2)
                                                .foregroundColor(.orange)
                                        }
                                    }
                                    
                                    if config.isPeriodicLoadingRun {
                                        VStack(alignment: .leading, spacing: 4) {
                                            HStack {
                                                Text("Periodic box control:").font(.subheadline)
                                                Spacer()
                                                Picker("", selection: $config.pbcStressControl) {
                                                    Text("Strain (F₁₂ = α)").tag("none")
                                                    Text("Cauchy shear σ_xy = α").tag("cauchy_shear")
                                                    Text("Cauchy uniaxial σ_yy = α").tag("cauchy_uniaxial_y")
                                                    Text("Cauchy uniaxial σ_xx = α").tag("cauchy_uniaxial_x")
                                                    Text("Nominal shear P₁₂ = α").tag("shear")
                                                    Text("Nominal uniaxial P₂₂ = α").tag("uniaxial_y")
                                                    Text("Nominal uniaxial P₁₁ = α").tag("uniaxial_x")
                                                    Text("Shear strain, free normals").tag("relax_normal")
                                                }
                                                .labelsHidden()
                                                .frame(width: 210)
                                            }
                                            Toggle(config.pbcRelaxStrainApplies && config.pbcRelaxStrain != 0
       ? "Relax box stress to zero after the relaxation step (σ_xx = σ_yy = σ_xy = 0)"
       : "Relax box stress to zero at α = 0 (σ_xx = σ_yy = σ_xy = 0)", isOn: $config.pbcRelaxBoxStress)
                                                .font(.caption)
                                            Text("Stress control solves the box F̄ (upper triangular) with the atoms on H = E − A₀ Pᵗ : (F̄ − I). Nominal presets fix P (force per reference length); Cauchy presets fix the true stress σ by updating Pᵗ = J σ F̄⁻ᵀ until σ settles. The other in-plane stresses are zero. Past the limit load the run stops cleanly.")
                                                .font(.caption2)
                                                .foregroundColor(.secondary)
                                                .fixedSize(horizontal: false, vertical: true)
                                        }
                                        .padding(6)
                                        .background(BlueHour.midnight.opacity(0.35), in: RoundedRectangle(cornerRadius: 6))
                                    }

                                    let stressNoun = (config.pbcForceControlPreset?.hasPrefix("cauchy_") ?? false) ? "Cauchy stress" : "nominal stress"
                                    let relaxStrainOn = config.pbcRelaxStrainApplies && config.pbcRelaxStrain != 0
                                    VStack(alignment: .leading, spacing: 6) {
                                        if relaxStrainOn {
                                            HStack {
                                                Text("Start \(stressNoun):")
                                                    .font(.subheadline)
                                                Spacer()
                                                Text(config.pbcRelaxBoxStress
                                                     ? "0, after relaxing the cell to σ = 0"
                                                     : "relaxed σ₀ at F₁₂ = \(String(format: "%g", config.pbcRelaxStrain))")
                                                    .font(.caption)
                                                    .foregroundColor(.secondary)
                                            }
                                            .help(config.pbcRelaxBoxStress
                                                  ? "After the relaxation step the cell is relaxed to σ = 0; the stress targets are then dα, 2dα, … up to α_end; α_start is not used."
                                                  : "After the relaxation step the stress targets are σ₀ + dα, σ₀ + 2dα, … up to α_end; α_start is not used.")
                                        } else {
                                            HStack {
                                                Text(indenterActive ? "Start depth ratio α_start:" : (isForceControl ? "Start \(stressNoun) α_start:" : "Start strain |α_start|:"))
                                                    .font(.subheadline)
                                                Spacer()
                                                DoubleField(title: "0.0", value: $config.alphaStart, width: 80)
                                            }
                                        }
                                        HStack {
                                            Text(indenterActive ? "End depth ratio α_end:" : (isForceControl ? "End \(stressNoun) α_end:" : "End strain |α_end|:"))
                                                .font(.subheadline)
                                            Spacer()
                                            DoubleField(title: "0.25", value: $config.alphaEnd, width: 80)
                                        }
                                        HStack {
                                            Text(isForceControl ? "Stress step |dα|:" : "Step size |dα|:")
                                                .font(.subheadline)
                                            Spacer()
                                            DoubleField(title: "0.0005", value: $config.stepSize, width: 90)
                                        }
                                        Divider()
                                        HStack {
                                            Text("Save VTK every N steps:")
                                                .font(.subheadline)
                                            Spacer()
                                            IntField(title: "50", value: $config.saveVTKInterval, width: 70)
                                        }
                                    }
                                }
                                .padding(8)
                                .background(BlueHour.pillSurface.opacity(0.55), in: RoundedRectangle(cornerRadius: 6))
                                
                            } else {
                                // MODE 3: SWEEP Δθ (Continuous or CSL Grain Boundary Energy Curve Builder)
                                VStack(alignment: .leading, spacing: 8) {
                                    HStack(spacing: 6) {
                                        Image(systemName: "chart.xyaxis.line")
                                            .foregroundColor(.orange)
                                            .font(.caption)
                                        Text("Misorientation Sweep γ_GB(Δθ) (α = 0)")
                                            .font(.caption.bold())
                                    }
                                    
                                    BlueHourSegmentedPicker(
                                        selection: $config.sweepContinuousMode,
                                        items: [
                                            BlueHourTabItem(true, title: "Continuous Δθ Grid", activeFill: Color(red: 0.58, green: 0.34, blue: 0.08), activeBorder: .orange),
                                            BlueHourTabItem(false, title: "Discrete Σ Catalog", activeFill: Color(red: 0.58, green: 0.34, blue: 0.08), activeBorder: .orange)
                                        ],
                                        scale: .compact,
                                        expandEqually: true
                                    )
                                    
                                    HStack {
                                        Text("Half-Angle θ_min (°):")
                                            .font(.caption)
                                        Spacer()
                                        DoubleField(title: "0.0", value: $config.sweepThetaMinDeg, width: 65, minValue: 0.0, maxValue: 44.5)
                                    }
                                    HStack {
                                        Text("Half-Angle θ_max (°):")
                                            .font(.caption)
                                        Spacer()
                                        DoubleField(title: config.latticeSymmetry == .triangular ? "30.0" : "45.0",
                                                    value: $config.sweepThetaMaxDeg,
                                                    width: 65,
                                                    minValue: 0.5,
                                                    maxValue: config.latticeSymmetry == .triangular ? 30.0 : 45.0)
                                    }
                                    
                                    if config.sweepContinuousMode {
                                        HStack(spacing: 6) {
                                            Text("Step d(Δθ) (°):")
                                                .font(.caption)
                                            Spacer()
                                            ForEach([1.0, 2.0, 3.0], id: \.self) { st in
                                                Button("\(Int(st))°") {
                                                    config.sweepDeltaThetaStepDeg = st
                                                }
                                                .buttonStyle(.bordered)
                                                .controlSize(.mini)
                                            }
                                            DoubleField(title: "2.0", value: $config.sweepDeltaThetaStepDeg, width: 52, minValue: 0.5, maxValue: 15.0)
                                        }
                                        Toggle("Include exact low-Σ cusp angles (Σ5, Σ7, Σ13)", isOn: $config.sweepIncludeExactCusps)
                                            .font(.caption2)
                                    } else {
                                        Toggle("Curated CSL catalog (0°–90° arch, 21 angles)", isOn: $config.sweepUseCuratedCSLOnly)
                                            .font(.caption2)
                                    }
                                    
                                    Toggle("Auto-adjust box to commensurate K·L_CSL per angle", isOn: $config.sweepAutoCommensurateBox)
                                        .font(.caption2)
                                        .help("Automatically sets each angle's box size to K·round(L_CSL) closest to your System Geometry NX×NY.")
                                    
                                    HStack(spacing: 6) {
                                        Toggle("Auto-scan parallel shift δ_∥ (min γ_GB per angle)", isOn: $config.geometryConfig.microstructure.auto_scan_gb_shift)
                                            .font(.caption2)
                                            .help("Coffman–Sethna γ-surface scan: tries N tangential shifts δ_∥ at α = 0 for each angle and keeps the global minimum γ_GB(Int) (saves gb_shift_scan.csv).")
                                        if config.geometryConfig.microstructure.auto_scan_gb_shift {
                                            Spacer()
                                            Stepper("N=\(config.geometryConfig.microstructure.gb_shift_scan_steps)",
                                                    value: $config.geometryConfig.microstructure.gb_shift_scan_steps,
                                                    in: 2...25)
                                                .font(.caption2.monospacedDigit())
                                        }
                                    }
                                    
                                    let cands = config.sweepCSLCandidates
                                    let previewStr = cands.prefix(8).map {
                                        $0.sigma > 0 ? String(format: "%.1f°(Σ%d)", $0.fullMisoriDeg, $0.sigma) : String(format: "%.1f°", $0.fullMisoriDeg)
                                    }.joined(separator: ", ")
                                    Text(config.sweepAutoCommensurateBox
                                         ? "Target box ≈ \(config.nx)×\(config.ny) a₀ (each angle snaps to K·L_CSL near \(config.nx)a₀)"
                                         : "Uniform box size: \(config.nx)×\(config.ny) a₀ across all \(cands.count) angles")
                                        .font(.system(size: 10, weight: .semibold, design: .monospaced))
                                        .foregroundColor(BlueHour.ice)
                                    Text("Scheduled \(cands.count) angles (Δθ = 2θ): \(previewStr)\(cands.count > 8 ? "..." : "")")
                                        .font(.system(size: 10, design: .monospaced))
                                        .foregroundColor(.secondary)
                                        .fixedSize(horizontal: false, vertical: true)
                                    
                                    Button(action: {
                                        displayTab = .curve
                                        runner.requestedChartMode = .gbEnergy
                                        runner.startCSLSweep(config: config, candidates: cands)
                                    }) {
                                        Label("Launch Δθ Angle Sweep (\(cands.count) runs)", systemImage: "play.circle.fill")
                                            .frame(maxWidth: .infinity)
                                    }
                                    .buttonStyle(.borderedProminent)
                                    .tint(.orange)
                                    .controlSize(.small)
                                    .disabled(runner.status.isRunning || cands.isEmpty)
                                    
                                    if !runner.gbEnergyPoints.isEmpty {
                                        HStack(spacing: 6) {
                                            Button(action: { runner.openSweepTextFile() }) {
                                                Label("Open angle_vs_energy.txt", systemImage: "doc.text")
                                                    .font(.system(size: 10, weight: .semibold))
                                                    .frame(maxWidth: .infinity)
                                            }
                                            .buttonStyle(.bordered)
                                            .controlSize(.mini)
                                            
                                            Button(action: { runner.openSweepRelaxedVTKFolder() }) {
                                                Label("Open Relaxed VTKs", systemImage: "folder")
                                                    .font(.system(size: 10, weight: .semibold))
                                                    .frame(maxWidth: .infinity)
                                            }
                                            .buttonStyle(.bordered)
                                            .controlSize(.mini)
                                        }
                                    }
                                }
                                .padding(8)
                                .background(Color.orange.opacity(0.08), in: RoundedRectangle(cornerRadius: 6))
                            }
                        }
                        .padding(8)
                    }
                }
                
    }
    
    @ViewBuilder
    var solverAndOutputCards: some View {
                VStack(alignment: .leading, spacing: 16) {
                    // 6. Stability Monitor & Eigenvalues
                    if config.mode != .shift {
                        GroupBox(label: HStack {
                            Label("Stability & Eigenvalues", systemImage: "waveform.path.ecg")
                            Spacer()
                            HelpPopoverButton(
                                title: "Hessian Stability & Soft Modes",
                                summary: "Computes the lowest eigenvalues λ_min of the tangent stiffness matrix H = ∂²E/∂u² via shift-invert Lanczos to detect incipient plastic instabilities and soft dislocation core modes.",
                                formulaOrTip: "• λ_min → 0 signals a saddle-node bifurcation (plastic avalanche).",
                                docTopic: .solverAndEigenvalues,
                                onOpenDocs: onOpenDocs
                            )
                        }) {
                            VStack(alignment: .leading, spacing: 10) {
                                Toggle(config.mode == .volterra ? "Analyze Dislocation Core Stability" : "Compute Lowest Stiffness Eigenvalues", isOn: $config.enableEigenvalues)
                                    .toggleStyle(.switch)
                                
                                if config.enableEigenvalues {
                                    if config.mode == .volterra {
                                        HStack {
                                            Text("Modes to compute:")
                                            Spacer()
                                            Stepper("\(config.eigModes)", value: $config.eigModes, in: 1...20)
                                        }
                                        HStack {
                                            Text("Soft modes exported:")
                                            Spacer()
                                            Stepper("\(config.eigVectors)", value: $config.eigVectors, in: 0...10)
                                        }
                                        Picker("Solver", selection: $config.eigSolver) {
                                            ForEach(EigenSolverType.allCases) { s in
                                                Text(s.displayName).tag(s)
                                            }
                                        }
                                        Text("Computes the lowest eigenvalues and soft deformation modes of the relaxed dislocation core via Cholesky shift-invert Lanczos.")
                                            .font(.caption2)
                                            .foregroundColor(.secondary)
                                    } else {
                                        HStack {
                                            Text("Every N steps:")
                                            Spacer()
                                            IntField(title: "5", value: $config.eigEvery, width: 60)
                                        }
                                        Toggle("Compute at avalanches / stress jumps", isOn: $config.eigAtAvalanche)
                                        HStack {
                                            Text("Modes to compute:")
                                            Spacer()
                                            Stepper("\(config.eigModes)", value: $config.eigModes, in: 1...20)
                                        }
                                        HStack {
                                            Text("Soft modes exported:")
                                            Spacer()
                                            Stepper("\(config.eigVectors)", value: $config.eigVectors, in: 0...10)
                                        }
                                        Picker("Solver", selection: $config.eigSolver) {
                                            ForEach(EigenSolverType.allCases) { s in
                                                Text(s.displayName).tag(s)
                                            }
                                        }
                                    }
                                }
                            }
                            .padding(8)
                        }
                    }
                    
                    // 7. Data Saving & Output Controls
                    GroupBox(label: HStack {
                        Label("Output & Checkpoint Controls", systemImage: "externaldrive")
                        Spacer()
                        HelpPopoverButton(
                            title: "VTK Snapshots & Checkpoints",
                            summary: "Controls how frequently Legacy VTK meshes (.vtk) for ParaView and binary simulation checkpoints are written to disk.",
                            formulaOrTip: "• 'Save Surgery VTK Snapshots' writes an extra VTK frame whenever Delaunay flips occur.",
                            docTopic: .solverAndEigenvalues,
                            onOpenDocs: onOpenDocs
                        )
                    }) {
                        VStack(alignment: .leading, spacing: 8) {
                            Toggle("Inner iterations trace (--trace=1)", isOn: $config.traceInnerIterations)
                            Toggle("Save Surgery VTK Snapshots (--surgery-vtk)", isOn: $config.saveSurgeryVTK)
                            Toggle("Save Legacy triangle_data", isOn: $config.saveTriangleData)
                            
                            if config.mode != .shift && config.mode != .volterra {
                                if config.protocolMode != .relaxThenLoad {
                                    HStack {
                                        Text("Save VTK every N steps:")
                                        Spacer()
                                        IntField(title: "50", value: $config.saveVTKInterval, width: 70)
                                    }
                                }
                                HStack {
                                    Text("Checkpoint every N steps:")
                                    Spacer()
                                    IntField(title: "500", value: $config.checkpointInterval, width: 70)
                                }
                                HStack {
                                    Text("Stress drop threshold Δσ/σ:")
                                    Spacer()
                                    DoubleField(title: "0.10", value: $config.stressDropThreshold, width: 70)
                                }
                            }
                        }
                        .padding(8)
                    }
                    
                    // 8. Hardware & Threads
                    GroupBox(label: Label("Hardware & CPU Threads", systemImage: "cpu")) {
                        VStack(alignment: .leading, spacing: 8) {
                            HStack {
                                Text("OpenMP threads (FEM loops):")
                                Spacer()
                                Stepper("\(config.ompThreads)", value: $config.ompThreads, in: 1...64)
                            }
                            HStack {
                                Text("BLAS threads (CHOLMOD):")
                                Spacer()
                                Stepper("\(config.blasThreads)", value: $config.blasThreads, in: 1...64)
                            }
                        }
                        .padding(8)
                    }
                    
                    // 9. Working & Output Directory
                    GroupBox(label: Label("Output Directory", systemImage: "folder.fill")) {
                        VStack(alignment: .leading, spacing: 6) {
                            Text(config.targetDirectory)
                                .font(.system(size: 10, design: .monospaced))
                                .lineLimit(2)
                                .truncationMode(.middle)
                                .foregroundColor(.secondary)
                            
                            HStack {
                                Button("Change Base Folder...") {
                                    let panel = NSOpenPanel()
                                    panel.canChooseFiles = false
                                    panel.canChooseDirectories = true
                                    panel.allowsMultipleSelection = false
                                    if panel.runModal() == .OK, let url = panel.url {
                                        config.projectRoot = url.path
                                    }
                                }
                                .buttonStyle(.bordered)
                                .controlSize(.small)
                                
                                Spacer()
                                
                                Button("Reset") {
                                    config.projectRoot = SimulationConfig.detectProjectRoot()
                                }
                                .buttonStyle(.borderless)
                                .controlSize(.small)
                            }
                        }
                        .padding(8)
                    }
                }
    }
}
