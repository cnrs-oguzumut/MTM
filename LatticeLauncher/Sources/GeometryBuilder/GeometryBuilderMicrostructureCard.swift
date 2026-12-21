import SwiftUI

extension GeometryBuilderView {
    // MARK: - Right Inspector Cards
    var crystalLatticeCard: some View {
        GroupBox(label: Label("Discrete Crystal & Rotation (Fills Box)", systemImage: "atom")) {
            VStack(alignment: .leading, spacing: 8) {
                Text("Step 1: The discrete crystal lattice completely fills the rectangular bounding box [0, Lx] × [0, Ly] at rotation angle θ. Step 2: Macroscopic geometry then carves the outer shape, cutouts, and regional boundary conditions.")
                    .font(.caption2)
                    .foregroundColor(.secondary)
                
                HStack {
                    Text("Symmetry:")
                        .font(.caption.bold())
                    Spacer()
                    BlueHourSegmentedPicker(
                        selection: $config.latticeSymmetry,
                        items: LatticeSymmetry.allCases.map { sym in
                            BlueHourTabItem(sym, title: sym.displayName)
                        },
                        scale: .compact
                    )
                }
                
                Toggle(isOn: $config.useRotation) {
                    Text("Rotate Crystal Lattice (Angle θ)")
                        .font(.caption.bold())
                }
                .toggleStyle(.checkbox)
                
                if config.useRotation {
                    VStack(alignment: .leading, spacing: 6) {
                        HStack {
                            Text("Rotation Angle θ:")
                                .font(.caption2.bold())
                            Spacer()
                            DoubleField(title: "0.0", value: $config.rotationAngle, width: 60, minValue: 0.0, maxValue: 360.0)
                            Text("°").font(.caption2)
                        }
                        Slider(value: $config.rotationAngle, in: 0.0...360.0, step: 0.5)
                        
                        HStack(spacing: 5) {
                            Text("Angles:")
                                .font(.caption2)
                                .foregroundColor(.secondary)
                            ForEach([0.0, 15.0, 30.0, 45.0, 60.0, 90.0], id: \.self) { deg in
                                selectableChipButton(
                                    title: "\(Int(deg))°",
                                    isSelected: abs(config.rotationAngle - deg) < 0.05
                                ) {
                                    config.rotationAngle = deg
                                }
                            }
                        }
                    }
                    .padding(6)
                    .background(BlueHour.midnight.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
                }
                
                HStack {
                    Image(systemName: "checkmark.shield")
                        .foregroundColor(Color(red: 0.31, green: 0.85, blue: 0.78))
                    Text("Discrete unit-cell spacing a₀ is strictly preserved.")
                        .font(.system(size: 9.5))
                        .foregroundColor(BlueHour.mist)
                }
            }
            .padding(6)
        }
    }
    
    // MARK: - Microstructure Card (Bicrystal & 2D Voronoi Polycrystal)
    var microstructureCard: some View {
        GroupBox(label: HStack {
            Label("Grains & Dislocations", systemImage: "square.split.diagonal.2x2")
            Spacer()
            HelpPopoverButton(
                title: "Microstructure, Grain Boundaries & Periodic Dislocations",
                summary: "Choose between:\n• Single Crystal: Defect-free crystal block.\n• Bicrystal (GB): Symmetric tilt or general grain boundary with Σ CSL presets.\n• 2D Voronoi: Multi-grain polycrystal or Tri-Crystal Y-junction.\n• Periodic Dislocs: Multi-plane edge dislocation dipoles (up to 100 dislocations) on a 2D periodic torus.\n• Subgrains: Hallberg et al. (2026) periodic CSL subgrain network with optional Σ13 HAGB framing band.",
                formulaOrTip: "• For Periodic Dislocs: Net Burgers vector Σ b_k = 0 is required for 2D PBC.\n• For Subgrains: Toggle HAGB frame ON (Fig. 1a) vs OFF (Fig. 1b LAGB-only) for controlled recovery studies.",
                docTopic: config.geometryConfig.microstructure.mode == .periodicDislocations ? .dislocationsGuide : (config.geometryConfig.microstructure.mode == .subgrainNetwork ? .thermalLangevin : .grainBoundaries),
                onOpenDocs: onOpenDocs
            )
        }) {
            VStack(alignment: .leading, spacing: 8) {
                BlueHourSegmentedPicker(
                    selection: $config.geometryConfig.microstructure.mode,
                    items: [
                        BlueHourTabItem(.singleCrystal, title: "Single", helpText: "Defect-free single crystal"),
                        BlueHourTabItem(.bicrystal, title: "Bicrystal", helpText: "Symmetric tilt or general grain boundary"),
                        BlueHourTabItem(.voronoi, title: "Voronoi", helpText: "2D Voronoi polycrystal or Tri-Crystal"),
                        BlueHourTabItem(.periodicDislocations, title: "Dislocs", helpText: "Periodic edge dislocation dipoles"),
                        BlueHourTabItem(.subgrainNetwork, title: "Subgrains", helpText: "Hallberg et al. (2026) CSL subgrain network with optional Σ13 HAGB frame")
                    ],
                    scale: .compact,
                    expandEqually: true
                )
                .onChange(of: config.geometryConfig.microstructure.mode) { newMode in
                    if newMode != .singleCrystal {
                        config.geometryConfig.enabled = true
                        if newMode == .bicrystal {
                            config.boundaryCondition = .fixed
                            // Ensure default loading is Simple Shear, never accidental Tension Y
                            if config.activeMechanicalLoading == .uniaxialTensionY {
                                config.applyMechanicalLoading(.simpleShearPos)
                            }
                        } else if newMode == .voronoi {
                            if config.geometryConfig.microstructure.seeds.isEmpty {
                                regenerateVoronoiSeeds()
                            }
                            // Relax grain boundaries under a minimal anchor rather than the clamped loading grips
                            if config.geometryConfig.isStage1LinkedToLoading {
                                config.geometryConfig.resetStage1ToMinimalAnchor()
                            }
                        } else if newMode == .periodicDislocations {
                            let hasOutOfBounds = config.geometryConfig.microstructure.dislocations.contains {
                                $0.glide_plane_row < 1 || $0.glide_plane_row >= config.ny - 1
                            }
                            if config.geometryConfig.microstructure.dislocations.isEmpty || hasOutOfBounds {
                                config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: config.ny)
                            }
                            config.boundaryCondition = .periodic
                            config.noiseLevel = 0.0
                        } else if newMode == .subgrainNetwork {
                            config.boundaryCondition = .periodic
                            config.noiseLevel = 0.0
                        }
                    }
                }
                .onChange(of: config.ny) { newNy in
                    if config.geometryConfig.microstructure.mode == .periodicDislocations &&
                        config.geometryConfig.microstructure.dislocation_layout != DislocationLayoutPreset.custom.rawValue {
                        config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: newNy)
                    }
                }
                
                if config.geometryConfig.microstructure.mode == .bicrystal {
                    let isTri = (config.latticeSymmetry == .triangular)
                    let phiGB = config.geometryConfig.microstructure.gb_angle_deg
                    let phiRad = phiGB * .pi / 180.0
                    let isMostlyVertical = abs(cos(phiRad)) >= abs(sin(phiRad))
                    let currentHalfTilt = max(0.0, 0.5 * abs(config.geometryConfig.microstructure.theta2_deg - config.geometryConfig.microstructure.theta1_deg))
                    let cslMatch = CSLRationalizer.closestMatch(forHalfAngleDeg: currentHalfTilt, maxIndex: 18, isTriangular: isTri)
                    let isExactCSL = abs(abs(config.geometryConfig.microstructure.theta1_deg - phiGB) - cslMatch.halfAngleDeg) < 0.025 &&
                                     abs(abs(config.geometryConfig.microstructure.theta2_deg - phiGB) - cslMatch.halfAngleDeg) < 0.025
                    let periodRadicand = max(1, Int(round(cslMatch.periodA0 * cslMatch.periodA0)))

                    let isVerticalGBSelected = abs(phiGB) < 0.5 || abs(abs(phiGB) - 180.0) < 0.5
                    let isHorizontalGBSelected = abs(abs(phiGB) - 90.0) < 0.5

                    VStack(alignment: .leading, spacing: 6) {
                        HStack(spacing: 5) {
                            selectableChipButton(
                                title: "Vertical GB (ϕ=0°)",
                                isSelected: isVerticalGBSelected
                            ) {
                                config.geometryConfig.microstructure.gb_cx = 0.50
                                config.geometryConfig.microstructure.gb_cy = 0.50
                                config.geometryConfig.rotateBicrystalOrientation(toAngleDeg: 0.0)
                            }
                            
                            selectableChipButton(
                                title: "Horizontal GB (ϕ=90°)",
                                isSelected: isHorizontalGBSelected
                            ) {
                                config.geometryConfig.microstructure.gb_cx = 0.50
                                config.geometryConfig.microstructure.gb_cy = 0.50
                                config.geometryConfig.rotateBicrystalOrientation(toAngleDeg: 90.0)
                            }
                            
                            Menu {
                                ForEach(isTri ? CSLRationalizer.curatedTriangularCatalog : CSLRationalizer.curatedCatalog) { item in
                                    Button(item.shortLabel) {
                                        applyCSLMatch(item, applyAnalyticGap: autoUpdateGBSeamParams)
                                    }
                                }
                            } label: {
                                HStack(spacing: 3) {
                                    Image(systemName: "list.bullet.rectangle")
                                        .font(.system(size: 9))
                                    Text("CSL Catalog")
                                        .font(.system(size: 9.5, weight: .semibold))
                                }
                                .foregroundColor(Color(red: 1.0, green: 0.85, blue: 0.40))
                                .padding(.horizontal, 6)
                                .padding(.vertical, 3)
                            }
                            .menuStyle(.borderlessButton)
                            .background(BlueHour.midnight.opacity(0.90), in: RoundedRectangle(cornerRadius: 5))
                            .overlay(
                                RoundedRectangle(cornerRadius: 5)
                                    .strokeBorder(Color(red: 1.0, green: 0.82, blue: 0.35).opacity(0.75), lineWidth: 1.0)
                            )
                        }
                        
                        HStack(spacing: 4) {
                            Text("Quick CSL:")
                                .font(.system(size: 9.5, weight: .semibold))
                                .foregroundColor(BlueHour.mist)
                            if isTri {
                                selectableChipButton(
                                    title: "Σ7 (21.8°) ±10.89°",
                                    isSelected: isExactCSL && cslMatch.m == 4 && cslMatch.n == 1
                                ) {
                                    applyCSLMatch(CSLRationalizer.makeTriangularMatch(m: 4, n: 1), applyAnalyticGap: autoUpdateGBSeamParams)
                                }
                                
                                selectableChipButton(
                                    title: "Σ13 (27.8°) ±13.90°",
                                    isSelected: isExactCSL && cslMatch.m == 3 && cslMatch.n == 1
                                ) {
                                    applyCSLMatch(CSLRationalizer.makeTriangularMatch(m: 3, n: 1), applyAnalyticGap: autoUpdateGBSeamParams)
                                }

                                selectableChipButton(
                                    title: "Σ13 (32.2°) ±16.10°",
                                    isSelected: isExactCSL && cslMatch.m == 5 && cslMatch.n == 2
                                ) {
                                    applyCSLMatch(CSLRationalizer.makeTriangularMatch(m: 5, n: 2), applyAnalyticGap: autoUpdateGBSeamParams)
                                }
                            } else {
                                selectableChipButton(
                                    title: "Σ5 (310) ±18.43°",
                                    isSelected: isExactCSL && cslMatch.m == 3 && cslMatch.n == 1
                                ) {
                                    applyCSLMatch(CSLRationalizer.makeMatch(m: 3, n: 1), applyAnalyticGap: autoUpdateGBSeamParams)
                                }
                                
                                selectableChipButton(
                                    title: "Σ5 (210) ±26.57°",
                                    isSelected: isExactCSL && cslMatch.m == 2 && cslMatch.n == 1
                                ) {
                                    applyCSLMatch(CSLRationalizer.makeMatch(m: 2, n: 1), applyAnalyticGap: autoUpdateGBSeamParams)
                                }

                                selectableChipButton(
                                    title: "Σ13 (320) ±33.69°",
                                    isSelected: isExactCSL && cslMatch.m == 3 && cslMatch.n == 2
                                ) {
                                    applyCSLMatch(CSLRationalizer.makeMatch(m: 3, n: 2), applyAnalyticGap: autoUpdateGBSeamParams)
                                }
                            }
                        }
                        
                        // General (m, n) CSL Rationalizer Box (gb_code / aimsgb)
                        VStack(alignment: .leading, spacing: 5) {
                            HStack(spacing: 4) {
                                Image(systemName: isExactCSL ? "checkmark.seal.fill" : "wand.and.stars")
                                    .foregroundColor(isExactCSL ? Color(red: 0.45, green: 0.90, blue: 0.62) : Color(red: 0.31, green: 0.85, blue: 0.78))
                                    .font(.system(size: 10))
                                Text("CSL Rationalizer (\(cslMatch.m),\(cslMatch.n)): Σ\(cslMatch.sigma) (\(cslMatch.m) \(cslMatch.n) 0)")
                                    .font(.system(size: 10, weight: .bold))
                                    .foregroundColor(BlueHour.ice)
                                Spacer()
                                Text(String(format: "±%.3f° (Δθ=%.2f°)", cslMatch.halfAngleDeg, cslMatch.fullMisoriDeg))
                                    .font(.system(size: 9.5, weight: .semibold, design: .monospaced))
                                    .foregroundColor(Color(red: 1.0, green: 0.82, blue: 0.35))
                            }
                            
                            Text(String(format: "L_CSL = √%d a₀ = %.3f a₀ • d_(%d%d) = %.3f a₀ • d_min = %.2f a₀ • δ_⊥* = %.2f a₀",
                                        periodRadicand,
                                        cslMatch.periodA0,
                                        cslMatch.m, cslMatch.n,
                                        cslMatch.layerSpacingA0,
                                        cslMatch.recommendedDMinA0,
                                        cslMatch.recommendedGapA0))
                                .font(.system(size: 9, design: .monospaced))
                                .foregroundColor(.secondary)
                            
                            HStack(spacing: 4) {
                                Button(action: {
                                    applyCSLMatch(cslMatch, applyAnalyticGap: autoUpdateGBSeamParams)
                                }) {
                                    Label(isExactCSL ? "Re-Sync (\(cslMatch.m),\(cslMatch.n)) Box & BCs" : "Snap to Exact (\(cslMatch.m),\(cslMatch.n)) CSL + Box & BCs",
                                          systemImage: "scope")
                                        .font(.system(size: 9.5, weight: .semibold))
                                        .frame(maxWidth: .infinity)
                                }
                                .buttonStyle(.borderedProminent)
                                .tint(Color(red: 0.24, green: 0.68, blue: 0.64))
                                .controlSize(.mini)
                            }
                            
                            HStack(spacing: 4) {
                                Text("Commensurate K·L_CSL:")
                                    .font(.system(size: 9, weight: .semibold))
                                    .foregroundColor(BlueHour.mist)
                                ForEach(cslMatch.suggestedPeriodCounts(around: config.nx), id: \.self) { k in
                                    let box = cslMatch.commensurateBoxForPeriods(k, isVerticalGB: isMostlyVertical)
                                    selectableChipButton(
                                        title: "\(box.nx)×\(box.ny) (\(k)L)",
                                        isSelected: config.nx == box.nx && config.ny == box.ny
                                    ) {
                                        config.nx = box.nx
                                        config.ny = box.ny
                                    }
                                }
                                if config.noiseLevel > 0.0 {
                                    Button("σ=0") {
                                        config.noiseLevel = 0.0
                                    }
                                    .buttonStyle(.borderedProminent)
                                    .tint(.orange)
                                    .controlSize(.mini)
                                }
                            }
                        }
                        .padding(6)
                        .background(BlueHour.slate.opacity(0.35), in: RoundedRectangle(cornerRadius: 6))
                        
                        // Applied Loading Quick-View & Switcher for Bicrystal
                        HStack(spacing: 6) {
                            Circle()
                                .fill(Color(red: 0.31, green: 0.85, blue: 0.78))
                                .frame(width: 7, height: 7)
                            Text("Applied Loading:")
                                .font(.system(size: 9.5, weight: .bold))
                                .foregroundColor(BlueHour.mist)
                            Text(config.activePhysicsSummaryBadge)
                                .font(.system(size: 10, weight: .bold, design: .monospaced))
                                .foregroundColor(BlueHour.ice)
                            Spacer()
                            Menu("Change Loading ▾") {
                                ForEach(ActiveMechanicalLoading.primaryGridModes) { load in
                                    Button(action: { config.applyMechanicalLoading(load) }) {
                                        if config.activeMechanicalLoading == load {
                                            Label(load.shortTitle, systemImage: "checkmark")
                                        } else {
                                            Label(load.shortTitle, systemImage: load.sfSymbol)
                                        }
                                    }
                                }
                            }
                            .font(.system(size: 9, weight: .semibold))
                            .menuStyle(.borderlessButton)
                        }
                        .padding(.horizontal, 8)
                        .padding(.vertical, 4)
                        .background(BlueHour.midnight.opacity(0.85), in: RoundedRectangle(cornerRadius: 6))
                        .overlay(RoundedRectangle(cornerRadius: 6).strokeBorder(BlueHour.border.opacity(0.6), lineWidth: 0.8))
                        
                        HStack {
                            Text("GB Center (cx, cy):")
                                .font(.caption2.bold())
                            Spacer()
                            DoubleField(title: "0.50", value: $config.geometryConfig.microstructure.gb_cx, width: 46, minValue: 0.05, maxValue: 0.95)
                            DoubleField(title: "0.50", value: $config.geometryConfig.microstructure.gb_cy, width: 46, minValue: 0.05, maxValue: 0.95)
                        }
                        
                        HStack {
                            Text("GB Plane Angle ϕ (°):")
                                .font(.caption2.bold())
                            Spacer()
                            Slider(value: Binding(
                                get: { config.geometryConfig.microstructure.gb_angle_deg },
                                set: { newPhi in config.geometryConfig.rotateBicrystalOrientation(toAngleDeg: newPhi) }
                            ), in: -90.0...90.0, step: 1.0)
                                .frame(width: 85)
                            DoubleField(title: "0.0", value: $config.geometryConfig.microstructure.gb_angle_deg, width: 48, minValue: -180.0, maxValue: 180.0)
                        }
                        
                        HStack {
                            Text("Grain 1 Angle θ₁ (°):")
                                .font(.caption2.bold())
                            Spacer()
                            Slider(value: $config.geometryConfig.microstructure.theta1_deg, in: -90.0...90.0, step: 0.5)
                                .frame(width: 85)
                            DoubleField(title: "-15.0", value: $config.geometryConfig.microstructure.theta1_deg, width: 48, minValue: -180.0, maxValue: 180.0)
                        }
                        .onChange(of: config.geometryConfig.microstructure.theta1_deg) { _ in
                            syncAutoSeamParamsFromCurrentAngles()
                        }
                        
                        HStack {
                            Text("Grain 2 Angle θ₂ (°):")
                                .font(.caption2.bold())
                            Spacer()
                            Slider(value: $config.geometryConfig.microstructure.theta2_deg, in: -90.0...90.0, step: 0.5)
                                .frame(width: 85)
                            DoubleField(title: "+15.0", value: $config.geometryConfig.microstructure.theta2_deg, width: 48, minValue: -180.0, maxValue: 180.0)
                        }
                        .onChange(of: config.geometryConfig.microstructure.theta2_deg) { _ in
                            syncAutoSeamParamsFromCurrentAngles()
                        }
                        
                        Divider().padding(.vertical, 1)
                        
                        HStack {
                            Toggle(isOn: $autoUpdateGBSeamParams) {
                                Text("Auto-set δ_⊥, δ_∥ & d_min when angles change (editable below)")
                                    .font(.system(size: 9.5, weight: .semibold))
                                    .foregroundColor(Color(red: 0.45, green: 0.90, blue: 0.62))
                            }
                            .toggleStyle(.checkbox)
                            .controlSize(.mini)
                            Spacer()
                        }
                        
                        HStack(spacing: 4) {
                            Text("Grain Separation δ_⊥ (in a₀):")
                                .font(.caption2.bold())
                                .foregroundColor(Color(red: 0.31, green: 0.85, blue: 0.78))
                            Spacer()
                            Slider(value: $config.geometryConfig.microstructure.gb_normal_gap_a0, in: -0.40...1.00, step: 0.02)
                                .frame(width: 78)
                            DoubleField(title: "0.0", value: $config.geometryConfig.microstructure.gb_normal_gap_a0, width: 44, minValue: -0.60, maxValue: 1.50)
                            Button("Auto") {
                                config.geometryConfig.microstructure.gb_normal_gap_a0 = cslMatch.recommendedGapA0
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                        
                        HStack(spacing: 4) {
                            Text("GB Parallel Shift δ_∥ (in a₀):")
                                .font(.caption2.bold())
                            Spacer()
                            Slider(value: $config.geometryConfig.microstructure.gb_tangential_shift_a0, in: -1.50...1.50, step: 0.02)
                                .frame(width: 78)
                            DoubleField(title: "0.0", value: $config.geometryConfig.microstructure.gb_tangential_shift_a0, width: 44, minValue: -5.00, maxValue: 5.00)
                            Button("0") {
                                config.geometryConfig.microstructure.gb_tangential_shift_a0 = 0.0
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                        .disabled(config.geometryConfig.microstructure.auto_scan_gb_shift)
                        .opacity(config.geometryConfig.microstructure.auto_scan_gb_shift ? 0.55 : 1.0)
                        
                        HStack(spacing: 6) {
                            Toggle("Auto-scan δ_∥ (min γ_GB)", isOn: $config.geometryConfig.microstructure.auto_scan_gb_shift)
                                .font(.caption2)
                                .help("At Stage 1 (α = 0), automatically test parallel shifts δ_∥ across the CSL period and keep the configuration with lowest interior GB energy γ_GB(Int).")
                                .onChange(of: config.geometryConfig.microstructure.auto_scan_gb_shift) { enabled in
                                    if enabled {
                                        config.geometryConfig.microstructure.gb_tangential_shift_a0 = 0.0
                                        config.geometryConfig.microstructure.pre_relax_gb = true
                                    }
                                }
                            if config.geometryConfig.microstructure.auto_scan_gb_shift {
                                Spacer()
                                Stepper("N=\(config.geometryConfig.microstructure.gb_shift_scan_steps)",
                                        value: $config.geometryConfig.microstructure.gb_shift_scan_steps,
                                        in: 2...25)
                                    .font(.caption2.monospacedDigit())
                            }
                        }
                        if config.geometryConfig.microstructure.auto_scan_gb_shift &&
                           config.protocolMode == .relaxThenLoad &&
                           !config.geometryConfig.microstructure.pre_relax_gb {
                            Text("Enable Stage-1 GB equilibration (pre_relax_gb) for δ_∥ scan to run.")
                                .font(.system(size: 9.5))
                                .foregroundColor(.orange)
                        }
                        
                        let misori = abs(config.geometryConfig.microstructure.theta2_deg - config.geometryConfig.microstructure.theta1_deg)
                        HStack {
                            Image(systemName: "angle")
                                .foregroundColor(Color(red: 1.0, green: 0.82, blue: 0.35))
                            Text(String(format: "Misorientation Δθ = %.2f° • Gap δ_⊥ = %.2f a₀", misori, config.geometryConfig.microstructure.gb_normal_gap_a0))
                                .font(.system(size: 9.5, weight: .medium).monospacedDigit())
                                .foregroundColor(Color(red: 1.0, green: 0.82, blue: 0.35))
                        }
                    }
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .padding(6)
                    .background(BlueHour.midnight.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
                } else if config.geometryConfig.microstructure.mode == .voronoi {
                    VStack(alignment: .leading, spacing: 6) {
                        HStack {
                            Text("Grains N_g:")
                                .font(.caption2.bold())
                            Stepper(
                                "\(config.geometryConfig.microstructure.num_grains)",
                                value: $config.geometryConfig.microstructure.num_grains,
                                in: 2...MicrostructureConfigModel.maxVoronoiGrains,
                                onEditingChanged: { _ in
                                    regenerateVoronoiSeeds()
                                }
                            )
                            .font(.caption2.monospacedDigit())
                            Spacer()
                            Text("Seed:")
                                .font(.caption2)
                            IntField(title: "42", value: $config.geometryConfig.microstructure.random_seed, width: 44)
                            Button("Regenerate") {
                                regenerateVoronoiSeeds()
                            }
                            .buttonStyle(.borderedProminent)
                            .controlSize(.mini)
                        }
                        
                        HStack {
                            Text("Orientation Range [θ_min, θ_max] (°):")
                                .font(.caption2)
                            Spacer()
                            DoubleField(title: "-30", value: $config.geometryConfig.microstructure.theta_min_deg, width: 46, minValue: -180.0, maxValue: 180.0)
                            Text("to").font(.caption2)
                            DoubleField(title: "+30", value: $config.geometryConfig.microstructure.theta_max_deg, width: 46, minValue: -180.0, maxValue: 180.0)
                        }

                        HStack {
                            Text("Min. Neighbour Misorientation (°):")
                                .font(.caption2)
                                .help("Redraws a grain's θ (on Regenerate) if it lies within this angle of a neighbouring grain, modulo the lattice symmetry (60° triangular, 90° square). 0 = off.")
                            Spacer()
                            DoubleField(title: "0", value: $config.geometryConfig.microstructure.min_misorientation_deg, width: 46, minValue: 0.0, maxValue: 45.0)
                        }

                        Toggle(isOn: Binding(
                            get: { config.geometryConfig.microstructure.voronoi_periodic },
                            set: { periodic in
                                config.setBoundaryRegime(periodic ? .periodicPBC : .finiteSurfaceBCs)
                                if !periodic && config.geometryConfig.isStage1LinkedToLoading {
                                    config.geometryConfig.resetStage1ToMinimalAnchor()
                                }
                                config.geometryConfig.sanitizeVoronoiSeedsInsideSolid()
                            }
                        )) {
                            Text("Periodic (T² torus)")
                                .font(.caption2.bold())
                        }
                        .toggleStyle(.switch)
                        .controlSize(.mini)
                        .help("Grains tile a fully periodic box: no free surfaces, no grips; Stage 1 relaxes all atoms, Stage 2 shears the periodic box. Grains crossing the box edge stay continuous.")

                        if let g = periodicVoronoiSelfContact {
                            Label("G\(g) reaches its own periodic copy, so it would border itself with a mismatched seam. The run will be refused: add grains (4+) or move seeds so every grain is enclosed by others.",
                                  systemImage: "exclamationmark.triangle.fill")
                                .font(.system(size: 9.5))
                                .foregroundColor(Color(red: 1.0, green: 0.55, blue: 0.40))
                                .fixedSize(horizontal: false, vertical: true)
                        }
                        
                        Text("Drag grain seeds (G0, G1, ...) directly on canvas or edit below:")
                            .font(.system(size: 9.5))
                            .foregroundColor(.secondary)
                        
                        ScrollView {
                            VStack(spacing: 4) {
                                ForEach(config.geometryConfig.microstructure.seeds.indices, id: \.self) { idx in
                                    HStack(spacing: 6) {
                                        Text("G\(idx)")
                                            .font(.system(size: 10, weight: .bold, design: .monospaced))
                                            .foregroundColor(grainPaletteColor(idx))
                                            .frame(width: 24, alignment: .leading)
                                        Text("cx:")
                                            .font(.system(size: 9.5))
                                        DoubleField(title: "0.5", value: $config.geometryConfig.microstructure.seeds[idx].cx, width: 42, minValue: 0.02, maxValue: 0.98)
                                        Text("cy:")
                                            .font(.system(size: 9.5))
                                        DoubleField(title: "0.5", value: $config.geometryConfig.microstructure.seeds[idx].cy, width: 42, minValue: 0.02, maxValue: 0.98)
                                        Text("θ:")
                                            .font(.system(size: 9.5))
                                        DoubleField(title: "0.0", value: $config.geometryConfig.microstructure.seeds[idx].theta_deg, width: 46, minValue: -180.0, maxValue: 180.0)
                                        Text("°").font(.system(size: 9.5))
                                    }
                                }
                            }
                        }
                        .frame(maxHeight: 110)
                    }
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .padding(6)
                    .background(BlueHour.midnight.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
                } else if config.geometryConfig.microstructure.mode == .periodicDislocations {
                    periodicDislocationsSection
                } else if config.geometryConfig.microstructure.mode == .subgrainNetwork {
                    subgrainNetworkSection
                }
                
                if config.geometryConfig.microstructure.mode == .bicrystal || config.geometryConfig.microstructure.mode == .voronoi || config.geometryConfig.microstructure.mode == .subgrainNetwork {
                    VStack(alignment: .leading, spacing: 5) {
                        HStack {
                            Text("Seam Overlap (r_ij < d_min):")
                                .font(.caption2.bold())
                            Spacer()
                            Picker("", selection: $config.geometryConfig.microstructure.seam_resolution) {
                                ForEach(SeamOverlapResolutionModel.allCases) { s in
                                    Text(s.displayName).tag(s)
                                }
                            }
                            .labelsHidden()
                            .controlSize(.mini)
                            .frame(width: 170)
                        }
                        HStack {
                            Text("Min Seam Distance d_min (in a₀):")
                                .font(.caption2)
                            Spacer()
                            Slider(value: $config.geometryConfig.microstructure.min_seam_distance_a0, in: 0.25...0.90, step: 0.05)
                                .frame(width: 85)
                            DoubleField(title: "0.55", value: $config.geometryConfig.microstructure.min_seam_distance_a0, width: 46, minValue: 0.20, maxValue: 0.95)
                        }
                        HStack {
                            Text("Max GB Element Edge L_max (in a₀):")
                                .font(.caption2)
                            Spacer()
                            Slider(value: $config.geometryConfig.microstructure.max_gb_edge_a0, in: 1.50...3.50, step: 0.05)
                                .frame(width: 85)
                            DoubleField(title: "2.60", value: $config.geometryConfig.microstructure.max_gb_edge_a0, width: 46, minValue: 1.40, maxValue: 5.00)
                        }
                        let dMin = config.geometryConfig.microstructure.min_seam_distance_a0
                        let lMax = config.geometryConfig.microstructure.max_gb_edge_a0
                        let isMerge = (config.geometryConfig.microstructure.seam_resolution == .mergeMidpoint)
                        if isMerge && dMin <= 0.62 && lMax >= 2.25 {
                            Text("✓ Defect-Free Kite Seam: merges coincidence apices (d=0) while preserving kite-wing pairs; use Grain Separation δ_⊥ to relieve core compression.")
                                .font(.system(size: 9))
                                .foregroundColor(Color(red: 0.45, green: 0.90, blue: 0.62))
                        } else if isMerge && dMin > 0.62 && lMax >= 2.25 {
                            Text("⚠ Large d_min (> 0.63 a₀) merges kite-wing atoms onto the GB line, which can buckle into opposite zig-zag phases (disconnection). Use d_min ≈ 0.45–0.50 a₀.")
                                .font(.system(size: 9))
                                .foregroundColor(.orange)
                        } else {
                            Text("⚠ Small L_max (< 2.1 a₀) or Delete Mode with large d_min (> 0.70 a₀) removes stretched GB elements to form core voids.")
                                .font(.system(size: 9))
                                .foregroundColor(.orange)
                        }
                    }
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .padding(6)
                    .background(BlueHour.midnight.opacity(0.35), in: RoundedRectangle(cornerRadius: 6))
                }
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .padding(6)
        }
    }
    
    /// Physical Lx / Ly of the reference crystal (Voronoi cells use physical distances, as in the solver)
    var physicalAspect: Double {
        config.latticeSymmetry == .triangular
            ? Double(config.nx) / (Double(max(1, config.ny)) * sqrt(3.0) / 2.0)
            : Double(config.nx) / Double(max(1, config.ny))
    }

    /// Rotation symmetry of the lattice (60° triangular, 90° square) for misorientation
    var latticeSymmetryDeg: Double {
        config.latticeSymmetry == .triangular ? 60.0 : 90.0
    }

    func regenerateVoronoiSeeds() {
        config.geometryConfig.microstructure.regenerateSeeds(aspect: physicalAspect, symmetryDeg: latticeSymmetryDeg)
        config.geometryConfig.sanitizeVoronoiSeedsInsideSolid()
    }

    /// Periodic Voronoi: grain whose cell reaches its own periodic image (the solver refuses such a run)
    var periodicVoronoiSelfContact: Int? {
        let micro = config.geometryConfig.microstructure
        guard micro.isPeriodicVoronoi else { return nil }
        let effNy = (config.latticeSymmetry == .triangular && config.ny % 2 != 0) ? config.ny + 1 : config.ny
        let sizeY = config.latticeSymmetry == .triangular ? Double(effNy) * sqrt(3.0) / 2.0 : Double(effNy)
        return MicrostructureConfigModel.selfContactingVoronoiCell(micro.seeds, sizeX: Double(config.nx), sizeY: sizeY)
    }

    func grainPaletteColor(_ gid: Int) -> Color {
        GrainPalette.color(gid)
    }

    // MARK: - Hallberg et al. (2026) CSL Subgrain Network Section
    var subgrainNetworkSection: some View {
        let isTri = (config.latticeSymmetry == .triangular)
        let autoM = isTri ? 3 : 5
        let autoN = 1
        let activeM = config.geometryConfig.microstructure.subgrain_csl_m > 0 ? config.geometryConfig.microstructure.subgrain_csl_m : autoM
        let activeN = config.geometryConfig.microstructure.subgrain_csl_m > 0 ? config.geometryConfig.microstructure.subgrain_csl_n : autoN
        let cslInfo = isTri
            ? CSLRationalizer.makeTriangularMatch(m: activeM, n: activeN)
            : CSLRationalizer.makeMatch(m: activeM, n: activeN)

        return VStack(alignment: .leading, spacing: 6) {
            Toggle(isOn: $config.geometryConfig.microstructure.subgrain_with_hagb) {
                Text("Include Σ13 HAGB Frame (Fig. 1a vs. Fig. 1b LAGB-only)")
                    .font(.caption2.bold())
            }
            .toggleStyle(.switch)
            .controlSize(.mini)
            .help("ON = Fig. 1a (opposite-tilt HAGB framing band around subgrain window). OFF = Fig. 1b (same-orientation LAGB-only control with identical interior subgrains and patches).")

            HStack {
                Text("CSL (m, n):")
                    .font(.caption2.bold())
                Spacer()
                IntField(title: "0", value: $config.geometryConfig.microstructure.subgrain_csl_m, width: 42, minValue: 0, maxValue: 40)
                IntField(title: "0", value: $config.geometryConfig.microstructure.subgrain_csl_n, width: 42, minValue: 0, maxValue: 40)
            }
            .help("Set m = 0 for automatic Σ13 framing: (3,1) 27.80° triangular or (5,1) 22.62° square.")

            Text(String(format: "Active CSL: Σ%d (%d,%d) · ±%.2f° (Δθ=%.2f°) · %@",
                        locale: Locale(identifier: "en_US_POSIX"),
                        cslInfo.sigma, activeM, activeN, cslInfo.halfAngleDeg, cslInfo.fullMisoriDeg,
                        config.geometryConfig.microstructure.subgrain_with_hagb ? "HAGB Frame" : "LAGB-only"))
                .font(.system(size: 9.5, design: .monospaced))
                .foregroundColor(config.geometryConfig.microstructure.subgrain_with_hagb ? Color.orange : Color(red: 0.31, green: 0.85, blue: 0.78))

            HStack {
                Text("Frame X / Y frac:")
                    .font(.caption2)
                Spacer()
                DoubleField(title: "0.14", value: $config.geometryConfig.microstructure.subgrain_frame_frac_x, width: 52, minValue: 0.06, maxValue: 0.45)
                DoubleField(title: "0.14", value: $config.geometryConfig.microstructure.subgrain_frame_frac_y, width: 52, minValue: 0.06, maxValue: 0.45)
            }
            .help("Total fraction of box width/height occupied by the periodic Grain 1 / Grain 2 framing bands (clamped to 0.06–0.45).")

            HStack {
                Text("Subgrains Nx × Ny:")
                    .font(.caption2.bold())
                Spacer()
                IntField(title: "3", value: $config.geometryConfig.microstructure.subgrain_hex_nx, width: 42, minValue: 1, maxValue: 20)
                Text("×").font(.caption2)
                IntField(title: "3", value: $config.geometryConfig.microstructure.subgrain_hex_ny, width: 42, minValue: 1, maxValue: 20)
            }

            HStack {
                Text("Subgrain ±Δθ (°):")
                    .font(.caption2)
                Spacer()
                DoubleField(title: "2.5", value: $config.geometryConfig.microstructure.subgrain_misorientation_deg, width: 52, minValue: 0.0, maxValue: 20.0)
                Text("Seed:").font(.caption2)
                IntField(title: "42", value: $config.geometryConfig.microstructure.random_seed, width: 48)
            }

            Divider().padding(.vertical, 1)

            Text("Interior Dislocation Patches")
                .font(.caption2.bold())
                .foregroundColor(BlueHour.mist)

            HStack {
                Text("Patches / Subgrain:")
                    .font(.caption2)
                Spacer()
                IntField(title: "6", value: $config.geometryConfig.microstructure.subgrain_interior_patches, width: 46, minValue: 0, maxValue: 40)
            }

            HStack {
                Text("Radius (a₀) / Angle (°):")
                    .font(.caption2)
                Spacer()
                DoubleField(title: "3.0", value: $config.geometryConfig.microstructure.subgrain_patch_radius_a0, width: 52, minValue: 0.5, maxValue: 20.0)
                DoubleField(title: "2.5", value: $config.geometryConfig.microstructure.subgrain_patch_angle_deg, width: 52, minValue: 0.0, maxValue: 25.0)
            }
        }
        .frame(maxWidth: .infinity, alignment: .leading)
        .padding(6)
        .background(BlueHour.midnight.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
    }
    
    // MARK: - Periodic Dislocations Section (2M Planes, 1 Dislocation Per Plane, Net b = 0)
    var periodicDislocationsSection: some View {
        let micro = config.geometryConfig.microstructure
        let dislocations = micro.dislocations
        let totalDislocs = dislocations.filter(\.enabled).count
        let sumB = dislocations.filter(\.enabled).reduce(0) { $0 + $1.burgers_sign }
        let posCount = dislocations.filter { $0.enabled && $0.burgers_sign > 0 }.count
        let negCount = dislocations.filter { $0.enabled && $0.burgers_sign < 0 }.count
        let isBalanced = (sumB == 0) && (totalDislocs > 0)
        let isTri = (config.latticeSymmetry == .triangular)

        return VStack(alignment: .leading, spacing: 8) {
            // Pair Count & Presets (supports up to M = 150 pairs = 300 dislocations)
            HStack(spacing: 6) {
                Text("Pairs M:")
                    .font(.caption2.bold())
                IntField(
                    title: "30",
                    value: Binding(
                        get: { config.geometryConfig.microstructure.dislocation_pair_count },
                        set: { newM in
                            let clamped = max(1, min(150, newM))
                            config.geometryConfig.microstructure.dislocation_pair_count = clamped
                            config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: config.ny)
                        }
                    ),
                    width: 44
                )
                Stepper(
                    "= \(config.geometryConfig.microstructure.dislocation_pair_count * 2) dislocs",
                    value: $config.geometryConfig.microstructure.dislocation_pair_count,
                    in: 1...150,
                    onEditingChanged: { _ in
                        config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: config.ny)
                    }
                )
                .font(.caption2.monospacedDigit())
                Spacer()
                Button("Randomize") {
                    config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: config.ny)
                }
                .buttonStyle(.borderedProminent)
                .controlSize(.mini)
            }

            // Quick Pair Selection Chips (including M=10, M=15, M=30 (60D), M=50 (100D))
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 4) {
                    Text("Quick M:")
                        .font(.system(size: 9.5, weight: .semibold))
                        .foregroundColor(BlueHour.mist)
                    ForEach([1, 2, 3, 5, 10, 15, 30, 50], id: \.self) { mVal in
                        let isSel = (config.geometryConfig.microstructure.dislocation_pair_count == mVal)
                        selectableChipButton(
                            title: "M=\(mVal) (\(2 * mVal)D)",
                            isSelected: isSel
                        ) {
                            config.geometryConfig.microstructure.dislocation_pair_count = mVal
                            if config.ny < 4 * mVal {
                                let recN = max(config.nx, ((6 * mVal + 49) / 50) * 50)
                                config.setSize(nx: recN, ny: recN)
                            } else {
                                config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: config.ny)
                            }
                        }
                    }
                }
            }

            let targetPlanes = 2 * config.geometryConfig.microstructure.dislocation_pair_count
            if config.ny < 3 * targetPlanes {
                let recNy = ((4 * targetPlanes + 49) / 50) * 50
                HStack(spacing: 5) {
                    Image(systemName: "arrow.up.left.and.arrow.down.right")
                        .foregroundColor(.orange)
                    Text("\(targetPlanes) planes on Ny=\(config.ny) gives Δj ≈ \(String(format: "%.1f", Double(config.ny) / Double(targetPlanes))) rows.")
                        .font(.system(size: 9.5))
                        .foregroundColor(.orange)
                    Spacer()
                    Button("Set \(recNy)×\(recNy)") {
                        config.setSize(nx: recNy, ny: recNy)
                    }
                    .buttonStyle(.borderedProminent)
                    .tint(.orange)
                    .controlSize(.mini)
                }
                .padding(4)
                .background(Color.orange.opacity(0.12), in: RoundedRectangle(cornerRadius: 5))
            }

            // Layout Preset & Spacing
            HStack(spacing: 6) {
                Text("Layout:")
                    .font(.caption2.bold())
                Picker("", selection: $config.geometryConfig.microstructure.dislocation_layout) {
                    ForEach(DislocationLayoutPreset.allCases) { preset in
                        Text(preset.displayName).tag(preset.rawValue)
                    }
                }
                .labelsHidden()
                .controlSize(.mini)
                .frame(maxWidth: .infinity)
                .onChange(of: config.geometryConfig.microstructure.dislocation_layout) { _ in
                    config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: config.ny)
                }
            }

            // Vertical ±b Sign Order Quick Controls
            let currentSigns = config.geometryConfig.microstructure.dislocations.map(\.burgers_sign)
            let isAlternatingOrder = !currentSigns.isEmpty && currentSigns.enumerated().allSatisfy { $0.element == (($0.offset % 2 == 0) ? 1 : -1) }
            let isGroupedOrder = !currentSigns.isEmpty && currentSigns.enumerated().allSatisfy { $0.element == (($0.offset < currentSigns.count / 2) ? 1 : -1) }
            HStack(spacing: 4) {
                Text("±b Order in Y:")
                    .font(.system(size: 9.5, weight: .semibold))
                    .foregroundColor(BlueHour.mist)
                selectableChipButton(
                    title: "🎲 Shuffle ±b",
                    isSelected: !isAlternatingOrder && !isGroupedOrder && isBalanced
                ) {
                    shuffleBurgersSigns()
                }
                selectableChipButton(
                    title: "+ − Alternating",
                    isSelected: isAlternatingOrder
                ) {
                    setAlternatingBurgersSigns()
                }
                selectableChipButton(
                    title: "+ + − − Grouped",
                    isSelected: isGroupedOrder && currentSigns.count >= 4
                ) {
                    setGroupedBurgersSigns()
                }
            }

            HStack(spacing: 8) {
                Text("Min Spacing Δj:")
                    .font(.caption2)
                Stepper("\(config.geometryConfig.microstructure.min_plane_spacing_rows) rows",
                        value: $config.geometryConfig.microstructure.min_plane_spacing_rows,
                        in: 2...20)
                    .font(.caption2.monospacedDigit())
                Spacer()
                Text("Core r₀:")
                    .font(.caption2)
                DoubleField(title: "0.8", value: $config.geometryConfig.microstructure.dislocation_core_radius_a0, width: 42, minValue: 0.2, maxValue: 3.0)
                Text("a₀").font(.caption2)
            }

            // Topological Balance Indicator
            HStack(spacing: 6) {
                if isBalanced {
                    Image(systemName: "checkmark.seal.fill")
                        .foregroundColor(Color(red: 0.45, green: 0.90, blue: 0.62))
                    Text("Topologically Balanced: ∑b = 0 (\(posCount)×[+a₀] ⊥, \(negCount)×[-a₀] ⊤) · Full 2D PBC Valid")
                        .font(.system(size: 9.5, weight: .semibold))
                        .foregroundColor(Color(red: 0.45, green: 0.90, blue: 0.62))
                } else {
                    Image(systemName: "exclamationmark.triangle.fill")
                        .foregroundColor(.orange)
                    Text("Net ∑b = \(sumB > 0 ? "+\(sumB)" : "\(sumB)") a₀ ≠ 0! Periodic boundary conditions require ∑b = 0.")
                        .font(.system(size: 9.5, weight: .semibold))
                        .foregroundColor(.orange)
                    Spacer()
                    Button("Auto-Balance") {
                        balanceBurgersVector()
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.mini)
                }
            }
            .padding(5)
            .background(BlueHour.midnight.opacity(0.55), in: RoundedRectangle(cornerRadius: 5))

            if isTri && (config.ny % 2 != 0) {
                HStack(spacing: 4) {
                    Image(systemName: "info.circle")
                        .foregroundColor(.orange)
                    Text("Triangular lattice vertical periodicity requires even Ny (Ny = \(config.ny) is odd). Auto-adjust to \(config.ny + 1)?")
                        .font(.system(size: 9.5))
                        .foregroundColor(.orange)
                    Spacer()
                    Button("Set Ny = \(config.ny + 1)") {
                        config.ny += 1
                        config.geometryConfig.microstructure.regeneratePeriodicDislocations(nx: config.nx, ny: config.ny)
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.mini)
                }
                .padding(4)
                .background(Color.orange.opacity(0.12), in: RoundedRectangle(cornerRadius: 5))
            }

            // Per-Plane Dislocation Table
            Text("Single Dislocation per Glide Plane (Drag ⊥/⊤ on canvas or edit below):")
                .font(.system(size: 9.5))
                .foregroundColor(.secondary)

            ScrollView {
                VStack(spacing: 4) {
                    ForEach(config.geometryConfig.microstructure.dislocations.indices, id: \.self) { idx in
                        let disloc = config.geometryConfig.microstructure.dislocations[idx]
                        HStack(spacing: 5) {
                            Text("D\(idx)")
                                .font(.system(size: 10, weight: .bold, design: .monospaced))
                                .foregroundColor(disloc.burgers_sign > 0 ? Color(red: 0.35, green: 0.90, blue: 0.85) : Color(red: 1.0, green: 0.65, blue: 0.45))
                                .frame(width: 24, alignment: .leading)

                            Text("Row j:")
                                .font(.system(size: 9.5))
                            IntField(title: "20", value: $config.geometryConfig.microstructure.dislocations[idx].glide_plane_row, width: 38)

                            Text("x/L:")
                                .font(.system(size: 9.5))
                            DoubleField(title: "0.50", value: $config.geometryConfig.microstructure.dislocations[idx].x_frac, width: 44, minValue: 0.02, maxValue: 0.98)

                            Button(action: {
                                config.geometryConfig.microstructure.dislocations[idx].burgers_sign *= -1
                            }) {
                                Text(disloc.burgers_sign > 0 ? "⊥ +a₀" : "⊤ -a₀")
                                    .font(.system(size: 10, weight: .bold, design: .monospaced))
                                    .foregroundColor(disloc.burgers_sign > 0 ? Color(red: 0.20, green: 1.0, blue: 0.85) : Color(red: 1.0, green: 0.70, blue: 0.50))
                                    .padding(.horizontal, 6)
                                    .padding(.vertical, 2)
                                    .background(
                                        disloc.burgers_sign > 0
                                            ? Color(red: 0.12, green: 0.60, blue: 0.50).opacity(0.35)
                                            : Color(red: 0.80, green: 0.40, blue: 0.20).opacity(0.35),
                                        in: RoundedRectangle(cornerRadius: 4)
                                    )
                                    .overlay(
                                        RoundedRectangle(cornerRadius: 4)
                                            .strokeBorder(
                                                disloc.burgers_sign > 0
                                                    ? Color(red: 0.20, green: 1.0, blue: 0.85).opacity(0.6)
                                                    : Color(red: 1.0, green: 0.70, blue: 0.50).opacity(0.6),
                                                lineWidth: 1
                                            )
                                    )
                            }
                            .buttonStyle(.plain)

                            Spacer()

                            Toggle("", isOn: $config.geometryConfig.microstructure.dislocations[idx].enabled)
                                .labelsHidden()
                                .controlSize(.mini)

                            if config.geometryConfig.microstructure.dislocations.count > 2 {
                                Button(role: .destructive, action: {
                                    config.geometryConfig.microstructure.dislocations.remove(at: idx)
                                    config.geometryConfig.microstructure.dislocation_pair_count = max(1, config.geometryConfig.microstructure.dislocations.count / 2)
                                }) {
                                    Image(systemName: "trash")
                                        .font(.system(size: 9))
                                        .foregroundColor(.red.opacity(0.8))
                                }
                                .buttonStyle(.plain)
                            }
                        }
                        .padding(.horizontal, 4)
                        .padding(.vertical, 2)
                        .background(BlueHour.midnight.opacity(0.35), in: RoundedRectangle(cornerRadius: 4))
                    }
                }
            }
            .frame(maxHeight: 195)

            HStack {
                Button("+ Add Balanced (±b) Pair") {
                    addDislocationPair()
                }
                .buttonStyle(.bordered)
                .controlSize(.mini)
                
                Spacer()
                
                Text("\(totalDislocs) dislocations across \(totalDislocs) distinct glide planes")
                    .font(.system(size: 9))
                    .foregroundColor(BlueHour.mist)
            }
        }
        .frame(maxWidth: .infinity, alignment: .leading)
        .padding(6)
        .background(BlueHour.midnight.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
    }

    func balanceBurgersVector() {
        var dislocs = config.geometryConfig.microstructure.dislocations
        let total = dislocs.count
        guard total >= 2 else { return }
        let half = total / 2
        for i in 0..<total {
            dislocs[i].burgers_sign = (i < half) ? 1 : -1
        }
        config.geometryConfig.microstructure.dislocations = dislocs
    }

    func shuffleBurgersSigns() {
        var dislocs = config.geometryConfig.microstructure.dislocations
        let total = dislocs.count
        guard total >= 2 else { return }
        let half = total / 2
        let oldSigns = dislocs.map(\.burgers_sign)
        var signs = (0..<total).map { ($0 < half) ? 1 : -1 }
        for _ in 0..<16 {
            signs.shuffle()
            let isAlt = (0..<total).allSatisfy { signs[$0] == (($0 % 2 == 0) ? 1 : -1) }
            if (!isAlt || total < 4) && signs != oldSigns { break }
        }
        for i in 0..<total {
            dislocs[i].burgers_sign = signs[i]
        }
        config.geometryConfig.microstructure.dislocations = dislocs
    }

    func setAlternatingBurgersSigns() {
        var dislocs = config.geometryConfig.microstructure.dislocations
        for i in 0..<dislocs.count {
            dislocs[i].burgers_sign = (i % 2 == 0) ? 1 : -1
        }
        config.geometryConfig.microstructure.dislocations = dislocs
    }

    func setGroupedBurgersSigns() {
        var dislocs = config.geometryConfig.microstructure.dislocations
        let half = dislocs.count / 2
        for i in 0..<dislocs.count {
            dislocs[i].burgers_sign = (i < half) ? 1 : -1
        }
        config.geometryConfig.microstructure.dislocations = dislocs
    }

    func addDislocationPair() {
        let ny = max(6, config.ny)
        var dislocs = config.geometryConfig.microstructure.dislocations
        let usedRows = Set(dislocs.map(\.glide_plane_row))
        var candidate1 = 3
        while candidate1 < ny - 3 && usedRows.contains(candidate1) {
            candidate1 += 1
        }
        var candidate2 = candidate1 + 4
        while candidate2 < ny - 3 && (usedRows.contains(candidate2) || candidate2 == candidate1) {
            candidate2 += 1
        }
        let nextID = (dislocs.map(\.id).max() ?? 0) + 1
        dislocs.append(SeededDislocationModel(id: nextID, glide_plane_row: candidate1, x_frac: 0.35, burgers_sign: 1, enabled: true))
        dislocs.append(SeededDislocationModel(id: nextID + 1, glide_plane_row: candidate2, x_frac: 0.65, burgers_sign: -1, enabled: true))
        config.geometryConfig.microstructure.dislocations = dislocs
        config.geometryConfig.microstructure.dislocation_pair_count = dislocs.count / 2
    }
    

    func syncAutoSeamParamsFromCurrentAngles() {
        guard autoUpdateGBSeamParams else { return }
        let isTri = (config.latticeSymmetry == .triangular)
        let halfTilt = max(0.0, 0.5 * abs(config.geometryConfig.microstructure.theta2_deg - config.geometryConfig.microstructure.theta1_deg))
        let match = CSLRationalizer.closestMatch(forHalfAngleDeg: halfTilt, maxIndex: 18, isTriangular: isTri)
        config.geometryConfig.microstructure.min_seam_distance_a0 = match.recommendedDMinA0
        config.geometryConfig.microstructure.gb_normal_gap_a0 = match.recommendedGapA0
        config.geometryConfig.microstructure.gb_tangential_shift_a0 = 0.0
    }

    func applyCSLMatch(_ match: CSLRationalMatch, applyAnalyticGap: Bool) {
        let phiGB = config.geometryConfig.microstructure.gb_angle_deg
        config.geometryConfig.microstructure.gb_cx = 0.50
        config.geometryConfig.microstructure.gb_cy = 0.50
        config.geometryConfig.microstructure.theta1_deg = phiGB - match.halfAngleDeg
        config.geometryConfig.microstructure.theta2_deg = phiGB + match.halfAngleDeg
        config.geometryConfig.microstructure.seam_resolution = .mergeMidpoint
        config.geometryConfig.microstructure.min_seam_distance_a0 = match.recommendedDMinA0
        config.geometryConfig.microstructure.gb_normal_gap_a0 = applyAnalyticGap ? match.recommendedGapA0 : 0.0
        config.geometryConfig.microstructure.gb_tangential_shift_a0 = 0.0
        config.geometryConfig.microstructure.max_gb_edge_a0 = 2.60
        if config.protocolMode == .relaxOnly && !config.geometryConfig.indenter.enabled {
            config.geometryConfig.applyGBFrameRollerBCs(forAngleDeg: phiGB)
        } else {
            config.geometryConfig.primary_stress_component = "sigma_xy"
            config.geometryConfig.microstructure.stage2_load_type = "shear_parallel_gb"
            // When snapping to CSL or re-syncing, ensure loading is Simple Shear along boundary unless user chose indenter/affine
            if config.geometryConfig.boundary_rules.contains(where: { $0.uy > 0.5 && $0.region == .top && $0.kind == .prescribed }) ||
               config.activeMechanicalLoading == .uniaxialTensionY {
                config.geometryConfig.boundary_rules = [
                    BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                    BoundaryZoneRuleModel(region: .top, kind: .prescribed, thickness_a0: 2.0, ux: 1.0, uy: 0.0),
                    BoundaryZoneRuleModel(region: .left, kind: .free, thickness_a0: 1.5),
                    BoundaryZoneRuleModel(region: .right, kind: .free, thickness_a0: 1.5),
                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                ]
            }
        }
        config.noiseLevel = 0.0
        let phiRad = phiGB * .pi / 180.0
        let isVerticalGB = abs(cos(phiRad)) >= abs(sin(phiRad))
        let box = match.commensurateBoxSizes(
            aroundNx: max(config.nx, 32),
            aroundNy: max(config.ny, 32),
            isVerticalGB: isVerticalGB
        )
        config.nx = box.nx
        config.ny = box.ny
    }

    func snapNearCSLAngle(_ deg: Double) -> Double {
        let phiGB = config.geometryConfig.microstructure.gb_angle_deg
        let rel = deg - phiGB
        let cands = (config.latticeSymmetry == .triangular)
            ? CSLRationalizer.allTriangularCandidates
            : CSLRationalizer.allCandidates
        for cand in cands {
            if abs(abs(rel) - cand.halfAngleDeg) < 0.025 {
                return phiGB + ((rel < 0.0) ? -cand.halfAngleDeg : cand.halfAngleDeg)
            }
        }
        return deg
    }

}
