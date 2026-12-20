import SwiftUI
import AppKit

public enum GeometryBuilderDisplayMode {
    case canvasOnly
    case inspectorMicrostructure
    case inspectorShapeAndCutouts
    case inspectorShapeAndBCs
    case splitCanvasAndInspector
}

public struct GeometryBuilderView: View {
    @ObservedObject var config: SimulationConfig
    @ObservedObject var previewManager: StiffnessStudyManager
    var displayMode: GeometryBuilderDisplayMode = .canvasOnly
    var onSwitchToCarvedMesh: () -> Void
    var onOpenDocs: (DocumentationTopic) -> Void = { _ in }
    
    @State var selectedCutoutID: String? = nil
    @State var selectedRuleID: String? = nil
    @State var showDiscreteLatticePreview: Bool = true
    @State var showBCArrows: Bool = true
    @State var activeDragMode: DragHandleMode = .none
    @State var dragStartCutout: GeometryCutoutItem? = nil
    @State var inspectorSection: InspectorSection = .microstructure
    @State var autoUpdateGBSeamParams: Bool = true
    @State var approvedLatticeSiteCount: Int? = nil
    /// Everything the Disk auto-swap changes, saved so Undo restores it exactly.
    struct DiskSwapSnapshot {
        var boundaryRules: [BoundaryZoneRuleModel]
        var stage1Rules: [BoundaryZoneRuleModel]
        var stress: String
        var mode: LoadingMode
        var boundaryCondition: BoundaryConditionMode
        var indenterEnabled: Bool
    }
    @State var diskSwapUndo: DiskSwapSnapshot? = nil
    
    /// Rough number of lattice sites the blueprint would draw.
    var estimatedLatticeSiteCount: Int { max(0, config.nx * config.ny) }
    
    /// Large crystal and the user has not asked to see every site → draw no individual sites.
    var latticeSitesAutoHidden: Bool {
        LargeMeshPolicy.isLarge(estimatedLatticeSiteCount) && approvedLatticeSiteCount != estimatedLatticeSiteCount
    }
    @AppStorage("geometryBCPreviewStage") var previewStageRaw: String = BCStagePreviewMode.stage2Load.rawValue
    
    var previewStage: BCStagePreviewMode {
        get { BCStagePreviewMode(rawValue: previewStageRaw) ?? .stage2Load }
        nonmutating set { previewStageRaw = newValue.rawValue }
    }
    
    enum BCStagePreviewMode: String, CaseIterable, Identifiable {
        case stage1Relax = "Relaxation Step BCs"
        case stage2Load = "Loading Step BCs & Indenter"
        var id: String { rawValue }
    }
    
    var isViewingStage1RelaxBCs: Bool {
        if config.protocolMode != .relaxThenLoad {
            return true
        }
        return previewStage == .stage1Relax
    }
    
    var activeEditingRulesBinding: Binding<[BoundaryZoneRuleModel]> {
        isViewingStage1RelaxBCs
            ? $config.geometryConfig.stage1_boundary_rules
            : $config.geometryConfig.boundary_rules
    }
    
    var activeCanvasBoundaryRules: [BoundaryZoneRuleModel] {
        if isViewingStage1RelaxBCs {
            return config.geometryConfig.stage1RelaxationRules()
        }
        if config.geometryConfig.indenter.enabled {
            return config.geometryConfig.boundary_rules.map { rule in
                if rule.region == .top && rule.kind != .free {
                    var copy = rule
                    copy.kind = .free
                    return copy
                }
                return rule
            }
        }
        return config.geometryConfig.boundary_rules
    }
    
    var activeCanvasIndenterEnabled: Bool {
        if isViewingStage1RelaxBCs {
            return false
        }
        return config.geometryConfig.indenter.enabled
    }
    
    enum InspectorSection: String, CaseIterable, Identifiable {
        case microstructure = "Microstructure & GB"
        case shapeAndCutouts = "Shape & Cutouts"
        case bcsAndIndenter = "BCs & Indenter"
        case all = "All"
        var id: String { rawValue }
    }
    
    enum DragHandleMode {
        case none
        case moveCenter(String)
        case resizeRadius(String)
        case crackStart(String)
        case crackEnd(String)
        case polygonVertex(String, Int)
        case movePolygon(String, Double, Double)
        case outerPolygonVertex(Int)
        case moveBicrystalGB
        case moveVoronoiSeed(Int)
        case moveDislocationCore(Int)
    }
    
    public init(
        config: SimulationConfig,
        previewManager: StiffnessStudyManager,
        displayMode: GeometryBuilderDisplayMode = .canvasOnly,
        onSwitchToCarvedMesh: @escaping () -> Void,
        onOpenDocs: @escaping (DocumentationTopic) -> Void = { _ in }
    ) {
        self.config = config
        self.previewManager = previewManager
        self.displayMode = displayMode
        self.onSwitchToCarvedMesh = onSwitchToCarvedMesh
        self.onOpenDocs = onOpenDocs
    }
    
    public var body: some View {
        Group {
            switch displayMode {
            case .canvasOnly:
                VStack(spacing: 0) {
                    studioTopBar
                    Divider()
                    VStack(spacing: 0) {
                        canvasHeaderHintBar
                        Divider()
                        GeometryReader { geo in
                            interactiveCanvas(size: geo.size)
                        }
                        .overlay(alignment: .bottom) {
                            if showDiscreteLatticePreview && latticeSitesAutoHidden {
                                NodesHiddenNote(nodeCount: estimatedLatticeSiteCount, noun: "lattice sites") {
                                    approvedLatticeSiteCount = estimatedLatticeSiteCount
                                }
                                .padding(.bottom, 10)
                            }
                        }
                        Divider()
                        canvasFooterLegend
                    }
                    .frame(minWidth: 380, maxWidth: .infinity, maxHeight: .infinity)
                    .background(BlueHour.canvasBackground)
                }
            case .inspectorMicrostructure:
                VStack(alignment: .leading, spacing: 12) {
                    microstructureCard
                }
                .frame(maxWidth: .infinity, alignment: .leading)
            case .inspectorShapeAndCutouts:
                VStack(alignment: .leading, spacing: 12) {
                    presetsCard
                    outerDomainCard
                    cutoutsCard
                }
                .frame(maxWidth: .infinity, alignment: .leading)
            case .inspectorShapeAndBCs:
                VStack(alignment: .leading, spacing: 12) {
                    presetsCard
                    outerDomainCard
                    cutoutsCard
                    stageProtocolBannerCard
                    boundaryConditionsCard
                    nanoindenterCard
                        .onChange(of: config.geometryConfig.indenter.enabled) { enabled in
                            if enabled {
                                if config.protocolMode == .relaxOnly {
                                    config.protocolMode = .relaxThenLoad
                                    config.geometryConfig.microstructure.relax_only = false
                                }
                                previewStage = .stage2Load
                            }
                        }
                }
                .frame(maxWidth: .infinity, alignment: .leading)
            case .splitCanvasAndInspector:
                VStack(spacing: 0) {
                    studioTopBar
                    Divider()
                    HStack(spacing: 0) {
                        VStack(spacing: 0) {
                            canvasHeaderHintBar
                            Divider()
                            GeometryReader { geo in
                                interactiveCanvas(size: geo.size)
                            }
                            Divider()
                            canvasFooterLegend
                        }
                        .frame(minWidth: 380, maxWidth: .infinity, maxHeight: .infinity)
                        .background(BlueHour.canvasBackground)
                    }
                }
            }
        }
        .onAppear {
            if selectedCutoutID == nil {
                selectedCutoutID = config.geometryConfig.cutouts.first?.id
            }
        }
    }
    
    var canvasHeaderHintBar: some View {
        HStack(spacing: 8) {
            Image(systemName: "hand.draw.fill")
                .font(.system(size: 10))
                .foregroundColor(BlueHour.ice)
            Text("Interactive Macroscopic Geometry Canvas:")
                .font(.system(size: 10.5, weight: .bold))
                .foregroundColor(BlueHour.ice)
            Text("Drag GB/seed/cutout handles directly on canvas • Click 'Generate & View Carved Triangulation' to mesh")
                .font(.system(size: 10))
                .foregroundColor(BlueHour.mist)
                .lineLimit(1)
            Spacer()
        }
        .padding(.horizontal, 12)
        .padding(.vertical, 5)
        .background(BlueHour.midnight.opacity(0.65))
    }
    
    var canvasSurfaceBadgeTitle: String {
        if isViewingStage1RelaxBCs {
            let s1 = config.geometryConfig.stage1_boundary_rules.filter(\.enabled)
            if config.geometryConfig.isStage1LinkedToLoading {
                return "STAGE 1 RELAXATION (α = 0, Noise OFF • Same Grips as Loading Step)"
            }
            return "STAGE 1 RELAXATION (α = 0, Noise OFF • \(s1.count) Active Rules)"
        }
        switch config.activeMechanicalLoading {
        case .simpleShearPos:
            return "STAGE 2: SIMPLE SHEAR (+γ_xy) • Driven Top ux → • Fixed Base"
        case .simpleShearNeg:
            return "STAGE 2: REVERSE SHEAR (-γ_xy) • Driven Top ux ← • Fixed Base"
        case .uniaxialTensionY:
            return "STAGE 2: UNIAXIAL TENSION Y (+ε_yy) • Pulling Top uy ↑ • Fixed Base"
        case .uniaxialCompY:
            return "STAGE 2: COMPRESSION Y (-ε_yy) • Pushing Top uy ↓ • Fixed Base"
        case .uniaxialTensionX:
            return "STAGE 2: UNIAXIAL TENSION X (+ε_xx) • Pulling Right ux → • Rollers"
        case .shearParallelGB:
            return "STAGE 2: SHEAR ∥ VERTICAL GB (+uy) • Driven Right Wall"
        case .radialExpansionOutward:
            return "STAGE 2: RADIAL OUTWARD PULL (+ε_r) • Rim Driven u = +α·(r - r_c)"
        case .radialCompressionInward:
            return "STAGE 2: RADIAL INWARD PUSH (-ε_r) • Rim Driven u = -α·(r - r_c)"
        case .affineShearBox:
            let affineMode = config.geometryConfig.boundary_rules.first(where: { $0.enabled && $0.kind == .affine })?.affine_mode ?? "simple_shear_x"
            if affineMode == "pure_shear" {
                return "STAGE 2: PURE SHEAR (±ε) • Rim Driven ux = +α·Δx, uy = -α·Δy"
            } else if affineMode == "circumferential_shear" || affineMode == "torsion" {
                return "STAGE 2: CIRCUMFERENTIAL TORSION (u_θ = +α·r) • Rim Driven"
            }
            return "STAGE 2: AFFINE SHEAR PERIMETER • Linear Shear Gradient F_xy"
        case .nanoindentation:
            return "STAGE 2: NANOINDENTATION • Tip δ_max = \(String(format: "%.1f", config.geometryConfig.indenter.max_depth_a0)) a₀"
        default:
            return "SURFACE BCs · \(config.activeMechanicalLoading.displayName.uppercased()) (\(config.geometryConfig.primary_stress_component))"
        }
    }

    var canvasSurfaceBadgeColor: Color {
        if isViewingStage1RelaxBCs {
            return Color(red: 0.45, green: 0.92, blue: 0.62)
        }
        if config.activeMechanicalLoading == .uniaxialTensionY || config.activeMechanicalLoading == .uniaxialCompY {
            return Color(red: 1.0, green: 0.80, blue: 0.40)
        }
        if config.activeMechanicalLoading == .nanoindentation {
            return Color(red: 1.0, green: 0.55, blue: 0.35)
        }
        return Color(red: 0.31, green: 0.85, blue: 0.78)
    }

    // MARK: - Top Toolbar
    var studioTopBar: some View {
        ScrollView(.horizontal, showsIndicators: false) {
            HStack(spacing: 12) {
                Toggle("Show Discrete Lattice Sites", isOn: $showDiscreteLatticePreview)
                    .font(.caption)
                    .toggleStyle(.checkbox)
                
                Toggle("Show BC Vectors", isOn: $showBCArrows)
                    .font(.caption)
                    .toggleStyle(.checkbox)
                
                Divider().frame(height: 18)
                
                Button(action: {
                    if !config.isEffectivePeriodicPBC {
                        config.geometryConfig.enabled = true
                    }
                    triggerCarvedMeshPreview()
                    onSwitchToCarvedMesh()
                }) {
                    if previewManager.isGeneratingPreview {
                        ProgressView().scaleEffect(0.6).frame(width: 14, height: 14)
                    } else {
                        Label("Generate & View Carved Triangulation", systemImage: "triangle.circle.fill")
                            .font(.caption.bold())
                    }
                }
                .buttonStyle(.borderedProminent)
                .controlSize(.small)
                
                // Discrete Lattice Fixed-Scale Badge
                HStack(spacing: 6) {
                    Image(systemName: "atom")
                        .font(.system(size: 10))
                    Text("\(config.nx)×\(config.ny) \(config.latticeSymmetry == .square ? "Square" : "Triangular") | Fixed Unit Cell a₀")
                        .font(.system(size: 10, weight: .semibold, design: .monospaced))
                }
                .padding(.horizontal, 8)
                .padding(.vertical, 4)
                .background(BlueHour.pillSurface, in: Capsule())
                .overlay(Capsule().strokeBorder(BlueHour.border, lineWidth: 1))
                
                // Active boundary regime and loading (status; edited in step 3, Shape & BCs)
                HStack(spacing: 5) {
                    Circle()
                        .fill(config.isEffectivePeriodicPBC ? Color(red: 0.45, green: 0.92, blue: 0.62) : Color(red: 0.31, green: 0.85, blue: 0.78))
                        .frame(width: 7, height: 7)
                    Text(config.activePhysicsSummaryBadge)
                        .font(.system(size: 10, weight: .bold, design: .monospaced))
                        .foregroundColor(config.isEffectivePeriodicPBC ? Color(red: 0.45, green: 0.92, blue: 0.62) : BlueHour.ice)
                }
                .padding(.horizontal, 8)
                .padding(.vertical, 4)
                .background(BlueHour.pillSurface, in: Capsule())
                .overlay(Capsule().strokeBorder(config.isEffectivePeriodicPBC ? Color.green.opacity(0.4) : BlueHour.border, lineWidth: 1))
                .help("Boundary regime and loading: change them in step 3, Shape & BCs.")
                
                HelpPopoverButton(
                    title: "Macroscopic Geometry & BC Studio",
                    summary: "Design your specimen in 3 steps using the right-hand inspector:\n1. Grains & Dislocs: Single Crystal, Bicrystal, Tri-Crystal, Voronoi, or Periodic Dislocations.\n2. Shape & Holes: Carve notches, dogbones, circular/elliptical holes, or cracks.\n3. BCs & Indenter: Configure Stage 1 (Relaxation) and Stage 2 (Loading) boundary conditions or Nanoindentation.",
                    formulaOrTip: "• Drag handles directly on the canvas to move grain boundaries, Voronoi seeds, cutouts, or dislocation cores.\n• Click 'Generate & View Carved Triangulation' to inspect the exact finite-element mesh.",
                    docTopic: .geometryAndBCs,
                    onOpenDocs: onOpenDocs
                )
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 6)
        }
        .frame(height: 36)
        .background(BlueHour.controlSurface)
    }
    
    // MARK: - Reusable High-Contrast Choice Chip
    func selectableChipButton(
        title: String,
        isSelected: Bool,
        activeFill: Color = Color(red: 0.12, green: 0.64, blue: 0.54),
        activeBorder: Color = Color(red: 0.42, green: 0.96, blue: 0.84),
        action: @escaping () -> Void
    ) -> some View {
        Button(action: action) {
            HStack(spacing: 3.5) {
                if isSelected {
                    Image(systemName: "checkmark.circle.fill")
                        .font(.system(size: 8.5, weight: .bold))
                        .foregroundColor(.white)
                }
                Text(title)
                    .font(.system(size: 9.5, weight: isSelected ? .bold : .medium, design: .monospaced))
                    .foregroundColor(isSelected ? .white : BlueHour.ice.opacity(0.90))
                    .lineLimit(1)
            }
            .padding(.horizontal, 6.5)
            .padding(.vertical, 3.5)
            .background(
                isSelected ? activeFill : BlueHour.midnight.opacity(0.88),
                in: RoundedRectangle(cornerRadius: 5)
            )
            .overlay(
                RoundedRectangle(cornerRadius: 5)
                    .strokeBorder(
                        isSelected ? activeBorder : BlueHour.steel.opacity(0.58),
                        lineWidth: isSelected ? 1.35 : 0.95
                    )
            )
        }
        .buttonStyle(.plain)
    }
    

    // MARK: - Footer Legend
    var canvasFooterLegend: some View {
        HStack(spacing: 16) {
            HStack(spacing: 5) {
                Circle().fill(BlueHour.ice).frame(width: 8, height: 8)
                Text("Free / Traction-Free Surface Atoms")
                    .font(.caption2)
            }
            HStack(spacing: 5) {
                Circle().fill(Color(red: 1.0, green: 0.42, blue: 0.42)).frame(width: 8, height: 8)
                Text("Fixed (u = 0)")
                    .font(.caption2)
            }
            HStack(spacing: 5) {
                Circle().fill(Color(red: 0.98, green: 0.72, blue: 0.24)).frame(width: 8, height: 8)
                Text("Roller (1-DOF Locked)")
                    .font(.caption2)
            }
            HStack(spacing: 5) {
                Circle().fill(Color(red: 0.31, green: 0.85, blue: 0.78)).frame(width: 8, height: 8)
                Text("Driven Δu(α)")
                    .font(.caption2)
            }
            if config.geometryConfig.indenter.enabled {
                HStack(spacing: 5) {
                    Circle().strokeBorder(Color(red: 1.0, green: 0.82, blue: 0.22), lineWidth: 1.5).frame(width: 8, height: 8)
                    Text("Rigid Indenter Tip (R=\(Int(config.geometryConfig.indenter.radius_a0))a₀)")
                        .font(.caption2)
                        .foregroundColor(Color(red: 1.0, green: 0.82, blue: 0.22))
                }
            }
            Spacer()
            Text("Discrete MTM Lattice: unit-cell spacing a₀ is invariant")
                .font(.caption2.italic())
                .foregroundColor(.secondary)
        }
        .padding(.horizontal, 14)
        .padding(.vertical, 7)
        .background(BlueHour.controlSurface)
    }
    
}
