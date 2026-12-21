import SwiftUI
import AppKit
import Combine
import UniformTypeIdentifiers
import simd

/// Built-in viewer for the solver's `.vtk` snapshots (Results & Plots → Snapshots).
struct VTKSnapshotViewer: View {
    let runDirectory: String
    let isRunning: Bool
    var requestedURL: URL? = nil
    var requestedJumpToken: Int = 0
    var requestedAutoPlay: Bool = false
    var externalPlayToggleToken: Int = 0
    var onFrameStateChange: ((URL?, Double?, Bool) -> Void)? = nil
    var onReachEndWhilePlaying: ((Bool) -> Bool)? = nil
    
    @StateObject private var model = SnapshotViewerModel()
    @State private var showEdges = false
    @State private var showNodes = false
    @State private var approvedNodeCount: Int? = nil
    @State private var fitToken = 0
    @State private var zoomInToken = 0
    @State private var zoomOutToken = 0
    @State private var boxZoomActive = false
    @State private var zoomScale: Float = 1.0
    @State private var marqueeRect: CGRect? = nil
    @State private var hoverInfo: HoverProbe? = nil
    @State private var playing = false
    @State private var playbackSpeed: Double = 1.0
    @State private var loopPlayback = false
    @State private var lastPlayStepDate: Date = .distantPast
    @State private var followLive = true
    @State private var paraViewMissing = false
    
    private let playTimer = Timer.publish(every: 0.075, on: .main, in: .common).autoconnect()
    private let liveTimer = Timer.publish(every: 2.0, on: .main, in: .common).autoconnect()
    
    private var nodeCount: Int { model.frame?.dataset.nodeCount ?? 0 }
    private var triangleCount: Int { model.frame?.dataset.triangleCount ?? 0 }
    private var nodesAutoHidden: Bool { LargeMeshPolicy.isLarge(nodeCount) && !showNodes && approvedNodeCount != nodeCount }
    
    private var appearance: MeshAppearance {
        var a = MeshAppearance()
        a.colormap = model.colormap
        let r = model.displayRange
        a.rangeMin = r.0
        a.rangeMax = r.1
        a.showEdges = showEdges
        a.showNodes = showNodes
        a.showArrows = model.showArrows && (model.quiver?.arrowCount ?? 0) > 0
        a.edgeColor = SIMD4(0, 0, 0, triangleCount > 40_000 ? 0.25 : 0.45)
        a.nodeSizePx = nodeCount > 20_000 ? 2.5 : 4
        return a
    }
    
    private var baseStack: some View {
        VStack(spacing: 0) {
            topBar
            Divider()
            controlBar
            Divider()
            canvas
            Divider()
            timeline
        }
        .onAppear {
            model.setRunDirectory(runDirectory, preferringURL: requestedURL)
            if requestedAutoPlay {
                followLive = false
                lastPlayStepDate = Date()
                playing = true
            }
            emitFrameState()
        }
        .onChange(of: runDirectory) { _, newDir in
            model.setRunDirectory(newDir, preferringURL: requestedURL)
            if requestedAutoPlay {
                followLive = false
                lastPlayStepDate = Date()
                playing = true
            }
            emitFrameState()
        }
        .onChange(of: requestedJumpToken) { _, _ in
            guard let url = requestedURL else { return }
            followLive = false
            playing = requestedAutoPlay
            if requestedAutoPlay { lastPlayStepDate = Date() }
            model.setRunDirectory(runDirectory, preferringURL: url)
            emitFrameState()
        }
        .onChange(of: externalPlayToggleToken) { _, _ in
            guard !model.files.isEmpty else { return }
            if !playing && model.index >= model.files.count - 1 {
                model.jump(to: 0)
            }
            followLive = false
            lastPlayStepDate = .distantPast
            playing.toggle()
            emitFrameState()
        }
        .onChange(of: model.frame?.url) { _, _ in
            hoverInfo = nil
            // Large crystal: hide nodes unless the user already approved this size
            if LargeMeshPolicy.isLarge(nodeCount) && approvedNodeCount != nodeCount { showNodes = false }
            emitFrameState()
        }
        .onChange(of: model.index) { _, _ in emitFrameState() }
        .onChange(of: model.source) { _, _ in emitFrameState() }
        .onChange(of: playing) { _, _ in emitFrameState() }
        .onChange(of: triangleCount) { _, n in showEdges = n > 0 && n <= 8_000 }
        .onChange(of: showNodes) { _, on in if on { approvedNodeCount = nodeCount } }
        .onChange(of: model.fieldID) { _, _ in
            model.syncVectorFieldForScalarField(recompute: true)
            model.recomputeValues()
        }
    }

    var body: some View {
        baseStack
            .onChange(of: model.showArrows) { _, _ in model.recomputeQuiver() }
            .onChange(of: model.vectorFieldID) { _, _ in model.recomputeQuiver() }
            .onChange(of: model.arrowScale) { _, _ in model.recomputeQuiver() }
            .onChange(of: model.arrowStrideOption) { _, _ in model.recomputeQuiver() }
            .onChange(of: model.arrowMinFraction) { _, _ in model.recomputeQuiver() }
            .onChange(of: model.arrowStyle) { _, _ in model.applyArrowStyle() }
            .onReceive(playTimer) { _ in
                guard playing, !model.isLoading else { return }
                let now = Date()
                let interval = 0.35 / max(0.25, playbackSpeed)
                guard now.timeIntervalSince(lastPlayStepDate) >= interval else { return }
                lastPlayStepDate = now
                if model.index >= model.files.count - 1 {
                    if let advance = onReachEndWhilePlaying, advance(loopPlayback) {
                        return
                    }
                    if loopPlayback && model.files.count > 1 {
                        model.jump(to: 0)
                    } else {
                        playing = false
                    }
                } else {
                    model.step(1)
                }
            }
            .onReceive(liveTimer) { _ in
                guard followLive, isRunning, model.source != .custom, !playing else { return }
                model.rescan(jumpToLatest: true)
            }
            .onReceive(NotificationCenter.default.publisher(for: .openVTKFilePanel)) { _ in openFile() }
            .alert("ParaView not found", isPresented: $paraViewMissing) {
                Button("Reveal in Finder") { if let u = model.currentURL { NSWorkspace.shared.activateFileViewerSelecting([u]) } }
                Button("OK", role: .cancel) {}
            } message: {
                Text("Install ParaView in /Applications to open snapshots there, or open the file from Finder.")
            }
    }
    
    // MARK: Top bar: source, file, open / ParaView
    
    private var visibleSources: [SnapshotSource] {
        var list: [SnapshotSource] = [.configurations]
        for s in [SnapshotSource.preAvalanche, .defects, .eigenModes] {
            if (model.sourceCounts[s] ?? 0) > 0 || model.source == s {
                list.append(s)
            }
        }
        if model.source == .custom {
            list.append(.custom)
        }
        return list
    }

    private var topBar: some View {
        HStack(spacing: 10) {
            HStack(spacing: 2) {
                ForEach(visibleSources) { s in
                    let isSelected = (model.source == s)
                    let count = model.sourceCounts[s] ?? 0
                    Button {
                        model.selectSource(s)
                    } label: {
                        HStack(spacing: 4) {
                            Text(s.rawValue)
                                .font(.system(size: 10.5, weight: isSelected ? .bold : .medium))
                                .lineLimit(1)
                            if s != .custom && count > 0 {
                                Text("\(count)")
                                    .font(.system(size: 9.5, weight: .bold, design: .monospaced))
                                    .padding(.horizontal, 4.5)
                                    .padding(.vertical, 1)
                                    .background(
                                        Capsule().fill(
                                            isSelected
                                            ? Color.white.opacity(0.24)
                                            : (s == .eigenModes ? Color.teal.opacity(0.28) : BlueHour.steel.opacity(0.45))
                                        )
                                    )
                            }
                        }
                        .foregroundColor(isSelected ? .white : (count > 0 || s == .configurations ? BlueHour.ice : BlueHour.mist.opacity(0.75)))
                        .padding(.horizontal, 8)
                        .padding(.vertical, 3.5)
                        .background(
                            RoundedRectangle(cornerRadius: 6, style: .continuous)
                                .fill(isSelected ? BlueHour.activeTabFill : Color.clear)
                        )
                        .overlay(
                            RoundedRectangle(cornerRadius: 6, style: .continuous)
                                .strokeBorder(isSelected ? BlueHour.activeTabBorder : Color.clear, lineWidth: 1.2)
                        )
                    }
                    .buttonStyle(.plain)
                    .fixedSize()
                    .help(s.tooltip)
                }
            }
            .padding(2)
            .background(RoundedRectangle(cornerRadius: 8, style: .continuous).fill(BlueHour.tabTrack))
            .overlay(RoundedRectangle(cornerRadius: 8, style: .continuous).strokeBorder(BlueHour.steel.opacity(0.45), lineWidth: 1))
            .fixedSize()
            .layoutPriority(2)

            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 8) {
                    if let url = model.currentURL {
                        Text(url.lastPathComponent)
                            .font(.system(size: 11, weight: .semibold, design: .monospaced))
                            .foregroundColor(BlueHour.ice)
                            .lineLimit(1)
                    }
                    if let a = model.frame?.dataset.loadParameter {
                        Text(String(format: "α = %.5g", a))
                            .font(.system(size: 11, design: .monospaced))
                            .foregroundColor(BlueHour.mist)
                            .lineLimit(1)
                    }
                    if let lambdas = model.frame?.dataset.modeEigenvalues, !lambdas.isEmpty {
                        let summary = lambdas.prefix(3).enumerated()
                            .map { idx, val in String(format: "λ%d=%.3e", idx + 1, val) }
                            .joined(separator: " · ")
                        Text(summary)
                            .font(.system(size: 10.5, weight: .semibold, design: .monospaced))
                            .foregroundColor(lambdas[0] <= 0 ? .red : Color(red: 0.35, green: 0.90, blue: 0.78))
                            .padding(.horizontal, 6)
                            .padding(.vertical, 2)
                            .background(Capsule().fill(Color.teal.opacity(0.16)))
                            .lineLimit(1)
                    }
                    if model.frame != nil {
                        Text("\(LargeMeshPolicy.formatted(nodeCount)) nodes · \(LargeMeshPolicy.formatted(triangleCount)) triangles")
                            .font(.system(size: 10))
                            .foregroundColor(BlueHour.mist)
                            .lineLimit(1)
                    }
                    if model.isLoading {
                        ProgressView().scaleEffect(0.5).frame(width: 14, height: 14)
                    }
                }
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .layoutPriority(0)

            HStack(spacing: 6) {
                Button(action: openFile) { Label("Open…", systemImage: "folder") }
                    .controlSize(.small)
                    .fixedSize()
                    .help("Open any .vtk file")
                Button(action: openInParaView) { Label("ParaView", systemImage: "arrow.up.forward.app") }
                    .controlSize(.small)
                    .fixedSize()
                    .help("Open current snapshot (or run VTK folder) in ParaView")
            }
            .fixedSize()
            .layoutPriority(2)
        }
        .padding(.horizontal, 12)
        .frame(height: 36)
        .background(BlueHour.controlSurface)
    }
    
    // MARK: Colour / display controls

    private struct QuickFieldSpec: Identifiable {
        let id: String
        let title: String
        let candidates: [String]
        let help: String
    }

    private static let quickFieldSpecs: [QuickFieldSpec] = [
        QuickFieldSpec(
            id: "vm",
            title: "Von Mises",
            candidates: ["cell:ElementVonMisesStress", "point:NodalVonMisesStress"],
            help: "2D Von Mises equivalent stress"
        ),
        QuickFieldSpec(
            id: "slip",
            title: "Plastic Slip",
            candidates: ["cell:ElementPlasticSlip", "cell:ElementPlasticStrainMag", "point:NodalPlasticSlip"],
            help: "Cumulative plastic slip γ_p = ||F_p − I||_F across Delaunay remeshing"
        ),
        QuickFieldSpec(
            id: "burgers",
            title: "Burgers |b|",
            candidates: ["cell:ElementBurgersMagnitude", "point:BurgersMagnitude"],
            help: "Discrete Burgers vector magnitude |b| around defect cores"
        ),
        QuickFieldSpec(
            id: "energy",
            title: "Energy",
            candidates: ["cell:ElementEnergy", "point:NodalEnergy", "point:NodalEnergyDensity"],
            help: "Strain energy per element / node"
        ),
        QuickFieldSpec(
            id: "orient",
            title: "Orient θ",
            candidates: ["cell:ElementLatticeOrientationDeg", "cell:ElementRotationAngleDeg", "point:NodalLatticeRotationDeg"],
            help: "Local crystal lattice orientation angle θ (deg)"
        )
    ]

    private var activeQuickFieldSpecs: [QuickFieldSpec] {
        guard let fields = model.frame?.dataset.fields else { return Self.quickFieldSpecs }
        // Build soft-mode quick-pick pills dynamically when viewing eigen_modes/*.vtk
        var softSpecs: [QuickFieldSpec] = []
        for k in 1...8 {
            let ampID = "point:mode_\(k)_amplitude"
            let magID = "point:mode_\(k)_magnitude"
            let xID   = "point:mode_\(k)_x"
            let yID   = "point:mode_\(k)_y"
            if fields.contains(where: { $0.id == ampID || $0.id == magID }) {
                let lamText: String = {
                    if let lams = model.frame?.dataset.modeEigenvalues, k - 1 < lams.count {
                        return String(format: " (λ_%d = %.4e)", k, lams[k - 1])
                    }
                    return ""
                }()
                softSpecs.append(QuickFieldSpec(
                    id: "m\(k)_amp",
                    title: "Mode \(k) |u|",
                    candidates: [ampID, magID],
                    help: "Normalized soft mode \(k) displacement magnitude |u| ∈ [0, 1]\(lamText)"
                ))
                if fields.contains(where: { $0.id == xID }) {
                    softSpecs.append(QuickFieldSpec(
                        id: "m\(k)_x",
                        title: "Mode \(k) uₓ",
                        candidates: [xID],
                        help: "Signed horizontal soft mode \(k) component uₓ\(lamText)"
                    ))
                }
                if fields.contains(where: { $0.id == yID }) {
                    softSpecs.append(QuickFieldSpec(
                        id: "m\(k)_y",
                        title: "Mode \(k) uᵧ",
                        candidates: [yID],
                        help: "Signed vertical soft mode \(k) component uᵧ\(lamText)"
                    ))
                }
            }
        }
        return softSpecs.isEmpty ? Self.quickFieldSpecs : softSpecs
    }

    private func resolvedQuickFieldID(for spec: QuickFieldSpec) -> String? {
        guard let fields = model.frame?.dataset.fields else { return nil }
        for cand in spec.candidates where fields.contains(where: { $0.id == cand }) {
            return cand
        }
        return nil
    }
    
    private var controlBar: some View {
        ScrollView(.horizontal, showsIndicators: false) {
            HStack(spacing: 8) {
                Text("Field")
                    .font(.system(size: 10.5, weight: .bold))
                    .foregroundColor(BlueHour.mist)

                // 1-Click Quick-Pick Field Pills
                HStack(spacing: 2) {
                    ForEach(activeQuickFieldSpecs) { spec in
                        if let resolvedID = resolvedQuickFieldID(for: spec) {
                            let isSelected = (model.fieldID == resolvedID)
                            Button {
                                model.fieldID = resolvedID
                                if resolvedID.hasPrefix("point:mode_") {
                                    if resolvedID.hasSuffix("_x") || resolvedID.hasSuffix("_y") {
                                        model.rangeMode = .symmetric
                                        model.colormap = .coolwarm
                                    } else {
                                        model.rangeMode = .full
                                    }
                                }
                            } label: {
                                Text(spec.title)
                                    .font(.system(size: 10.5, weight: isSelected ? .bold : .medium))
                                    .foregroundColor(isSelected ? .white : BlueHour.mist)
                                    .padding(.horizontal, 7.5)
                                    .padding(.vertical, 3.5)
                                    .background(
                                        RoundedRectangle(cornerRadius: 6, style: .continuous)
                                            .fill(isSelected ? BlueHour.activeTabFill : Color.clear)
                                    )
                                    .overlay(
                                        RoundedRectangle(cornerRadius: 6, style: .continuous)
                                            .strokeBorder(isSelected ? BlueHour.activeTabBorder : Color.clear, lineWidth: 1.2)
                                    )
                            }
                            .buttonStyle(.plain)
                            .help(spec.help)
                        }
                    }
                }
                .padding(2)
                .background(RoundedRectangle(cornerRadius: 8, style: .continuous).fill(BlueHour.tabTrack))
                .overlay(RoundedRectangle(cornerRadius: 8, style: .continuous).strokeBorder(BlueHour.steel.opacity(0.4), lineWidth: 1))

                fieldMenu

                Divider().frame(height: 16)

                Picker("Map", selection: $model.colormap) {
                    ForEach(MeshColormap.allCases) { Text($0.rawValue).tag($0) }
                }
                .labelsHidden().pickerStyle(.menu).controlSize(.small).frame(width: 98)

                Picker("Range", selection: $model.rangeMode) {
                    ForEach(SnapshotRangeMode.allCases) { Text($0.rawValue).tag($0) }
                }
                .labelsHidden().pickerStyle(.menu).controlSize(.small).frame(width: 122)
                .disabled(model.cyclicPeriod != nil)
                .help(model.cyclicPeriod != nil
                      ? "Cyclic map: the range is one lattice-symmetry period (−P/2 … +P/2, the two ends are the same orientation)"
                      : "Colour range")

                if model.rangeMode == .manual {
                    DoubleField(title: "min", value: $model.manualMin, width: 58)
                    DoubleField(title: "max", value: $model.manualMax, width: 58)
                }

                Divider().frame(height: 16)

                BlueHourToggleChip(
                    "Edges",
                    isOn: $showEdges,
                    scale: .compact,
                    helpText: "Overlay FEM triangle edges on the mesh"
                )
                GuardedNodesToggle(isOn: $showNodes, nodeCount: nodeCount)
                    .toggleStyle(.checkbox)
                    .controlSize(.small)

                if !model.availableVectorFields.isEmpty {
                    Divider().frame(height: 16)
                    quiverControls
                }

                Divider().frame(height: 16)

                HStack(spacing: 5) {
                    BlueHourToggleChip(
                        "Box Zoom",
                        icon: "plus.viewfinder",
                        isOn: $boxZoomActive,
                        showsCheckmark: false,
                        scale: .compact,
                        helpText: "Zoom to Box: drag a rectangle on the snapshot to zoom in (or hold Shift + drag)"
                    )
                    
                    Button(action: { zoomOutToken += 1 }) {
                        Image(systemName: "minus.magnifyingglass")
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.small)
                    .help("Zoom out (or scroll / right-drag)")
                    
                    Button(action: { fitToken += 1 }) {
                        Text(String(format: "%.0f%%", max(10, min(25000, zoomScale * 100))))
                            .font(.system(size: 10, weight: .semibold, design: .monospaced))
                            .frame(minWidth: 38)
                    }
                    .buttonStyle(.borderless)
                    .controlSize(.small)
                    .help("Current zoom level (click to reset to 100%)")
                    
                    Button(action: { zoomInToken += 1 }) {
                        Image(systemName: "plus.magnifyingglass")
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.small)
                    .help("Zoom in (or scroll / right-drag)")
                    
                    Button(action: { boxZoomActive = false; fitToken += 1 }) {
                        Image(systemName: "arrow.up.left.and.down.right.magnifyingglass")
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.small)
                    .help("Reset camera / Fit to view (or double-click the mesh)")
                }
            }
            .padding(.horizontal, 12)
            .padding(.vertical, 4)
        }
        .background(BlueHour.controlSurface.opacity(0.85))
    }
    
    private var fieldMenu: some View {
        let fields = model.frame?.dataset.fields ?? []
        let cells = fields.filter { $0.location == .cell }
        let points = fields.filter { $0.location == .point }
        return Menu {
            Button("Solid (no colouring)") { model.fieldID = nil }
            if !cells.isEmpty {
                Section("Per element") { ForEach(cells) { f in Button(f.displayName) { model.fieldID = f.id } } }
            }
            if !points.isEmpty {
                Section("Per node (smooth)") { ForEach(points) { f in Button(f.displayName) { model.fieldID = f.id } } }
            }
        } label: {
            Label(model.currentField?.displayName ?? "All Fields", systemImage: "square.stack.3d.up")
                .font(.system(size: 10.5, weight: .medium))
                .lineLimit(1)
        }
        .menuStyle(.borderedButton)
        .controlSize(.small)
        .frame(maxWidth: 210)
        .disabled(fields.isEmpty)
        .help("Choose any cell or nodal VTK field")
    }
    
    @ViewBuilder
    private var quiverControls: some View {
        HStack(spacing: 6) {
            BlueHourToggleChip(
                "Arrows",
                icon: "location.north.line.fill",
                isOn: $model.showArrows,
                scale: .compact,
                helpText: "Overlay 2D displacement / soft-mode quiver arrows (uₓ, uᵧ) on the mesh"
            )
            
            if model.showArrows {
                HStack(spacing: 4) {
                    Slider(value: $model.arrowScale, in: 0.25...4.5)
                        .controlSize(.mini)
                        .frame(width: 66)
                        .help("Arrow length scale multiplier")
                    Button {
                        model.arrowScale = 1.0
                    } label: {
                        Text(String(format: "%.1f×", model.arrowScale))
                            .font(.system(size: 10, weight: .semibold, design: .monospaced))
                            .foregroundColor(BlueHour.ice)
                            .frame(minWidth: 28, alignment: .leading)
                    }
                    .buttonStyle(.plain)
                    .help("Arrow length multiplier (click to reset to 1.0×)")
                }
                
                Menu {
                    if model.availableVectorFields.count > 1 {
                        Section("Vector Field") {
                            ForEach(model.availableVectorFields) { vf in
                                Button {
                                    model.vectorFieldID = vf.id
                                } label: {
                                    if model.vectorFieldID == vf.id {
                                        Label(vf.displayName, systemImage: "checkmark")
                                    } else {
                                        Text(vf.displayName)
                                    }
                                }
                            }
                        }
                    }
                    Section("Arrow Density (Stride)") {
                        ForEach(QuiverStrideOption.allCases) { opt in
                            Button {
                                model.arrowStrideOption = opt
                            } label: {
                                if model.arrowStrideOption == opt {
                                    Label(opt.label, systemImage: "checkmark")
                                } else {
                                    Text(opt.label)
                                }
                            }
                        }
                    }
                    Section("Noise Cutoff (|u| / |u|_max)") {
                        ForEach([
                            (0.0, "Show All (≥ 0%)"),
                            (0.02, "Hide < 2% (Default)"),
                            (0.05, "Hide < 5%"),
                            (0.15, "Hide < 15% (Core Only)")
                        ], id: \.0) { pair in
                            Button {
                                model.arrowMinFraction = pair.0
                            } label: {
                                if abs(model.arrowMinFraction - pair.0) < 1e-4 {
                                    Label(pair.1, systemImage: "checkmark")
                                } else {
                                    Text(pair.1)
                                }
                            }
                        }
                    }
                    Section("Arrow Colour") {
                        ForEach(QuiverStylePreset.allCases) { style in
                            Button {
                                model.arrowStyle = style
                            } label: {
                                if model.arrowStyle == style {
                                    Label(style.rawValue, systemImage: "checkmark")
                                } else {
                                    Text(style.rawValue)
                                }
                            }
                        }
                    }
                } label: {
                    let densityText = model.arrowStrideOption == .auto
                        ? "Auto (\(model.effectiveArrowStride)×)"
                        : model.arrowStrideOption.shortLabel
                    Label(densityText, systemImage: "slider.horizontal.3")
                        .font(.system(size: 10, weight: .medium))
                }
                .menuStyle(.borderedButton)
                .controlSize(.small)
                .help("Configure quiver arrow density, noise cutoff, colour, and vector field")
            }
        }
    }
    
    // MARK: Canvas
    
    private var canvas: some View {
        ZStack(alignment: .topLeading) {
            MetalMeshView(
                geometry: model.frame?.geometry,
                values: model.currentField == nil ? nil : model.values,
                quiver: model.showArrows ? model.quiver : nil,
                appearance: appearance,
                fitToken: fitToken,
                zoomInToken: zoomInToken,
                zoomOutToken: zoomOutToken,
                boxZoomActive: boxZoomActive,
                onHover: { p in
                    let newInfo = p.flatMap { model.probe($0) }
                    if newInfo != hoverInfo {
                        hoverInfo = newInfo
                    }
                },
                onZoomChange: { z in
                    zoomScale = z
                    model.updateZoomFactor(z)
                },
                onBoxZoomChange: { rect in
                    marqueeRect = rect
                },
                onBoxZoomComplete: {
                    boxZoomActive = false
                }
            )
            
            if let r = marqueeRect, r.width > 1, r.height > 1 {
                ZStack {
                    Rectangle()
                        .fill(Color.accentColor.opacity(0.16))
                    Rectangle()
                        .strokeBorder(style: StrokeStyle(lineWidth: 1.5, dash: [5, 3]))
                        .foregroundColor(.accentColor)
                }
                .frame(width: r.width, height: r.height)
                .position(x: r.midX, y: r.midY)
                .allowsHitTesting(false)
            }
            
            if model.frame == nil {
                placeholder
                    .frame(maxWidth: .infinity, maxHeight: .infinity)
            }
            
            VStack {
                if boxZoomActive && model.frame != nil {
                    HStack(spacing: 6) {
                        Image(systemName: "plus.viewfinder")
                        Text("Drag a rectangle to zoom in")
                        Button("Cancel") { boxZoomActive = false }
                            .buttonStyle(.link)
                    }
                    .font(.system(size: 11, weight: .medium))
                    .foregroundColor(BlueHour.ice)
                    .padding(.horizontal, 10)
                    .padding(.vertical, 5)
                    .background(.ultraThinMaterial, in: Capsule())
                    .padding(.top, 8)
                } else if nodesAutoHidden && model.frame != nil {
                    NodesHiddenNote(nodeCount: nodeCount) {
                        approvedNodeCount = nodeCount
                        showNodes = true
                    }
                    .padding(.top, 8)
                }
                Spacer()
                HStack(alignment: .bottom) {
                    if let h = hoverInfo { hoverCard(h) }
                    Spacer()
                    if model.currentField != nil, model.stats != nil { colorbar }
                }
                .padding(10)
            }
            .frame(maxWidth: .infinity, maxHeight: .infinity)
        }
        .frame(maxWidth: .infinity, maxHeight: .infinity)
        .background(BlueHour.canvasBackground)
    }
    
    @ViewBuilder
    private var placeholder: some View {
        VStack(spacing: 10) {
            if model.isLoading {
                ProgressView()
                Text("Loading snapshot…").font(.caption).foregroundColor(BlueHour.mist)
            } else if let err = model.errorMessage {
                Image(systemName: "exclamationmark.triangle").font(.system(size: 30)).foregroundColor(.orange)
                Text(err).font(.caption).foregroundColor(BlueHour.mist).multilineTextAlignment(.center).frame(maxWidth: 420)
            } else {
                Image(systemName: model.source == .eigenModes ? "waveform.path.ecg" : "cube.transparent")
                    .font(.system(size: 36)).foregroundColor(BlueHour.mist)
                Text("No \(model.source.rawValue.lowercased()) found")
                    .font(.headline).foregroundColor(BlueHour.ice)
                Text(model.source == .eigenModes
                     ? "No soft-mode VTK files in eigen_modes/ yet. Make sure 'Compute Lowest Stiffness Eigenvalues' (with Soft modes exported ≥ 1) is enabled in 4 Solver, then re-run the simulation."
                     : (model.source.folder.map { "Looked in \($0)/ of the current output folder. Run a simulation, pick another source, or open a .vtk file." }
                        ?? "Open a .vtk file to view it."))
                    .font(.caption).foregroundColor(BlueHour.mist).multilineTextAlignment(.center).frame(maxWidth: 420)
                Button("Open .vtk File…", action: openFile).buttonStyle(.borderedProminent).controlSize(.small)
            }
        }
        .padding(20)
    }
    
    private func hoverCard(_ h: HoverProbe) -> some View {
        VStack(alignment: .leading, spacing: 3) {
            Text("Element \(h.triangle)")
                .font(.system(size: 10.5, weight: .bold, design: .monospaced))
            if let f = model.currentField, let v = h.value {
                Text("\(f.displayName): \(String(format: "%.5g", v))")
                    .font(.system(size: 10.5, design: .monospaced))
            }
            if let vec = h.vector {
                let mag = simd_length(vec)
                Text(String(format: "u = (%.3g, %.3g) · |u| = %.3g", vec.x, vec.y, mag))
                    .font(.system(size: 10, design: .monospaced))
                    .foregroundColor(Color(red: 0.55, green: 0.94, blue: 0.98))
            }
        }
        .foregroundColor(BlueHour.ice)
        .padding(8)
        .background(.ultraThinMaterial, in: RoundedRectangle(cornerRadius: 7))
    }
    
    private var colorbar: some View {
        let r = model.displayRange
        return VStack(alignment: .leading, spacing: 4) {
            Text(model.currentField?.displayName ?? "")
                .font(.system(size: 10, weight: .bold))
                .lineLimit(1)
            HStack(spacing: 6) {
                Text(String(format: "%.3g", r.0)).font(.system(size: 9.5, design: .monospaced))
                LinearGradient(colors: model.colormap.gradientColors(), startPoint: .leading, endPoint: .trailing)
                    .frame(width: 150, height: 10)
                    .clipShape(RoundedRectangle(cornerRadius: 3))
                Text(String(format: "%.3g", r.1)).font(.system(size: 9.5, design: .monospaced))
            }
            if let period = model.cyclicPeriod {
                Text(String(format: "cyclic: %.0f° period, −%.0f° ≡ +%.0f°", period, period / 2, period / 2))
                    .font(.system(size: 9)).foregroundColor(BlueHour.mist)
            } else if let s = model.stats, model.rangeMode == .percentile {
                Text(String(format: "data range %.3g … %.3g", s.min, s.max))
                    .font(.system(size: 9)).foregroundColor(BlueHour.mist)
            }
        }
        .foregroundColor(BlueHour.ice)
        .padding(8)
        .background(.ultraThinMaterial, in: RoundedRectangle(cornerRadius: 7))
    }
    
    // MARK: Timeline
    
    private var timeline: some View {
        HStack(spacing: 8) {
            HStack(spacing: 4) {
                Button(action: { playing = false; model.jump(to: 0) }) { Image(systemName: "backward.end.fill") }
                    .buttonStyle(.borderless)
                    .help("First snapshot")
                Button(action: { playing = false; model.step(-1) }) { Image(systemName: "chevron.left") }
                    .buttonStyle(.borderless)
                    .help("Previous snapshot")
                Button(action: {
                    if !playing && model.index >= model.files.count - 1 { model.jump(to: 0) }
                    followLive = false
                    lastPlayStepDate = .distantPast
                    playing.toggle()
                }) {
                    Label(playing ? "Pause" : "Play", systemImage: playing ? "pause.fill" : "play.fill")
                        .font(.system(size: 10.5, weight: .semibold))
                }
                .modifier(PlayButtonProminenceModifier(isPlaying: playing))
                .fixedSize()
                .help(playing ? "Pause playback" : "Play saved configurations")
                Button(action: { playing = false; model.step(1) }) { Image(systemName: "chevron.right") }
                    .buttonStyle(.borderless)
                    .help("Next snapshot")
                Button(action: { playing = false; model.jump(to: model.files.count - 1) }) { Image(systemName: "forward.end.fill") }
                    .buttonStyle(.borderless)
                    .help("Last snapshot")
            }
            .fixedSize()

            if model.files.count > 1 {
                Slider(value: Binding(
                    get: { Double(model.index) },
                    set: { playing = false; followLive = false; model.jump(to: Int($0.rounded())) }
                ), in: 0...Double(model.files.count - 1), step: 1)
            } else {
                Spacer()
            }

            Text(model.files.isEmpty ? "–" : "\(model.index + 1) / \(model.files.count)")
                .font(.system(size: 10.5, design: .monospaced))
                .foregroundColor(BlueHour.mist)
                .frame(minWidth: 54)
                .fixedSize()

            Menu {
                ForEach([0.5, 1.0, 2.0, 4.0], id: \.self) { spd in
                    Button {
                        playbackSpeed = spd
                    } label: {
                        if abs(playbackSpeed - spd) < 1e-6 {
                            Label(speedLabel(spd), systemImage: "checkmark")
                        } else {
                            Text(speedLabel(spd))
                        }
                    }
                }
            } label: {
                Text(speedLabel(playbackSpeed))
                    .font(.system(size: 10, weight: .semibold, design: .monospaced))
            }
            .menuStyle(.borderedButton)
            .controlSize(.small)
            .frame(width: 58)
            .fixedSize()
            .help("Playback speed")

            Button {
                loopPlayback.toggle()
            } label: {
                Image(systemName: "repeat")
                    .font(.system(size: 10.5, weight: .semibold))
                    .foregroundColor(loopPlayback ? .white : BlueHour.mist)
                    .padding(.horizontal, 6)
                    .padding(.vertical, 3)
                    .background(
                        RoundedRectangle(cornerRadius: 5)
                            .fill(loopPlayback ? AppTheme.accent : BlueHour.tabTrack)
                    )
            }
            .buttonStyle(.plain)
            .fixedSize()
            .help(loopPlayback ? "Loop playback: On" : "Loop playback: Off")

            Toggle("Follow live run", isOn: $followLive)
                .toggleStyle(.checkbox)
                .controlSize(.small)
                .fixedSize()
                .disabled(model.source == .custom)
                .help("While a simulation runs, jump to each new snapshot as it is written")
        }
        .controlSize(.small)
        .disabled(model.files.isEmpty)
        .padding(.horizontal, 12)
        .frame(height: 36)
        .background(BlueHour.controlSurface)
    }

    private func speedLabel(_ spd: Double) -> String {
        spd == floor(spd) ? String(format: "%.0f×", spd) : String(format: "%.1f×", spd)
    }

    private func emitFrameState() {
        onFrameStateChange?(model.currentURL, model.frame?.dataset.loadParameter, playing)
    }
    
    // MARK: Actions
    
    private func openFile() {
        let panel = NSOpenPanel()
        panel.allowsMultipleSelection = false
        panel.canChooseDirectories = false
        if let vtk = UTType(filenameExtension: "vtk") { panel.allowedContentTypes = [vtk] }
        if !runDirectory.isEmpty { panel.directoryURL = URL(fileURLWithPath: runDirectory) }
        if panel.runModal() == .OK, let url = panel.url {
            playing = false
            model.open(url: url)
        }
    }
    
    private func openInParaView() {
        let fm = FileManager.default
        var appURL: URL? = NSWorkspace.shared.urlForApplication(withBundleIdentifier: "org.paraview.ParaView")
        if appURL == nil {
            for dir in ["/Applications", NSHomeDirectory() + "/Applications"] {
                if let names = try? fm.contentsOfDirectory(atPath: dir),
                   let n = names.filter({ $0.lowercased().hasPrefix("paraview") && $0.hasSuffix(".app") }).sorted().last {
                    appURL = URL(fileURLWithPath: dir).appendingPathComponent(n)
                    break
                }
            }
        }
        guard let app = appURL else { paraViewMissing = true; return }

        let targetVTK = model.currentURL ?? model.files.last
        let execURL = app.appendingPathComponent("Contents/MacOS/paraview")
        if fm.isExecutableFile(atPath: execURL.path) {
            let proc = Process()
            proc.executableURL = execURL
            if let vtk = targetVTK {
                proc.arguments = [vtk.path]
                proc.currentDirectoryURL = vtk.deletingLastPathComponent()
            } else if !runDirectory.isEmpty && fm.fileExists(atPath: runDirectory) {
                proc.currentDirectoryURL = URL(fileURLWithPath: runDirectory)
            }
            if (try? proc.run()) != nil {
                return
            }
        }

        let openConfig = NSWorkspace.OpenConfiguration()
        openConfig.activates = true
        if let vtk = targetVTK {
            openConfig.arguments = [vtk.path]
            NSWorkspace.shared.open([vtk], withApplicationAt: app, configuration: openConfig)
        } else {
            NSWorkspace.shared.openApplication(at: app, configuration: openConfig)
        }
    }
}

private struct PlayButtonProminenceModifier: ViewModifier {
    let isPlaying: Bool
    func body(content: Content) -> some View {
        if isPlaying {
            content
                .buttonStyle(.borderedProminent)
                .tint(AppTheme.accent)
        } else {
            content
                .buttonStyle(.bordered)
                .tint(AppTheme.accent)
        }
    }
}
