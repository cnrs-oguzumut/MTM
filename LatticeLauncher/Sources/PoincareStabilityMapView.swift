import SwiftUI
import AppKit

public struct PoincareStabilityMapView: View {
    @ObservedObject var manager: AcousticStudyManager

    // Camera state
    @State private var scale: CGFloat = 1.0
    @State private var lastScale: CGFloat = 1.0
    @State private var offset: CGSize = .zero
    @State private var lastOffset: CGSize = .zero
    @State private var hasAutoFitted: Bool = false

    // Hover inspection state (drives only the lightweight overlay Canvas)
    @State private var hoveredPoint: AcousticPointModel? = nil
    @State private var showMaskScalePopover: Bool = false
    @State private var activeLabelDragDeltas: [String: CGSize] = [:]

    private var stabilityBounds: (min: Double, max: Double, keptCount: Int, totalCount: Int, maskedCount: Int) {
        manager.effectiveStabilityBounds
    }
    private var energyBounds: (min: Double, max: Double, keptCount: Int, totalCount: Int) {
        manager.effectiveEnergyBounds
    }
    private var hasModifiedLabels: Bool {
        !manager.hiddenLabelIDs.isEmpty || !manager.customLabelDiskPositions.isEmpty ||
            !manager.showCriticalLabels || !manager.showRingLabels || !manager.showAxisLabels
    }
    private var activeMaskIsOn: Bool {
        manager.colorField == .acousticStability ? manager.hasActiveStabilityMask : manager.hasActiveEnergyMask
    }
    private var activeMaskedCount: Int {
        if manager.colorField == .acousticStability {
            return stabilityBounds.maskedCount
        }
        let b = energyBounds
        return max(0, b.totalCount - b.keptCount)
    }

    public var body: some View {
        VStack(spacing: 0) {
            topToolbar

            if manager.colorField == .strainEnergy {
                Divider()
                energyScaleToolbar
            }

            Divider()

            poincareViewport

            Divider()

            compactFooter
        }
    }

    // MARK: - Top Toolbar

    private var topToolbar: some View {
        ScrollView(.horizontal, showsIndicators: false) {
            HStack(spacing: 8) {
                Picker("", selection: $manager.useReducedCoordinates) {
                    Text("Original").tag(false)
                    Text("Reduced").tag(true)
                }
                .labelsHidden()
                .pickerStyle(.segmented)
                .controlSize(.small)
                .fixedSize()

                Picker("", selection: $manager.colorField) {
                    ForEach(ColorFieldMode.allCases) { mode in
                        Text(mode.shortLabel).tag(mode)
                    }
                }
                .labelsHidden()
                .pickerStyle(.segmented)
                .controlSize(.small)
                .fixedSize()

                Picker("", selection: $manager.renderStyle) {
                    Text("Surface").tag(RenderStyleMode.smoothSurface)
                    Text("Scatter").tag(RenderStyleMode.scatterPoints)
                }
                .labelsHidden()
                .pickerStyle(.segmented)
                .controlSize(.small)
                .fixedSize()

                Divider().frame(height: 14)

                Menu {
                    Toggle("Zero Boundary Contour", isOn: $manager.highlightZeroBoundary)
                    Toggle("Fundamental Domain (GL(2,ℤ))", isOn: $manager.showFundamentalDomain)
                    Toggle("Deformation Path", isOn: $manager.showShearPath)
                    Divider()
                    Toggle("Critical Labels (αc, α=0)", isOn: $manager.showCriticalLabels)
                    Toggle("Ring Labels (t=0.4, 0.8, 1.2)", isOn: $manager.showRingLabels)
                    Toggle("Axis Legends (x, y)", isOn: $manager.showAxisLabels)
                    Toggle("Colorbar Legend", isOn: $manager.showColorbarLegend)
                    Button("Reset Moved / Deleted Labels") {
                        activeLabelDragDeltas.removeAll()
                        manager.resetPoincareLabels()
                    }
                    .disabled(!hasModifiedLabels)
                    if manager.colorField == .acousticStability {
                        Divider()
                        Toggle("Log Stability Scale (asinh)", isOn: $manager.useLogStabilityScale)
                    }
                    if manager.renderStyle == .scatterPoints {
                        Divider()
                        Text(String(format: "Point Radius: %.1f", manager.pointRadius))
                    }
                } label: {
                    Label("Options", systemImage: "slider.horizontal.2.square")
                        .font(.caption)
                }
                .menuStyle(.borderedButton)
                .controlSize(.small)
                .fixedSize()
                .help("Overlays, labels & stability color scaling")

                Button {
                    showMaskScalePopover.toggle()
                } label: {
                    HStack(spacing: 4) {
                        Image(systemName: activeMaskIsOn ? "line.3.horizontal.decrease.circle.fill" : "line.3.horizontal.decrease.circle")
                            .font(.caption)
                        Text("Mask / Scale")
                            .font(.caption)
                    }
                    .foregroundColor(activeMaskIsOn ? AppTheme.accent : AppTheme.textPrimary)
                }
                .buttonStyle(.bordered)
                .controlSize(.small)
                .fixedSize()
                .help("Set NaN threshold cutoffs (> max / < min) and custom colormap range")
                .popover(isPresented: $showMaskScalePopover, arrowEdge: .bottom) {
                    maskAndScalePopover
                }

                if !manager.hiddenLabelIDs.isEmpty || !manager.customLabelDiskPositions.isEmpty {
                    Button {
                        activeLabelDragDeltas.removeAll()
                        manager.resetPoincareLabels()
                    } label: {
                        Label("Reset Labels", systemImage: "arrow.counterclockwise")
                            .font(.caption)
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.small)
                    .fixedSize()
                    .help("Restore all deleted or dragged labels back to their default positions")
                }

                HStack(spacing: 3) {
                    Button { zoomBy(1.0 / 1.25) } label: {
                        Image(systemName: "minus.magnifyingglass").font(.caption)
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.small)
                    .help("Zoom out")

                    Button { zoomBy(1.25) } label: {
                        Image(systemName: "plus.magnifyingglass").font(.caption)
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.small)
                    .help("Zoom in")

                    Button("Fit") { fitToData() }
                        .buttonStyle(.bordered)
                        .controlSize(.small)
                        .font(.caption)
                        .help("Auto-fit camera to plotted data radius")

                    Button("1:1") { resetView() }
                        .buttonStyle(.bordered)
                        .controlSize(.small)
                        .font(.caption)
                        .help("Show full Poincaré unit disk (r = 1)")
                }
                .fixedSize()
            }
            .padding(.vertical, 1)
        }
        .frame(maxWidth: .infinity, alignment: .leading)
        .padding(.horizontal, 10)
        .padding(.vertical, 6)
        .background(AppTheme.controlSurface)
    }

    // MARK: - Energy Colormap Controls (only visible in Energy mode)

    private var energyScaleToolbar: some View {
        VStack(alignment: .leading, spacing: 5) {
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 8) {
                    HStack(spacing: 4) {
                        Image(systemName: "paintpalette.fill")
                            .foregroundColor(.orange)
                            .font(.caption)
                        Picker("", selection: $manager.energyColormap) {
                            ForEach(EnergyColormapPreset.allCases) { cmap in
                                Text(cmap.rawValue).tag(cmap)
                            }
                        }
                        .labelsHidden()
                        .controlSize(.small)
                        .fixedSize()

                        Toggle("Invert", isOn: $manager.invertEnergyColormap)
                            .toggleStyle(.checkbox)
                            .controlSize(.small)
                            .font(.caption2)
                            .fixedSize()
                    }

                    Divider().frame(height: 16)

                    if !manager.useCustomEnergyRange {
                        HStack(spacing: 5) {
                            Text("P_max:")
                                .font(.caption.bold())
                                .fixedSize()
                            Slider(value: $manager.energyUpperPercentile, in: 10.0...100.0, step: 0.5)
                                .controlSize(.small)
                                .frame(width: 90)
                            Text(String(format: "%.1f%%", manager.energyUpperPercentile))
                                .font(.system(size: 11, weight: .bold, design: .monospaced))
                                .foregroundColor(.orange)
                                .frame(width: 44, alignment: .trailing)

                            ForEach([100.0, 99.0, 95.0, 90.0, 80.0, 65.0], id: \.self) { pct in
                                Button(String(format: "%.0f%%", pct)) {
                                    manager.energyUpperPercentile = pct
                                }
                                .buttonStyle(.bordered)
                                .controlSize(.mini)
                                .fixedSize()
                            }
                        }
                    } else {
                        HStack(spacing: 6) {
                            Text("Min:").font(.caption)
                            DoubleField(title: "0.0", value: $manager.customEnergyMin, width: 60)
                            Text("Max:").font(.caption)
                            DoubleField(title: "10.0", value: $manager.customEnergyMax, width: 60)
                        }
                    }

                    Toggle("Custom", isOn: $manager.useCustomEnergyRange)
                        .toggleStyle(.checkbox)
                        .controlSize(.small)
                        .font(.caption2)
                        .fixedSize()
                }
                .padding(.vertical, 1)
            }

            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 8) {
                    Picker("", selection: $manager.discardAbovePercentile) {
                        Text("Mask → NaN").tag(true)
                        Text("Clamp Color").tag(false)
                    }
                    .labelsHidden()
                    .pickerStyle(.segmented)
                    .controlSize(.small)
                    .fixedSize()

                    Divider().frame(height: 16)

                    HStack(spacing: 5) {
                        Text("γ:").font(.caption.bold())
                        Slider(value: $manager.energyGamma, in: 0.15...2.50, step: 0.05)
                            .controlSize(.small)
                            .frame(width: 80)
                        Text(String(format: "%.2f", manager.energyGamma))
                            .font(.system(size: 11, weight: .semibold, design: .monospaced))
                            .frame(width: 34)
                        ForEach([0.5, 0.7, 1.0], id: \.self) { g in
                            Button(String(format: "%.1f", g)) { manager.energyGamma = g }
                                .buttonStyle(.bordered).controlSize(.mini).fixedSize()
                        }
                    }

                    let b = energyBounds
                    Text(String(format: "ΔΦ ∈ [%.2f, %.2f] (%d/%d)", b.min, b.max, b.keptCount, b.totalCount))
                        .font(.system(size: 10, weight: .medium, design: .monospaced))
                        .foregroundColor(.secondary)
                        .lineLimit(1)
                        .fixedSize()
                }
                .padding(.vertical, 1)
            }
        }
        .padding(.horizontal, 10)
        .padding(.vertical, 6)
        .background(AppTheme.controlSurface.opacity(0.95))
    }

    // MARK: - Mask / Scale Popover (NaN Thresholding & Custom Colormap Range)

    private var maskAndScalePopover: some View {
        let isStability = (manager.colorField == .acousticStability)
        let sBounds = stabilityBounds
        let eBounds = energyBounds

        return VStack(alignment: .leading, spacing: 10) {
            HStack(spacing: 6) {
                Image(systemName: "line.3.horizontal.decrease.circle.fill")
                    .foregroundColor(AppTheme.accent)
                Text(isStability ? "Stability Mask & Scale (det Q)" : "Energy Mask & Scale (ΔΦ)")
                    .font(.system(size: 12, weight: .bold))
                    .foregroundColor(AppTheme.textPrimary)
                Spacer()
            }

            Picker("", selection: isStability ? $manager.stabilityMaskAsNaN : $manager.discardAbovePercentile) {
                Text("Mask → NaN (Hide)").tag(true)
                Text("Clamp Color").tag(false)
            }
            .labelsHidden()
            .pickerStyle(.segmented)
            .controlSize(.small)
            .help("Hide out-of-range values as transparent NaN holes or clamp them to the edge of the colormap.")

            Divider()

            if isStability {
                VStack(alignment: .leading, spacing: 5) {
                    HStack {
                        Toggle("Mask > Max Threshold", isOn: $manager.stabilityMaskAboveEnabled)
                            .toggleStyle(.checkbox)
                            .controlSize(.small)
                            .font(.caption.weight(.semibold))
                        Spacer()
                        DoubleField(title: "200", value: $manager.stabilityMaskAboveValue, width: 78)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                    }
                    HStack(spacing: 4) {
                        ForEach([0.0, 10.0, 50.0, 200.0, 1000.0], id: \.self) { v in
                            Button(DoubleField.formatDecimal(v)) {
                                manager.stabilityMaskAboveValue = v
                                manager.stabilityMaskAboveEnabled = true
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                    }
                }

                VStack(alignment: .leading, spacing: 5) {
                    HStack {
                        Toggle("Mask < Min Threshold", isOn: $manager.stabilityMaskBelowEnabled)
                            .toggleStyle(.checkbox)
                            .controlSize(.small)
                            .font(.caption.weight(.semibold))
                        Spacer()
                        DoubleField(title: "-200", value: $manager.stabilityMaskBelowValue, width: 78)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                    }
                    HStack(spacing: 4) {
                        ForEach([0.0, -10.0, -50.0, -200.0, -1000.0], id: \.self) { v in
                            Button(DoubleField.formatDecimal(v)) {
                                manager.stabilityMaskBelowValue = v
                                manager.stabilityMaskBelowEnabled = true
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                    }
                }

                Divider()

                Toggle("Log Stability Scale (asinh)", isOn: $manager.useLogStabilityScale)
                    .toggleStyle(.checkbox)
                    .controlSize(.small)
                    .font(.caption)

                Toggle("Custom Color Range", isOn: $manager.useCustomStabilityRange)
                    .toggleStyle(.checkbox)
                    .controlSize(.small)
                    .font(.caption.weight(.semibold))

                if manager.useCustomStabilityRange {
                    HStack(spacing: 8) {
                        Text("Min:").font(.caption)
                        DoubleField(title: "-100", value: $manager.customStabilityMin, width: 82)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                        Spacer()
                        Text("Max:").font(.caption)
                        DoubleField(title: "100", value: $manager.customStabilityMax, width: 82)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                    }
                }
            } else {
                VStack(alignment: .leading, spacing: 5) {
                    HStack {
                        Toggle("Mask > Max Threshold", isOn: $manager.useCustomEnergyRange)
                            .toggleStyle(.checkbox)
                            .controlSize(.small)
                            .font(.caption.weight(.semibold))
                        Spacer()
                        DoubleField(title: "10", value: $manager.customEnergyMax, width: 78)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                    }
                    HStack(spacing: 4) {
                        ForEach([0.5, 1.0, 5.0, 20.0], id: \.self) { v in
                            Button(DoubleField.formatDecimal(v)) {
                                manager.customEnergyMax = v
                                manager.useCustomEnergyRange = true
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                    }
                }

                VStack(alignment: .leading, spacing: 5) {
                    HStack {
                        Toggle("Mask < Min Threshold", isOn: $manager.energyMaskBelowEnabled)
                            .toggleStyle(.checkbox)
                            .controlSize(.small)
                            .font(.caption.weight(.semibold))
                        Spacer()
                        DoubleField(title: "0", value: $manager.energyMaskBelowValue, width: 78)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                    }
                    HStack(spacing: 4) {
                        ForEach([0.0, 0.1, 0.5], id: \.self) { v in
                            Button(DoubleField.formatDecimal(v)) {
                                manager.energyMaskBelowValue = v
                                manager.energyMaskBelowEnabled = true
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                    }
                }

                if manager.useCustomEnergyRange {
                    HStack(spacing: 8) {
                        Text("Min:").font(.caption)
                        DoubleField(title: "0", value: $manager.customEnergyMin, width: 82)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                        Spacer()
                        Text("Max:").font(.caption)
                        DoubleField(title: "10", value: $manager.customEnergyMax, width: 82)
                            .controlSize(.small)
                            .font(.system(size: 11, design: .monospaced))
                    }
                }
            }

            Divider()

            HStack {
                if isStability {
                    Text("Showing \(sBounds.keptCount)/\(sBounds.totalCount) pts" + (sBounds.maskedCount > 0 ? " (\(sBounds.maskedCount) NaN)" : ""))
                        .font(.system(size: 10, design: .monospaced))
                        .foregroundColor(AppTheme.textSecondary)
                } else {
                    let masked = max(0, eBounds.totalCount - eBounds.keptCount)
                    Text("Showing \(eBounds.keptCount)/\(eBounds.totalCount) pts" + (masked > 0 ? " (\(masked) NaN)" : ""))
                        .font(.system(size: 10, design: .monospaced))
                        .foregroundColor(AppTheme.textSecondary)
                }
                Spacer()
                Button("Reset") {
                    manager.resetColorMaskAndScale(for: manager.colorField)
                }
                .buttonStyle(.bordered)
                .controlSize(.small)
            }
        }
        .padding(12)
        .frame(width: 332)
        .background(AppTheme.windowBackground)
    }

    // MARK: - Two-Layer 60fps Viewport

    private var poincareViewport: some View {
        GeometryReader { geo in
            let center = CGPoint(x: geo.size.width * 0.5 + offset.width, y: geo.size.height * 0.5 + offset.height)
            let baseRadius = min(geo.size.width, geo.size.height) * 0.42 * scale
            let visibleLabels = computeVisibleLabels(center: center, diskRadius: baseRadius, canvasSize: geo.size)

            ZStack {
                AppTheme.canvasBackground

                // Layer 1: Static / data-driven base canvas (does NOT redraw on mouse hover)
                Canvas { context, size in
                    drawDiskBackdrop(context: context, center: center, diskRadius: baseRadius)
                    drawSurfaceOrPointsClipped(context: context, center: center, diskRadius: baseRadius)
                    drawHyperbolicGrid(context: context, center: center, diskRadius: baseRadius)
                    drawFundamentalDomain(context: context, center: center, diskRadius: baseRadius)
                    drawZeroBoundaryContours(context: context, center: center, diskRadius: baseRadius)
                    drawShearPathMarkers(context: context, center: center, diskRadius: baseRadius)
                    drawRimStroke(context: context, center: center, diskRadius: baseRadius)
                }

                // Layer 2: Lightweight interactive leader lines + hover / synchronized-cursor overlay
                Canvas { context, _ in
                    for lbl in visibleLabels {
                        guard let anchor = lbl.anchor else { continue }
                        let delta = activeLabelDragDeltas[lbl.id] ?? .zero
                        let pos = CGPoint(x: lbl.pos.x + delta.width, y: lbl.pos.y + delta.height)
                        var leader = Path()
                        leader.move(to: anchor)
                        leader.addLine(to: pos)
                        context.stroke(leader, with: .color(lbl.borderColor.opacity(0.75)), lineWidth: 0.9)
                    }
                    drawSyncedAlphaCursor(context: context, center: center, diskRadius: baseRadius)
                    drawHoverCrosshair(context: context, center: center, diskRadius: baseRadius)
                }
                .allowsHitTesting(false)

                // Layer 3: Movable & deletable interactive legend/label pills
                ForEach(visibleLabels) { lbl in
                    let delta = activeLabelDragDeltas[lbl.id] ?? .zero
                    PoincareDraggableLabelPill(
                        text: lbl.text,
                        textColor: lbl.textColor,
                        borderColor: lbl.borderColor,
                        bgOpacity: lbl.bgOpacity,
                        fontSize: lbl.fontSize,
                        hPad: lbl.hPad,
                        vPad: lbl.vPad,
                        isMoved: lbl.isPinned,
                        canRestoreAll: hasModifiedLabels,
                        onTap: {
                            if let a = lbl.criticalAlpha {
                                manager.hoveredAlpha = a
                                manager.selectedCriticalAlpha = a
                            }
                        },
                        onDragChanged: { translation in
                            activeLabelDragDeltas[lbl.id] = translation
                        },
                        onDragEnded: { translation in
                            let safeR = max(1.0, baseRadius)
                            let finalPos = CGPoint(x: lbl.pos.x + translation.width, y: lbl.pos.y + translation.height)
                            let nx = (finalPos.x - center.x) / safeR
                            let ny = (center.y - finalPos.y) / safeR
                            manager.customLabelDiskPositions[lbl.id] = CGPoint(x: nx, y: ny)
                            activeLabelDragDeltas.removeValue(forKey: lbl.id)
                        },
                        onHide: {
                            activeLabelDragDeltas.removeValue(forKey: lbl.id)
                            manager.hiddenLabelIDs.insert(lbl.id)
                        },
                        onResetPosition: {
                            activeLabelDragDeltas.removeValue(forKey: lbl.id)
                            manager.customLabelDiskPositions.removeValue(forKey: lbl.id)
                        },
                        onRestoreAll: {
                            activeLabelDragDeltas.removeAll()
                            manager.resetPoincareLabels()
                        }
                    )
                    .position(lbl.pos)
                    .offset(delta)
                }

                // Transparent scroll-wheel zoom monitor (never blocks drag or hover)
                ScrollWheelZoomMonitor { deltaY in
                    let factor = deltaY > 0 ? 1.09 : (1.0 / 1.09)
                    zoomBy(factor, animated: false)
                }
                .allowsHitTesting(false)

                // Top-left floating hover HUD (never shifts layout)
                if let pt = hoveredPoint {
                    let isMasked = (manager.colorField == .acousticStability)
                        ? manager.isStabilityMaskedToNaN(pt.min_detAc)
                        : manager.isEnergyMaskedToNaN(pt.energy, maxCutoff: max(energyBounds.min + 1e-6, energyBounds.max))
                    VStack {
                        HStack {
                            FloatingHoverHUD(point: pt, useReduced: manager.useReducedCoordinates, isMaskedNaN: isMasked)
                            Spacer()
                        }
                        Spacer()
                    }
                    .padding(10)
                    .allowsHitTesting(false)
                }

                // Bottom-right zoom badge
                VStack {
                    Spacer()
                    HStack {
                        Spacer()
                        Text(String(format: "%.1f×", scale))
                            .font(.system(size: 10, weight: .semibold, design: .monospaced))
                            .foregroundColor(AppTheme.textSecondary)
                            .padding(.horizontal, 7)
                            .padding(.vertical, 3)
                            .background(.ultraThinMaterial, in: Capsule())
                            .overlay(Capsule().strokeBorder(AppTheme.border, lineWidth: 0.6))
                    }
                }
                .padding(10)
                .allowsHitTesting(false)
            }
            .contentShape(Rectangle())
            .clipped()
            .gesture(
                DragGesture()
                    .onChanged { val in
                        offset = CGSize(
                            width: lastOffset.width + val.translation.width,
                            height: lastOffset.height + val.translation.height
                        )
                    }
                    .onEnded { _ in
                        lastOffset = offset
                    }
            )
            .simultaneousGesture(
                MagnificationGesture()
                    .onChanged { val in
                        scale = max(0.5, min(12.0, lastScale * val))
                    }
                    .onEnded { _ in
                        lastScale = scale
                    }
            )
            .simultaneousGesture(
                SpatialTapGesture()
                    .onEnded { val in
                        handleTap(at: val.location, center: center, diskRadius: baseRadius)
                    }
            )
            .onContinuousHover { phase in
                switch phase {
                case .active(let loc):
                    updateHoveredPoint(at: loc, center: center, diskRadius: baseRadius)
                case .ended:
                    hoveredPoint = nil
                }
            }
            .onAppear {
                if !hasAutoFitted && !manager.points.isEmpty {
                    fitToData(animated: false)
                    hasAutoFitted = true
                }
            }
            .onChange(of: manager.points.count) { _, newCount in
                if newCount > 0 {
                    fitToData(animated: true)
                    hasAutoFitted = true
                }
            }
            .onChange(of: manager.useReducedCoordinates) { _, _ in
                fitToData(animated: true)
            }
        }
        .frame(minHeight: 280)
    }

    // MARK: - Compact Fixed-Height Footer (Never Overflows in Split View)

    private var compactFooter: some View {
        let s = stabilityBounds
        let b = energyBounds
        let masked = activeMaskedCount
        return VStack(alignment: .leading, spacing: 5) {
            if manager.showColorbarLegend {
                ColorbarLegendView(
                    colorField: manager.colorField,
                    minDet: s.min,
                    maxDet: s.max,
                    minEnergy: b.min,
                    maxEnergy: b.max,
                    colormap: manager.energyColormap,
                    invertColormap: manager.invertEnergyColormap,
                    gamma: manager.energyGamma,
                    upperPercentile: manager.useCustomEnergyRange ? nil : manager.energyUpperPercentile,
                    useLogScale: manager.useLogStabilityScale,
                    maskedCount: masked
                )
                .frame(maxWidth: .infinity)
            }

            HStack(spacing: 8) {
                Text("\(manager.points.count) pts · \(manager.renderStyle == .smoothSurface ? "Surface" : "Scatter")")
                    .font(.system(size: 10, weight: .semibold, design: .monospaced))
                    .foregroundColor(AppTheme.textPrimary)
                    .lineLimit(1)

                if masked > 0 {
                    Button {
                        showMaskScalePopover = true
                    } label: {
                        Text("NaN: \(masked) masked")
                            .font(.system(size: 9.5, weight: .semibold, design: .monospaced))
                            .padding(.horizontal, 6)
                            .padding(.vertical, 1.5)
                            .background(Color.orange.opacity(0.18), in: Capsule())
                            .foregroundColor(.orange)
                    }
                    .buttonStyle(.plain)
                    .help("Click to edit NaN mask thresholds")
                }

                Text("·")
                    .foregroundColor(AppTheme.textSecondary)

                Text("Scroll zoom · Drag pan · Drag/× labels · Click αc")
                    .font(.system(size: 10))
                    .foregroundColor(AppTheme.textSecondary)
                    .lineLimit(1)
                    .truncationMode(.tail)

                Spacer()
            }
        }
        .padding(.horizontal, 12)
        .padding(.vertical, 8)
        .fixedSize(horizontal: false, vertical: true)
        .background(AppTheme.controlSurface)
    }

    // MARK: - Camera Helpers

    private func zoomBy(_ factor: CGFloat, animated: Bool = true) {
        let target = max(0.5, min(12.0, scale * factor))
        if animated {
            withAnimation(.easeOut(duration: 0.16)) {
                scale = target
                lastScale = target
            }
        } else {
            scale = target
            lastScale = target
        }
    }

    private func fitToData(animated: Bool = true) {
        let rData = max(0.25, manager.dataMaxRadius)
        let targetScale = CGFloat(min(4.0, max(1.0, 0.88 / rData)))
        if animated {
            withAnimation(.easeOut(duration: 0.25)) {
                scale = targetScale
                lastScale = targetScale
                offset = .zero
                lastOffset = .zero
            }
        } else {
            scale = targetScale
            lastScale = targetScale
            offset = .zero
            lastOffset = .zero
        }
    }

    private func resetView() {
        withAnimation(.easeOut(duration: 0.25)) {
            scale = 1.0
            lastScale = 1.0
            offset = .zero
            lastOffset = .zero
        }
    }

    private func handleTap(at location: CGPoint, center: CGPoint, diskRadius: CGFloat) {
        guard let sp = manager.shearPath, !sp.critical_points.isEmpty else { return }
        let useRed = manager.useReducedCoordinates
        var best: ShearPathPointModel? = nil
        var bestDist: CGFloat = 18.0
        for cp in sp.critical_points {
            let px = useRed ? cp.x_red : cp.x
            let py = useRed ? cp.y_red : cp.y
            let sx = center.x + CGFloat(px) * diskRadius
            let sy = center.y - CGFloat(py) * diskRadius
            let d = hypot(sx - location.x, sy - location.y)
            if d < bestDist {
                bestDist = d
                best = cp
            }
        }
        if let found = best {
            manager.hoveredAlpha = found.alpha
            manager.selectedCriticalAlpha = found.alpha
        }
    }

    // MARK: - Drawing Layer 1: Base Map

    private func diskPath(center: CGPoint, radius: CGFloat) -> Path {
        Path(ellipseIn: CGRect(x: center.x - radius, y: center.y - radius, width: radius * 2, height: radius * 2))
    }

    private func drawDiskBackdrop(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        let dp = diskPath(center: center, radius: diskRadius)
        context.fill(dp, with: .color(Color(red: 0.04, green: 0.055, blue: 0.085)))
    }

    private func drawSurfaceOrPointsClipped(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        guard !manager.points.isEmpty else { return }
        var clipped = context
        clipped.clip(to: diskPath(center: center, radius: diskRadius))

        let sBounds = stabilityBounds
        let minZ = min(0.0, sBounds.min)
        let maxZ = max(0.0, sBounds.max)
        let eBounds = energyBounds
        let minE = eBounds.min
        let maxE = max(minE + 1e-6, eBounds.max)
        let useRed = manager.useReducedCoordinates

        if manager.renderStyle == .smoothSurface && !manager.surfaceCells.isEmpty {
            for cell in manager.surfaceCells {
                if manager.colorField == .strainEnergy {
                    if manager.isEnergyMaskedToNaN(cell.avgEnergy, maxCutoff: maxE) { continue }
                } else {
                    if manager.isStabilityMaskedToNaN(cell.avgDetAc) { continue }
                }
                let pts = useRed ? cell.ptsRed : cell.ptsOrig
                guard pts.count >= 3 else { continue }

                // Prevent smeared quads across Lagrange fundamental-domain fold-overs
                if useRed && cellHasJump(pts, maxDistSq: 0.08) { continue }

                var path = Path()
                path.move(to: CGPoint(x: center.x + pts[0].x * diskRadius, y: center.y - pts[0].y * diskRadius))
                for k in 1..<pts.count {
                    path.addLine(to: CGPoint(x: center.x + pts[k].x * diskRadius, y: center.y - pts[k].y * diskRadius))
                }
                path.closeSubpath()

                let color: Color = (manager.colorField == .acousticStability)
                    ? Self.colorForDetAc(cell.avgDetAc, minVal: minZ, maxVal: maxZ, useLog: manager.useLogStabilityScale)
                    : Self.evaluateEnergyColormap(val: cell.avgEnergy, minVal: minE, maxVal: maxE, preset: manager.energyColormap, invert: manager.invertEnergyColormap, gamma: manager.energyGamma)

                clipped.fill(path, with: .color(color))
                // Same-color hairline stroke eliminates anti-aliasing seams between adjacent quads
                clipped.stroke(path, with: .color(color), lineWidth: 0.65)
            }
        } else {
            let ptRadius = CGFloat(manager.pointRadius)
            for pt in manager.points {
                if manager.colorField == .strainEnergy {
                    if manager.isEnergyMaskedToNaN(pt.energy, maxCutoff: maxE) { continue }
                } else {
                    if manager.isStabilityMaskedToNaN(pt.min_detAc) { continue }
                }
                let px = useRed ? pt.x_red : pt.x
                let py = useRed ? pt.y_red : pt.y
                let sx = center.x + CGFloat(px) * diskRadius
                let sy = center.y - CGFloat(py) * diskRadius
                let color: Color = (manager.colorField == .acousticStability)
                    ? Self.colorForDetAc(pt.min_detAc, minVal: minZ, maxVal: maxZ, useLog: manager.useLogStabilityScale)
                    : Self.evaluateEnergyColormap(val: pt.energy, minVal: minE, maxVal: maxE, preset: manager.energyColormap, invert: manager.invertEnergyColormap, gamma: manager.energyGamma)
                let rect = CGRect(x: sx - ptRadius, y: sy - ptRadius, width: ptRadius * 2, height: ptRadius * 2)
                clipped.fill(Path(ellipseIn: rect), with: .color(color))
            }
        }
    }

    private func cellHasJump(_ pts: [CGPoint], maxDistSq: CGFloat) -> Bool {
        for i in 0..<pts.count {
            let a = pts[i]
            let b = pts[(i + 1) % pts.count]
            let dx = b.x - a.x
            let dy = b.y - a.y
            if dx * dx + dy * dy > maxDistSq { return true }
        }
        return false
    }

    private func drawHyperbolicGrid(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        var clipped = context
        clipped.clip(to: diskPath(center: center, radius: diskRadius))

        let tCircles: [Double] = [0.4, 0.8, 1.2, 1.6]
        for tVal in tCircles {
            let rHyp = CGFloat(tanh(tVal * 0.5)) * diskRadius
            guard rHyp < diskRadius else { continue }
            let rRect = CGRect(x: center.x - rHyp, y: center.y - rHyp, width: rHyp * 2, height: rHyp * 2)
            clipped.stroke(
                Path(ellipseIn: rRect),
                with: .color(Color.white.opacity(0.20)),
                style: StrokeStyle(lineWidth: 0.9, dash: [4, 4])
            )
        }

        var axes = Path()
        axes.move(to: CGPoint(x: center.x - diskRadius, y: center.y))
        axes.addLine(to: CGPoint(x: center.x + diskRadius, y: center.y))
        axes.move(to: CGPoint(x: center.x, y: center.y - diskRadius))
        axes.addLine(to: CGPoint(x: center.x, y: center.y + diskRadius))
        clipped.stroke(axes, with: .color(Color.white.opacity(0.28)), lineWidth: 1.0)
    }

    /// Exact GL(2,ℤ) Lagrange fundamental domain geodesics: (x ± 1)² + (y ± 2)² = 4, plus lattice symmetry wells.
    private func drawFundamentalDomain(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        guard manager.showFundamentalDomain else { return }
        var clipped = context
        clipped.clip(to: diskPath(center: center, radius: diskRadius))

        let R = 2.0 * diskRadius
        let geodesicCenters: [(CGFloat, CGFloat)] = [
            (-1.0,  2.0), ( 1.0,  2.0),
            (-1.0, -2.0), ( 1.0, -2.0)
        ]
        let geoStyle = StrokeStyle(lineWidth: 1.15, dash: [5, 4])
        for (cx, cy) in geodesicCenters {
            let sc = CGPoint(x: center.x + cx * diskRadius, y: center.y - cy * diskRadius)
            let rect = CGRect(x: sc.x - R, y: sc.y - R, width: 2 * R, height: 2 * R)
            clipped.stroke(Path(ellipseIn: rect), with: .color(Color(red: 1.0, green: 0.88, blue: 0.48).opacity(0.58)), style: geoStyle)
        }

        // Square symmetry well □ at (0, 0)
        let sqR: CGFloat = 4.2
        let sqRect = CGRect(x: center.x - sqR, y: center.y - sqR, width: sqR * 2, height: sqR * 2)
        clipped.stroke(Path(sqRect), with: .color(Color.white.opacity(0.75)), lineWidth: 1.1)

        // Triangular / hexagonal wells ◇ at (0, ±(2 - √3)) ≈ (0, ±0.26795)
        let yTri = CGFloat(2.0 - sqrt(3.0))
        for sgn in [-1.0, 1.0] as [CGFloat] {
            let pt = CGPoint(x: center.x, y: center.y - sgn * yTri * diskRadius)
            let d: CGFloat = 4.2
            var diamond = Path()
            diamond.move(to: CGPoint(x: pt.x, y: pt.y - d))
            diamond.addLine(to: CGPoint(x: pt.x + d, y: pt.y))
            diamond.addLine(to: CGPoint(x: pt.x, y: pt.y + d))
            diamond.addLine(to: CGPoint(x: pt.x - d, y: pt.y))
            diamond.closeSubpath()
            clipped.stroke(diamond, with: .color(Color(red: 1.0, green: 0.88, blue: 0.48).opacity(0.90)), lineWidth: 1.1)
        }

        // Nearest shear-twin square wells at (-0.2, ±0.4) in Original coordinates
        if !manager.useReducedCoordinates {
            for sgn in [-1.0, 1.0] as [CGFloat] {
                let pt = CGPoint(x: center.x - 0.2 * diskRadius, y: center.y - sgn * 0.4 * diskRadius)
                let r: CGFloat = 2.6
                clipped.fill(Path(ellipseIn: CGRect(x: pt.x - r, y: pt.y - r, width: r * 2, height: r * 2)),
                             with: .color(Color.white.opacity(0.55)))
            }
        }
    }

    private func drawZeroBoundaryContours(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        guard manager.highlightZeroBoundary, !manager.zeroContourSegments.isEmpty else { return }
        let useRed = manager.useReducedCoordinates
        var contourPath = Path()
        for seg in manager.zeroContourSegments {
            let sx = useRed ? seg.startXRed : seg.startX
            let sy = useRed ? seg.startYRed : seg.startY
            let ex = useRed ? seg.endXRed : seg.endX
            let ey = useRed ? seg.endYRed : seg.endY
            if useRed {
                let dx = ex - sx
                let dy = ey - sy
                if dx * dx + dy * dy > 0.08 { continue }
            }
            contourPath.move(to: CGPoint(x: center.x + sx * diskRadius, y: center.y - sy * diskRadius))
            contourPath.addLine(to: CGPoint(x: center.x + ex * diskRadius, y: center.y - ey * diskRadius))
        }
        context.stroke(contourPath, with: .color(Color.black.opacity(0.85)), lineWidth: 3.2)
        context.stroke(contourPath, with: .color(Color.white), lineWidth: 1.8)
    }

    private struct InteractivePoincareLabel: Identifiable {
        let id: String
        let anchor: CGPoint?
        var pos: CGPoint
        let isPinned: Bool
        let text: String
        let textColor: Color
        let borderColor: Color
        let bgOpacity: Double
        let fontSize: CGFloat
        let hPad: CGFloat
        let vPad: CGFloat
        let halfW: CGFloat
        let halfH: CGFloat
        let criticalAlpha: Double?
    }

    private func labelKey(_ rawID: String) -> String {
        "\(manager.useReducedCoordinates ? "r" : "o"):\(rawID)"
    }

    private func drawShearPathMarkers(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        guard manager.showShearPath, let sp = manager.shearPath, sp.points.count > 1 else { return }
        let useRed = manager.useReducedCoordinates

        func screen(_ p: ShearPathPointModel) -> CGPoint {
            let px = useRed ? p.x_red : p.x
            let py = useRed ? p.y_red : p.y
            return CGPoint(x: center.x + CGFloat(px) * diskRadius, y: center.y - CGFloat(py) * diskRadius)
        }

        for i in 1..<sp.points.count {
            let a = sp.points[i - 1]
            let b = sp.points[i]
            let dx = useRed ? (b.x_red - a.x_red) : (b.x - a.x)
            let dy = useRed ? (b.y_red - a.y_red) : (b.y - a.y)
            if dx * dx + dy * dy > 0.01 { continue }
            var seg = Path()
            seg.move(to: screen(a))
            seg.addLine(to: screen(b))
            let stable = (a.is_stable ?? true) && (b.is_stable ?? true)
            context.stroke(seg, with: .color(.black.opacity(0.82)), style: StrokeStyle(lineWidth: 4.8, lineCap: .round))
            context.stroke(
                seg,
                with: .color(stable ? Color(red: 0.22, green: 0.94, blue: 0.48) : Color(red: 1.0, green: 0.24, blue: 0.85)),
                style: StrokeStyle(lineWidth: 2.5, lineCap: .round)
            )
        }

        if let ref = sp.points.min(by: { abs($0.alpha) < abs($1.alpha) }) {
            let s = screen(ref)
            let r: CGFloat = 5.0
            context.fill(Path(ellipseIn: CGRect(x: s.x - r, y: s.y - r, width: 2 * r, height: 2 * r)), with: .color(.white))
            context.stroke(Path(ellipseIn: CGRect(x: s.x - r, y: s.y - r, width: 2 * r, height: 2 * r)), with: .color(.black), lineWidth: 1.5)
        }

        for cp in sp.critical_points {
            let s = screen(cp)
            let r: CGFloat = 6.2
            let rect = CGRect(x: s.x - r, y: s.y - r, width: 2 * r, height: 2 * r)
            context.fill(Path(ellipseIn: rect), with: .color(Color(red: 1.0, green: 0.86, blue: 0.20)))
            context.stroke(Path(ellipseIn: rect), with: .color(.black), lineWidth: 1.8)
        }
    }

    private func computeVisibleLabels(center: CGPoint, diskRadius: CGFloat, canvasSize: CGSize) -> [InteractivePoincareLabel] {
        var result: [InteractivePoincareLabel] = []
        let useRed = manager.useReducedCoordinates

        func customScreenPos(_ key: String) -> CGPoint? {
            guard let norm = manager.customLabelDiskPositions[key] else { return nil }
            return CGPoint(x: center.x + norm.x * diskRadius, y: center.y - norm.y * diskRadius)
        }

        // 1. Critical / α=0 labels (run overlap resolver only on unpinned ones)
        if manager.showShearPath && manager.showCriticalLabels, let sp = manager.shearPath, sp.points.count > 1 {
            func screen(_ p: ShearPathPointModel) -> CGPoint {
                let px = useRed ? p.x_red : p.x
                let py = useRed ? p.y_red : p.y
                return CGPoint(x: center.x + CGFloat(px) * diskRadius, y: center.y - CGFloat(py) * diskRadius)
            }

            var pathLabels: [InteractivePoincareLabel] = []

            if let ref = sp.points.min(by: { abs($0.alpha) < abs($1.alpha) }) {
                let k = labelKey("alpha0")
                if !manager.hiddenLabelIDs.contains(k) {
                    let s = screen(ref)
                    let pin = customScreenPos(k)
                    pathLabels.append(makeInteractiveLabel(
                        id: k, anchor: s, center: center, pinnedPos: pin,
                        text: "α=0", textColor: .white, borderColor: Color.white.opacity(0.55),
                        bgOpacity: 0.88, fontSize: 9.5, hPad: 4.5, vPad: 2.0, halfW: 24, criticalAlpha: ref.alpha
                    ))
                }
            }

            for (idx, cp) in sp.critical_points.enumerated() {
                let k = labelKey("cp_\(idx)")
                if !manager.hiddenLabelIDs.contains(k) {
                    let s = screen(cp)
                    let pin = customScreenPos(k)
                    let text = String(format: "αc=%.3f", cp.alpha)
                    pathLabels.append(makeInteractiveLabel(
                        id: k, anchor: s, center: center, pinnedPos: pin,
                        text: text, textColor: Color(red: 1.0, green: 0.90, blue: 0.35),
                        borderColor: Color(red: 1.0, green: 0.84, blue: 0.22).opacity(0.65),
                        bgOpacity: 0.88, fontSize: 9.5, hPad: 4.5, vPad: 2.0, halfW: 36, criticalAlpha: cp.alpha
                    ))
                }
            }

            resolveLabelOverlaps(&pathLabels, canvasSize: canvasSize)
            result.append(contentsOf: pathLabels)
        }

        // 2. Hyperbolic ring labels (t = 0.4, 0.8, 1.2)
        if manager.showRingLabels && diskRadius > 105 {
            let diag = CGFloat(0.70710678)
            for tVal in [0.4, 0.8, 1.2] {
                let k = labelKey(String(format: "ring_%.1f", tVal))
                guard !manager.hiddenLabelIDs.contains(k) else { continue }
                let rHyp = CGFloat(tanh(tVal * 0.5)) * diskRadius
                guard rHyp < diskRadius else { continue }
                let defaultPos = CGPoint(x: center.x - rHyp * diag, y: center.y - rHyp * diag)
                let pin = customScreenPos(k)
                result.append(InteractivePoincareLabel(
                    id: k, anchor: nil, pos: pin ?? defaultPos, isPinned: pin != nil,
                    text: String(format: "t=%.1f", tVal),
                    textColor: Color.white.opacity(0.85), borderColor: Color.white.opacity(0.22),
                    bgOpacity: 0.62, fontSize: 8.5, hPad: 3.5, vPad: 1.5,
                    halfW: 19, halfH: 8, criticalAlpha: nil
                ))
            }
        }

        // 3. Axis legends
        if manager.showAxisLabels {
            let kx = labelKey("axis_x")
            if !manager.hiddenLabelIDs.contains(kx) {
                let defaultX = CGPoint(
                    x: min(canvasSize.width - 62, max(62, center.x + min(diskRadius - 52, canvasSize.width * 0.42))),
                    y: min(canvasSize.height - 16, max(16, center.y + 18))
                )
                let pin = customScreenPos(kx)
                result.append(InteractivePoincareLabel(
                    id: kx, anchor: nil, pos: pin ?? defaultX, isPinned: pin != nil,
                    text: "x = t·(c₁₁−c₂₂)/2",
                    textColor: Color.white.opacity(0.90), borderColor: Color.white.opacity(0.20),
                    bgOpacity: 0.58, fontSize: 9.5, hPad: 5, vPad: 2,
                    halfW: 56, halfH: 10, criticalAlpha: nil
                ))
            }

            let ky = labelKey("axis_y")
            if !manager.hiddenLabelIDs.contains(ky) {
                let defaultY = CGPoint(
                    x: min(canvasSize.width - 42, max(42, center.x + 36)),
                    y: min(canvasSize.height - 16, max(16, center.y - min(diskRadius - 14, canvasSize.height * 0.44)))
                )
                let pin = customScreenPos(ky)
                result.append(InteractivePoincareLabel(
                    id: ky, anchor: nil, pos: pin ?? defaultY, isPinned: pin != nil,
                    text: "y = t·c₁₂",
                    textColor: Color.white.opacity(0.90), borderColor: Color.white.opacity(0.20),
                    bgOpacity: 0.58, fontSize: 9.5, hPad: 5, vPad: 2,
                    halfW: 34, halfH: 10, criticalAlpha: nil
                ))
            }
        }

        return result
    }

    private func makeInteractiveLabel(
        id: String,
        anchor: CGPoint,
        center: CGPoint,
        pinnedPos: CGPoint?,
        text: String,
        textColor: Color,
        borderColor: Color,
        bgOpacity: Double,
        fontSize: CGFloat,
        hPad: CGFloat,
        vPad: CGFloat,
        halfW: CGFloat,
        criticalAlpha: Double?
    ) -> InteractivePoincareLabel {
        if let pinnedPos {
            return InteractivePoincareLabel(
                id: id, anchor: anchor, pos: pinnedPos, isPinned: true,
                text: text, textColor: textColor, borderColor: borderColor,
                bgOpacity: bgOpacity, fontSize: fontSize, hPad: hPad, vPad: vPad,
                halfW: halfW, halfH: 10.0, criticalAlpha: criticalAlpha
            )
        }
        var vx = anchor.x - center.x
        var vy = anchor.y - center.y
        let norm = hypot(vx, vy)
        if norm < 6.0 {
            vx = 1.0
            vy = -0.35
        } else {
            vx /= norm
            vy /= norm
        }
        let dist: CGFloat = 34.0
        return InteractivePoincareLabel(
            id: id, anchor: anchor, pos: CGPoint(x: anchor.x + vx * dist, y: anchor.y + vy * dist), isPinned: false,
            text: text, textColor: textColor, borderColor: borderColor,
            bgOpacity: bgOpacity, fontSize: fontSize, hPad: hPad, vPad: vPad,
            halfW: halfW, halfH: 10.0, criticalAlpha: criticalAlpha
        )
    }

    private func resolveLabelOverlaps(_ labels: inout [InteractivePoincareLabel], canvasSize: CGSize) {
        let padX: CGFloat = 6.0
        let padY: CGFloat = 4.0
        let margin: CGFloat = 14.0

        for _ in 0..<18 {
            for i in 0..<labels.count {
                for j in (i + 1)..<labels.count {
                    if labels[i].isPinned && labels[j].isPinned { continue }
                    let dx = labels[j].pos.x - labels[i].pos.x
                    let dy = labels[j].pos.y - labels[i].pos.y
                    let minSepX = labels[i].halfW + labels[j].halfW + padX
                    let minSepY = labels[i].halfH + labels[j].halfH + padY
                    let overlapX = minSepX - abs(dx)
                    let overlapY = minSepY - abs(dy)
                    if overlapX > 0 && overlapY > 0 {
                        if overlapY <= overlapX {
                            let sgn: CGFloat = (dy >= 0) ? 1.0 : -1.0
                            if labels[i].isPinned {
                                labels[j].pos.y += sgn * overlapY
                            } else if labels[j].isPinned {
                                labels[i].pos.y -= sgn * overlapY
                            } else {
                                let push = overlapY * 0.55
                                labels[i].pos.y -= sgn * push
                                labels[j].pos.y += sgn * push
                            }
                        } else {
                            let sgn: CGFloat = (dx >= 0) ? 1.0 : -1.0
                            if labels[i].isPinned {
                                labels[j].pos.x += sgn * overlapX
                            } else if labels[j].isPinned {
                                labels[i].pos.x -= sgn * overlapX
                            } else {
                                let push = overlapX * 0.55
                                labels[i].pos.x -= sgn * push
                                labels[j].pos.x += sgn * push
                            }
                        }
                    }
                }
            }
            for i in 0..<labels.count where !labels[i].isPinned {
                let minX = margin + labels[i].halfW
                let maxX = max(minX, canvasSize.width - margin - labels[i].halfW)
                let minY = margin + labels[i].halfH
                let maxY = max(minY, canvasSize.height - margin - labels[i].halfH)
                labels[i].pos.x = min(maxX, max(minX, labels[i].pos.x))
                labels[i].pos.y = min(maxY, max(minY, labels[i].pos.y))
            }
        }
    }

    private func drawRimStroke(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        let dp = diskPath(center: center, radius: diskRadius)
        context.stroke(dp, with: .color(Color(red: 0.25, green: 0.58, blue: 0.98).opacity(0.92)), lineWidth: 2.0)
    }

    private func drawPillLabel(
        context: GraphicsContext,
        text: String,
        at point: CGPoint,
        textColor: Color,
        borderColor: Color,
        bgOpacity: Double,
        fontSize: CGFloat,
        hPad: CGFloat,
        vPad: CGFloat
    ) {
        let resolved = context.resolve(
            Text(text)
                .font(.system(size: fontSize, weight: .semibold, design: .monospaced))
                .foregroundColor(textColor)
        )
        let sz = resolved.measure(in: CGSize(width: 240, height: 40))
        let pillRect = CGRect(
            x: point.x - sz.width * 0.5 - hPad,
            y: point.y - sz.height * 0.5 - vPad,
            width: sz.width + hPad * 2,
            height: sz.height + vPad * 2
        )
        let pill = Path(roundedRect: pillRect, cornerRadius: 4)
        context.fill(pill, with: .color(Color.black.opacity(bgOpacity)))
        context.stroke(pill, with: .color(borderColor), lineWidth: 0.7)
        context.draw(resolved, at: point)
    }

    // MARK: - Drawing Layer 2: Lightweight Hover Overlay

    private func drawSyncedAlphaCursor(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        guard let hAlpha = manager.hoveredAlpha, let sp = manager.shearPath, !sp.points.isEmpty else { return }
        guard let pt = sp.points.min(by: { abs($0.alpha - hAlpha) < abs($1.alpha - hAlpha) }) else { return }
        let useRed = manager.useReducedCoordinates
        let sx = center.x + CGFloat(useRed ? pt.x_red : pt.x) * diskRadius
        let sy = center.y - CGFloat(useRed ? pt.y_red : pt.y) * diskRadius

        let halo: CGFloat = 12
        context.fill(Path(ellipseIn: CGRect(x: sx - halo, y: sy - halo, width: halo * 2, height: halo * 2)), with: .color(Color.cyan.opacity(0.32)))
        let r: CGFloat = 7
        context.fill(Path(ellipseIn: CGRect(x: sx - r, y: sy - r, width: r * 2, height: r * 2)), with: .color(.cyan))
        context.stroke(Path(ellipseIn: CGRect(x: sx - r, y: sy - r, width: r * 2, height: r * 2)), with: .color(.black), lineWidth: 1.8)

        drawPillLabel(
            context: context,
            text: String(format: "α=%.3f · E=%.3f", pt.alpha, pt.energy),
            at: CGPoint(x: sx, y: sy - 24),
            textColor: .cyan,
            borderColor: Color.cyan.opacity(0.75),
            bgOpacity: 0.88,
            fontSize: 9.5,
            hPad: 5,
            vPad: 2
        )
    }

    private func drawHoverCrosshair(context: GraphicsContext, center: CGPoint, diskRadius: CGFloat) {
        guard let pt = hoveredPoint else { return }
        let useRed = manager.useReducedCoordinates
        let sx = center.x + CGFloat(useRed ? pt.x_red : pt.x) * diskRadius
        let sy = center.y - CGFloat(useRed ? pt.y_red : pt.y) * diskRadius

        var cross = Path()
        cross.move(to: CGPoint(x: sx - 12, y: sy))
        cross.addLine(to: CGPoint(x: sx + 12, y: sy))
        cross.move(to: CGPoint(x: sx, y: sy - 12))
        cross.addLine(to: CGPoint(x: sx, y: sy + 12))
        context.stroke(cross, with: .color(Color.white.opacity(0.65)), lineWidth: 0.8)

        let ringRect = CGRect(x: sx - 8, y: sy - 8, width: 16, height: 16)
        context.stroke(Path(ellipseIn: ringRect), with: .color(AppTheme.accent), lineWidth: 2.2)
        context.fill(Path(ellipseIn: CGRect(x: sx - 2.5, y: sy - 2.5, width: 5, height: 5)), with: .color(.white))
    }

    private func updateHoveredPoint(at screenPos: CGPoint, center: CGPoint, diskRadius: CGFloat) {
        guard !manager.points.isEmpty else { return }
        let useRed = manager.useReducedCoordinates
        var closestPt: AcousticPointModel? = nil
        var minDistSq: CGFloat = 28.0 * 28.0

        for pt in manager.points {
            let sx = center.x + CGFloat(useRed ? pt.x_red : pt.x) * diskRadius
            let sy = center.y - CGFloat(useRed ? pt.y_red : pt.y) * diskRadius
            let dx = sx - screenPos.x
            let dy = sy - screenPos.y
            let d2 = dx * dx + dy * dy
            if d2 < minDistSq {
                minDistSq = d2
                closestPt = pt
            }
        }
        hoveredPoint = closestPt
    }

    // MARK: - Colormaps (Symmetric asinh Diverging Stability + Perceptual Energy)

    public static func colorForDetAc(_ val: Double, minVal: Double, maxVal: Double, useLog: Bool) -> Color {
        let negScale = max(1e-6, -min(0.0, minVal))
        let posScale = max(1e-6, max(0.0, maxVal))
        let u: Double
        if val < 0.0 {
            if useLog {
                let knee = max(0.25, negScale * 0.12)
                u = max(-1.0, min(0.0, asinh(val / knee) / max(1e-9, asinh(negScale / knee))))
            } else {
                u = max(-1.0, min(0.0, val / negScale))
            }
        } else {
            if useLog {
                let knee = max(0.25, posScale * 0.12)
                u = max(0.0, min(1.0, asinh(val / knee) / max(1e-9, asinh(posScale / knee))))
            } else {
                u = max(0.0, min(1.0, val / posScale))
            }
        }

        if u < 0.0 {
            let t = min(1.0, -u) // 0 near 0-, 1 at deep negative
            // Warm coral/amber -> crimson -> deep burgundy
            let r: Double; let g: Double; let b: Double
            if t < 0.5 {
                let f = t * 2.0
                r = 0.941 + f * (0.788 - 0.941)
                g = 0.549 + f * (0.165 - 0.549)
                b = 0.357 + f * (0.165 - 0.357)
            } else {
                let f = (t - 0.5) * 2.0
                r = 0.788 + f * (0.369 - 0.788)
                g = 0.165 + f * (0.043 - 0.165)
                b = 0.165 + f * (0.082 - 0.165)
            }
            return Color(red: r, green: g, blue: b, opacity: 0.96)
        } else {
            let t = min(1.0, u) // 0 near 0+, 1 at deep positive
            // Bright aqua -> cerulean -> deep royal blue
            let r: Double; let g: Double; let b: Double
            if t < 0.5 {
                let f = t * 2.0
                r = 0.180 + f * (0.133 - 0.180)
                g = 0.769 + f * (0.545 - 0.769)
                b = 0.714 + f * (0.902 - 0.714)
            } else {
                let f = (t - 0.5) * 2.0
                r = 0.133 + f * (0.094 - 0.133)
                g = 0.545 + f * (0.306 - 0.545)
                b = 0.902 + f * (0.620 - 0.902)
            }
            return Color(red: r, green: g, blue: b, opacity: 0.96)
        }
    }

    public static func evaluateEnergyColormap(
        val: Double,
        minVal: Double,
        maxVal: Double,
        preset: EnergyColormapPreset,
        invert: Bool,
        gamma: Double
    ) -> Color {
        let span = max(1e-9, maxVal - minVal)
        let rawU = max(0.0, min(1.0, (val - minVal) / span))
        let gammaSafe = max(0.1, min(5.0, gamma))
        var u = pow(rawU, gammaSafe)
        if invert { u = 1.0 - u }

        let stops: [(Double, Double, Double, Double)]
        switch preset {
        case .inferno:
            stops = [(0.00, 0.00, 0.00, 0.05), (0.25, 0.32, 0.07, 0.48), (0.50, 0.73, 0.22, 0.33), (0.75, 0.97, 0.58, 0.11), (1.00, 0.99, 0.99, 0.65)]
        case .viridis:
            stops = [(0.00, 0.267, 0.005, 0.329), (0.25, 0.230, 0.322, 0.546), (0.50, 0.128, 0.567, 0.551), (0.75, 0.369, 0.788, 0.383), (1.00, 0.993, 0.906, 0.144)]
        case .plasma:
            stops = [(0.00, 0.050, 0.030, 0.528), (0.25, 0.494, 0.012, 0.658), (0.50, 0.798, 0.280, 0.470), (0.75, 0.973, 0.580, 0.254), (1.00, 0.940, 0.975, 0.131)]
        case .turbo:
            stops = [(0.00, 0.190, 0.072, 0.232), (0.20, 0.157, 0.565, 0.933), (0.40, 0.180, 0.925, 0.600), (0.60, 0.733, 0.949, 0.204), (0.80, 0.984, 0.502, 0.133), (1.00, 0.478, 0.016, 0.012)]
        case .spectral:
            stops = [(0.00, 0.196, 0.533, 0.741), (0.25, 0.400, 0.761, 0.647), (0.50, 0.902, 0.961, 0.596), (0.75, 0.992, 0.682, 0.380), (1.00, 0.835, 0.243, 0.310)]
        case .coolwarm:
            stops = [(0.00, 0.230, 0.299, 0.754), (0.25, 0.553, 0.690, 0.996), (0.50, 0.865, 0.865, 0.865), (0.75, 0.957, 0.604, 0.482), (1.00, 0.706, 0.016, 0.150)]
        }

        for i in 0..<(stops.count - 1) {
            let s0 = stops[i]
            let s1 = stops[i + 1]
            if u >= s0.0 && u <= s1.0 {
                let f = (u - s0.0) / max(1e-9, s1.0 - s0.0)
                return Color(
                    red: s0.1 + f * (s1.1 - s0.1),
                    green: s0.2 + f * (s1.2 - s0.2),
                    blue: s0.3 + f * (s1.3 - s0.3),
                    opacity: 0.95
                )
            }
        }
        let last = stops.last!
        return Color(red: last.1, green: last.2, blue: last.3, opacity: 0.95)
    }
}

// MARK: - Non-Intrusive Scroll-Wheel Zoom Monitor (AppKit)

private struct ScrollWheelZoomMonitor: NSViewRepresentable {
    let onScroll: (CGFloat) -> Void

    func makeNSView(context: Context) -> MonitorView {
        let view = MonitorView()
        view.onScroll = onScroll
        return view
    }

    func updateNSView(_ nsView: MonitorView, context: Context) {
        nsView.onScroll = onScroll
    }

    static func dismantleNSView(_ nsView: MonitorView, coordinator: ()) {
        nsView.removeMonitor()
    }

    final class MonitorView: NSView {
        var onScroll: ((CGFloat) -> Void)?
        private var monitor: Any?

        override func viewDidMoveToWindow() {
            super.viewDidMoveToWindow()
            removeMonitor()
            guard window != nil else { return }
            monitor = NSEvent.addLocalMonitorForEvents(matching: .scrollWheel) { [weak self] event in
                guard let self, let win = self.window, event.window == win else { return event }
                let localPt = self.convert(event.locationInWindow, from: nil)
                guard self.bounds.contains(localPt), abs(event.scrollingDeltaY) > 0.01 else { return event }
                self.onScroll?(event.scrollingDeltaY)
                return nil
            }
        }

        func removeMonitor() {
            if let m = monitor {
                NSEvent.removeMonitor(m)
                monitor = nil
            }
        }

        deinit {
            removeMonitor()
        }
    }
}

// MARK: - Movable & Deletable Interactive Label Pill

private struct PoincareDraggableLabelPill: View {
    let text: String
    let textColor: Color
    let borderColor: Color
    let bgOpacity: Double
    let fontSize: CGFloat
    let hPad: CGFloat
    let vPad: CGFloat
    let isMoved: Bool
    let canRestoreAll: Bool
    let onTap: () -> Void
    let onDragChanged: (CGSize) -> Void
    let onDragEnded: (CGSize) -> Void
    let onHide: () -> Void
    let onResetPosition: () -> Void
    let onRestoreAll: () -> Void

    @State private var isHovered: Bool = false

    var body: some View {
        Text(text)
            .font(.system(size: fontSize, weight: .semibold, design: .monospaced))
            .foregroundColor(textColor)
            .padding(.horizontal, hPad)
            .padding(.vertical, vPad)
            .background(RoundedRectangle(cornerRadius: 4).fill(Color.black.opacity(bgOpacity)))
            .overlay(
                RoundedRectangle(cornerRadius: 4)
                    .strokeBorder(isHovered ? Color.white.opacity(0.85) : borderColor, lineWidth: isHovered ? 1.1 : 0.7)
            )
            .overlay(alignment: .topTrailing) {
                if isHovered {
                    Button(action: onHide) {
                        Image(systemName: "xmark")
                            .font(.system(size: 6.5, weight: .bold))
                            .foregroundColor(.white)
                            .frame(width: 12, height: 12)
                            .background(Circle().fill(Color.red.opacity(0.92)))
                            .overlay(Circle().strokeBorder(Color.black.opacity(0.6), lineWidth: 0.6))
                    }
                    .buttonStyle(.plain)
                    .offset(x: 6, y: -6)
                    .help("Hide label (restore from Options or Reset Labels)")
                }
            }
            .onHover { hovering in
                isHovered = hovering
            }
            .onTapGesture(perform: onTap)
            .highPriorityGesture(
                DragGesture(minimumDistance: 2)
                    .onChanged { val in
                        onDragChanged(val.translation)
                    }
                    .onEnded { val in
                        onDragEnded(val.translation)
                    }
            )
            .contextMenu {
                Button("Hide Label", action: onHide)
                if isMoved {
                    Button("Reset Position", action: onResetPosition)
                }
                if canRestoreAll {
                    Divider()
                    Button("Restore All Labels", action: onRestoreAll)
                }
            }
    }
}

// MARK: - Floating Top-Left Hover HUD

private struct FloatingHoverHUD: View {
    let point: AcousticPointModel
    let useReduced: Bool
    var isMaskedNaN: Bool = false

    var body: some View {
        VStack(alignment: .leading, spacing: 4) {
            HStack(spacing: 6) {
                Text(point.is_stable ? "STABLE" : "UNSTABLE")
                    .font(.system(size: 9, weight: .bold))
                    .padding(.horizontal, 6)
                    .padding(.vertical, 2)
                    .background(point.is_stable ? Color(red: 0.13, green: 0.55, blue: 0.90).opacity(0.28) : Color.red.opacity(0.28))
                    .foregroundColor(point.is_stable ? Color(red: 0.35, green: 0.80, blue: 1.0) : Color(red: 1.0, green: 0.45, blue: 0.40))
                    .cornerRadius(4)
                if isMaskedNaN {
                    Text("MASKED (NaN)")
                        .font(.system(size: 8.5, weight: .bold))
                        .padding(.horizontal, 5)
                        .padding(.vertical, 2)
                        .background(Color.orange.opacity(0.24))
                        .foregroundColor(.orange)
                        .cornerRadius(4)
                }
                Text(String(format: "det Q = %.2f", point.min_detAc))
                    .font(.system(size: 10.5, weight: .bold, design: .monospaced))
                    .foregroundColor(.primary)
            }
            HStack(spacing: 8) {
                Text(String(format: "ΔΦ = %.4f", point.energy))
                    .foregroundColor(.orange)
                Text(String(format: "θ = %.1f°", point.angle_deg))
                    .foregroundColor(.secondary)
            }
            .font(.system(size: 9.5, weight: .semibold, design: .monospaced))

            Text(String(format: "(%.3f, %.3f) · C=[%.2f, %.2f; %.2f]",
                        useReduced ? point.x_red : point.x,
                        useReduced ? point.y_red : point.y,
                        useReduced ? point.c11_red : point.c11,
                        useReduced ? point.c22_red : point.c22,
                        useReduced ? point.c12_red : point.c12))
                .font(.system(size: 9, design: .monospaced))
                .foregroundColor(.secondary)
        }
        .padding(.horizontal, 9)
        .padding(.vertical, 7)
        .background(.ultraThinMaterial, in: RoundedRectangle(cornerRadius: 8))
        .overlay(RoundedRectangle(cornerRadius: 8).strokeBorder(AppTheme.border, lineWidth: 0.8))
    }
}

// MARK: - Full-Width Adaptive Colorbar Legend

struct ColorbarLegendView: View {
    let colorField: ColorFieldMode
    let minDet: Double
    let maxDet: Double
    let minEnergy: Double
    let maxEnergy: Double
    var colormap: EnergyColormapPreset = .inferno
    var invertColormap: Bool = false
    var gamma: Double = 1.0
    var upperPercentile: Double? = nil
    var useLogScale: Bool = true
    var maskedCount: Int = 0

    var body: some View {
        VStack(alignment: .leading, spacing: 3) {
            HStack(spacing: 6) {
                Text(colorField == .acousticStability ? "min det Q(n)" : "Strain Energy ΔΦ(C)")
                    .font(.system(size: 10, weight: .bold))
                    .lineLimit(1)
                if maskedCount > 0 {
                    Text("NaN: \(maskedCount)")
                        .font(.system(size: 8.5, weight: .semibold, design: .monospaced))
                        .foregroundColor(.orange)
                        .padding(.horizontal, 4)
                        .padding(.vertical, 1)
                        .background(Color.orange.opacity(0.16), in: Capsule())
                }
                Spacer()
                if colorField == .acousticStability {
                    Text(useLogScale ? "asinh Log Scale" : "Linear Scale")
                        .font(.system(size: 9, design: .monospaced))
                        .foregroundColor(.secondary)
                        .lineLimit(1)
                } else {
                    let pctText = upperPercentile != nil ? String(format: "P%.0f", upperPercentile!) : "Custom"
                    Text("\(colormap.rawValue) (\(pctText), γ=\(String(format: "%.2f", gamma)))")
                        .font(.system(size: 9, design: .monospaced))
                        .foregroundColor(.secondary)
                        .lineLimit(1)
                }
            }

            if colorField == .acousticStability {
                let lo = min(0.0, minDet)
                let hi = max(0.0, maxDet)
                let sampled = (0...20).map { i -> Color in
                    let v: Double
                    if i < 10 {
                        let f = Double(i) / 10.0
                        v = lo * (1.0 - f)
                    } else if i == 10 {
                        v = 0.0
                    } else {
                        let f = Double(i - 10) / 10.0
                        v = hi * f
                    }
                    return PoincareStabilityMapView.colorForDetAc(v, minVal: lo, maxVal: hi, useLog: useLogScale)
                }
                LinearGradient(colors: sampled, startPoint: .leading, endPoint: .trailing)
                    .frame(height: 9)
                    .cornerRadius(3)

                HStack {
                    Text(compactNumber(lo) + " (Loss)")
                        .foregroundColor(Color(red: 0.90, green: 0.35, blue: 0.30))
                    Spacer()
                    Text("0")
                        .fontWeight(.semibold)
                        .foregroundColor(.primary)
                    Spacer()
                    Text(compactNumber(hi) + " (Stable)")
                        .foregroundColor(Color(red: 0.22, green: 0.65, blue: 0.95))
                }
                .font(.system(size: 8.5, design: .monospaced))
                .lineLimit(1)
            } else {
                let sampled = (0...16).map { i -> Color in
                    let v = minEnergy + (Double(i) / 16.0) * (maxEnergy - minEnergy)
                    return PoincareStabilityMapView.evaluateEnergyColormap(
                        val: v, minVal: minEnergy, maxVal: maxEnergy,
                        preset: colormap, invert: invertColormap, gamma: gamma
                    )
                }
                LinearGradient(colors: sampled, startPoint: .leading, endPoint: .trailing)
                    .frame(height: 9)
                    .cornerRadius(3)

                HStack {
                    Text(String(format: "%.3f", minEnergy)).foregroundColor(.secondary)
                    Spacer()
                    Text(String(format: "%.3f", 0.5 * (minEnergy + maxEnergy))).foregroundColor(.secondary)
                    Spacer()
                    Text(String(format: "%.3f (Max)", maxEnergy)).fontWeight(.semibold).foregroundColor(.orange)
                }
                .font(.system(size: 8.5, design: .monospaced))
                .lineLimit(1)
            }
        }
    }

    private func compactNumber(_ v: Double) -> String {
        if abs(v) >= 1000 { return String(format: "%.1e", v) }
        return String(format: "%.1f", v)
    }
}

// MARK: - Simple Shear Critical Strain Overlay (preserved for compatibility)

struct ShearCriticalOverlay: View {
    let path: ShearPathModel
    let lattice: String

    var body: some View {
        VStack(alignment: .leading, spacing: 4) {
            HStack(spacing: 6) {
                Image(systemName: "arrow.left.and.right.righttriangle.left.righttriangle.right")
                    .foregroundColor(.green)
                Text("Simple shear  F = [1 α; 0 1]·F₀")
                    .font(.caption.bold())
            }
            Text("Reference: \(lattice) ground state  ·  α ∈ [\(String(format: "%.2f", path.alpha_min)), \(String(format: "%.2f", path.alpha_max))]")
                .font(.caption2)
                .foregroundColor(.secondary)
            Divider()
            if path.critical_alphas.isEmpty {
                Text("No sign change of min det Q(n) in range")
                    .font(.caption2)
                    .foregroundColor(.orange)
            } else {
                ForEach(Array(path.critical_alphas.enumerated()), id: \.offset) { idx, a in
                    HStack(spacing: 6) {
                        Circle().fill(Color.yellow).frame(width: 8, height: 8)
                        Text(String(format: "α_c%d = %+.5f", idx + 1, a))
                            .font(.system(size: 12, weight: .semibold, design: .monospaced))
                    }
                }
            }
        }
        .padding(10)
        .background(.ultraThinMaterial, in: RoundedRectangle(cornerRadius: 10))
        .overlay(RoundedRectangle(cornerRadius: 10).stroke(Color.white.opacity(0.15)))
    }
}
