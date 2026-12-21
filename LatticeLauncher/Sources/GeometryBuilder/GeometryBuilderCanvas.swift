import SwiftUI
import AppKit

extension GeometryBuilderView {
    // MARK: - Interactive Canvas
    func interactiveCanvas(size: CGSize) -> some View {
        let isIndenterActive = config.geometryConfig.indenter.enabled
        let padSide: CGFloat = 48.0
        let padTop: CGFloat = isIndenterActive ? 82.0 : 66.0
        let padBottom: CGFloat = 46.0
        let availW = max(100.0, size.width - 2 * padSide)
        let availH = max(100.0, size.height - (padTop + padBottom))
        let aspect = (config.latticeSymmetry == .triangular)
            ? (Double(config.nx) / (Double(config.ny) * sqrt(3.0) / 2.0))
            : (Double(config.nx) / Double(max(1, config.ny)))
        let boxW: CGFloat
        let boxH: CGFloat
        if availW / availH > CGFloat(aspect) {
            boxH = availH
            boxW = availH * CGFloat(aspect)
        } else {
            boxW = availW
            boxH = availW / CGFloat(max(0.2, aspect))
        }
        let originX = (size.width - boxW) * 0.5
        let originY = padTop + (availH - boxH) * 0.5
        
        func toScreen(_ xHat: Double, _ yHat: Double) -> CGPoint {
            CGPoint(
                x: originX + CGFloat(xHat) * boxW,
                y: originY + CGFloat(1.0 - yHat) * boxH
            )
        }
        
        func toNormalized(_ pt: CGPoint) -> (Double, Double) {
            let xh = Double((pt.x - originX) / max(1.0, boxW))
            let yh = 1.0 - Double((pt.y - originY) / max(1.0, boxH))
            return (min(1.0, max(0.0, xh)), min(1.0, max(0.0, yh)))
        }
        
        return ZStack {
            Canvas { ctx, canvasSize in
                let boxRect = CGRect(x: originX, y: originY, width: boxW, height: boxH)
                
                // 1. Reference bounding box outline (dashed)
                var boxPath = Path()
                boxPath.addRect(boxRect)
                ctx.stroke(
                    boxPath,
                    with: .color(BlueHour.steel.opacity(0.45)),
                    style: StrokeStyle(lineWidth: 1.0, dash: [5, 4])
                )
                
                // 2. Outer Macroscopic Domain Path
                let outerPath = buildOuterDomainPath(originX: originX, originY: originY, boxW: boxW, boxH: boxH)
                ctx.fill(outerPath, with: .color(BlueHour.midnight.opacity(0.85)))
                ctx.stroke(outerPath, with: .color(BlueHour.mist.opacity(0.9)), lineWidth: 2.0)
                
                // 3. Cutout / Hole Shapes (Filled with Abyss background & highlighted rim)
                for cutout in config.geometryConfig.cutouts where cutout.enabled {
                    let isSelected = (cutout.id == selectedCutoutID)
                    let cPath = buildCutoutPath(cutout: cutout, originX: originX, originY: originY, boxW: boxW, boxH: boxH)
                    ctx.fill(cPath, with: .color(BlueHour.abyss))
                    ctx.stroke(
                        cPath,
                        with: .color(isSelected ? Color(red: 0.31, green: 0.85, blue: 0.78) : BlueHour.ice.opacity(0.75)),
                        style: StrokeStyle(lineWidth: isSelected ? 2.4 : 1.5, dash: cutout.type == .preCrack ? [4, 2] : [])
                    )
                }
                
                // 4. Discrete Crystal Lattice Sites (Square or Triangular, Color-Coded by Grain & BC Role)
                //    When large crystals hide interior sites for speed, we still draw the perimeter boundary sites
                //    so boundary conditions (fixed, driven, roller, free) remain immediately visible on every wall!
                if showDiscreteLatticePreview {
                    if !latticeSitesAutoHidden {
                        drawDiscreteLatticeSitesPreview(ctx: &ctx, toScreen: toScreen, boxW: boxW, boxH: boxH)
                    } else {
                        drawPerimeterLatticeSitesPreview(ctx: &ctx, toScreen: toScreen, boxW: boxW, boxH: boxH)
                    }
                }
                
                // 4b. Bicrystal GB Plane / Voronoi Grain Cell Boundaries & Seed Handles
                if config.geometryConfig.microstructure.mode != .singleCrystal {
                    drawMicrostructureOverlay(ctx: &ctx, toScreen: toScreen, originX: originX, originY: originY, boxW: boxW, boxH: boxH)
                }
                
                // 5. Boundary Condition Velocity Arrows on Driven Edges (suppressed in Periodic Microstructure modes)
                if showBCArrows && (config.isEffectivePeriodicPBC || !config.geometryConfig.microstructure.isPeriodic) {
                    drawBoundaryArrows(ctx: &ctx, originX: originX, originY: originY, boxW: boxW, boxH: boxH)
                }
                
                // 6. Interactive Drag Handles for Selected Cutout
                if let selID = selectedCutoutID,
                   let cutout = config.geometryConfig.cutouts.first(where: { $0.id == selID && $0.enabled }) {
                    drawCutoutHandles(ctx: &ctx, cutout: cutout, toScreen: toScreen, boxW: boxW, boxH: boxH)
                }
                
                // 7. Outer Polygon Vertex Handles
                if config.geometryConfig.outer_shape == .polygon {
                    for vert in config.geometryConfig.outer_polygon {
                        let p = toScreen(vert.x, vert.y)
                        let hRect = CGRect(x: p.x - 5, y: p.y - 5, width: 10, height: 10)
                        ctx.fill(Path(ellipseIn: hRect), with: .color(BlueHour.ice))
                        ctx.stroke(Path(ellipseIn: hRect), with: .color(BlueHour.abyss), lineWidth: 1.5)
                    }
                }
                
                // 8. Nanoindenter Tip Visual Preview (always visible when enabled so user can position it in either tab)
                if config.geometryConfig.indenter.enabled && !config.geometryConfig.microstructure.isPeriodic {
                    drawNanoindenterTip(ctx: &ctx, toScreen: toScreen, boxW: boxW, boxH: boxH)
                }
            }
            .overlay(alignment: .topLeading) {
                let isPeriodic = config.isEffectivePeriodicPBC
                let isPeriodicMicro = config.geometryConfig.enabled && config.geometryConfig.microstructure.isPeriodic
                HStack(spacing: 6) {
                    Circle()
                        .fill((isPeriodic || isViewingStage1RelaxBCs) ? Color.green : canvasSurfaceBadgeColor)
                        .frame(width: 7, height: 7)
                    if isPeriodic {
                        if isPeriodicMicro {
                            Text(config.protocolMode == .relaxOnly
                                 ? "FULL 2D PERIODIC TORUS (PBC) · Stage 1 Core Relaxation Only (α = 0)"
                                 : "FULL 2D PERIODIC TORUS (PBC) · Stage 1 Relax (α = 0) → Stage 2 Shear (\(config.mode == .negative ? "-α" : "+α"))")
                                .font(.system(size: 10, weight: .bold, design: .monospaced))
                                .foregroundColor(Color(red: 0.45, green: 0.92, blue: 0.62))
                        } else {
                            Text("FULL 2D PERIODIC TORUS (PBC) · SIMPLE SHEAR γ_xy (\(config.mode == .negative ? "-α" : "+α"))")
                                .font(.system(size: 10, weight: .bold, design: .monospaced))
                                .foregroundColor(Color(red: 0.45, green: 0.92, blue: 0.62))
                        }
                    } else {
                        Text(canvasSurfaceBadgeTitle)
                            .font(.system(size: 10, weight: .bold, design: .monospaced))
                            .foregroundColor(canvasSurfaceBadgeColor)
                        if config.protocolMode == .relaxThenLoad {
                            Button(isViewingStage1RelaxBCs ? "Loading Step BCs →" : "← Relaxation Step BCs") {
                                previewStage = isViewingStage1RelaxBCs ? .stage2Load : .stage1Relax
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                    }
                }
                .padding(.horizontal, 10)
                .padding(.vertical, 5)
                .background(BlueHour.abyss.opacity(0.88), in: Capsule())
                .overlay(Capsule().strokeBorder((isPeriodic || isViewingStage1RelaxBCs) ? Color.green.opacity(0.55) : BlueHour.ice.opacity(0.45), lineWidth: 1))
                .padding(10)
            }
            .gesture(
                DragGesture(minimumDistance: 1)
                    .onChanged { value in
                        handleCanvasDragChanged(
                            startLocation: value.startLocation,
                            currentLocation: value.location,
                            toScreen: toScreen,
                            toNormalized: toNormalized,
                            boxW: boxW,
                            boxH: boxH
                        )
                    }
                    .onEnded { _ in
                        activeDragMode = .none
                        dragStartCutout = nil
                    }
            )
        }
    }
    
    // MARK: - Canvas Path & Handle Helpers
    func buildOuterDomainPath(originX: CGFloat, originY: CGFloat, boxW: CGFloat, boxH: CGFloat) -> Path {
        var path = Path()
        switch config.geometryConfig.outer_shape {
        case .rectangle:
            path.addRect(CGRect(x: originX, y: originY, width: boxW, height: boxH))
        case .disk:
            let r = CGFloat(config.geometryConfig.disk_radius) * min(boxW, boxH)
            let cx = originX + 0.5 * boxW
            let cy = originY + 0.5 * boxH
            path.addEllipse(in: CGRect(x: cx - r, y: cy - r, width: 2 * r, height: 2 * r))
        case .dogbone:
            let steps = 120
            var pts: [CGPoint] = []
            let halfGW = 0.5 * min(0.98, max(0.15, config.geometryConfig.dogbone_gauge_width))
            let halfGL = 0.5 * min(0.90, max(0.10, config.geometryConfig.dogbone_gauge_length))
            let rf = max(0.02, config.geometryConfig.dogbone_fillet_radius)
            func halfWidthAt(_ yHat: Double) -> Double {
                let dy = abs(yHat - 0.5)
                if dy <= halfGL { return halfGW }
                if dy <= halfGL + rf {
                    let u = dy - halfGL
                    let filletDx = rf - sqrt(max(0.0, rf * rf - u * u))
                    return min(0.5, halfGW + filletDx * ((0.5 - halfGW) / rf))
                }
                return 0.5
            }
            for k in 0...steps {
                let yh = Double(k) / Double(steps)
                let xh = 0.5 + halfWidthAt(yh)
                pts.append(CGPoint(x: originX + CGFloat(xh) * boxW, y: originY + CGFloat(1.0 - yh) * boxH))
            }
            for k in (0...steps).reversed() {
                let yh = Double(k) / Double(steps)
                let xh = 0.5 - halfWidthAt(yh)
                pts.append(CGPoint(x: originX + CGFloat(xh) * boxW, y: originY + CGFloat(1.0 - yh) * boxH))
            }
            if let first = pts.first {
                path.move(to: first)
                for p in pts.dropFirst() { path.addLine(to: p) }
                path.closeSubpath()
            }
        case .polygon:
            let verts = config.geometryConfig.outer_polygon
            if let first = verts.first {
                path.move(to: CGPoint(x: originX + CGFloat(first.x) * boxW, y: originY + CGFloat(1.0 - first.y) * boxH))
                for v in verts.dropFirst() {
                    path.addLine(to: CGPoint(x: originX + CGFloat(v.x) * boxW, y: originY + CGFloat(1.0 - v.y) * boxH))
                }
                path.closeSubpath()
            }
        }
        return path
    }
    
    /// Carved solid region (outer shape minus area cutouts) for even-odd clipping of GB overlays.
    func buildSolidClipPath(originX: CGFloat, originY: CGFloat, boxW: CGFloat, boxH: CGFloat) -> Path {
        var path = buildOuterDomainPath(originX: originX, originY: originY, boxW: boxW, boxH: boxH)
        for cutout in config.geometryConfig.cutouts where cutout.enabled && cutout.type != .preCrack {
            path.addPath(buildCutoutPath(cutout: cutout, originX: originX, originY: originY, boxW: boxW, boxH: boxH))
        }
        return path
    }
    
    func buildCutoutPath(cutout: GeometryCutoutItem, originX: CGFloat, originY: CGFloat, boxW: CGFloat, boxH: CGFloat) -> Path {
        var path = Path()
        let cx = originX + CGFloat(cutout.cx) * boxW
        let cy = originY + CGFloat(1.0 - cutout.cy) * boxH
        let minDim = min(boxW, boxH)
        
        switch cutout.type {
        case .circle:
            let r = CGFloat(cutout.rx) * minDim
            path.addEllipse(in: CGRect(x: cx - r, y: cy - r, width: 2 * r, height: 2 * r))
        case .ellipse:
            let rx = CGFloat(cutout.rx) * boxW
            let ry = CGFloat(cutout.ry) * boxH
            var local = Path(ellipseIn: CGRect(x: -rx, y: -ry, width: 2 * rx, height: 2 * ry))
            let tr = CGAffineTransform(translationX: cx, y: cy)
                .rotated(by: CGFloat(-cutout.rotation_deg * .pi / 180.0))
            path.addPath(local, transform: tr)
        case .rectangle:
            let rx = CGFloat(cutout.rx) * boxW
            let ry = CGFloat(cutout.ry) * boxH
            let local = Path(CGRect(x: -rx, y: -ry, width: 2 * rx, height: 2 * ry))
            let tr = CGAffineTransform(translationX: cx, y: cy)
                .rotated(by: CGFloat(-cutout.rotation_deg * .pi / 180.0))
            path.addPath(local, transform: tr)
        case .edgeNotch:
            let d = cutout.rx
            let w = cutout.ry
            if cutout.notch_edge == "left" {
                let p1 = CGPoint(x: originX, y: originY + CGFloat(1.0 - (cutout.cy - w)) * boxH)
                let pTip = CGPoint(x: originX + CGFloat(d) * boxW, y: originY + CGFloat(1.0 - cutout.cy) * boxH)
                let p2 = CGPoint(x: originX, y: originY + CGFloat(1.0 - (cutout.cy + w)) * boxH)
                path.move(to: p1); path.addLine(to: pTip); path.addLine(to: p2); path.closeSubpath()
            } else if cutout.notch_edge == "right" {
                let p1 = CGPoint(x: originX + boxW, y: originY + CGFloat(1.0 - (cutout.cy - w)) * boxH)
                let pTip = CGPoint(x: originX + CGFloat(1.0 - d) * boxW, y: originY + CGFloat(1.0 - cutout.cy) * boxH)
                let p2 = CGPoint(x: originX + boxW, y: originY + CGFloat(1.0 - (cutout.cy + w)) * boxH)
                path.move(to: p1); path.addLine(to: pTip); path.addLine(to: p2); path.closeSubpath()
            } else if cutout.notch_edge == "bottom" {
                let p1 = CGPoint(x: originX + CGFloat(cutout.cx - w) * boxW, y: originY + boxH)
                let pTip = CGPoint(x: originX + CGFloat(cutout.cx) * boxW, y: originY + CGFloat(1.0 - d) * boxH)
                let p2 = CGPoint(x: originX + CGFloat(cutout.cx + w) * boxW, y: originY + boxH)
                path.move(to: p1); path.addLine(to: pTip); path.addLine(to: p2); path.closeSubpath()
            } else {
                let p1 = CGPoint(x: originX + CGFloat(cutout.cx - w) * boxW, y: originY)
                let pTip = CGPoint(x: originX + CGFloat(cutout.cx) * boxW, y: originY + CGFloat(d) * boxH)
                let p2 = CGPoint(x: originX + CGFloat(cutout.cx + w) * boxW, y: originY)
                path.move(to: p1); path.addLine(to: pTip); path.addLine(to: p2); path.closeSubpath()
            }
        case .preCrack:
            let p1 = CGPoint(x: originX + CGFloat(cutout.x1) * boxW, y: originY + CGFloat(1.0 - cutout.y1) * boxH)
            let p2 = CGPoint(x: originX + CGFloat(cutout.x2) * boxW, y: originY + CGFloat(1.0 - cutout.y2) * boxH)
            path.move(to: p1)
            path.addLine(to: p2)
        case .polygon:
            if let first = cutout.vertices.first {
                path.move(to: CGPoint(x: originX + CGFloat(first.x) * boxW, y: originY + CGFloat(1.0 - first.y) * boxH))
                for v in cutout.vertices.dropFirst() {
                    path.addLine(to: CGPoint(x: originX + CGFloat(v.x) * boxW, y: originY + CGFloat(1.0 - v.y) * boxH))
                }
                path.closeSubpath()
            }
        }
        return path
    }
    
    func drawCutoutHandles(
        ctx: inout GraphicsContext,
        cutout: GeometryCutoutItem,
        toScreen: (Double, Double) -> CGPoint,
        boxW: CGFloat,
        boxH: CGFloat
    ) {
        let cyan = Color(red: 0.31, green: 0.85, blue: 0.78)
        let gold = Color(red: 1.0, green: 0.82, blue: 0.40)
        
        switch cutout.type {
        case .circle, .ellipse, .rectangle, .edgeNotch:
            let centerPt: CGPoint
            if cutout.type == .edgeNotch {
                if cutout.notch_edge == "left" { centerPt = toScreen(0.0, cutout.cy) }
                else if cutout.notch_edge == "right" { centerPt = toScreen(1.0, cutout.cy) }
                else if cutout.notch_edge == "bottom" { centerPt = toScreen(cutout.cx, 0.0) }
                else { centerPt = toScreen(cutout.cx, 1.0) }
            } else {
                centerPt = toScreen(cutout.cx, cutout.cy)
            }
            let cRect = CGRect(x: centerPt.x - 6, y: centerPt.y - 6, width: 12, height: 12)
            ctx.fill(Path(ellipseIn: cRect), with: .color(gold))
            ctx.stroke(Path(ellipseIn: cRect), with: .color(BlueHour.abyss), lineWidth: 1.5)
            
            // Resize handle
            let rimPt: CGPoint
            if cutout.type == .circle {
                let rPx = CGFloat(cutout.rx) * min(boxW, boxH)
                rimPt = CGPoint(x: centerPt.x + rPx, y: centerPt.y)
            } else if cutout.type == .edgeNotch {
                if cutout.notch_edge == "left" { rimPt = toScreen(cutout.rx, cutout.cy) }
                else if cutout.notch_edge == "right" { rimPt = toScreen(1.0 - cutout.rx, cutout.cy) }
                else if cutout.notch_edge == "bottom" { rimPt = toScreen(cutout.cx, cutout.rx) }
                else { rimPt = toScreen(cutout.cx, 1.0 - cutout.rx) }
            } else {
                rimPt = toScreen(min(1.0, cutout.cx + cutout.rx), min(1.0, cutout.cy + cutout.ry))
            }
            let rRect = CGRect(x: rimPt.x - 5.5, y: rimPt.y - 5.5, width: 11, height: 11)
            ctx.fill(Path(ellipseIn: rRect), with: .color(cyan))
            ctx.stroke(Path(ellipseIn: rRect), with: .color(BlueHour.abyss), lineWidth: 1.5)
            
        case .preCrack:
            let p1 = toScreen(cutout.x1, cutout.y1)
            let p2 = toScreen(cutout.x2, cutout.y2)
            for p in [p1, p2] {
                let r = CGRect(x: p.x - 6, y: p.y - 6, width: 12, height: 12)
                ctx.fill(Path(ellipseIn: r), with: .color(cyan))
                ctx.stroke(Path(ellipseIn: r), with: .color(BlueHour.abyss), lineWidth: 1.5)
            }
        case .polygon:
            if !cutout.vertices.isEmpty {
                let cx = cutout.vertices.map(\.x).reduce(0.0, +) / Double(cutout.vertices.count)
                let cy = cutout.vertices.map(\.y).reduce(0.0, +) / Double(cutout.vertices.count)
                let centerPt = toScreen(cx, cy)
                let cRect = CGRect(x: centerPt.x - 6, y: centerPt.y - 6, width: 12, height: 12)
                ctx.fill(Path(ellipseIn: cRect), with: .color(gold))
                ctx.stroke(Path(ellipseIn: cRect), with: .color(BlueHour.abyss), lineWidth: 1.5)
            }
            for v in cutout.vertices {
                let p = toScreen(v.x, v.y)
                let r = CGRect(x: p.x - 5.5, y: p.y - 5.5, width: 11, height: 11)
                ctx.fill(Path(ellipseIn: r), with: .color(cyan))
                ctx.stroke(Path(ellipseIn: r), with: .color(BlueHour.abyss), lineWidth: 1.5)
            }
        }
    }
    
    // MARK: - Crisp Vector Arrow with Filled Head
    func drawVectorArrow(
        ctx: inout GraphicsContext,
        start: CGPoint,
        end: CGPoint,
        color: Color,
        lineWidth: CGFloat = 2.2,
        headLength: CGFloat = 6.5
    ) {
        let dx = end.x - start.x
        let dy = end.y - start.y
        let len = hypot(dx, dy)
        guard len > 1e-4 else { return }
        let ux = dx / len
        let uy = dy / len
        let nx = -uy
        let ny = ux
        
        var shaft = Path()
        shaft.move(to: start)
        shaft.addLine(to: end)
        ctx.stroke(shaft, with: .color(color), lineWidth: lineWidth)
        
        var head = Path()
        let p1 = end
        let p2 = CGPoint(x: end.x - headLength * ux + (headLength * 0.45) * nx,
                         y: end.y - headLength * uy + (headLength * 0.45) * ny)
        let p3 = CGPoint(x: end.x - headLength * ux - (headLength * 0.45) * nx,
                         y: end.y - headLength * uy - (headLength * 0.45) * ny)
        head.move(to: p1)
        head.addLine(to: p2)
        head.addLine(to: p3)
        head.closeSubpath()
        ctx.fill(head, with: .color(color))
    }

    // MARK: - Structural Mechanics Fixed-Base Clamp Marker
    func drawFixedClampSupport(
        ctx: inout GraphicsContext,
        at pt: CGPoint,
        tangent: CGPoint,
        normalOut: CGPoint,
        color: Color = Color(red: 1.0, green: 0.42, blue: 0.42)
    ) {
        let r: CGFloat = 3.5
        let nodeRect = CGRect(x: pt.x - r, y: pt.y - r, width: r * 2, height: r * 2)
        ctx.fill(Path(ellipseIn: nodeRect), with: .color(color))
        ctx.stroke(Path(ellipseIn: nodeRect), with: .color(BlueHour.abyss), lineWidth: 1.0)
        
        let barHalf: CGFloat = 6.5
        let b1 = CGPoint(x: pt.x - barHalf * tangent.x + 3.0 * normalOut.x,
                         y: pt.y - barHalf * tangent.y + 3.0 * normalOut.y)
        let b2 = CGPoint(x: pt.x + barHalf * tangent.x + 3.0 * normalOut.x,
                         y: pt.y + barHalf * tangent.y + 3.0 * normalOut.y)
        var bar = Path()
        bar.move(to: b1)
        bar.addLine(to: b2)
        ctx.stroke(bar, with: .color(color), lineWidth: 1.8)
        
        let hatchLen: CGFloat = 4.5
        let hatchSpacing: CGFloat = 4.5
        for s in [-hatchSpacing, 0.0, hatchSpacing] {
            let hp = CGPoint(x: pt.x + s * tangent.x + 3.0 * normalOut.x,
                             y: pt.y + s * tangent.y + 3.0 * normalOut.y)
            let he = CGPoint(x: hp.x + (hatchLen * 0.7) * normalOut.x - (hatchLen * 0.7) * tangent.x,
                             y: hp.y + (hatchLen * 0.7) * normalOut.y - (hatchLen * 0.7) * tangent.y)
            var hLine = Path()
            hLine.move(to: hp)
            hLine.addLine(to: he)
            ctx.stroke(hLine, with: .color(color.opacity(0.85)), lineWidth: 1.2)
        }
    }

    // MARK: - Structural Mechanics Roller Support Marker
    func drawRollerSupport(
        ctx: inout GraphicsContext,
        at pt: CGPoint,
        freeDir: CGPoint,
        normalOut: CGPoint,
        color: Color = Color(red: 0.98, green: 0.72, blue: 0.24)
    ) {
        let r: CGFloat = 3.5
        let rollerCenter = CGPoint(x: pt.x + 4.5 * normalOut.x, y: pt.y + 4.5 * normalOut.y)
        let nodeRect = CGRect(x: rollerCenter.x - r, y: rollerCenter.y - r, width: r * 2, height: r * 2)
        ctx.stroke(Path(ellipseIn: nodeRect), with: .color(color), lineWidth: 1.6)
        
        let trackHalf: CGFloat = 7.0
        let t1 = CGPoint(x: rollerCenter.x - trackHalf * freeDir.x + 3.5 * normalOut.x,
                         y: rollerCenter.y - trackHalf * freeDir.y + 3.5 * normalOut.y)
        let t2 = CGPoint(x: rollerCenter.x + trackHalf * freeDir.x + 3.5 * normalOut.x,
                         y: rollerCenter.y + trackHalf * freeDir.y + 3.5 * normalOut.y)
        var track = Path()
        track.move(to: t1)
        track.addLine(to: t2)
        ctx.stroke(track, with: .color(color.opacity(0.85)), lineWidth: 1.4)
    }

    // MARK: - Perimeter Boundary Atoms (Drawn Even When Large Meshes Hide Interior Sites)
    func drawPerimeterLatticeSitesPreview(
        ctx: inout GraphicsContext,
        toScreen: (Double, Double) -> CGPoint,
        boxW: CGFloat,
        boxH: CGFloat
    ) {
        let micro = config.geometryConfig.microstructure
        let nx = max(2, config.nx)
        let ny = max(2, config.ny)
        let r: CGFloat = 2.8
        let eps = 0.25 / Double(max(nx, ny))
        
        let countX = min(nx, 80)
        let countY = min(ny, 60)
        
        var coords: [(Double, Double)] = []
        coords.reserveCapacity(countX * 2 + countY * 2 + 160)
        
        switch config.geometryConfig.outer_shape {
        case .rectangle:
            for i in 0..<countX {
                let x = Double(i) / Double(countX - 1)
                coords.append((x, 0.0))
                coords.append((x, 1.0))
            }
            for j in 1..<(countY - 1) {
                let y = Double(j) / Double(countY - 1)
                coords.append((0.0, y))
                coords.append((1.0, y))
            }
            
        case .disk:
            let rimCount = min(160, max(72, countX + countY))
            let rDisk = max(0.02, config.geometryConfig.disk_radius - eps)
            for k in 0..<rimCount {
                let theta = 2.0 * .pi * Double(k) / Double(rimCount)
                let x = 0.5 + rDisk * cos(theta)
                let y = 0.5 + rDisk * sin(theta)
                coords.append((x, y))
            }
            
        case .dogbone:
            for i in 0..<countX {
                let x = Double(i) / Double(countX - 1)
                coords.append((x, 0.0))
                coords.append((x, 1.0))
            }
            let sideSamples = max(countY, 64)
            for j in 1..<(sideSamples - 1) {
                let y = Double(j) / Double(sideSamples - 1)
                let hw = max(0.02, config.geometryConfig.dogboneHalfWidth(atYHat: y) - eps)
                coords.append((0.5 - hw, y))
                coords.append((0.5 + hw, y))
            }
            
        case .polygon:
            let verts = config.geometryConfig.outer_polygon
            if verts.count >= 3 {
                let pcx = verts.map(\.x).reduce(0.0, +) / Double(verts.count)
                let pcy = verts.map(\.y).reduce(0.0, +) / Double(verts.count)
                for idx in 0..<verts.count {
                    let v1 = verts[idx]
                    let v2 = verts[(idx + 1) % verts.count]
                    let edgeLen = hypot(v2.x - v1.x, v2.y - v1.y)
                    let segSteps = max(8, Int(ceil(edgeLen * Double(countX))))
                    for s in 0..<segSteps {
                        let t = Double(s) / Double(segSteps)
                        let ex = v1.x + t * (v2.x - v1.x)
                        let ey = v1.y + t * (v2.y - v1.y)
                        let toCx = pcx - ex
                        let toCy = pcy - ey
                        let dC = max(1e-6, hypot(toCx, toCy))
                        coords.append((ex + eps * (toCx / dC), ey + eps * (toCy / dC)))
                    }
                }
            }
        }
        
        // Sample points along enabled cutout rims so hole boundary conditions are also visible
        for cutout in config.geometryConfig.cutouts where cutout.enabled {
            let rimEps = max(eps, 0.004)
            switch cutout.type {
            case .circle:
                let cSteps = 44
                let rad = cutout.rx + rimEps
                for k in 0..<cSteps {
                    let ang = 2.0 * .pi * Double(k) / Double(cSteps)
                    coords.append((cutout.cx + rad * cos(ang), cutout.cy + rad * sin(ang)))
                }
            case .ellipse:
                let cSteps = 44
                let rx = cutout.rx + rimEps
                let ry = cutout.ry + rimEps
                let phi = cutout.rotation_deg * .pi / 180.0
                let cosP = cos(phi), sinP = sin(phi)
                for k in 0..<cSteps {
                    let ang = 2.0 * .pi * Double(k) / Double(cSteps)
                    let lx = rx * cos(ang)
                    let ly = ry * sin(ang)
                    coords.append((cutout.cx + cosP * lx - sinP * ly, cutout.cy + sinP * lx + cosP * ly))
                }
            case .rectangle:
                let rx = cutout.rx + rimEps
                let ry = cutout.ry + rimEps
                let phi = cutout.rotation_deg * .pi / 180.0
                let cosP = cos(phi), sinP = sin(phi)
                let sideN = 12
                for k in 0...sideN {
                    let u = -1.0 + 2.0 * Double(k) / Double(sideN)
                    for (lx, ly) in [(u * rx, -ry), (u * rx, ry), (-rx, u * ry), (rx, u * ry)] {
                        coords.append((cutout.cx + cosP * lx - sinP * ly, cutout.cy + sinP * lx + cosP * ly))
                    }
                }
            case .polygon:
                let pVerts = cutout.vertices
                if pVerts.count >= 3 {
                    let ccx = pVerts.map(\.x).reduce(0.0, +) / Double(pVerts.count)
                    let ccy = pVerts.map(\.y).reduce(0.0, +) / Double(pVerts.count)
                    for idx in 0..<pVerts.count {
                        let v1 = pVerts[idx]
                        let v2 = pVerts[(idx + 1) % pVerts.count]
                        let segSteps = 10
                        for s in 0..<segSteps {
                            let t = Double(s) / Double(segSteps)
                            let ex = v1.x + t * (v2.x - v1.x)
                            let ey = v1.y + t * (v2.y - v1.y)
                            let outX = ex - ccx
                            let outY = ey - ccy
                            let dOut = max(1e-6, hypot(outX, outY))
                            coords.append((ex + rimEps * (outX / dOut), ey + rimEps * (outY / dOut)))
                        }
                    }
                }
            default:
                break
            }
        }
        
        for (xHat, yHat) in coords {
            guard config.geometryConfig.isPointInsideSolid(xHat: xHat, yHat: yHat) else { continue }
            let role = micro.isPeriodic
                ? 0
                : config.geometryConfig.classifyNodeRole(
                    xHat: xHat,
                    yHat: yHat,
                    nx: nx,
                    ny: ny,
                    overrideRules: activeCanvasBoundaryRules,
                    overrideIndenterEnabled: activeCanvasIndenterEnabled
                )
            let pt = toScreen(xHat, yHat)
            let rect = CGRect(x: pt.x - r, y: pt.y - r, width: r * 2, height: r * 2)
            let baseColor: Color
            if micro.mode == .bicrystal || micro.mode == .voronoi || micro.mode == .subgrainNetwork {
                let gid = micro.grainAt(xHat: xHat, yHat: yHat, aspect: physicalAspect).0
                baseColor = grainPaletteColor(gid).opacity(0.90)
            } else {
                baseColor = BlueHour.ice.opacity(0.85)
            }
            let dotColor: Color
            switch role {
            case 1: dotColor = Color(red: 1.0, green: 0.42, blue: 0.42) // Fixed (red)
            case 2: dotColor = Color(red: 0.31, green: 0.85, blue: 0.78) // Driven (cyan)
            case 3, 4: dotColor = Color(red: 0.98, green: 0.72, blue: 0.24) // Roller (yellow)
            default: dotColor = baseColor // Free / Interior
            }
            ctx.fill(Path(ellipseIn: rect), with: .color(dotColor))
            ctx.stroke(Path(ellipseIn: rect), with: .color(BlueHour.abyss.opacity(0.8)), lineWidth: 0.8)
        }
    }
    
    func drawBoundaryArrows(
        ctx: inout GraphicsContext,
        originX: CGFloat,
        originY: CGFloat,
        boxW: CGFloat,
        boxH: CGFloat
    ) {
        // -------------------------------------------------------------
        // CASE 1: FULL 2D PERIODIC BOUNDARY CONDITIONS (PBC)
        // -------------------------------------------------------------
        if config.isEffectivePeriodicPBC {
            let shearSign: CGFloat = (config.mode == .negative) ? -1.0 : 1.0
            let pbcColor = Color(red: 0.45, green: 0.90, blue: 0.62)
            
            // Top Edge: Macroscopic shear vectors pointing right (+X) or left (-X)
            let topY = originY - 14
            for k in 1...6 {
                let t = CGFloat(k) / 7.0
                let x = originX + t * boxW
                let start = CGPoint(x: x - shearSign * 12, y: topY)
                let end = CGPoint(x: x + shearSign * 12, y: topY)
                drawVectorArrow(ctx: &ctx, start: start, end: end, color: pbcColor, lineWidth: 2.2, headLength: 6.5)
            }
            
            // Bottom Edge: Complementary macroscopic shear vectors
            let botY = originY + boxH + 14
            for k in 1...6 {
                let t = CGFloat(k) / 7.0
                let x = originX + t * boxW
                let start = CGPoint(x: x + shearSign * 12, y: botY)
                let end = CGPoint(x: x - shearSign * 12, y: botY)
                drawVectorArrow(ctx: &ctx, start: start, end: end, color: pbcColor.opacity(0.85), lineWidth: 1.8, headLength: 6.0)
            }
            
            // Left & Right Edges: Periodic Torus wrap dashed lines
            var leftWrap = Path()
            leftWrap.move(to: CGPoint(x: originX, y: originY))
            leftWrap.addLine(to: CGPoint(x: originX, y: originY + boxH))
            ctx.stroke(leftWrap, with: .color(pbcColor.opacity(0.7)), style: StrokeStyle(lineWidth: 1.8, dash: [6, 4]))
            
            var rightWrap = Path()
            rightWrap.move(to: CGPoint(x: originX + boxW, y: originY))
            rightWrap.addLine(to: CGPoint(x: originX + boxW, y: originY + boxH))
            ctx.stroke(rightWrap, with: .color(pbcColor.opacity(0.7)), style: StrokeStyle(lineWidth: 1.8, dash: [6, 4]))
            
            // Informative Labels on Boundaries
            ctx.draw(
                Text("Top: Macroscopic Shear \(shearSign > 0 ? "+γ_xy" : "-γ_xy")")
                    .font(.system(size: 9.5, weight: .bold, design: .monospaced))
                    .foregroundColor(pbcColor),
                at: CGPoint(x: originX + boxW * 0.5, y: originY - 26)
            )
            ctx.draw(
                Text("Bottom: Wrap to Top (-γ_xy)")
                    .font(.system(size: 9.5, weight: .bold, design: .monospaced))
                    .foregroundColor(pbcColor.opacity(0.8)),
                at: CGPoint(x: originX + boxW * 0.5, y: originY + boxH + 26)
            )
            return
        }

        // -------------------------------------------------------------
        // CASE 2: SURFACE BOUNDARY CONDITIONS (FINITE SPECIMEN)
        // All markers are attached to the TRUE carved contour (rectangle, disk rim,
        // dogbone shoulders/fillets/waist, polygon edges, cutout rims).
        // -------------------------------------------------------------
        let drivenColor = Color(red: 0.31, green: 0.85, blue: 0.78)
        let fixedColor = Color(red: 1.0, green: 0.42, blue: 0.42)
        let rollerColor = Color(red: 0.98, green: 0.72, blue: 0.24)
        let tractionColor = Color(red: 0.95, green: 0.38, blue: 0.82) // dead-load force arrows (f), distinct from driven u
        let geo = config.geometryConfig
        let nxL = max(2, config.nx)
        let nyL = max(2, config.ny)
        let indenterOn = activeCanvasIndenterEnabled
        let insetEps = 0.6 / Double(max(nxL, nyL))
        
        func scr(_ x: Double, _ y: Double) -> CGPoint {
            CGPoint(x: originX + CGFloat(x) * boxW, y: originY + CGFloat(1.0 - y) * boxH)
        }
        func scrDir(_ dx: Double, _ dy: Double) -> CGPoint {
            // Screen direction (y down) of a normalized vector, accounting for box aspect.
            let sx = CGFloat(dx) * boxW
            let sy = -CGFloat(dy) * boxH
            let len = max(1e-6, hypot(sx, sy))
            return CGPoint(x: sx / len, y: sy / len)
        }
        
        let contour = geo.outerContourSamples(perUnitLength: 140)
        
        /// Contour samples whose (slightly inset) lattice point belongs to `rule.region`.
        func matchedContour(_ rule: BoundaryZoneRuleModel) -> [(x: Double, y: Double, nx: Double, ny: Double)] {
            contour.filter { s in
                let ix = s.x - insetEps * s.nx
                let iy = s.y - insetEps * s.ny
                guard geo.ruleRegionMatches(rule, xHat: ix, yHat: iy, nx: nxL, ny: nyL, indenterActive: indenterOn) else { return false }
                // Keep visual markers on the face that actually looks toward the selected side
                switch rule.region {
                case .top: return s.ny > 0.25
                case .bottom: return s.ny < -0.25
                case .left: return s.nx < -0.25
                case .right: return s.nx > 0.25
                default: return true
                }
            }
        }
        
        /// Evenly sub-samples a list to at most `n` entries (ordered along the contour).
        func pick<T>(_ arr: [T], _ n: Int) -> [T] {
            guard arr.count > n, n > 0 else { return arr }
            return (0..<n).map { arr[Int((Double($0) + 0.5) * Double(arr.count) / Double(n))] }
        }
        
        func drawLabel(_ text: String, at pt: CGPoint, color: Color, anchor: UnitPoint = .center) {
            let resolved = ctx.resolve(
                Text(text)
                    .font(.system(size: 9.5, weight: .bold, design: .monospaced))
                    .foregroundColor(color)
            )
            let sz = resolved.measure(in: CGSize(width: 900, height: 40))
            let w = sz.width + 10, h = sz.height + 4
            let ox = pt.x - anchor.x * w
            let oy = pt.y - anchor.y * h
            let rect = CGRect(x: ox, y: oy, width: w, height: h)
            ctx.fill(Path(roundedRect: rect, cornerRadius: 4), with: .color(BlueHour.abyss.opacity(0.86)))
            ctx.stroke(Path(roundedRect: rect, cornerRadius: 4), with: .color(color.opacity(0.45)), lineWidth: 0.8)
            ctx.draw(resolved, at: CGPoint(x: rect.midX, y: rect.midY))
        }
        
        /// Places a region label just outside the region's centroid, kept clear of the top-left stage badge.
        func labelPoint(for pts: [(x: Double, y: Double, nx: Double, ny: Double)], region: BoundaryRegionSelector) -> (CGPoint, UnitPoint) {
            switch region {
            case .top:
                // Inside the reference box, right-aligned, below the top edge (never collides with the stage capsule)
                return (CGPoint(x: originX + boxW - 6, y: originY + 6), UnitPoint(x: 1.0, y: 0.0))
            case .bottom:
                return (CGPoint(x: originX + boxW * 0.5, y: originY + boxH + 22), .center)
            default:
                guard !pts.isEmpty else { return (CGPoint(x: originX + boxW * 0.5, y: originY + boxH * 0.5), .center) }
                let mx = pts.map(\.x).reduce(0, +) / Double(pts.count)
                let my = pts.map(\.y).reduce(0, +) / Double(pts.count)
                let mnx = pts.map(\.nx).reduce(0, +) / Double(pts.count)
                let mny = pts.map(\.ny).reduce(0, +) / Double(pts.count)
                let p = scr(mx, my)
                let d = scrDir(mnx, mny)
                let anchor: UnitPoint = d.x > 0.4 ? UnitPoint(x: 0.0, y: 0.5) : (d.x < -0.4 ? UnitPoint(x: 1.0, y: 0.5) : .center)
                return (CGPoint(x: p.x + d.x * 30, y: p.y + d.y * 30), anchor)
            }
        }
        
        func regionName(_ r: BoundaryRegionSelector) -> String {
            switch r {
            case .top: return "Top"
            case .bottom: return "Bottom"
            case .left: return "Left"
            case .right: return "Right"
            case .outerPerimeter: return "Outer Rim"
            case .holeSurfaces: return "Hole Rims"
            case .customBox: return "Box"
            }
        }
        
        for rule in activeCanvasBoundaryRules where rule.enabled {
            // ---------------- Custom Box: shaded box + markers on enclosed lattice ----------------
            if rule.region == .customBox {
                let bx = originX + CGFloat(rule.box_x_min) * boxW
                let by = originY + CGFloat(1.0 - rule.box_y_max) * boxH
                let bw = CGFloat(max(0.01, rule.box_x_max - rule.box_x_min)) * boxW
                let bh = CGFloat(max(0.01, rule.box_y_max - rule.box_y_min)) * boxH
                let rect = CGRect(x: bx, y: by, width: bw, height: bh)
                let col: Color
                switch rule.kind {
                case .fixed: col = fixedColor
                case .rollerX, .rollerY: col = rollerColor
                case .free: col = Color.gray
                case .prescribed, .affine: col = drivenColor
                case .traction, .forceGrip: col = tractionColor
                }
                ctx.fill(Path(rect), with: .color(col.opacity(0.12)))
                ctx.stroke(Path(rect), with: .color(col.opacity(0.85)), style: StrokeStyle(lineWidth: 1.5, dash: [4, 3]))
                if rule.kind == .prescribed {
                    let mag = hypot(rule.ux, rule.uy)
                    if mag > 1e-4 {
                        let d = scrDir(rule.ux / mag, rule.uy / mag)
                        let c = CGPoint(x: rect.midX, y: rect.midY)
                        drawVectorArrow(ctx: &ctx, start: CGPoint(x: c.x - d.x * 12, y: c.y - d.y * 12),
                                        end: CGPoint(x: c.x + d.x * 12, y: c.y + d.y * 12), color: drivenColor)
                    }
                }
                drawLabel("Box: \(rule.kind.shortBadge)", at: CGPoint(x: rect.midX, y: rect.minY - 9), color: col)
                continue
            }
            
            // ---------------- Hole surfaces: highlight every enabled cutout rim ----------------
            if rule.region == .holeSurfaces {
                guard rule.kind != .free else { continue }
                let col: Color = rule.kind.isForceControl ? tractionColor
                    : (rule.kind == .fixed ? fixedColor : ((rule.kind == .rollerX || rule.kind == .rollerY) ? rollerColor : drivenColor))
                for cutout in geo.cutouts where cutout.enabled {
                    let cPath = buildCutoutPath(cutout: cutout, originX: originX, originY: originY, boxW: boxW, boxH: boxH)
                    ctx.stroke(cPath, with: .color(col.opacity(0.9)), style: StrokeStyle(lineWidth: 3.0, dash: [5, 3]))
                    if rule.kind == .traction {
                        let noun: String
                        switch rule.traction_mode {
                        case "radial_outward": noun = "f: p = +α"
                        case "radial_inward": noun = "f: p = −α"
                        case "circumferential_shear": noun = "f: τ_θ = α"
                        default: noun = String(format: "f: α·(%.1f, %.1f)", rule.tx, rule.ty)
                        }
                        drawLabel(noun, at: scr(cutout.cx, cutout.cy), color: tractionColor)
                    }
                }
                continue
            }
            
            let pts = matchedContour(rule)
            guard !pts.isEmpty else { continue }
            let rName = regionName(rule.region)
            
            switch rule.kind {
            case .fixed:
                for s in pick(pts, rule.region == .outerPerimeter ? 18 : 7) {
                    let n = scrDir(s.nx, s.ny)
                    drawFixedClampSupport(ctx: &ctx, at: scr(s.x, s.y), tangent: CGPoint(x: -n.y, y: n.x), normalOut: n, color: fixedColor)
                }
                let (lp, an) = labelPoint(for: pts, region: rule.region)
                drawLabel("\(rName) Fixed: u = 0 (Clamped)", at: lp, color: fixedColor, anchor: an)
                
            case .rollerX, .rollerY:
                let freeDir = rule.kind == .rollerX ? CGPoint(x: 1, y: 0) : CGPoint(x: 0, y: 1)
                for s in pick(pts, rule.region == .outerPerimeter ? 16 : 6) {
                    drawRollerSupport(ctx: &ctx, at: scr(s.x, s.y), freeDir: freeDir, normalOut: scrDir(s.nx, s.ny), color: rollerColor)
                }
                if rule.region == .left || rule.region == .right || rule.region == .outerPerimeter {
                    let (lp, an) = labelPoint(for: pts, region: rule.region)
                    drawLabel(rule.kind == .rollerX ? "\(rName) Roller (uy = 0)" : "\(rName) Roller (ux = 0)", at: lp, color: rollerColor, anchor: an)
                }
                
            case .prescribed:
                let mag = hypot(rule.ux, rule.uy)
                guard mag > 1e-4 else { continue }
                let d = scrDir(rule.ux / mag, rule.uy / mag)
                for s in pick(pts, rule.region == .outerPerimeter ? 16 : 6) {
                    let p = scr(s.x, s.y)
                    let n = scrDir(s.nx, s.ny)
                    let start = CGPoint(x: p.x + n.x * 4, y: p.y + n.y * 4)
                    drawVectorArrow(ctx: &ctx, start: start, end: CGPoint(x: start.x + d.x * 20, y: start.y + d.y * 20),
                                    color: drivenColor, lineWidth: 2.2, headLength: 6.5)
                }
                let modeNoun: String
                if abs(rule.ux) > 0.5 && abs(rule.uy) < 0.5 {
                    modeNoun = rule.ux > 0 ? "+ux (Shear)" : "-ux (Reverse Shear)"
                } else if abs(rule.uy) > 0.5 && abs(rule.ux) < 0.5 {
                    modeNoun = rule.uy > 0 ? "+uy (Pull)" : "-uy (Push)"
                } else {
                    modeNoun = String(format: "(%.1f, %.1f)", rule.ux, rule.uy)
                }
                let (lp, an) = labelPoint(for: pts, region: rule.region)
                drawLabel("\(rName) Driven: \(modeNoun)", at: lp, color: drivenColor, anchor: an)
                
            case .affine:
                let mode = rule.affine_mode
                let samples = pick(pts, 28)
                let vecs = samples.map { geo.affineDisplacement(mode: mode, region: rule.region, xHat: $0.x, yHat: $0.y) }
                let maxMag = max(1e-9, vecs.map { hypot($0.ux, $0.uy) }.max() ?? 1.0)
                for (s, v) in zip(samples, vecs) {
                    let m = hypot(v.ux, v.uy)
                    let p = scr(s.x, s.y)
                    guard m > 0.04 * maxMag else {
                        ctx.fill(Path(ellipseIn: CGRect(x: p.x - 2, y: p.y - 2, width: 4, height: 4)), with: .color(drivenColor))
                        continue
                    }
                    let d = scrDir(v.ux / m, v.uy / m)
                    let len = 7.0 + 17.0 * CGFloat(m / maxMag)
                    let inward = (d.x * scrDir(s.nx, s.ny).x + d.y * scrDir(s.nx, s.ny).y) < -0.3
                    // Inward (pushing) vectors end ON the rim; outward/tangential vectors start on it.
                    let start = inward ? CGPoint(x: p.x - d.x * len, y: p.y - d.y * len) : p
                    let end = inward ? p : CGPoint(x: p.x + d.x * len, y: p.y + d.y * len)
                    drawVectorArrow(ctx: &ctx, start: start, end: end, color: drivenColor, lineWidth: 1.9, headLength: 5.5)
                }
                if rule.region == .outerPerimeter {
                    let outerPath = buildOuterDomainPath(originX: originX, originY: originY, boxW: boxW, boxH: boxH)
                    ctx.stroke(outerPath, with: .color(drivenColor.opacity(0.75)), style: StrokeStyle(lineWidth: 1.8, dash: [6, 4]))
                }
                let title: String
                switch mode {
                case "biaxial", "radial_outward": title = "Outer Rim Driven: Radial Outward Pull  u = +α·(X − X_c)"
                case "radial_inward", "biaxial_compression": title = "Outer Rim Driven: Radial Inward Push  u = −α·(X − X_c)"
                case "pure_shear": title = "Outer Rim Driven: Pure Shear  ux = +α·Δx, uy = −α·Δy"
                case "circumferential_shear", "torsion": title = "Outer Rim Driven: Circumferential Torsion  u_θ = +α·r"
                case "bending_finite": title = "\(rName): Pure Bending (Finite Arc)"
                case "bending": title = "\(rName): Pure Bending (Small-Strain)"
                case "k_field_mode1": title = "\(rName): LEFM Mode I K-Field"
                case "k_field_mode2": title = "\(rName): LEFM Mode II K-Field"
                case "combined_shear_normal": title = "\(rName): Combined Shear + Normal"
                case "uniaxial_y": title = "Outer Rim Driven: Uniaxial Y  uy = α·(y − y_min)"
                case "uniaxial_x": title = "Outer Rim Driven: Uniaxial X  ux = α·(x − x_min)"
                case "simple_shear_y": title = "Outer Rim Driven: Simple Shear Y  uy = α·(x − x_min)"
                default: title = "Outer Rim Driven: Simple Shear X  ux = α·(y − y_min)"
                }
                if rule.region == .outerPerimeter {
                    drawLabel(title, at: CGPoint(x: originX + boxW * 0.5, y: originY + boxH + 24), color: drivenColor)
                } else {
                    let (lp, an) = labelPoint(for: pts, region: rule.region)
                    drawLabel(title, at: lp, color: drivenColor, anchor: an)
                }
                
            case .free:
                if rule.region == .left || rule.region == .right {
                    let (lp, an) = labelPoint(for: pts, region: rule.region)
                    drawLabel("Free Surface", at: lp, color: BlueHour.mist.opacity(0.9), anchor: an)
                }

            case .traction:
                // Dead-load force arrows f on the contour (the atoms stay free)
                if rule.traction_mode == "bending_moment" {
                    for s in pick(pts, rule.region == .outerPerimeter ? 18 : 9) {
                        let yRel = 2.0 * (s.y - 0.5)
                        if abs(yRel) < 0.08 { continue }
                        let p = scr(s.x, s.y)
                        let n = scrDir(s.nx, s.ny)
                        let d = scrDir(-yRel * s.nx, 0.0)
                        let mag = CGFloat(min(1.0, abs(yRel))) * 22.0
                        let pushing = (d.x * n.x + d.y * n.y) < -0.3
                        let start = pushing ? CGPoint(x: p.x - d.x * mag, y: p.y - d.y * mag) : CGPoint(x: p.x + n.x * 3, y: p.y + n.y * 3)
                        let end = pushing ? p : CGPoint(x: start.x + d.x * mag, y: start.y + d.y * mag)
                        drawVectorArrow(ctx: &ctx, start: start, end: end, color: tractionColor, lineWidth: 2.0, headLength: 5.5)
                    }
                    let (lp, an) = labelPoint(for: pts, region: rule.region)
                    drawLabel("\(rName) Dead Load: Bending Moment M(α)", at: lp, color: tractionColor, anchor: an)
                    continue
                }
                let cartMag = hypot(rule.tx, rule.ty)
                if rule.traction_mode == "cartesian" && cartMag < 1e-9 { continue }
                for s in pick(pts, rule.region == .outerPerimeter ? 18 : 7) {
                    let p = scr(s.x, s.y)
                    let n = scrDir(s.nx, s.ny)
                    let d: CGPoint
                    switch rule.traction_mode {
                    case "radial_outward": d = n
                    case "radial_inward": d = CGPoint(x: -n.x, y: -n.y)
                    case "circumferential_shear": d = scrDir(-s.ny, s.nx)
                    default: d = scrDir(rule.tx / cartMag, rule.ty / cartMag)
                    }
                    let pushing = (d.x * n.x + d.y * n.y) < -0.3
                    // Pushing forces end ON the surface; pulling / tangential forces start on it.
                    let start = pushing ? CGPoint(x: p.x - d.x * 18, y: p.y - d.y * 18) : CGPoint(x: p.x + n.x * 3, y: p.y + n.y * 3)
                    let end = pushing ? p : CGPoint(x: start.x + d.x * 18, y: start.y + d.y * 18)
                    drawVectorArrow(ctx: &ctx, start: start, end: end, color: tractionColor, lineWidth: 2.0, headLength: 6.0)
                }
                let noun: String
                switch rule.traction_mode {
                case "radial_outward": noun = "Pressure Pull t = +α·n"
                case "radial_inward": noun = "Pressure Push t = −α·n"
                case "circumferential_shear": noun = "Rim Shear t = α·θ̂"
                default: noun = String(format: "t = α·(%.2g, %.2g)", rule.tx, rule.ty)
                }
                let (lp, an) = labelPoint(for: pts, region: rule.region)
                drawLabel("\(rName) Dead Load f: \(noun)", at: lp, color: tractionColor, anchor: an)

            case .forceGrip:
                // Rigid grip bar along the contour plus the total-force arrow at its middle
                let mag = hypot(rule.tx, rule.ty)
                let ordered = pts.sorted { ($0.x + $0.y) < ($1.x + $1.y) }
                if let first = ordered.first, let last = ordered.last {
                    var bar = Path()
                    bar.move(to: scr(first.x, first.y))
                    bar.addLine(to: scr(last.x, last.y))
                    ctx.stroke(bar, with: .color(tractionColor.opacity(0.9)), style: StrokeStyle(lineWidth: 4.0, lineCap: .round))
                }
                if mag > 1e-9, let mid = ordered.dropFirst(ordered.count / 2).first {
                    let p = scr(mid.x, mid.y)
                    let n = scrDir(mid.nx, mid.ny)
                    let d = scrDir(rule.tx / mag, rule.ty / mag)
                    let start = CGPoint(x: p.x + n.x * 5, y: p.y + n.y * 5)
                    drawVectorArrow(ctx: &ctx, start: start, end: CGPoint(x: start.x + d.x * 30, y: start.y + d.y * 30),
                                    color: tractionColor, lineWidth: 3.0, headLength: 8.0)
                }
                let (lp, an) = labelPoint(for: pts, region: rule.region)
                drawLabel(String(format: "\(rName) Force Grip: F = α·(%.2g, %.2g)·L", rule.tx, rule.ty), at: lp, color: tractionColor, anchor: an)
            }
        }
    }
    
    // MARK: - Drag Gesture Logic
    func handleCanvasDragChanged(
        startLocation: CGPoint,
        currentLocation: CGPoint,
        toScreen: (Double, Double) -> CGPoint,
        toNormalized: (CGPoint) -> (Double, Double),
        boxW: CGFloat,
        boxH: CGFloat
    ) {
        if case .none = activeDragMode {
            // Hit-test Bicrystal GB center handle, Voronoi grain seeds, or Periodic Dislocation cores
            let micro = config.geometryConfig.microstructure
            if micro.mode == .bicrystal {
                let gbPt = toScreen(micro.gb_cx, micro.gb_cy)
                if hypot(startLocation.x - gbPt.x, startLocation.y - gbPt.y) < 16 {
                    activeDragMode = .moveBicrystalGB
                }
            } else if micro.mode == .voronoi {
                for (sIdx, s) in micro.seeds.enumerated() {
                    let sPt = toScreen(s.cx, s.cy)
                    if hypot(startLocation.x - sPt.x, startLocation.y - sPt.y) < 16 {
                        activeDragMode = .moveVoronoiSeed(sIdx)
                        break
                    }
                }
            } else if micro.mode == .periodicDislocations {
                let ny = max(4, config.ny)
                for (dIdx, d) in micro.dislocations.enumerated() where d.enabled {
                    let yFrac = (Double(d.glide_plane_row) + 0.5) / Double(ny - 1)
                    let dPt = toScreen(d.x_frac, yFrac)
                    if hypot(startLocation.x - dPt.x, startLocation.y - dPt.y) < 18 {
                        activeDragMode = .moveDislocationCore(dIdx)
                        break
                    }
                }
            }

            // Hit-test outer polygon vertices
            if case .none = activeDragMode, config.geometryConfig.outer_shape == .polygon {
                for (idx, v) in config.geometryConfig.outer_polygon.enumerated() {
                    let p = toScreen(v.x, v.y)
                    if hypot(startLocation.x - p.x, startLocation.y - p.y) < 14 {
                        activeDragMode = .outerPolygonVertex(idx)
                        break
                    }
                }
            }
            
            // Hit-test cutout handles
            if case .none = activeDragMode {
                for cutout in config.geometryConfig.cutouts where cutout.enabled {
                    switch cutout.type {
                    case .circle, .ellipse, .rectangle, .edgeNotch:
                        let centerPt: CGPoint
                        if cutout.type == .edgeNotch {
                            if cutout.notch_edge == "left" { centerPt = toScreen(0.0, cutout.cy) }
                            else if cutout.notch_edge == "right" { centerPt = toScreen(1.0, cutout.cy) }
                            else if cutout.notch_edge == "bottom" { centerPt = toScreen(cutout.cx, 0.0) }
                            else { centerPt = toScreen(cutout.cx, 1.0) }
                        } else {
                            centerPt = toScreen(cutout.cx, cutout.cy)
                        }
                        let rimPt: CGPoint
                        if cutout.type == .circle {
                            let rPx = CGFloat(cutout.rx) * min(boxW, boxH)
                            rimPt = CGPoint(x: centerPt.x + rPx, y: centerPt.y)
                        } else if cutout.type == .edgeNotch {
                            if cutout.notch_edge == "left" { rimPt = toScreen(cutout.rx, cutout.cy) }
                            else if cutout.notch_edge == "right" { rimPt = toScreen(1.0 - cutout.rx, cutout.cy) }
                            else if cutout.notch_edge == "bottom" { rimPt = toScreen(cutout.cx, cutout.rx) }
                            else { rimPt = toScreen(cutout.cx, 1.0 - cutout.rx) }
                        } else {
                            rimPt = toScreen(min(1.0, cutout.cx + cutout.rx), min(1.0, cutout.cy + cutout.ry))
                        }
                        if hypot(startLocation.x - rimPt.x, startLocation.y - rimPt.y) < 15 {
                            selectedCutoutID = cutout.id
                            dragStartCutout = cutout
                            activeDragMode = .resizeRadius(cutout.id)
                            break
                        }
                        if hypot(startLocation.x - centerPt.x, startLocation.y - centerPt.y) < 22 {
                            selectedCutoutID = cutout.id
                            dragStartCutout = cutout
                            activeDragMode = .moveCenter(cutout.id)
                            break
                        }
                    case .preCrack:
                        let p1 = toScreen(cutout.x1, cutout.y1)
                        let p2 = toScreen(cutout.x2, cutout.y2)
                        if hypot(startLocation.x - p1.x, startLocation.y - p1.y) < 16 {
                            selectedCutoutID = cutout.id
                            activeDragMode = .crackStart(cutout.id)
                            break
                        }
                        if hypot(startLocation.x - p2.x, startLocation.y - p2.y) < 16 {
                            selectedCutoutID = cutout.id
                            activeDragMode = .crackEnd(cutout.id)
                            break
                        }
                    case .polygon:
                        var matchedVertex = false
                        for (vIdx, v) in cutout.vertices.enumerated() {
                            let p = toScreen(v.x, v.y)
                            if hypot(startLocation.x - p.x, startLocation.y - p.y) < 14 {
                                selectedCutoutID = cutout.id
                                activeDragMode = .polygonVertex(cutout.id, vIdx)
                                matchedVertex = true
                                break
                            }
                        }
                        if matchedVertex { break }
                        if !cutout.vertices.isEmpty {
                            let cx = cutout.vertices.map(\.x).reduce(0.0, +) / Double(cutout.vertices.count)
                            let cy = cutout.vertices.map(\.y).reduce(0.0, +) / Double(cutout.vertices.count)
                            let centerPt = toScreen(cx, cy)
                            if hypot(startLocation.x - centerPt.x, startLocation.y - centerPt.y) < 20 {
                                selectedCutoutID = cutout.id
                                dragStartCutout = cutout
                                let (sxh, syh) = toNormalized(startLocation)
                                activeDragMode = .movePolygon(cutout.id, sxh, syh)
                                break
                            }
                        }
                    }
                }
            }
        }
        
        let (xh, yh) = toNormalized(currentLocation)
        switch activeDragMode {
        case .none:
            break
        case .moveBicrystalGB:
            config.geometryConfig.microstructure.gb_cx = (round(xh * 200) / 200)
            config.geometryConfig.microstructure.gb_cy = (round(yh * 200) / 200)
        case .moveVoronoiSeed(let sIdx):
            if sIdx >= 0 && sIdx < config.geometryConfig.microstructure.seeds.count {
                if config.geometryConfig.microstructure.isPeriodicVoronoi {
                    config.geometryConfig.microstructure.seeds[sIdx].cx = MacroscopicGeometryConfigModel.wrapUnit(round(xh * 200) / 200)
                    config.geometryConfig.microstructure.seeds[sIdx].cy = MacroscopicGeometryConfigModel.wrapUnit(round(yh * 200) / 200)
                } else {
                    let clamped = config.geometryConfig.clampSeedToSolid(xHat: round(xh * 200) / 200, yHat: round(yh * 200) / 200)
                    config.geometryConfig.microstructure.seeds[sIdx].cx = clamped.x
                    config.geometryConfig.microstructure.seeds[sIdx].cy = clamped.y
                }
            }
        case .moveDislocationCore(let dIdx):
            if dIdx >= 0 && dIdx < config.geometryConfig.microstructure.dislocations.count {
                config.geometryConfig.microstructure.dislocations[dIdx].x_frac = min(0.95, max(0.05, round(xh * 100) / 100.0))
                let ny = max(4, config.ny)
                let targetRow = Int(round(yh * Double(ny - 1) - 0.5))
                config.geometryConfig.microstructure.dislocations[dIdx].glide_plane_row = min(ny - 3, max(2, targetRow))
            }
        case .outerPolygonVertex(let idx):
            if idx < config.geometryConfig.outer_polygon.count {
                config.geometryConfig.outer_polygon[idx].x = xh
                config.geometryConfig.outer_polygon[idx].y = yh
            }
        case .moveCenter(let id):
            if let idx = config.geometryConfig.cutouts.firstIndex(where: { $0.id == id }) {
                config.geometryConfig.cutouts[idx].cx = (round(xh * 200) / 200)
                config.geometryConfig.cutouts[idx].cy = (round(yh * 200) / 200)
            }
        case .resizeRadius(let id):
            if let idx = config.geometryConfig.cutouts.firstIndex(where: { $0.id == id }) {
                let c = config.geometryConfig.cutouts[idx]
                if c.type == .circle {
                    let r = max(0.03, min(0.46, hypot(xh - c.cx, yh - c.cy)))
                    config.geometryConfig.cutouts[idx].rx = (round(r * 200) / 200)
                    config.geometryConfig.cutouts[idx].ry = config.geometryConfig.cutouts[idx].rx
                } else if c.type == .edgeNotch {
                    if c.notch_edge == "left" { config.geometryConfig.cutouts[idx].rx = max(0.03, min(0.45, xh)) }
                    else if c.notch_edge == "right" { config.geometryConfig.cutouts[idx].rx = max(0.03, min(0.45, 1.0 - xh)) }
                    else if c.notch_edge == "bottom" { config.geometryConfig.cutouts[idx].rx = max(0.03, min(0.45, yh)) }
                    else { config.geometryConfig.cutouts[idx].rx = max(0.03, min(0.45, 1.0 - yh)) }
                } else {
                    config.geometryConfig.cutouts[idx].rx = max(0.03, min(0.46, abs(xh - c.cx)))
                    config.geometryConfig.cutouts[idx].ry = max(0.03, min(0.46, abs(yh - c.cy)))
                }
            }
        case .crackStart(let id):
            if let idx = config.geometryConfig.cutouts.firstIndex(where: { $0.id == id }) {
                config.geometryConfig.cutouts[idx].x1 = xh
                config.geometryConfig.cutouts[idx].y1 = yh
            }
        case .crackEnd(let id):
            if let idx = config.geometryConfig.cutouts.firstIndex(where: { $0.id == id }) {
                config.geometryConfig.cutouts[idx].x2 = xh
                config.geometryConfig.cutouts[idx].y2 = yh
            }
        case .polygonVertex(let id, let vIdx):
            if let idx = config.geometryConfig.cutouts.firstIndex(where: { $0.id == id }),
               vIdx < config.geometryConfig.cutouts[idx].vertices.count {
                config.geometryConfig.cutouts[idx].vertices[vIdx].x = xh
                config.geometryConfig.cutouts[idx].vertices[vIdx].y = yh
            }
        case .movePolygon(let id, let startXH, let startYH):
            if let idx = config.geometryConfig.cutouts.firstIndex(where: { $0.id == id }),
               let orig = dragStartCutout, !orig.vertices.isEmpty {
                var dx = xh - startXH
                var dy = yh - startYH
                let minX = orig.vertices.map(\.x).min() ?? 0.0
                let maxX = orig.vertices.map(\.x).max() ?? 1.0
                let minY = orig.vertices.map(\.y).min() ?? 0.0
                let maxY = orig.vertices.map(\.y).max() ?? 1.0
                dx = max(-minX, min(1.0 - maxX, dx))
                dy = max(-minY, min(1.0 - maxY, dy))
                for k in 0..<orig.vertices.count {
                    config.geometryConfig.cutouts[idx].vertices[k].x = (round((orig.vertices[k].x + dx) * 200) / 200)
                    config.geometryConfig.cutouts[idx].vertices[k].y = (round((orig.vertices[k].y + dy) * 200) / 200)
                }
                let verts = config.geometryConfig.cutouts[idx].vertices
                config.geometryConfig.cutouts[idx].cx = verts.map(\.x).reduce(0.0, +) / Double(verts.count)
                config.geometryConfig.cutouts[idx].cy = verts.map(\.y).reduce(0.0, +) / Double(verts.count)
            }
        }
    }
    

    struct CanvasLatticeSite {
        var xPhys: Double
        var yPhys: Double
        var gid: Int
        var thetaDeg: Double
        var isMergedSeam: Bool = false
        var isOverhang: Bool = false
    }


    func drawDiscreteLatticeSitesPreview(
        ctx: inout GraphicsContext,
        toScreen: (Double, Double) -> CGPoint,
        boxW: CGFloat,
        boxH: CGFloat
    ) {
        let stepStride = max(1, Int(ceil(Double(max(config.nx, config.ny)) / 350.0)))
        let isTri = (config.latticeSymmetry == .triangular)
        let dotR: CGFloat = max(0.85, min(4.2, min(boxW, boxH) / CGFloat(max(config.nx, config.ny) / stepStride) * 0.30))
        let sqrt3 = sqrt(3.0)
        let a0 = 1.0
        let Lx = max(1e-4, Double(config.nx) * a0)
        let Ly = max(1e-4, isTri ? (Double(config.ny) * a0 * sqrt3 * 0.5) : (Double(config.ny) * a0))
        let scaleStep = Double(stepStride)
        let aCanvas = scaleStep * a0
        let dMinGrid = isTri ? (aCanvas * sqrt3 * 0.5) : aCanvas
        let rBox = hypot(Lx, Ly)
        let nSpan = Int(ceil(rBox / dMinGrid)) + 4
        let micro = config.geometryConfig.microstructure

        var rawSites: [CanvasLatticeSite] = []
        rawSites.reserveCapacity(6400)

        func appendGrainLattice(gid: Int, thetaDeg: Double, originXHat: Double, originYHat: Double, pred: (Double, Double) -> Bool) {
            let snappedDeg = snapNearCSLAngle(thetaDeg)
            let thetaRad = snappedDeg * .pi / 180.0
            let cosT = cos(thetaRad), sinT = sin(thetaRad)
            let a1X = aCanvas * cosT
            let a1Y = aCanvas * sinT
            let a2X = isTri ? (aCanvas * (0.5 * cosT - 0.5 * sqrt3 * sinT)) : (-aCanvas * sinT)
            let a2Y = isTri ? (aCanvas * (0.5 * sinT + 0.5 * sqrt3 * cosT)) : (aCanvas * cosT)
            let ox = originXHat * Lx
            let oy = originYHat * Ly
            let boundTol = 1e-4 * aCanvas

            for i in -nSpan...nSpan {
                for j in -nSpan...nSpan {
                    let rx = ox + Double(i) * a1X + Double(j) * a2X
                    let ry = oy + Double(i) * a1Y + Double(j) * a2Y
                    guard rx >= -boundTol && rx <= Lx + boundTol && ry >= -boundTol && ry <= Ly + boundTol else { continue }
                    let xHat = min(1.0, max(0.0, rx / Lx))
                    let yHat = min(1.0, max(0.0, ry / Ly))
                    guard pred(xHat, yHat) else { continue }
                    guard config.geometryConfig.isPointInsideSolid(xHat: xHat, yHat: yHat) else { continue }
                    rawSites.append(CanvasLatticeSite(xPhys: xHat * Lx, yPhys: yHat * Ly, gid: gid, thetaDeg: snappedDeg))
                }
            }
        }

        switch micro.mode {
        case .singleCrystal:
            let theta = config.useRotation ? config.rotationAngle : 0.0
            appendGrainLattice(gid: 0, thetaDeg: theta, originXHat: 0.5, originYHat: 0.5) { _, _ in true }
        case .bicrystal:
            let phi = micro.gb_angle_deg * .pi / 180.0
            let nx = cos(phi), ny = sin(phi)
            let tx = -ny, ty = nx
            let deltaPar = (micro.auto_scan_gb_shift ? 0.0 : micro.gb_tangential_shift_a0) * aCanvas
            let x0 = micro.gb_cx * Lx
            let y0 = micro.gb_cy * Ly
            let cslBand = 0.02 * aCanvas
            let dMinCanvas = max(0.15, min(0.98, micro.min_seam_distance_a0)) * aCanvas
            let captureBand = (micro.seam_resolution == .mergeMidpoint)
                ? max(cslBand, 0.5 * dMinCanvas)
                : cslBand
            let ox0 = (x0 - 0.5 * deltaPar * tx) / Lx
            let oy0 = (y0 - 0.5 * deltaPar * ty) / Ly
            let ox1 = (x0 + 0.5 * deltaPar * tx) / Lx
            let oy1 = (y0 + 0.5 * deltaPar * ty) / Ly
            appendGrainLattice(gid: 0, thetaDeg: micro.theta1_deg, originXHat: ox0, originYHat: oy0) { x, y in
                ((x * Lx - x0) * nx + (y * Ly - y0) * ny) <= captureBand
            }
            appendGrainLattice(gid: 1, thetaDeg: micro.theta2_deg, originXHat: ox1, originYHat: oy1) { x, y in
                ((x * Lx - x0) * nx + (y * Ly - y0) * ny) >= -captureBand
            }
            for idx in rawSites.indices {
                let dist = (rawSites[idx].xPhys - x0) * nx + (rawSites[idx].yPhys - y0) * ny
                rawSites[idx].isOverhang = (rawSites[idx].gid == 0) ? (dist > cslBand) : (dist < -cslBand)
            }
        case .voronoi:
            if micro.isPeriodicVoronoi {
                // Mirrors the C++ periodic generator: each grain is one lattice anchored at its seed, built over the
                // seed-centred half-period box (nearest-image ownership) and folded into [0, Lx) x [0, Ly)
                let voronoiTieEps = 1e-10 * aCanvas * aCanvas
                let seedsP = micro.seeds
                let halfX = 0.5 * Lx, halfY = 0.5 * Ly
                let nSpanP = Int(ceil(hypot(halfX, halfY) / dMinGrid)) + 4
                for (k, sd) in seedsP.enumerated() {
                    let thetaRad = sd.theta_deg * .pi / 180.0
                    let cosT = cos(thetaRad), sinT = sin(thetaRad)
                    let a1X = aCanvas * cosT, a1Y = aCanvas * sinT
                    let a2X = isTri ? (aCanvas * (0.5 * cosT - 0.5 * sqrt3 * sinT)) : (-aCanvas * sinT)
                    let a2Y = isTri ? (aCanvas * (0.5 * sinT + 0.5 * sqrt3 * cosT)) : (aCanvas * cosT)
                    let sx = sd.cx * Lx, sy = sd.cy * Ly
                    for i in -nSpanP...nSpanP {
                        for j in -nSpanP...nSpanP {
                            let rx = Double(i) * a1X + Double(j) * a2X
                            let ry = Double(i) * a1Y + Double(j) * a2Y
                            if rx < -halfX || rx >= halfX || ry < -halfY || ry >= halfY { continue }
                            let dK = rx * rx + ry * ry
                            var px = sx + rx, py = sy + ry
                            var own = true
                            for (q, sq) in seedsP.enumerated() where q != k {
                                var dx = px - sq.cx * Lx, dy = py - sq.cy * Ly
                                dx -= Lx * (dx / Lx).rounded()
                                dy -= Ly * (dy / Ly).rounded()
                                let dQ = dx * dx + dy * dy
                                if dQ < dK - voronoiTieEps || (abs(dQ - dK) <= voronoiTieEps && q < k) { own = false; break }
                            }
                            guard own else { continue }
                            px -= Lx * floor(px / Lx)
                            py -= Ly * floor(py / Ly)
                            rawSites.append(CanvasLatticeSite(xPhys: px, yPhys: py, gid: k, thetaDeg: sd.theta_deg))
                        }
                    }
                }
            } else {
                for (k, s) in micro.seeds.enumerated() {
                    appendGrainLattice(gid: k, thetaDeg: s.theta_deg, originXHat: s.cx, originYHat: s.cy) { x, y in
                        micro.grainAt(xHat: x, yHat: y, aspect: Lx / Ly).0 == k
                    }
                }
            }
        case .subgrainNetwork:
            let fx = min(0.45, max(0.06, micro.subgrain_frame_frac_x))
            let fy = min(0.45, max(0.06, micro.subgrain_frame_frac_y))
            let x0 = 0.5 * fx, x1 = 1.0 - 0.5 * fx
            let y0 = 0.5 * fy, y1 = 1.0 - 0.5 * fy
            let thCSL = isTri ? 13.9 : 11.31
            let th1 = micro.subgrain_with_hagb ? -thCSL : thCSL
            let th2 = thCSL
            let nxH = max(1, micro.subgrain_hex_nx)
            let nyH = max(1, micro.subgrain_hex_ny)
            let dxC = (x1 - x0) / Double(nxH)
            let dyC = (y1 - y0) / Double(nyH)
            var centers: [(Double, Double)] = []
            for r in 0..<nyH {
                let cy = y0 + (Double(r) + 0.5) * dyC
                let stagger = (nyH > 1 && nxH > 1) ? ((r % 2 == 1) ? 0.20 * dxC : -0.20 * dxC) : 0.0
                for c in 0..<nxH {
                    centers.append((x0 + (Double(c) + 0.5) * dxC + stagger, cy))
                }
            }
            appendGrainLattice(gid: 0, thetaDeg: th1, originXHat: 0.5, originYHat: 0.5) { x, _ in
                x < x0 || x >= x1
            }
            appendGrainLattice(gid: 1, thetaDeg: th2, originXHat: 0.5, originYHat: 0.5) { x, y in
                x >= x0 && x < x1 && (y < y0 || y >= y1)
            }
            for s in 0..<centers.count {
                let (cx, cy) = centers[s]
                let thOff = Double((s * 7 + micro.random_seed) % 11 - 5) / 5.0 * micro.subgrain_misorientation_deg
                appendGrainLattice(gid: 2 + s, thetaDeg: th2 + thOff, originXHat: cx, originYHat: cy) { x, y in
                    guard x >= x0 && x < x1 && y >= y0 && y < y1 else { return false }
                    var best = 0
                    var bestD2 = Double.infinity
                    for k in 0..<centers.count {
                        let ddx = (x - centers[k].0) * Lx
                        let ddy = (y - centers[k].1) * Ly
                        let d2 = ddx * ddx + ddy * ddy
                        if d2 < bestD2 { bestD2 = d2; best = k }
                    }
                    return best == s
                }
            }
        case .periodicDislocations:
            let ny = config.ny
            let nx = config.nx
            let hy = isTri ? (a0 * sqrt3 * 0.5) : a0
            let activeDislocs = micro.dislocations.filter(\.enabled)
            let rc2 = pow(max(0.4, micro.dislocation_core_radius_a0 * a0), 2)
            let nu = 0.30
            let pStride = max(1, Int(ceil(sqrt(Double(nx * ny) / 9000.0))))

            for j in stride(from: 0, to: ny, by: pStride) {
                var nStrip = 0
                for d in activeDislocs where d.glide_plane_row < j {
                    nStrip += d.burgers_sign
                }
                let Nj = max(2, nx + nStrip)
                let rowStagger = isTri ? (0.5 * Double(j % 2)) : 0.0
                let y0 = Double(j) * hy

                for i in stride(from: 0, to: Nj, by: pStride) {
                    var x0 = (Double(i) + 0.5 + rowStagger) * (Lx / Double(Nj))
                    x0 = fmod(x0, Lx)
                    if x0 < 0 { x0 += Lx }

                    var ux = 0.0
                    var uy = 0.0

                    for d in activeDislocs {
                        let yk = (Double(d.glide_plane_row) + 0.5) * hy
                        let xk = d.x_frac * Lx
                        let bk = Double(d.burgers_sign) * a0

                        var xi = x0 - xk
                        while xi < -0.5 * Lx { xi += Lx }
                        while xi >= 0.5 * Lx { xi -= Lx }
                        var eta = y0 - yk
                        while eta < -0.5 * Ly { eta += Ly }
                        while eta >= 0.5 * Ly { eta -= Ly }
                        let r2 = xi * xi + eta * eta + rc2

                        let sgnEta = eta >= 0 ? 1.0 : -1.0
                        let thetaK = atan2(eta, xi)
                        let thetaCentered = thetaK - sgnEta * (.pi / 2.0)
                        let termX = (bk / (2.0 * .pi)) * (thetaCentered + (xi * eta) / (2.0 * (1.0 - nu) * r2))
                        let termY = -(bk / (2.0 * .pi)) * (((1.0 - 2.0 * nu) / (4.0 * (1.0 - nu))) * log(r2) + (xi * xi - eta * eta) / (4.0 * (1.0 - nu) * r2))
                        let closureTilt = -sgnEta * (bk / (2.0 * Lx)) * xi

                        ux += termX + closureTilt
                        uy += termY
                    }

                    let xFinal = x0 + ux
                    var yFinal = fmod(y0 + uy, Ly)
                    if yFinal < 0 { yFinal += Ly }
                    let xHat = min(1.0, max(0.0, xFinal / Lx))
                    let yHat = min(1.0, max(0.0, yFinal / Ly))
                    if config.geometryConfig.isPointInsideSolid(xHat: xHat, yHat: yHat) {
                        rawSites.append(CanvasLatticeSite(xPhys: xHat * Lx, yPhys: yHat * Ly, gid: 0, thetaDeg: 0.0))
                    }
                }
            }
        }

        // Apply live Seam Overlap Filter using fast 2D spatial grid (O(N) on UI thread)
        var filteredSites = rawSites
        if (micro.mode == .bicrystal || micro.mode == .voronoi || micro.mode == .subgrainNetwork) && filteredSites.count > 1 {
            let dMinPhys = max(0.15, min(0.98, micro.min_seam_distance_a0)) * aCanvas
            let dMinSq = dMinPhys * dMinPhys
            let dSameSafeSq = pow(min(dMinPhys, 0.68 * aCanvas), 2)
            let n = filteredSites.count
            var removed = [Bool](repeating: false, count: n)

            let cellH = max(1e-3, 2.5 * aCanvas)
            // Periodic Voronoi: wrapping hash grid + nearest-image separations (mirrors the C++ seam filter)
            let periodicSeams = micro.isPeriodicVoronoi || micro.mode == .subgrainNetwork
            let gNx = periodicSeams ? max(1, Int(floor(Lx / cellH))) : max(1, Int(ceil(Lx / cellH)) + 3)
            let gNy = periodicSeams ? max(1, Int(floor(Ly / cellH))) : max(1, Int(ceil(Ly / cellH)) + 3)
            let invCellX = periodicSeams ? Double(gNx) / Lx : 1.0 / cellH
            let invCellY = periodicSeams ? Double(gNy) / Ly : 1.0 / cellH
            var buckets = [[Int]](repeating: [], count: gNx * gNy)

            @inline(__always)
            func cellCoord(_ x: Double, _ y: Double) -> (Int, Int) {
                if periodicSeams {
                    var ix = Int(floor(x * invCellX)) % gNx
                    var iy = Int(floor(y * invCellY)) % gNy
                    if ix < 0 { ix += gNx }
                    if iy < 0 { iy += gNy }
                    return (ix, iy)
                }
                let ix = min(gNx - 1, max(0, Int(floor(x * invCellX)) + 1))
                let iy = min(gNy - 1, max(0, Int(floor(y * invCellY)) + 1))
                return (ix, iy)
            }

            /// Distinct neighbouring bucket indices of (ix, iy), wrapped when periodic
            func neighbourBuckets(_ ix: Int, _ iy: Int) -> [Int] {
                var out: [Int] = []
                out.reserveCapacity(9)
                for dy in -1...1 {
                    var cy = iy + dy
                    if periodicSeams { cy = (cy + gNy) % gNy } else if cy < 0 || cy >= gNy { continue }
                    for dx in -1...1 {
                        var cx = ix + dx
                        if periodicSeams { cx = (cx + gNx) % gNx } else if cx < 0 || cx >= gNx { continue }
                        let b = cy * gNx + cx
                        if !out.contains(b) { out.append(b) }
                    }
                }
                return out
            }

            /// Separation (dx, dy) from a to b, nearest periodic image when periodic
            @inline(__always)
            func sep(_ ax: Double, _ ay: Double, _ bx: Double, _ by: Double) -> (Double, Double) {
                var dx = bx - ax, dy = by - ay
                if periodicSeams {
                    dx -= Lx * (dx / Lx).rounded()
                    dy -= Ly * (dy / Ly).rounded()
                }
                return (dx, dy)
            }

            for i in 0..<n {
                let (ix, iy) = cellCoord(filteredSites[i].xPhys, filteredSites[i].yPhys)
                buckets[iy * gNx + ix].append(i)
            }

            var primaryPairs: [(Int, Int, Double)] = []
            var deadzonePairs: [(Int, Int, Double)] = []
            for i in 0..<n {
                let xi = filteredSites[i].xPhys, yi = filteredSites[i].yPhys
                let gi = filteredSites[i].gid
                let (ix, iy) = cellCoord(xi, yi)
                for b in neighbourBuckets(ix, iy) {
                    for j in buckets[b] where j > i {
                        if filteredSites[j].gid == gi { continue }
                        let (ddx, ddy) = sep(xi, yi, filteredSites[j].xPhys, filteredSites[j].yPhys)
                        let d2 = ddx * ddx + ddy * ddy
                        if d2 < dMinSq {
                            if !filteredSites[i].isOverhang && !filteredSites[j].isOverhang {
                                primaryPairs.append((i, j, d2))
                            } else if filteredSites[i].isOverhang && filteredSites[j].isOverhang {
                                deadzonePairs.append((i, j, d2))
                            }
                        }
                    }
                }
            }
            primaryPairs.sort { $0.2 < $1.2 }
            deadzonePairs.sort { $0.2 < $1.2 }

            func resolveCrossPairList(_ pairs: [(Int, Int, Double)], isDeadzonePass: Bool) {
                for (i, j, _) in pairs {
                    if removed[i] || removed[j] { continue }
                    if isDeadzonePass && (filteredSites[i].isMergedSeam || filteredSites[j].isMergedSeam) { continue }
                    let (dx, dy) = sep(filteredSites[i].xPhys, filteredSites[i].yPhys, filteredSites[j].xPhys, filteredSites[j].yPhys)
                    if dx * dx + dy * dy >= dMinSq { continue }

                    if micro.seam_resolution == .mergeMidpoint {
                        var mx = filteredSites[i].xPhys + 0.5 * dx
                        var my = filteredSites[i].yPhys + 0.5 * dy
                        if periodicSeams {
                            mx -= Lx * floor(mx / Lx)
                            my -= Ly * floor(my / Ly)
                        }
                        let (mix, miy) = cellCoord(mx, my)
                        var crowded = false
                        outerCheck: for b in neighbourBuckets(mix, miy) {
                            for k in buckets[b] where !removed[k] && k != i && k != j {
                                if filteredSites[k].isOverhang && !filteredSites[k].isMergedSeam { continue }
                                let (kx, ky) = sep(mx, my, filteredSites[k].xPhys, filteredSites[k].yPhys)
                                let sameOrSeam = (filteredSites[k].gid == filteredSites[i].gid) || filteredSites[k].isMergedSeam
                                let tol2 = sameOrSeam ? dSameSafeSq : dMinSq
                                if kx * kx + ky * ky < tol2 {
                                    crowded = true
                                    break outerCheck
                                }
                            }
                        }
                        if isDeadzonePass && crowded { continue }
                        if !crowded {
                            filteredSites[i].xPhys = mx
                            filteredSites[i].yPhys = my
                            filteredSites[i].isOverhang = false
                            buckets[miy * gNx + mix].append(i)
                        }
                        filteredSites[i].isMergedSeam = true
                    } else if isDeadzonePass {
                        continue
                    }
                    removed[j] = true
                }
            }

            resolveCrossPairList(primaryPairs, isDeadzonePass: false)
            if micro.seam_resolution == .mergeMidpoint && !deadzonePairs.isEmpty {
                resolveCrossPairList(deadzonePairs, isDeadzonePass: true)
            }
            for k in 0..<n where filteredSites[k].isOverhang && !filteredSites[k].isMergedSeam {
                removed[k] = true
            }

            // Secondary cleanup pass on spatial buckets to guarantee zero overlapping nodes at Voronoi triple junctions
            for idx in 0..<buckets.count { buckets[idx].removeAll(keepingCapacity: true) }
            for i in 0..<n where !removed[i] {
                let (ix, iy) = cellCoord(filteredSites[i].xPhys, filteredSites[i].yPhys)
                buckets[iy * gNx + ix].append(i)
            }
            for i in 0..<n where !removed[i] {
                let xi = filteredSites[i].xPhys, yi = filteredSites[i].yPhys
                let gi = filteredSites[i].gid
                let (ix, iy) = cellCoord(xi, yi)
                for b in neighbourBuckets(ix, iy) {
                    for j in buckets[b] where j > i && !removed[j] {
                        let (ddx, ddy) = sep(xi, yi, filteredSites[j].xPhys, filteredSites[j].yPhys)
                        let bothMergedSeam = filteredSites[i].isMergedSeam && filteredSites[j].isMergedSeam
                        let cutoff2 = (filteredSites[j].gid != gi && !bothMergedSeam) ? dMinSq : dSameSafeSq
                        if ddx * ddx + ddy * ddy < cutoff2 {
                            removed[j] = true
                        }
                    }
                }
            }

            let phiSep = micro.gb_angle_deg * .pi / 180.0
            let nxSep = cos(phiSep), nySep = sin(phiSep)
            let deltaPerp = (micro.mode == .bicrystal) ? (micro.gb_normal_gap_a0 * aCanvas) : 0.0
            let survivorBoundTol = 1e-4 * aCanvas

            var survivors: [CanvasLatticeSite] = []
            survivors.reserveCapacity(n)
            for i in 0..<n where !removed[i] {
                var site = filteredSites[i]
                if abs(deltaPerp) > 1e-12 && !site.isMergedSeam {
                    let sgn = (site.gid == 0) ? -0.5 : 0.5
                    site.xPhys += sgn * deltaPerp * nxSep
                    site.yPhys += sgn * deltaPerp * nySep
                }
                if site.xPhys >= -survivorBoundTol && site.xPhys <= Lx + survivorBoundTol && site.yPhys >= -survivorBoundTol && site.yPhys <= Ly + survivorBoundTol {
                    survivors.append(site)
                }
            }
            filteredSites = survivors

            // Rebuild buckets on survivors for O(N) live cross-seam GB bond preview
            for idx in 0..<buckets.count { buckets[idx].removeAll(keepingCapacity: true) }
            let m = filteredSites.count
            for i in 0..<m {
                let (ix, iy) = cellCoord(filteredSites[i].xPhys, filteredSites[i].yPhys)
                buckets[iy * gNx + ix].append(i)
            }

            let lMaxPhys = micro.max_gb_edge_a0 * aCanvas
            let maxSearchPhys = 2.40 * aCanvas
            let maxSearchSq = maxSearchPhys * maxSearchPhys
            var connectedPath = Path()
            var brokenPath = Path()

            for i in 0..<m {
                let si = filteredSites[i]
                let (ix, iy) = cellCoord(si.xPhys, si.yPhys)
                var nearestCrossIdx = -1
                var nearestD2 = maxSearchSq
                for b in neighbourBuckets(ix, iy) {
                    for j in buckets[b] where filteredSites[j].gid != si.gid {
                        let (ddx, ddy) = sep(si.xPhys, si.yPhys, filteredSites[j].xPhys, filteredSites[j].yPhys)
                        let d2 = ddx * ddx + ddy * ddy
                        if d2 < nearestD2 {
                            nearestD2 = d2
                            nearestCrossIdx = j
                        }
                    }
                }
                if nearestCrossIdx >= 0 {
                    let sj = filteredSites[nearestCrossIdx]
                    let dist = sqrt(nearestD2)
                    let (bx, by) = sep(si.xPhys, si.yPhys, sj.xPhys, sj.yPhys)
                    let p1 = toScreen(si.xPhys / Lx, si.yPhys / Ly)
                    let p2 = toScreen((si.xPhys + bx) / Lx, (si.yPhys + by) / Ly)
                    if dist <= lMaxPhys {
                        connectedPath.move(to: p1)
                        connectedPath.addLine(to: p2)
                    } else {
                        brokenPath.move(to: p1)
                        brokenPath.addLine(to: p2)
                    }
                }
            }
            // Periodic: bonds across the box edge point at the neighbour's periodic image, so clip them to the box
            var bondCtx = ctx
            if periodicSeams {
                let topLeft = toScreen(0.0, 1.0)
                let bottomRight = toScreen(1.0, 0.0)
                bondCtx.clip(to: Path(CGRect(x: topLeft.x, y: topLeft.y,
                                             width: bottomRight.x - topLeft.x, height: bottomRight.y - topLeft.y)))
            }
            bondCtx.stroke(connectedPath, with: .color(Color(red: 0.45, green: 0.90, blue: 0.62).opacity(0.42)), lineWidth: 1.1)
            bondCtx.stroke(brokenPath, with: .color(Color(red: 1.0, green: 0.38, blue: 0.36).opacity(0.90)), style: StrokeStyle(lineWidth: 1.6, dash: [3, 2]))
        }

        // Render all surviving lattice sites (highlighting merged seam-core atoms)
        let goldRing = Color(red: 1.0, green: 0.85, blue: 0.35)
        for site in filteredSites {
            let xHat = min(1.0, max(0.0, site.xPhys / Lx))
            let yHat = min(1.0, max(0.0, site.yPhys / Ly))
            let role = micro.isPeriodic
                ? 0
                : config.geometryConfig.classifyNodeRole(
                    xHat: xHat,
                    yHat: yHat,
                    nx: config.nx,
                    ny: config.ny,
                    overrideRules: activeCanvasBoundaryRules,
                    overrideIndenterEnabled: activeCanvasIndenterEnabled
                )
            let pt = toScreen(xHat, yHat)
            let r = site.isMergedSeam ? (dotR * 1.18) : dotR
            let rect = CGRect(x: pt.x - r, y: pt.y - r, width: r * 2, height: r * 2)
            let baseColor = (micro.mode == .singleCrystal || micro.mode == .periodicDislocations)
                ? BlueHour.ice.opacity(0.68)
                : grainPaletteColor(site.gid).opacity(0.82)
            let dotColor: Color
            if role == 1 {
                dotColor = Color(red: 1.0, green: 0.42, blue: 0.42)
            } else if role == 2 {
                dotColor = Color(red: 0.31, green: 0.85, blue: 0.78)
            } else if role == 3 || role == 4 {
                dotColor = Color(red: 0.98, green: 0.72, blue: 0.24)
            } else {
                dotColor = baseColor
            }
            ctx.fill(Path(ellipseIn: rect), with: .color(dotColor))
            if site.isMergedSeam {
                ctx.stroke(Path(ellipseIn: rect.insetBy(dx: -0.8, dy: -0.8)), with: .color(goldRing.opacity(0.95)), lineWidth: 1.1)
            }
        }
    }
    
    func drawMicrostructureOverlay(
        ctx: inout GraphicsContext,
        toScreen: (Double, Double) -> CGPoint,
        originX: CGFloat,
        originY: CGFloat,
        boxW: CGFloat,
        boxH: CGFloat
    ) {
        let micro = config.geometryConfig.microstructure
        let gold = Color(red: 1.0, green: 0.82, blue: 0.35)
        
        if micro.mode == .bicrystal {
            let phi = micro.gb_angle_deg * .pi / 180.0
            // Tangent vector along the GB plane: (-sin(phi), cos(phi))
            let tx = -sin(phi)
            let ty = cos(phi)
            let p1 = toScreen(micro.gb_cx - 1.5 * tx, micro.gb_cy - 1.5 * ty)
            let p2 = toScreen(micro.gb_cx + 1.5 * tx, micro.gb_cy + 1.5 * ty)
            
            var clipCtx = ctx
            clipCtx.clip(to: buildSolidClipPath(originX: originX, originY: originY, boxW: boxW, boxH: boxH), style: FillStyle(eoFill: true))
            var gbLine = Path()
            gbLine.move(to: p1)
            gbLine.addLine(to: p2)
            clipCtx.stroke(gbLine, with: .color(gold), style: StrokeStyle(lineWidth: 2.2, dash: [6, 4]))
            
            // Draggable GB center handle
            let cPt = toScreen(micro.gb_cx, micro.gb_cy)
            let hRect = CGRect(x: cPt.x - 6, y: cPt.y - 6, width: 12, height: 12)
            ctx.fill(Path(ellipseIn: hRect), with: .color(gold))
            ctx.stroke(Path(ellipseIn: hRect), with: .color(BlueHour.abyss), lineWidth: 1.5)
            
            let nx = cos(phi), ny = sin(phi)
            let g0Pt = toScreen(min(0.88, max(0.12, micro.gb_cx - 0.18 * nx)), min(0.88, max(0.12, micro.gb_cy - 0.18 * ny)))
            let g1Pt = toScreen(min(0.88, max(0.12, micro.gb_cx + 0.18 * nx)), min(0.88, max(0.12, micro.gb_cy + 0.18 * ny)))
            let pill0 = CGRect(x: g0Pt.x - 42, y: g0Pt.y - 10, width: 84, height: 20)
            let pill1 = CGRect(x: g1Pt.x - 42, y: g1Pt.y - 10, width: 84, height: 20)
            ctx.fill(Path(roundedRect: pill0, cornerRadius: 5), with: .color(BlueHour.abyss.opacity(0.86)))
            ctx.stroke(Path(roundedRect: pill0, cornerRadius: 5), with: .color(grainPaletteColor(0).opacity(0.65)), lineWidth: 1.0)
            ctx.fill(Path(roundedRect: pill1, cornerRadius: 5), with: .color(BlueHour.abyss.opacity(0.86)))
            ctx.stroke(Path(roundedRect: pill1, cornerRadius: 5), with: .color(grainPaletteColor(1).opacity(0.65)), lineWidth: 1.0)
            ctx.draw(
                Text(String(format: "G0 (%.1f°)", micro.theta1_deg))
                    .font(.system(size: 10, weight: .bold, design: .monospaced))
                    .foregroundColor(grainPaletteColor(0)),
                at: g0Pt
            )
            ctx.draw(
                Text(String(format: "G1 (%.1f°)", micro.theta2_deg))
                    .font(.system(size: 10, weight: .bold, design: .monospaced))
                    .foregroundColor(grainPaletteColor(1)),
                at: g1Pt
            )
        } else if micro.mode == .voronoi {
            // Draw analytical Voronoi grain-boundary network (dashed gold bisector edges).
            // Distances are physical (x scaled by Lx/Ly), as in the solver. Periodic: every seed competes with
            // the 9 periodic images of all seeds, and each edge is redrawn at the 9 box translations so cells
            // that wrap across the box edge show on both sides. Edges between a grain and its own image are red.
            let seeds = micro.seeds
            let ng = seeds.count
            if ng >= 2 {
                let asp = max(1e-6, physicalAspect)
                let periodic = micro.isPeriodicVoronoi
                var clipCtx = ctx
                clipCtx.clip(to: buildSolidClipPath(originX: originX, originY: originY, boxW: boxW, boxH: boxH), style: FillStyle(eoFill: true))
                let shifts: [(Double, Double)] = periodic
                    ? [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)]
                    : [(0, 0)]
                var comp: [(x: Double, y: Double, owner: Int, image: Bool)] = []
                comp.reserveCapacity(ng * shifts.count)
                for (k, sd) in seeds.enumerated() {
                    for (sx, sy) in shifts {
                        comp.append(((sd.cx + sx) * asp, sd.cy + sy, k, sx != 0 || sy != 0))
                    }
                }
                var segments: [(Double, Double, Double, Double, Bool)] = []
                for i in 0..<ng {
                    let px = seeds[i].cx * asp, py = seeds[i].cy
                    for (ci, c) in comp.enumerated() {
                        if c.owner < i || (c.owner == i && !c.image) { continue }
                        let dx = c.x - px, dy = c.y - py
                        let dist = hypot(dx, dy)
                        if dist < 1e-9 { continue }
                        let mx = 0.5 * (px + c.x), my = 0.5 * (py + c.y)
                        let tx = -dy / dist, ty = dx / dist
                        var tMin = -4.0 * max(1.0, asp)
                        var tMax = 4.0 * max(1.0, asp)
                        if !periodic {
                            if abs(tx) > 1e-9 {
                                let t0 = (0.0 - mx) / tx, t1 = (asp - mx) / tx
                                tMin = max(tMin, min(t0, t1)); tMax = min(tMax, max(t0, t1))
                            }
                            if abs(ty) > 1e-9 {
                                let t0 = (0.0 - my) / ty, t1 = (1.0 - my) / ty
                                tMin = max(tMin, min(t0, t1)); tMax = min(tMax, max(t0, t1))
                            }
                        }
                        let rP2 = (mx - px) * (mx - px) + (my - py) * (my - py)
                        for (qi, q) in comp.enumerated() where qi != ci && !(q.owner == i && !q.image) {
                            let a = 2.0 * (tx * (q.x - px) + ty * (q.y - py))
                            let b = ((mx - q.x) * (mx - q.x) + (my - q.y) * (my - q.y)) - rP2
                            if abs(a) < 1e-12 {
                                if b < 0.0 { tMin = 1.0; tMax = -1.0; break }
                            } else if a > 0.0 {
                                tMax = min(tMax, b / a)
                            } else {
                                tMin = max(tMin, b / a)
                            }
                            if tMin >= tMax { break }
                        }
                        if tMin < tMax {
                            segments.append((mx + tMin * tx, my + tMin * ty, mx + tMax * tx, my + tMax * ty, c.owner == i))
                        }
                    }
                }
                var voronoiPath = Path()
                var selfPath = Path()
                for (x1, y1, x2, y2, isSelf) in segments {
                    for (sx, sy) in shifts {
                        let p1 = toScreen(x1 / asp + sx, y1 + sy)
                        let p2 = toScreen(x2 / asp + sx, y2 + sy)
                        if isSelf {
                            selfPath.move(to: p1); selfPath.addLine(to: p2)
                        } else {
                            voronoiPath.move(to: p1); voronoiPath.addLine(to: p2)
                        }
                    }
                }
                clipCtx.stroke(voronoiPath, with: .color(gold.opacity(0.82)), style: StrokeStyle(lineWidth: 1.8, dash: [5, 3]))
                clipCtx.stroke(selfPath, with: .color(Color(red: 1.0, green: 0.38, blue: 0.36).opacity(0.95)), style: StrokeStyle(lineWidth: 2.4, dash: [4, 2]))
            }

            for (idx, s) in micro.seeds.enumerated() {
                let p = toScreen(s.cx, s.cy)
                let col = grainPaletteColor(idx)
                let hRect = CGRect(x: p.x - 5.5, y: p.y - 5.5, width: 11, height: 11)
                ctx.fill(Path(ellipseIn: hRect), with: .color(col))
                ctx.stroke(Path(ellipseIn: hRect), with: .color(BlueHour.abyss), lineWidth: 1.5)
                let labelPt = CGPoint(x: p.x, y: p.y - 15)
                let pillRect = CGRect(x: labelPt.x - 34, y: labelPt.y - 8, width: 68, height: 16)
                ctx.fill(Path(roundedRect: pillRect, cornerRadius: 4), with: .color(BlueHour.abyss.opacity(0.86)))
                ctx.draw(
                    Text(String(format: "G%d (%.0f°)", idx, s.theta_deg))
                        .font(.system(size: 9.5, weight: .bold, design: .monospaced))
                        .foregroundColor(col),
                    at: labelPt
                )
            }
        } else if micro.mode == .subgrainNetwork {
            let fx = min(0.45, max(0.06, micro.subgrain_frame_frac_x))
            let fy = min(0.45, max(0.06, micro.subgrain_frame_frac_y))
            let x0 = 0.5 * fx, x1 = 1.0 - 0.5 * fx
            let y0 = 0.5 * fy, y1 = 1.0 - 0.5 * fy
            let pTL = toScreen(x0, y1)
            let pBR = toScreen(x1, y0)
            let winRect = CGRect(x: min(pTL.x, pBR.x), y: min(pTL.y, pBR.y),
                                 width: abs(pBR.x - pTL.x), height: abs(pBR.y - pTL.y))
            let frameColor = micro.subgrain_with_hagb
                ? Color(red: 1.0, green: 0.60, blue: 0.25)
                : Color(red: 0.31, green: 0.85, blue: 0.78)
            ctx.stroke(Path(winRect), with: .color(frameColor), style: StrokeStyle(lineWidth: 2.2, dash: [6, 4]))

            let nxH = max(1, micro.subgrain_hex_nx)
            let nyH = max(1, micro.subgrain_hex_ny)
            let dxC = (x1 - x0) / Double(nxH)
            let dyC = (y1 - y0) / Double(nyH)
            for r in 0..<nyH {
                let cy = y0 + (Double(r) + 0.5) * dyC
                let stagger = (nyH > 1 && nxH > 1) ? ((r % 2 == 1) ? 0.20 * dxC : -0.20 * dxC) : 0.0
                for c in 0..<nxH {
                    let sPt = toScreen(x0 + (Double(c) + 0.5) * dxC + stagger, cy)
                    let dotR = CGRect(x: sPt.x - 4, y: sPt.y - 4, width: 8, height: 8)
                    ctx.fill(Path(ellipseIn: dotR), with: .color(grainPaletteColor(2 + r * nxH + c)))
                    ctx.stroke(Path(ellipseIn: dotR), with: .color(BlueHour.abyss), lineWidth: 1.0)
                }
            }
            let badgeText = "CSL Subgrains \(nxH)×\(nyH) · \(micro.subgrain_with_hagb ? "Σ13 HAGB" : "LAGB-only")"
            let pillPt = CGPoint(x: winRect.midX, y: max(18, winRect.minY + 14))
            let pillW: CGFloat = CGFloat(badgeText.count) * 6.4 + 18
            let pillRect = CGRect(x: pillPt.x - pillW * 0.5, y: pillPt.y - 9, width: pillW, height: 18)
            ctx.fill(Path(roundedRect: pillRect, cornerRadius: 5), with: .color(BlueHour.abyss.opacity(0.88)))
            ctx.stroke(Path(roundedRect: pillRect, cornerRadius: 5), with: .color(frameColor.opacity(0.8)), lineWidth: 1.0)
            ctx.draw(
                Text(badgeText)
                    .font(.system(size: 9.5, weight: .bold, design: .monospaced))
                    .foregroundColor(frameColor),
                at: pillPt
            )
            let frameLabel = micro.subgrain_with_hagb ? "G1 Frame (HAGB)" : "G1 Frame (LAGB)"
            let fPt = CGPoint(x: max(56, originX + CGFloat(0.25 * fx) * boxW), y: originY + boxH * 0.5)
            let fRect = CGRect(x: fPt.x - 50, y: fPt.y - 9, width: 100, height: 18)
            ctx.fill(Path(roundedRect: fRect, cornerRadius: 4), with: .color(BlueHour.abyss.opacity(0.85)))
            ctx.draw(
                Text(frameLabel)
                    .font(.system(size: 8.5, weight: .bold, design: .monospaced))
                    .foregroundColor(frameColor),
                at: fPt
            )
        } else if micro.mode == .periodicDislocations {
            let ny = max(4, config.ny)
            let h_y_norm = 1.0 / Double(ny - 1)
            let activeCount = micro.dislocations.filter(\.enabled).count
            let isDense = (activeCount > 14)
            
            for (dIdx, d) in micro.dislocations.enumerated() where d.enabled {
                let yFrac = (Double(d.glide_plane_row) + 0.5) * h_y_norm
                let pLeft = toScreen(0.0, yFrac)
                let pRight = toScreen(1.0, yFrac)
                let pCore = toScreen(d.x_frac, yFrac)
                
                let isPos = (d.burgers_sign > 0)
                let planeColor = isPos
                    ? Color(red: 0.20, green: 0.88, blue: 0.85)
                    : Color(red: 1.0, green: 0.62, blue: 0.42)
                
                // Horizontal dashed glide plane line
                var planePath = Path()
                planePath.move(to: pLeft)
                planePath.addLine(to: pRight)
                ctx.stroke(
                    planePath,
                    with: .color(planeColor.opacity(isDense ? 0.38 : 0.70)),
                    style: StrokeStyle(lineWidth: isDense ? 0.8 : 1.4, dash: [4, 3])
                )
                
                // Glide motion arrow under shear tau_xy > 0 (+b moves right, -b moves left)
                let arrowDir: CGFloat = isPos ? 1.0 : -1.0
                let arrowHalfLen: CGFloat = isDense ? 13 : 22
                let arrowStartX = pCore.x - arrowDir * arrowHalfLen
                let arrowEndX = pCore.x + arrowDir * arrowHalfLen
                var arrowPath = Path()
                arrowPath.move(to: CGPoint(x: arrowStartX, y: pCore.y))
                arrowPath.addLine(to: CGPoint(x: arrowEndX, y: pCore.y))
                arrowPath.addLine(to: CGPoint(x: arrowEndX - arrowDir * 4, y: pCore.y - 3.0))
                arrowPath.move(to: CGPoint(x: arrowEndX, y: pCore.y))
                arrowPath.addLine(to: CGPoint(x: arrowEndX - arrowDir * 4, y: pCore.y + 3.0))
                ctx.stroke(arrowPath, with: .color(planeColor.opacity(isDense ? 0.65 : 0.85)), lineWidth: isDense ? 0.9 : 1.2)
                
                // Core handle with ⊥ or ⊤ symbol
                let coreR: CGFloat = isDense ? 6.0 : 8.5
                let hRect = CGRect(x: pCore.x - coreR, y: pCore.y - coreR, width: 2 * coreR, height: 2 * coreR)
                ctx.fill(Path(ellipseIn: hRect), with: .color(BlueHour.midnight))
                ctx.stroke(Path(ellipseIn: hRect), with: .color(planeColor), lineWidth: isDense ? 1.3 : 1.8)
                
                ctx.draw(
                    Text(isPos ? "⊥" : "⊤")
                        .font(.system(size: isDense ? 8.5 : 11, weight: .heavy))
                        .foregroundColor(planeColor),
                    at: CGPoint(x: pCore.x, y: pCore.y)
                )
                
                if !isDense {
                    // Core tag pill (clamp y inside the canvas box so top/bottom planes never clip)
                    let clampedLabelY = max(originY + 12, min(originY + boxH - 12, pCore.y - 15))
                    let clampedLabelX = max(originX + 40, min(originX + boxW - 40, pCore.x))
                    let labelPt = CGPoint(x: clampedLabelX, y: clampedLabelY)
                    let pillW: CGFloat = 76
                    let pillH: CGFloat = 16
                    let pillRect = CGRect(x: labelPt.x - pillW * 0.5, y: labelPt.y - pillH * 0.5, width: pillW, height: pillH)
                    ctx.fill(Path(roundedRect: pillRect, cornerRadius: 4), with: .color(BlueHour.abyss.opacity(0.88)))
                    ctx.stroke(Path(roundedRect: pillRect, cornerRadius: 4), with: .color(planeColor.opacity(0.60)), lineWidth: 0.8)
                    ctx.draw(
                        Text("D\(dIdx) \(isPos ? "+a₀" : "-a₀") j=\(d.glide_plane_row)")
                            .font(.system(size: 8.5, weight: .bold, design: .monospaced))
                            .foregroundColor(planeColor),
                        at: labelPt
                    )
                }
            }
        }
    }
    

    func drawNanoindenterTip(ctx: inout GraphicsContext, toScreen: (Double, Double) -> CGPoint, boxW: CGFloat, boxH: CGFloat) {
        let indenter = config.geometryConfig.indenter
        let cx = indenter.cx
        let isTri = (config.latticeSymmetry == .triangular)
        let sqrt3 = sqrt(3.0)
        let Ly = isTri ? (Double(config.ny) * sqrt3 * 0.5) : Double(config.ny)
        let Lx = Double(config.nx)
        
        let rxNorm = indenter.radius_a0 / max(1.0, Lx)
        let rx = CGFloat(rxNorm) * boxW
        let ry = rx
        let yTop = config.geometryConfig.topSurfaceYHat(at: cx)
        let contactPt = toScreen(cx, yTop)
        
        let depthNormY = indenter.max_depth_a0 / max(1.0, Ly)
        let depthPx = CGFloat(depthNormY) * boxH
        
        let goldFill = Color(red: 1.0, green: 0.82, blue: 0.22).opacity(0.22)
        let goldStroke = Color(red: 1.0, green: 0.82, blue: 0.22)
        let cyanDash = Color(red: 0.31, green: 0.85, blue: 0.78).opacity(0.85)
        
        switch indenter.shape {
        case .cylinder:
            let circleRect = CGRect(x: contactPt.x - rx, y: contactPt.y - 2 * ry, width: 2 * rx, height: 2 * ry)
            var tipPath = Path()
            tipPath.addEllipse(in: circleRect)
            ctx.fill(tipPath, with: .color(goldFill))
            ctx.stroke(tipPath, with: .color(goldStroke), lineWidth: 2.2)
            
            if depthPx > 1 {
                let strokeRect = CGRect(x: contactPt.x - rx, y: contactPt.y - 2 * ry + depthPx, width: 2 * rx, height: 2 * ry)
                var strokePath = Path()
                strokePath.addEllipse(in: strokeRect)
                ctx.stroke(strokePath, with: .color(cyanDash), style: StrokeStyle(lineWidth: 1.5, dash: [4, 3]))
            }
            
            let arrowTop = contactPt.y - min(ry * 1.3, 50.0)
            let arrowBottom = contactPt.y - min(ry * 0.15, 8.0)
            var arrowPath = Path()
            arrowPath.move(to: CGPoint(x: contactPt.x, y: arrowTop))
            arrowPath.addLine(to: CGPoint(x: contactPt.x, y: arrowBottom))
            arrowPath.move(to: CGPoint(x: contactPt.x - 5, y: arrowBottom - 7))
            arrowPath.addLine(to: CGPoint(x: contactPt.x, y: arrowBottom))
            arrowPath.addLine(to: CGPoint(x: contactPt.x + 5, y: arrowBottom - 7))
            ctx.stroke(arrowPath, with: .color(goldStroke), style: StrokeStyle(lineWidth: 2.4, lineCap: .round, lineJoin: .round))
            
        case .flatPunch:
            let h = min(22.0, max(12.0, ry * 0.5))
            let barRect = CGRect(x: contactPt.x - rx, y: contactPt.y - h, width: 2 * rx, height: h)
            let tipPath = Path(roundedRect: barRect, cornerRadius: 3)
            ctx.fill(tipPath, with: .color(goldFill))
            ctx.stroke(tipPath, with: .color(goldStroke), lineWidth: 2.2)
            
            if depthPx > 1 {
                let strokeRect = CGRect(x: contactPt.x - rx, y: contactPt.y - h + depthPx, width: 2 * rx, height: h)
                let strokePath = Path(roundedRect: strokeRect, cornerRadius: 3)
                ctx.stroke(strokePath, with: .color(cyanDash), style: StrokeStyle(lineWidth: 1.5, dash: [4, 3]))
            }
            
            var arrowPath = Path()
            arrowPath.move(to: CGPoint(x: contactPt.x, y: contactPt.y - h - 16))
            arrowPath.addLine(to: CGPoint(x: contactPt.x, y: contactPt.y - h + 2))
            arrowPath.move(to: CGPoint(x: contactPt.x - 5, y: contactPt.y - h - 5))
            arrowPath.addLine(to: CGPoint(x: contactPt.x, y: contactPt.y - h + 2))
            arrowPath.addLine(to: CGPoint(x: contactPt.x + 5, y: contactPt.y - h - 5))
            ctx.stroke(arrowPath, with: .color(goldStroke), style: StrokeStyle(lineWidth: 2.4, lineCap: .round, lineJoin: .round))
            
        case .wedge:
            let theta = min(85.0, max(15.0, indenter.wedge_half_angle_deg)) * .pi / 180.0
            let h = min(50.0, max(20.0, ry / max(0.35, CGFloat(tan(theta)))))
            let halfSpan = min(rx, max(12.0, h * CGFloat(tan(theta))))
            var tipPath = Path()
            tipPath.move(to: contactPt)
            tipPath.addLine(to: CGPoint(x: contactPt.x - halfSpan, y: contactPt.y - h))
            tipPath.addLine(to: CGPoint(x: contactPt.x + halfSpan, y: contactPt.y - h))
            tipPath.closeSubpath()
            ctx.fill(tipPath, with: .color(goldFill))
            ctx.stroke(tipPath, with: .color(goldStroke), lineWidth: 2.2)
            
            if depthPx > 1 {
                var strokePath = Path()
                strokePath.move(to: CGPoint(x: contactPt.x, y: contactPt.y + depthPx))
                strokePath.addLine(to: CGPoint(x: contactPt.x - halfSpan, y: contactPt.y - h + depthPx))
                strokePath.addLine(to: CGPoint(x: contactPt.x + halfSpan, y: contactPt.y - h + depthPx))
                strokePath.closeSubpath()
                ctx.stroke(strokePath, with: .color(cyanDash), style: StrokeStyle(lineWidth: 1.5, dash: [4, 3]))
            }
            
            var arrowPath = Path()
            arrowPath.move(to: CGPoint(x: contactPt.x, y: contactPt.y - h - 14))
            arrowPath.addLine(to: CGPoint(x: contactPt.x, y: contactPt.y - h * 0.35))
            arrowPath.move(to: CGPoint(x: contactPt.x - 5, y: contactPt.y - h * 0.35 - 7))
            arrowPath.addLine(to: CGPoint(x: contactPt.x, y: contactPt.y - h * 0.35))
            arrowPath.addLine(to: CGPoint(x: contactPt.x + 5, y: contactPt.y - h * 0.35 - 7))
            ctx.stroke(arrowPath, with: .color(goldStroke), style: StrokeStyle(lineWidth: 2.4, lineCap: .round, lineJoin: .round))
        }
    }
}
