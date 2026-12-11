import SwiftUI

extension GeometryBuilderView {
    var presetsCard: some View {
        GroupBox(label: Label("Engineering Benchmark Presets", systemImage: "sparkles.rectangle.stack")) {
            VStack(alignment: .leading, spacing: 8) {
                ForEach(GeometryEngineeringPreset.allCases) { preset in
                    Button(action: {
                        config.geometryConfig.enabled = true
                        config.geometryConfig.applyPreset(preset)
                        config.alphaStart = 0.0
                        config.noiseLevel = 0.0
                        selectedCutoutID = config.geometryConfig.cutouts.first?.id
                    }) {
                        HStack {
                            VStack(alignment: .leading, spacing: 2) {
                                Text(preset.title)
                                    .font(.caption.bold())
                                    .foregroundColor(BlueHour.ice)
                                Text(preset.subtitle)
                                    .font(.system(size: 9.5))
                                    .foregroundColor(BlueHour.mist)
                                    .lineLimit(2)
                            }
                            Spacer()
                            if config.geometryConfig.preset_name == preset.rawValue {
                                Image(systemName: "checkmark.circle.fill")
                                    .foregroundColor(Color(red: 0.31, green: 0.85, blue: 0.78))
                            }
                        }
                        .padding(6)
                        .background(
                            config.geometryConfig.preset_name == preset.rawValue
                                ? BlueHour.slate.opacity(0.65)
                                : BlueHour.midnight.opacity(0.45),
                            in: RoundedRectangle(cornerRadius: 6)
                        )
                    }
                    .buttonStyle(.plain)
                }
            }
            .padding(6)
        }
    }
    
    var outerDomainCard: some View {
        GroupBox(label: Label("Outer Macroscopic Shape", systemImage: "square.on.circle")) {
            VStack(alignment: .leading, spacing: 8) {
                Picker("Shape", selection: Binding(
                    get: { config.geometryConfig.outer_shape },
                    set: { newShape in userPickedOuterShape(newShape) }
                )) {
                    ForEach(OuterDomainShape.allCases) { shape in
                        Label(shape.displayName, systemImage: shape.icon).tag(shape)
                    }
                }
                .controlSize(.small)
                .onChange(of: config.geometryConfig.outer_shape) { _ in
                    // Any shape change (picker, preset, loaded config) keeps Voronoi seeds inside the solid;
                    // boundary rules are only touched when the user picks the shape (userPickedOuterShape).
                    config.geometryConfig.sanitizeVoronoiSeedsInsideSolid()
                }
                
                if config.geometryConfig.outer_shape == .dogbone {
                    HStack {
                        Text("Gauge Width Ratio (w/Lx):")
                            .font(.caption2)
                        Spacer()
                        Slider(value: $config.geometryConfig.dogbone_gauge_width, in: 0.25...0.85, onEditingChanged: { editing in
                            if !editing { config.geometryConfig.sanitizeVoronoiSeedsInsideSolid() }
                        })
                            .frame(width: 110)
                        Text(String(format: "%.2f", config.geometryConfig.dogbone_gauge_width))
                            .font(.caption2.monospacedDigit())
                    }
                    HStack {
                        Text("Gauge Length Ratio (l/Ly):")
                            .font(.caption2)
                        Spacer()
                        Slider(value: $config.geometryConfig.dogbone_gauge_length, in: 0.20...0.75)
                            .frame(width: 110)
                        Text(String(format: "%.2f", config.geometryConfig.dogbone_gauge_length))
                            .font(.caption2.monospacedDigit())
                    }
                } else if config.geometryConfig.outer_shape == .disk {
                    HStack {
                        Text("Disk Radius (R/L):")
                            .font(.caption2)
                        Spacer()
                        Slider(value: $config.geometryConfig.disk_radius, in: 0.25...0.50, onEditingChanged: { editing in
                            if !editing { config.geometryConfig.sanitizeVoronoiSeedsInsideSolid() }
                        })
                            .frame(width: 110)
                        Text(String(format: "%.2f", config.geometryConfig.disk_radius))
                            .font(.caption2.monospacedDigit())
                    }
                    if let undo = diskSwapUndo {
                        HStack(alignment: .top, spacing: 6) {
                            Image(systemName: "info.circle.fill")
                                .font(.caption2)
                                .foregroundColor(BlueHour.mist)
                            Text("Top/bottom grips only grab the polar caps of a disk, so the rim load was switched to Radial Outward Pull.")
                                .font(.system(size: 9.5))
                                .foregroundColor(BlueHour.mist)
                                .fixedSize(horizontal: false, vertical: true)
                            Spacer(minLength: 4)
                            Button("Undo") {
                                config.geometryConfig.boundary_rules = undo.boundaryRules
                                // Restore Stage 1 after the loading rules so the link sync can't overwrite it
                                config.geometryConfig.stage1_boundary_rules = undo.stage1Rules
                                config.geometryConfig.primary_stress_component = undo.stress
                                config.mode = undo.mode
                                config.boundaryCondition = undo.boundaryCondition
                                config.geometryConfig.indenter.enabled = undo.indenterEnabled
                                diskSwapUndo = nil
                            }
                            .controlSize(.mini)
                            Button {
                                diskSwapUndo = nil
                            } label: {
                                Image(systemName: "xmark")
                                    .font(.system(size: 8, weight: .bold))
                            }
                            .buttonStyle(.plain)
                            .help("Dismiss")
                        }
                    }
                    diskLoadingChips
                } else if config.geometryConfig.outer_shape == .polygon {
                    VStack(alignment: .leading, spacing: 6) {
                        ScrollView(.horizontal, showsIndicators: false) {
                            HStack(spacing: 5) {
                                Button("Hexagon") {
                                    config.geometryConfig.outer_polygon = (0..<6).map { k in
                                        let a = Double(k) * .pi / 3.0
                                        return NormalizedVertex(x: round((0.5 + 0.46 * cos(a)) * 100) / 100,
                                                                y: round((0.5 + 0.46 * sin(a)) * 100) / 100)
                                    }
                                }
                                Button("Octagon") {
                                    config.geometryConfig.outer_polygon = (0..<8).map { k in
                                        let a = Double(k) * .pi / 4.0 + .pi / 8.0
                                        return NormalizedVertex(x: round((0.5 + 0.48 * cos(a)) * 100) / 100,
                                                                y: round((0.5 + 0.48 * sin(a)) * 100) / 100)
                                    }
                                }
                                Button("Trapezoid") {
                                    config.geometryConfig.outer_polygon = [
                                        NormalizedVertex(x: 0.05, y: 0.02),
                                        NormalizedVertex(x: 0.95, y: 0.02),
                                        NormalizedVertex(x: 0.72, y: 0.98),
                                        NormalizedVertex(x: 0.28, y: 0.98)
                                    ]
                                }
                                Button("Hourglass") {
                                    config.geometryConfig.outer_polygon = [
                                        NormalizedVertex(x: 0.08, y: 0.02),
                                        NormalizedVertex(x: 0.92, y: 0.02),
                                        NormalizedVertex(x: 0.68, y: 0.50),
                                        NormalizedVertex(x: 0.92, y: 0.98),
                                        NormalizedVertex(x: 0.08, y: 0.98),
                                        NormalizedVertex(x: 0.32, y: 0.50)
                                    ]
                                }
                                Button("Reset Box") {
                                    config.geometryConfig.outer_polygon = [
                                        NormalizedVertex(x: 0.02, y: 0.02),
                                        NormalizedVertex(x: 0.98, y: 0.02),
                                        NormalizedVertex(x: 0.98, y: 0.98),
                                        NormalizedVertex(x: 0.02, y: 0.98)
                                    ]
                                }
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                        
                        HStack {
                            Text("Vertices (\(config.geometryConfig.outer_polygon.count)):")
                                .font(.caption2.bold())
                            Spacer()
                            Button("+ Add Vertex") {
                                insertVertexOnLongestEdge(vertices: &config.geometryConfig.outer_polygon)
                            }
                            .buttonStyle(.bordered)
                            .controlSize(.mini)
                        }
                        
                        ForEach(config.geometryConfig.outer_polygon.indices, id: \.self) { idx in
                            HStack(spacing: 6) {
                                Text("V\(idx + 1)")
                                    .font(.caption2.monospacedDigit())
                                    .foregroundColor(.secondary)
                                    .frame(width: 22, alignment: .leading)
                                Text("x:").font(.caption2)
                                DoubleField(title: "0.5", value: $config.geometryConfig.outer_polygon[idx].x, width: 48, minValue: 0.0, maxValue: 1.0)
                                Text("y:").font(.caption2)
                                DoubleField(title: "0.5", value: $config.geometryConfig.outer_polygon[idx].y, width: 48, minValue: 0.0, maxValue: 1.0)
                                Spacer()
                                if config.geometryConfig.outer_polygon.count > 3 {
                                    Button(role: .destructive) {
                                        config.geometryConfig.outer_polygon.remove(at: idx)
                                    } label: {
                                        Image(systemName: "minus.circle")
                                            .font(.caption2)
                                    }
                                    .buttonStyle(.borderless)
                                }
                            }
                        }
                    }
                }
            }
            .padding(6)
        }
    }
    
    var cutoutsCard: some View {
        GroupBox(label: Label("Holes, Notches & Cracks (\(config.geometryConfig.cutouts.count))", systemImage: "circle.dashed.inset.filled")) {
            VStack(alignment: .leading, spacing: 8) {
                // Add Cutout Buttons
                ScrollView(.horizontal, showsIndicators: false) {
                    HStack(spacing: 6) {
                        Button("+ Circle") { addCutout(.circle) }
                        Button("+ Ellipse") { addCutout(.ellipse) }
                        Button("+ Slot") { addCutout(.rectangle) }
                        Button("+ Notch") { addCutout(.edgeNotch) }
                        Button("+ Crack") { addCutout(.preCrack) }
                        Button("+ Polygon") { addCutout(.polygon) }
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.mini)
                }
                
                if config.geometryConfig.cutouts.isEmpty {
                    Text("No holes or cutouts active (solid outer domain).")
                        .font(.caption2)
                        .foregroundColor(.secondary)
                } else {
                    ForEach($config.geometryConfig.cutouts) { $cutout in
                        VStack(alignment: .leading, spacing: 6) {
                            HStack {
                                Toggle("", isOn: $cutout.enabled)
                                    .labelsHidden()
                                    .controlSize(.mini)
                                Text(cutout.summaryLabel)
                                    .font(.caption.bold())
                                    .foregroundColor(selectedCutoutID == cutout.id ? Color(red: 0.31, green: 0.85, blue: 0.78) : BlueHour.ice)
                                    .onTapGesture { selectedCutoutID = cutout.id }
                                Spacer()
                                Button(role: .destructive, action: {
                                    let idToRemove = cutout.id
                                    config.geometryConfig.cutouts.removeAll { $0.id == idToRemove }
                                }) {
                                    Image(systemName: "trash")
                                        .font(.caption2)
                                }
                                .buttonStyle(.borderless)
                            }
                            
                            if selectedCutoutID == cutout.id {
                                Divider()
                                cutoutDetailEditor(cutout: $cutout)
                            }
                        }
                        .padding(6)
                        .background(
                            selectedCutoutID == cutout.id ? BlueHour.slate.opacity(0.45) : BlueHour.midnight.opacity(0.4),
                            in: RoundedRectangle(cornerRadius: 6)
                        )
                    }
                }
            }
            .padding(6)
        }
    }
    
    @ViewBuilder
    func cutoutDetailEditor(cutout: Binding<GeometryCutoutItem>) -> some View {
        VStack(alignment: .leading, spacing: 6) {
            Picker("Type", selection: cutout.type) {
                ForEach(CutoutPrimitiveType.allCases) { t in
                    Text(t.displayName).tag(t)
                }
            }
            .controlSize(.mini)
            
            if cutout.wrappedValue.type == .preCrack {
                HStack {
                    Text("Start (x₁, y₁):").font(.caption2)
                    Spacer()
                    Slider(value: cutout.x1, in: 0.0...1.0).frame(width: 65)
                    Slider(value: cutout.y1, in: 0.0...1.0).frame(width: 65)
                }
                HStack {
                    Text("Tip (x₂, y₂):").font(.caption2)
                    Spacer()
                    Slider(value: cutout.x2, in: 0.0...1.0).frame(width: 65)
                    Slider(value: cutout.y2, in: 0.0...1.0).frame(width: 65)
                }
                HStack {
                    Text("Slit Opening:").font(.caption2)
                    Spacer()
                    Slider(value: cutout.thickness, in: 0.002...0.08).frame(width: 100)
                    Text(String(format: "%.3f", cutout.wrappedValue.thickness)).font(.caption2.monospacedDigit())
                }
            } else if cutout.wrappedValue.type == .edgeNotch {
                BlueHourSegmentedPicker(
                    selection: cutout.notch_edge,
                    items: [
                        BlueHourTabItem("left", title: "Left"),
                        BlueHourTabItem("right", title: "Right"),
                        BlueHourTabItem("top", title: "Top"),
                        BlueHourTabItem("bottom", title: "Bottom")
                    ],
                    scale: .compact,
                    expandEqually: true
                )
                
                HStack {
                    Text("Notch Depth:").font(.caption2)
                    Spacer()
                    Slider(value: cutout.rx, in: 0.03...0.45).frame(width: 110)
                    Text(String(format: "%.2f", cutout.wrappedValue.rx)).font(.caption2.monospacedDigit())
                }
                HStack {
                    Text("Half-Width:").font(.caption2)
                    Spacer()
                    Slider(value: cutout.ry, in: 0.02...0.30).frame(width: 110)
                    Text(String(format: "%.2f", cutout.wrappedValue.ry)).font(.caption2.monospacedDigit())
                }
            } else if cutout.wrappedValue.type != .polygon {
                HStack {
                    Text("Center X:").font(.caption2)
                    Spacer()
                    Slider(value: cutout.cx, in: 0.05...0.95).frame(width: 110)
                    Text(String(format: "%.2f", cutout.wrappedValue.cx)).font(.caption2.monospacedDigit())
                }
                HStack {
                    Text("Center Y:").font(.caption2)
                    Spacer()
                    Slider(value: cutout.cy, in: 0.05...0.95).frame(width: 110)
                    Text(String(format: "%.2f", cutout.wrappedValue.cy)).font(.caption2.monospacedDigit())
                }
                HStack {
                    Text(cutout.wrappedValue.type == .circle ? "Radius R:" : "Semi-Axis Rx:").font(.caption2)
                    Spacer()
                    Slider(value: Binding(
                        get: { cutout.wrappedValue.rx },
                        set: { val in
                            cutout.wrappedValue.rx = val
                            if cutout.wrappedValue.type == .circle {
                                cutout.wrappedValue.ry = val
                            }
                        }
                    ), in: 0.03...0.45).frame(width: 110)
                    Text(String(format: "%.2f", cutout.wrappedValue.rx)).font(.caption2.monospacedDigit())
                }
                if cutout.wrappedValue.type != .circle {
                    HStack {
                        Text("Semi-Axis Ry:").font(.caption2)
                        Spacer()
                        Slider(value: cutout.ry, in: 0.02...0.45).frame(width: 110)
                        Text(String(format: "%.2f", cutout.wrappedValue.ry)).font(.caption2.monospacedDigit())
                    }
                    HStack {
                        Text("Rotation φ:").font(.caption2)
                        Spacer()
                        Slider(value: cutout.rotation_deg, in: -90.0...90.0).frame(width: 110)
                        Text(String(format: "%.0f°", cutout.wrappedValue.rotation_deg)).font(.caption2.monospacedDigit())
                    }
                }
            } else {
                // Polygon cutout inspector controls
                ScrollView(.horizontal, showsIndicators: false) {
                    HStack(spacing: 5) {
                        Button("Triangle") {
                            let cx = cutout.wrappedValue.cx
                            let cy = cutout.wrappedValue.cy
                            let r = max(0.08, min(0.28, cutout.wrappedValue.rx))
                            cutout.wrappedValue.vertices = (0..<3).map { k in
                                let a = Double(k) * 2.0 * .pi / 3.0 + .pi / 2.0
                                return NormalizedVertex(
                                    x: min(0.98, max(0.02, round((cx + r * cos(a)) * 100) / 100)),
                                    y: min(0.98, max(0.02, round((cy + r * sin(a)) * 100) / 100))
                                )
                            }
                        }
                        Button("Diamond") {
                            let cx = cutout.wrappedValue.cx
                            let cy = cutout.wrappedValue.cy
                            let r = max(0.08, min(0.28, cutout.wrappedValue.rx))
                            cutout.wrappedValue.vertices = [
                                NormalizedVertex(x: cx, y: min(0.98, cy + r)),
                                NormalizedVertex(x: min(0.98, cx + r), y: cy),
                                NormalizedVertex(x: cx, y: max(0.02, cy - r)),
                                NormalizedVertex(x: max(0.02, cx - r), y: cy)
                            ]
                        }
                        Button("Hexagon") {
                            let cx = cutout.wrappedValue.cx
                            let cy = cutout.wrappedValue.cy
                            let r = max(0.08, min(0.28, cutout.wrappedValue.rx))
                            cutout.wrappedValue.vertices = (0..<6).map { k in
                                let a = Double(k) * .pi / 3.0
                                return NormalizedVertex(
                                    x: min(0.98, max(0.02, round((cx + r * cos(a)) * 100) / 100)),
                                    y: min(0.98, max(0.02, round((cy + r * sin(a)) * 100) / 100))
                                )
                            }
                        }
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.mini)
                }
                
                HStack {
                    Text("Vertices (\(cutout.wrappedValue.vertices.count)):")
                        .font(.caption2.bold())
                    Spacer()
                    Button("+ Add Vertex") {
                        insertVertexOnLongestEdge(vertices: &cutout.wrappedValue.vertices)
                    }
                    .buttonStyle(.bordered)
                    .controlSize(.mini)
                }
                
                ForEach(cutout.wrappedValue.vertices.indices, id: \.self) { vIdx in
                    HStack(spacing: 6) {
                        Text("V\(vIdx + 1)")
                            .font(.caption2.monospacedDigit())
                            .foregroundColor(.secondary)
                            .frame(width: 22, alignment: .leading)
                        Text("x:").font(.caption2)
                        DoubleField(title: "0.5", value: cutout.vertices[vIdx].x, width: 48, minValue: 0.0, maxValue: 1.0)
                        Text("y:").font(.caption2)
                        DoubleField(title: "0.5", value: cutout.vertices[vIdx].y, width: 48, minValue: 0.0, maxValue: 1.0)
                        Spacer()
                        if cutout.wrappedValue.vertices.count > 3 {
                            Button(role: .destructive) {
                                cutout.wrappedValue.vertices.remove(at: vIdx)
                            } label: {
                                Image(systemName: "minus.circle")
                                    .font(.caption2)
                            }
                            .buttonStyle(.borderless)
                        }
                    }
                }
            }
        }
    }
    

    func userPickedOuterShape(_ newShape: OuterDomainShape) {
        let previous = config.geometryConfig.outer_shape
        config.geometryConfig.outer_shape = newShape
        guard newShape != previous else { return }
        diskSwapUndo = nil
        guard newShape == .disk, !config.geometryConfig.indenter.enabled else { return }
        // Plain tension/shear grips (top driven +y or ±x, bottom fixed) only grab the polar caps of a disk,
        // so switch them to a true rim load. Compression grips (top uy = -1) are a valid diametral
        // (Brazilian) test and are never swapped.
        let rules = config.geometryConfig.boundary_rules.filter(\.enabled)
        let hasPlainTopGrip = rules.contains { r in
            r.region == .top && r.kind == .prescribed &&
            ((r.uy > 0.5 && abs(r.ux) < 0.5) || (abs(r.ux) > 0.5 && abs(r.uy) < 0.5))
        }
        let hasBottomFixed = rules.contains { $0.region == .bottom && $0.kind == .fixed }
        let hasCompressionGrip = rules.contains { $0.region == .top && $0.kind == .prescribed && $0.uy < -0.5 }
        guard hasPlainTopGrip && hasBottomFixed && !hasCompressionGrip else { return }
        diskSwapUndo = DiskSwapSnapshot(
            boundaryRules: config.geometryConfig.boundary_rules,
            stage1Rules: config.geometryConfig.stage1_boundary_rules,
            stress: config.geometryConfig.primary_stress_component,
            mode: config.mode,
            boundaryCondition: config.boundaryCondition,
            indenterEnabled: config.geometryConfig.indenter.enabled
        )
        setOuterAffine("radial_outward", stress: "hydrostatic")
    }
    
    // MARK: - Helpers
    func addCutout(_ type: CutoutPrimitiveType) {
        config.geometryConfig.enabled = true
        let item = GeometryCutoutItem(type: type)
        config.geometryConfig.cutouts.append(item)
        selectedCutoutID = item.id
    }
    
    func insertVertexOnLongestEdge(vertices: inout [NormalizedVertex]) {
        guard vertices.count >= 2 else { return }
        var bestIdx = 0
        var bestLen2 = -1.0
        for i in 0..<vertices.count {
            let j = (i + 1) % vertices.count
            let dx = vertices[j].x - vertices[i].x
            let dy = vertices[j].y - vertices[i].y
            let len2 = dx * dx + dy * dy
            if len2 > bestLen2 {
                bestLen2 = len2
                bestIdx = i
            }
        }
        let nextIdx = (bestIdx + 1) % vertices.count
        let midX = round(0.5 * (vertices[bestIdx].x + vertices[nextIdx].x) * 200) / 200
        let midY = round(0.5 * (vertices[bestIdx].y + vertices[nextIdx].y) * 200) / 200
        vertices.insert(NormalizedVertex(x: midX, y: midY), at: bestIdx + 1)
    }
    
    public func triggerCarvedMeshPreview() {
        let root = config.projectRoot
        let scratchGeomPath = "\(root)/scratch/geometry_config.json"
        if config.geometryConfig.enabled {
            try? config.geometryConfig.writeJSON(to: scratchGeomPath)
            previewManager.geometryJSONPath = scratchGeomPath
        } else {
            previewManager.geometryJSONPath = ""
        }
        previewManager.nx = config.nx
        previewManager.ny = config.ny
        previewManager.latticeSymmetry = config.latticeSymmetry
        previewManager.potentialMode = config.potentialMode
        previewManager.triangularReference = config.triangularReference
        previewManager.boundaryCondition = config.geometryConfig.enabled ? .fixed : config.boundaryCondition
        previewManager.beta = config.beta
        previewManager.bulkK = config.bulkK
        previewManager.useRotation = config.useRotation
        previewManager.rotationAngle = config.rotationAngle
        previewManager.cslM = config.cslM
        previewManager.cslN = config.cslN
        previewManager.cslKx = config.cslKx
        previewManager.cslKy = config.cslKy
        previewManager.generateInitialMeshPreview()
    }
    
}
