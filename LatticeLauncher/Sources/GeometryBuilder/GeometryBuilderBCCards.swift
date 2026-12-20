import SwiftUI

extension GeometryBuilderView {
    var stageProtocolBannerCard: some View {
        GroupBox(label: Label("Select Step to Edit in BCs & Indenter", systemImage: "arrow.triangle.branch")) {
            VStack(alignment: .leading, spacing: 8) {
                if config.protocolMode == .relaxThenLoad {
                    HStack(spacing: 4) {
                        ForEach(BCStagePreviewMode.allCases) { mode in
                            let isSelected = previewStage == mode
                            let activeColor = mode == .stage1Relax
                                ? Color(red: 0.16, green: 0.72, blue: 0.52)
                                : Color(red: 0.18, green: 0.62, blue: 0.78)
                            let borderColor = mode == .stage1Relax
                                ? Color(red: 0.45, green: 0.96, blue: 0.78)
                                : Color(red: 0.48, green: 0.90, blue: 0.98)
                            Button {
                                previewStage = mode
                            } label: {
                                HStack(spacing: 4) {
                                    Image(systemName: isSelected ? "checkmark.circle.fill" : "circle")
                                        .font(.system(size: 9, weight: .bold))
                                    Text(mode.rawValue)
                                        .font(.system(size: 10.5, weight: isSelected ? .bold : .medium))
                                        .lineLimit(1)
                                }
                                .foregroundColor(isSelected ? .white : BlueHour.ice.opacity(0.88))
                                .frame(maxWidth: .infinity)
                                .padding(.vertical, 5)
                                .padding(.horizontal, 6)
                                .background(
                                    RoundedRectangle(cornerRadius: 6)
                                        .fill(isSelected ? activeColor : BlueHour.midnight.opacity(0.75))
                                )
                                .overlay(
                                    RoundedRectangle(cornerRadius: 6)
                                        .strokeBorder(
                                            isSelected ? borderColor : BlueHour.steel.opacity(0.65),
                                            lineWidth: isSelected ? 1.3 : 0.8
                                        )
                                )
                            }
                            .buttonStyle(.plain)
                        }
                    }
                    .padding(3)
                    .background(
                        RoundedRectangle(cornerRadius: 8)
                            .fill(BlueHour.midnight.opacity(0.92))
                    )
                    .overlay(
                        RoundedRectangle(cornerRadius: 8)
                            .strokeBorder(BlueHour.steel.opacity(0.55), lineWidth: 1)
                    )
                } else {
                    HStack {
                        Label("Protocol Mode: \(config.protocolMode.shortTitle)", systemImage: "checkmark.seal.fill")
                            .font(.caption.bold())
                            .foregroundColor(Color(red: 0.45, green: 0.92, blue: 0.62))
                        Spacer()
                        Button("Switch to 2. Relax → Load") {
                            config.protocolMode = .relaxThenLoad
                            config.geometryConfig.microstructure.relax_only = false
                            previewStage = .stage2Load
                        }
                        .buttonStyle(.borderedProminent)
                        .controlSize(.mini)
                    }
                }
                
                if isViewingStage1RelaxBCs {
                    HStack(alignment: .top, spacing: 6) {
                        Circle().fill(Color.green).frame(width: 7, height: 7).padding(.top, 3)
                        VStack(alignment: .leading, spacing: 2) {
                            Text("Editing Relaxation Step BCs (\(config.geometryConfig.stage1_boundary_rules.filter(\.enabled).count) active rules)")
                                .font(.caption.bold())
                                .foregroundColor(Color(red: 0.45, green: 0.92, blue: 0.62))
                            Text("Boundary conditions used during the initial relaxation step before mechanical loading.")
                                .font(.system(size: 9.5))
                                .foregroundColor(.secondary)
                        }
                    }
                    .padding(7)
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .background(Color.green.opacity(0.12), in: RoundedRectangle(cornerRadius: 6))
                    .overlay(RoundedRectangle(cornerRadius: 6).strokeBorder(Color.green.opacity(0.55), lineWidth: 1))
                } else {
                    HStack(alignment: .top, spacing: 6) {
                        Circle().fill(Color(red: 0.31, green: 0.85, blue: 0.78)).frame(width: 7, height: 7).padding(.top, 3)
                        VStack(alignment: .leading, spacing: 2) {
                            Text("Editing Loading Step BCs & Indenter (\(config.geometryConfig.boundary_rules.filter(\.enabled).count) active rules)")
                                .font(.caption.bold())
                                .foregroundColor(BlueHour.ice)
                            Text("Boundary conditions and Nanoindenter used during the mechanical loading step.")
                                .font(.system(size: 9.5))
                                .foregroundColor(.secondary)
                        }
                    }
                    .padding(7)
                    .frame(maxWidth: .infinity, alignment: .leading)
                    .background(BlueHour.slate.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
                    .overlay(RoundedRectangle(cornerRadius: 6).strokeBorder(BlueHour.ice.opacity(0.55), lineWidth: 1))
                }
            }
            .padding(6)
        }
    }
    
    var boundaryConditionsCard: some View {
        GroupBox(label: Label(
            isViewingStage1RelaxBCs
                ? "Relaxation Step BCs"
                : "Loading Step BCs",
            systemImage: isViewingStage1RelaxBCs ? "checkmark.seal.fill" : "arrow.up.and.down.and.sparkles"
        )) {
            VStack(alignment: .leading, spacing: 8) {
                // Quick BC Templates (Stage-aware)
                ScrollView(.horizontal, showsIndicators: false) {
                    HStack(spacing: 6) {
                        if isViewingStage1RelaxBCs {
                            let s1 = config.geometryConfig.stage1_boundary_rules
                            let s2 = config.geometryConfig.boundary_rules
                            let kindOf = { (reg: BoundaryRegionSelector) -> BoundaryConditionKindModel? in
                                s1.first(where: { $0.enabled && $0.region == reg })?.kind
                            }
                            let isSameAsLoading = !s1.isEmpty && s1.count == s2.count && zip(s1, s2).allSatisfy { a, b in
                                a.region == b.region && a.kind == b.kind && a.affine_mode == b.affine_mode
                            }
                            let isGBRollerDefault = !isSameAsLoading && ((kindOf(.top) == .rollerX && kindOf(.bottom) == .rollerX && kindOf(.left) == .rollerY && kindOf(.right) == .free)
                                || (kindOf(.left) == .rollerY && kindOf(.right) == .rollerY && kindOf(.bottom) == .rollerX && kindOf(.top) == .free))
                            let is4EdgeRoller = !isSameAsLoading && ((kindOf(.top) == .rollerX && kindOf(.bottom) == .rollerX && kindOf(.left) == .rollerX && kindOf(.right) == .rollerX)
                                || (kindOf(.top) == .rollerY && kindOf(.bottom) == .rollerY && kindOf(.left) == .rollerY && kindOf(.right) == .rollerY))
                            let isIndentBase = !isSameAsLoading && (kindOf(.bottom) == .fixed && kindOf(.left) == .rollerY && kindOf(.right) == .rollerY && kindOf(.top) == .free)
                            let isAllFree = !isSameAsLoading && (kindOf(.bottom) == .free && kindOf(.top) == .free && kindOf(.left) == .free && kindOf(.right) == .free)
                            
                            selectableChipButton(title: "GB Roller (Default)", isSelected: isGBRollerDefault) {
                                config.geometryConfig.resetStage1ToGBFrameRollerBCs(forAngleDeg: config.geometryConfig.microstructure.gb_angle_deg)
                            }
                            selectableChipButton(title: "Same as Loading (α = 0)", isSelected: isSameAsLoading) {
                                config.geometryConfig.stage1_boundary_rules = config.geometryConfig.boundary_rules
                            }
                            selectableChipButton(title: "4-Edge Roller (Auto X/Y)", isSelected: is4EdgeRoller) {
                                let phiRad = config.geometryConfig.microstructure.gb_angle_deg * .pi / 180.0
                                let isVert = abs(cos(phiRad)) >= abs(sin(phiRad))
                                let rk: BoundaryConditionKindModel = isVert ? .rollerX : .rollerY
                                config.geometryConfig.stage1_boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert),
                                    BoundaryZoneRuleModel(region: .top, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert),
                                    BoundaryZoneRuleModel(region: .left, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert),
                                    BoundaryZoneRuleModel(region: .right, kind: rk, thickness_a0: 2.0, lock_x: !isVert, lock_y: isVert)
                                ]
                            }
                            selectableChipButton(title: "Indent Base (Bottom Fixed)", isSelected: isIndentBase) {
                                config.geometryConfig.stage1_boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .left, kind: .rollerY, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .right, kind: .rollerY, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5)
                                ]
                            }
                            selectableChipButton(title: "All Free Surface", isSelected: isAllFree) {
                                config.geometryConfig.stage1_boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .left, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .right, kind: .free, thickness_a0: 1.5)
                                ]
                            }
                        } else {
                            let s2 = config.geometryConfig.boundary_rules
                            let ruleOf = { (reg: BoundaryRegionSelector) -> BoundaryZoneRuleModel? in
                                s2.first(where: { $0.enabled && $0.region == reg })
                            }
                            let isIndentBase = ruleOf(.bottom)?.kind == .fixed && ruleOf(.left)?.kind == .rollerY && ruleOf(.right)?.kind == .rollerY && ruleOf(.top)?.kind == .free
                            let isShearGB = ruleOf(.left)?.kind == .fixed && ruleOf(.right)?.kind == .prescribed && abs((ruleOf(.right)?.uy ?? 0) - 1.0) < 0.01
                            let isTensionGB = ruleOf(.left)?.kind == .rollerY && ruleOf(.right)?.kind == .prescribed && abs((ruleOf(.right)?.ux ?? 0) - 1.0) < 0.01
                            let isTensionY = ruleOf(.bottom)?.kind == .fixed && ruleOf(.top)?.kind == .prescribed && abs((ruleOf(.top)?.uy ?? 0) - 1.0) < 0.01
                            let isCompY = ruleOf(.bottom)?.kind == .fixed && ruleOf(.top)?.kind == .prescribed && abs((ruleOf(.top)?.uy ?? 0) + 1.0) < 0.01
                            let isShearTop = ruleOf(.bottom)?.kind == .fixed && ruleOf(.top)?.kind == .prescribed && abs((ruleOf(.top)?.ux ?? 0) - 1.0) < 0.01
                            let isAffine = ruleOf(.outerPerimeter)?.kind == .affine
                            let isGBRoller2 = (ruleOf(.top)?.kind == .rollerX && ruleOf(.bottom)?.kind == .rollerX && ruleOf(.left)?.kind == .rollerY && ruleOf(.right)?.kind == .free)
                                || (ruleOf(.left)?.kind == .rollerY && ruleOf(.right)?.kind == .rollerY && ruleOf(.bottom)?.kind == .rollerX && ruleOf(.top)?.kind == .free)
                            
                            selectableChipButton(title: "Indent Base (Bottom Fixed)", isSelected: isIndentBase) {
                                config.geometryConfig.boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .left, kind: .rollerY, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .right, kind: .rollerY, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                                ]
                                config.geometryConfig.primary_stress_component = "indentation_load"
                            }
                            selectableChipButton(title: "Shear ∥ GB (Right +Y)", isSelected: isShearGB) {
                                config.geometryConfig.boundary_rules = [
                                    BoundaryZoneRuleModel(region: .left, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .right, kind: .prescribed, thickness_a0: 2.0, ux: 0.0, uy: 1.0, lock_x: true, lock_y: true),
                                    BoundaryZoneRuleModel(region: .bottom, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                                ]
                                config.geometryConfig.primary_stress_component = "sigma_xy"
                            }
                            selectableChipButton(title: "Tension ⊥ GB (Right +X)", isSelected: isTensionGB) {
                                config.geometryConfig.boundary_rules = [
                                    BoundaryZoneRuleModel(region: .left, kind: .rollerY, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .right, kind: .prescribed, thickness_a0: 2.0, ux: 1.0, uy: 0.0, lock_x: true, lock_y: false),
                                    BoundaryZoneRuleModel(region: .bottom, kind: .rollerX, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .top, kind: .rollerX, thickness_a0: 2.0),
                                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                                ]
                                config.geometryConfig.primary_stress_component = "sigma_xx"
                            }
                            selectableChipButton(title: "Tension (+Y)", isSelected: isTensionY) {
                                config.geometryConfig.boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .top, kind: .prescribed, thickness_a0: 2.0, ux: 0.0, uy: 1.0),
                                    BoundaryZoneRuleModel(region: .left, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .right, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                                ]
                                config.geometryConfig.primary_stress_component = "sigma_yy"
                            }
                            selectableChipButton(title: "Compression (-Y)", isSelected: isCompY) {
                                config.geometryConfig.boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .top, kind: .prescribed, thickness_a0: 2.0, ux: 0.0, uy: -1.0),
                                    BoundaryZoneRuleModel(region: .left, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .right, kind: .free, thickness_a0: 1.5),
                                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                                ]
                                config.geometryConfig.primary_stress_component = "sigma_yy"
                            }
                            selectableChipButton(title: "Shear Grips (Top +X)", isSelected: isShearTop) {
                                config.geometryConfig.boundary_rules = [
                                    BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .top, kind: .prescribed, thickness_a0: 2.0, ux: 1.0, uy: 0.0),
                                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                                ]
                                config.geometryConfig.primary_stress_component = "sigma_xy"
                            }
                            selectableChipButton(title: "Affine Shear Box", isSelected: isAffine && (ruleOf(.outerPerimeter)?.affine_mode ?? "") == "simple_shear_x") {
                                config.geometryConfig.boundary_rules = [
                                    BoundaryZoneRuleModel(region: .outerPerimeter, kind: .affine, thickness_a0: 2.0, affine_mode: "simple_shear_x"),
                                    BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                                ]
                                config.geometryConfig.primary_stress_component = "sigma_xy"
                            }
                            selectableChipButton(title: "Radial Outward (+ε_r)", isSelected: isAffine && ["radial_outward", "biaxial"].contains(ruleOf(.outerPerimeter)?.affine_mode ?? "")) {
                                config.applyMechanicalLoading(.radialExpansionOutward)
                            }
                            selectableChipButton(title: "Radial Inward (-ε_r)", isSelected: isAffine && ["radial_inward", "biaxial_compression"].contains(ruleOf(.outerPerimeter)?.affine_mode ?? "")) {
                                config.applyMechanicalLoading(.radialCompressionInward)
                            }
                            selectableChipButton(title: "GB Roller (Auto X/Y)", isSelected: isGBRoller2) {
                                config.geometryConfig.applyGBFrameRollerBCs(forAngleDeg: config.geometryConfig.microstructure.gb_angle_deg)
                            }
                        }
                    }
                    .padding(.vertical, 2)
                }
                
                ForEach(activeEditingRulesBinding) { $rule in
                    VStack(alignment: .leading, spacing: 5) {
                        HStack {
                            Toggle("", isOn: $rule.enabled)
                                .labelsHidden()
                                .controlSize(.mini)
                            Picker("", selection: $rule.region) {
                                ForEach(BoundaryRegionSelector.allCases) { reg in
                                    Text(reg.displayName).tag(reg)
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
                            .frame(width: 125)
                            .onChange(of: rule.kind) { newKind in
                                if newKind == .rollerX {
                                    rule.lock_x = false
                                    rule.lock_y = true
                                } else if newKind == .rollerY {
                                    rule.lock_x = true
                                    rule.lock_y = false
                                } else if newKind == .fixed || newKind == .prescribed {
                                    if !rule.lock_x && !rule.lock_y {
                                        rule.lock_x = true
                                        rule.lock_y = true
                                    }
                                }
                            }
                            
                            Button(role: .destructive, action: {
                                let idToRemove = rule.id
                                if isViewingStage1RelaxBCs {
                                    config.geometryConfig.stage1_boundary_rules.removeAll { $0.id == idToRemove }
                                } else {
                                    config.geometryConfig.boundary_rules.removeAll { $0.id == idToRemove }
                                }
                            }) {
                                Image(systemName: "xmark.circle")
                                    .font(.caption2)
                            }
                            .buttonStyle(.borderless)
                        }

                        if rule.region == .customBox {
                            VStack(alignment: .leading, spacing: 3) {
                                Text("Custom Box Bounds in [0, 1]:").font(.caption2).foregroundColor(BlueHour.ice)
                                HStack(spacing: 6) {
                                    Text("X:").font(.caption2.bold())
                                    DoubleField(title: "0.0", value: $rule.box_x_min, width: 44)
                                    Text("→").font(.caption2).foregroundColor(.secondary)
                                    DoubleField(title: "1.0", value: $rule.box_x_max, width: 44)
                                    
                                    Text("Y:").font(.caption2.bold())
                                    DoubleField(title: "0.0", value: $rule.box_y_min, width: 44)
                                    Text("→").font(.caption2).foregroundColor(.secondary)
                                    DoubleField(title: "1.0", value: $rule.box_y_max, width: 44)
                                }
                            }
                        }
                        
                        if rule.kind == .prescribed {
                            VStack(alignment: .leading, spacing: 4) {
                                HStack(spacing: 6) {
                                    Text("Grip Δu/α:").font(.caption2).foregroundColor(.secondary)
                                    Text("ux:").font(.caption2.bold())
                                    BlueHourSegmentedPicker(
                                        selection: Binding(
                                            get: { BoundaryZoneRuleModel.snapUnitDirection(rule.ux) },
                                            set: { rule.ux = $0 }
                                        ),
                                        items: [
                                            BlueHourTabItem(-1.0, title: "-1"),
                                            BlueHourTabItem(0.0, title: "0"),
                                            BlueHourTabItem(1.0, title: "+1")
                                        ],
                                        scale: .micro
                                    )
                                    .opacity(rule.lock_x ? 1.0 : 0.45)
                                    .disabled(!rule.lock_x)

                                    Text("uy:").font(.caption2.bold())
                                    BlueHourSegmentedPicker(
                                        selection: Binding(
                                            get: { BoundaryZoneRuleModel.snapUnitDirection(rule.uy) },
                                            set: { rule.uy = $0 }
                                        ),
                                        items: [
                                            BlueHourTabItem(-1.0, title: "-1"),
                                            BlueHourTabItem(0.0, title: "0"),
                                            BlueHourTabItem(1.0, title: "+1")
                                        ],
                                        scale: .micro
                                    )
                                    .opacity(rule.lock_y ? 1.0 : 0.45)
                                    .disabled(!rule.lock_y)

                                    Text("Strip (a₀):").font(.caption2)
                                    DoubleField(title: "2.0", value: $rule.thickness_a0, width: 42)
                                }
                                HStack(spacing: 12) {
                                    Text("Active DOFs:").font(.caption2).foregroundColor(.secondary)
                                    Toggle("Lock ux", isOn: $rule.lock_x)
                                        .font(.caption2)
                                        .controlSize(.mini)
                                    Toggle("Lock uy", isOn: $rule.lock_y)
                                        .font(.caption2)
                                        .controlSize(.mini)
                                    Spacer()
                                    Text(rule.lock_x && rule.lock_y ? "Both Prescribed" : (rule.lock_x ? "Free uy (Roller)" : (rule.lock_y ? "Free ux (Roller)" : "All Free")))
                                        .font(.system(size: 9.5, weight: .medium))
                                        .foregroundColor(Color(red: 0.98, green: 0.72, blue: 0.24))
                                }
                            }
                        } else if rule.kind == .fixed {
                            VStack(alignment: .leading, spacing: 4) {
                                HStack(spacing: 8) {
                                    Text("Clamped Strip Thickness (in a₀):").font(.caption2).foregroundColor(.secondary)
                                    Spacer()
                                    DoubleField(title: "2.0", value: $rule.thickness_a0, width: 52)
                                }
                                HStack(spacing: 12) {
                                    Text("Clamped DOFs:").font(.caption2).foregroundColor(.secondary)
                                    Toggle("Lock ux = 0", isOn: $rule.lock_x)
                                        .font(.caption2)
                                        .controlSize(.mini)
                                    Toggle("Lock uy = 0", isOn: $rule.lock_y)
                                        .font(.caption2)
                                        .controlSize(.mini)
                                    Spacer()
                                }
                            }
                        } else if rule.kind == .rollerX || rule.kind == .rollerY {
                            HStack(spacing: 8) {
                                Text(rule.kind == .rollerX ? "Free ux, Fix uy = 0 (Strip in a₀):" : "Fix ux = 0, Free uy (Strip in a₀):")
                                    .font(.caption2)
                                    .foregroundColor(Color(red: 0.98, green: 0.72, blue: 0.24))
                                Spacer()
                                DoubleField(title: "2.0", value: $rule.thickness_a0, width: 52)
                            }
                        } else if rule.kind == .forceGrip {
                            VStack(alignment: .leading, spacing: 4) {
                                HStack(spacing: 6) {
                                    Text("Grip stress per unit α:").font(.caption2).foregroundColor(.secondary)
                                    Text("tx:").font(.caption2.bold())
                                    DoubleField(title: "0.0", value: $rule.tx, width: 48)
                                    Text("ty:").font(.caption2.bold())
                                    DoubleField(title: "1.0", value: $rule.ty, width: 48)
                                    Text("Strip:").font(.caption2)
                                    DoubleField(title: "2.0", value: $rule.thickness_a0, width: 42)
                                }
                                HStack(spacing: 12) {
                                    Text("Unloaded axis:").font(.caption2).foregroundColor(.secondary)
                                    Toggle("Hold ux", isOn: $rule.lock_x)
                                        .font(.caption2)
                                        .controlSize(.mini)
                                        .disabled(abs(rule.tx) > 0)
                                    Toggle("Hold uy", isOn: $rule.lock_y)
                                        .font(.caption2)
                                        .controlSize(.mini)
                                        .disabled(abs(rule.ty) > 0)
                                }
                                Text("Load-controlled testing machine: the gripped atoms move together (flat grip), and the grip displacement is solved so the total force is α·t₀·L_face. Needs another boundary (e.g. the opposite edge clamped).")
                                    .font(.system(size: 9.5))
                                    .foregroundColor(.secondary)
                                    .fixedSize(horizontal: false, vertical: true)
                            }
                        } else if rule.kind == .traction {
                            VStack(alignment: .leading, spacing: 4) {
                                HStack(spacing: 8) {
                                    Picker("Dead Load", selection: $rule.traction_mode) {
                                        Text("Cartesian t = α·(tx, ty)").tag("cartesian")
                                        Text("Pressure Pull (+α·n)").tag("radial_outward")
                                        Text("Pressure Push (−α·n)").tag("radial_inward")
                                        Text("Rim Shear (α·θ̂)").tag("circumferential_shear")
                                        Text("Bending Moment M(α)").tag("bending_moment")
                                    }
                                    .controlSize(.mini)
                                    Text("Strip:").font(.caption2)
                                    DoubleField(title: "2.0", value: $rule.thickness_a0, width: 42)
                                }
                                if rule.traction_mode == "cartesian" {
                                    HStack(spacing: 6) {
                                        Text("t₀ per unit α:").font(.caption2).foregroundColor(.secondary)
                                        Text("tx:").font(.caption2.bold())
                                        DoubleField(title: "0.0", value: $rule.tx, width: 48)
                                        Text("ty:").font(.caption2.bold())
                                        DoubleField(title: "1.0", value: $rule.ty, width: 48)
                                    }
                                }
                                Text("Force control: α is the nominal traction (stress units) on the outermost atoms; the loaded atoms stay free and may slip.")
                                    .font(.system(size: 9.5))
                                    .foregroundColor(.secondary)
                                    .fixedSize(horizontal: false, vertical: true)
                            }
                        } else if rule.kind == .affine {
                            HStack(spacing: 8) {
                                Picker("Affine Mode", selection: $rule.affine_mode) {
                                    Text("Simple Shear X").tag("simple_shear_x")
                                    Text("Uniaxial Y").tag("uniaxial_y")
                                    Text("Uniaxial X").tag("uniaxial_x")
                                    Text("Simple Shear Y").tag("simple_shear_y")
                                    Text("Pure Shear").tag("pure_shear")
                                    Text("Radial Outward (+ε_r)").tag("radial_outward")
                                    Text("Radial Inward (-ε_r)").tag("radial_inward")
                                    Text("Circumferential Torsion").tag("circumferential_shear")
                                    Text("Pure Bending (Finite Arc)").tag("bending_finite")
                                    Text("Pure Bending (Small-Strain)").tag("bending")
                                    Text("Biaxial (legacy = Radial Outward)").tag("biaxial")
                                }
                                .controlSize(.mini)
                                Text("Strip:").font(.caption2)
                                DoubleField(title: "2.0", value: $rule.thickness_a0, width: 42)
                            }
                        }
                    }
                    .padding(6)
                    .background(BlueHour.midnight.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
                }
                
                if !isViewingStage1RelaxBCs {
                    deadLoadPresetRow
                }

                Button("+ Add Boundary Zone Rule") {
                    if isViewingStage1RelaxBCs {
                        config.geometryConfig.stage1_boundary_rules.append(
                            BoundaryZoneRuleModel(region: .top, kind: .rollerX, thickness_a0: 1.5, ux: 0.0, uy: 0.0, lock_x: false, lock_y: true)
                        )
                    } else {
                        config.geometryConfig.boundary_rules.append(
                            BoundaryZoneRuleModel(region: .top, kind: .prescribed, thickness_a0: 2.0, ux: 0.0, uy: 1.0)
                        )
                    }
                }
                .buttonStyle(.bordered)
                .controlSize(.mini)
            }
            .padding(6)
        }
    }
    
    // MARK: - Dead-Load (Force Control) Presets
    var deadLoadPresetRow: some View {
        VStack(alignment: .leading, spacing: 4) {
            Text("Force Control (Dead Load, α = nominal stress):")
                .font(.system(size: 9.5, weight: .semibold))
                .foregroundColor(BlueHour.mist)
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 5) {
                    selectableChipButton(title: "Dead-Load Tension σ_yy = α", isSelected: false) {
                        setDeadLoad([
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                            BoundaryZoneRuleModel(region: .top, kind: .traction, thickness_a0: 2.0, ux: 0.0, uy: 0.0,
                                                  traction_mode: "cartesian", tx: 0.0, ty: 1.0)
                        ])
                    }
                    .help("Bottom clamped, uniform dead-load tension on the top surface. The top atoms stay free.")
                    selectableChipButton(title: "Dead-Load Shear τ = α", isSelected: false) {
                        setDeadLoad([
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                            BoundaryZoneRuleModel(region: .top, kind: .traction, thickness_a0: 2.0, ux: 0.0, uy: 0.0,
                                                  traction_mode: "cartesian", tx: 1.0, ty: 0.0)
                        ])
                    }
                    .help("Bottom clamped, uniform dead-load shear traction on the top surface.")
                    selectableChipButton(title: "Force-Grip Tension σ = α", isSelected: false) {
                        setDeadLoad([
                            BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                            BoundaryZoneRuleModel(region: .top, kind: .forceGrip, thickness_a0: 2.0, ux: 0.0, uy: 0.0,
                                                  lock_x: true, lock_y: false, tx: 0.0, ty: 1.0)
                        ])
                    }
                    .help("Bottom clamped; a rigid flat top grip pulled with total force α·L (load-controlled tensile test).")
                    selectableChipButton(title: "Pressurized Hole p = α", isSelected: false) {
                        setDeadLoad([
                            BoundaryZoneRuleModel(region: .outerPerimeter, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                            BoundaryZoneRuleModel(region: .holeSurfaces, kind: .traction, thickness_a0: 1.5, ux: 0.0, uy: 0.0,
                                                  traction_mode: "radial_outward", tx: 0.0, ty: 0.0)
                        ])
                    }
                    .disabled(!hasEnabledAreaCutout)
                    .opacity(hasEnabledAreaCutout ? 1.0 : 0.45)
                    .help(hasEnabledAreaCutout
                          ? "Outer boundary clamped, internal pressure p = α on every hole rim (cavity expansion)."
                          : "Add a hole (circle, ellipse or polygon cutout) first.")
                    selectableChipButton(title: "Bending Moment M = α", isSelected: false) {
                        setDeadLoad([
                            BoundaryZoneRuleModel(region: .left, kind: .traction, thickness_a0: 2.0, ux: 0.0, uy: 0.0,
                                                  traction_mode: "bending_moment", tx: 0.0, ty: 0.0),
                            BoundaryZoneRuleModel(region: .right, kind: .traction, thickness_a0: 2.0, ux: 0.0, uy: 0.0,
                                                  traction_mode: "bending_moment", tx: 0.0, ty: 0.0)
                        ])
                    }
                    .help("Self-equilibrated linear bending-moment dead load on left and right ends (top & bottom free, zero net force/torque).")
                }
            }
            if let issue = config.tractionBalanceIssue {
                Label(issue, systemImage: "exclamationmark.triangle.fill")
                    .font(.system(size: 9.5))
                    .foregroundColor(.orange)
                    .fixedSize(horizontal: false, vertical: true)
            }
        }
    }

    func setDeadLoad(_ rules: [BoundaryZoneRuleModel]) {
        config.mode = .positive
        config.boundaryCondition = .fixed
        config.geometryConfig.enabled = true
        config.geometryConfig.indenter.enabled = false
        config.geometryConfig.boundary_rules = rules
        config.geometryConfig.primary_stress_component = "auto"
    }

    // MARK: - Disk / Shape Loading Helpers
    func setOuterAffine(_ mode: String, stress: String, holeKind: BoundaryConditionKindModel = .free) {
        config.mode = .positive
        config.boundaryCondition = .fixed
        config.geometryConfig.enabled = true
        config.geometryConfig.indenter.enabled = false
        config.geometryConfig.boundary_rules = [
            BoundaryZoneRuleModel(region: .outerPerimeter, kind: .affine, thickness_a0: 2.0, affine_mode: mode),
            BoundaryZoneRuleModel(region: .holeSurfaces, kind: holeKind, thickness_a0: 1.5, ux: 0.0, uy: 0.0)
        ]
        config.geometryConfig.primary_stress_component = stress
    }

    /// Torsion needs a clamped inner boundary: an enabled area cutout plus a fixed hole_surfaces rule.
    var torsionHasClampedHole: Bool {
        let g = config.geometryConfig
        let hasAreaHole = g.cutouts.contains { $0.enabled && [.circle, .ellipse, .polygon].contains($0.type) }
        let holeFixed = g.boundary_rules.contains { $0.enabled && $0.region == .holeSurfaces && $0.kind == .fixed }
        return hasAreaHole && holeFixed
    }

    var hasEnabledAreaCutout: Bool {
        config.geometryConfig.cutouts.contains { $0.enabled && [.circle, .ellipse, .polygon].contains($0.type) }
    }

    /// One-click annulus: centred circular hole (r = 0.35 R) clamped, outer rim rotated rigidly.
    func makeAnnulusTorsion() {
        if !hasEnabledAreaCutout {
            let r = 0.35 * config.geometryConfig.disk_radius
            config.geometryConfig.cutouts.append(
                GeometryCutoutItem(type: .circle, cx: 0.50, cy: 0.50, rx: r, ry: r)
            )
        }
        setOuterAffine("circumferential_shear", stress: "torque", holeKind: .fixed)
    }
    
    var currentOuterAffineMode: String? {
        config.geometryConfig.boundary_rules.first(where: { $0.enabled && $0.region == .outerPerimeter && $0.kind == .affine })?.affine_mode
    }
    
    var diskLoadingChips: some View {
        let m = currentOuterAffineMode ?? ""
        let rules = config.geometryConfig.boundary_rules.filter(\.enabled)
        let isDiametral = rules.contains { $0.region == .bottom && $0.kind == .fixed } &&
            rules.contains { $0.region == .top && $0.kind == .prescribed && $0.uy < -0.5 }
        return VStack(alignment: .leading, spacing: 4) {
            Text("Disk Loading (rim BCs, centered at disk center):")
                .font(.system(size: 9.5, weight: .semibold))
                .foregroundColor(BlueHour.mist)
            ScrollView(.horizontal, showsIndicators: false) {
                HStack(spacing: 5) {
                    selectableChipButton(title: "Radial Outward Pull (+ε_r)", isSelected: m == "radial_outward" || m == "biaxial") {
                        setOuterAffine("radial_outward", stress: "hydrostatic")
                    }
                    selectableChipButton(title: "Radial Inward Push (-ε_r)", isSelected: m == "radial_inward" || m == "biaxial_compression") {
                        setOuterAffine("radial_inward", stress: "hydrostatic")
                    }
                    selectableChipButton(title: "Pure Shear", isSelected: m == "pure_shear") {
                        setOuterAffine("pure_shear", stress: "auto")
                    }
                    selectableChipButton(title: "Circumferential Torsion", isSelected: m == "circumferential_shear" || m == "torsion") {
                        setOuterAffine("circumferential_shear", stress: "torque", holeKind: .fixed)
                    }
                    .disabled(!torsionHasClampedHole)
                    .opacity(torsionHasClampedHole ? 1.0 : 0.45)
                    .help(torsionHasClampedHole
                          ? "Rotate the outer rim rigidly about the disk centre (θ = α rad) with the hole clamped; reports the rim torque."
                          : "Torsion needs a clamped inner boundary; a free disk only rotates rigidly. Add a hole with a fixed hole_surfaces rule, or use \"Make annulus + torsion\".")
                    if !torsionHasClampedHole {
                        selectableChipButton(title: "Make Annulus + Torsion", isSelected: false) {
                            makeAnnulusTorsion()
                        }
                        .help("Adds a centred circular hole (r = 0.35 R) clamped on its rim, and rotates the outer rim (circumferential_shear). Reports torque.")
                    }
                    selectableChipButton(title: "Diametral Compression (Caps)", isSelected: isDiametral) {
                        config.applyMechanicalLoading(.uniaxialCompY)
                    }
                }
            }
        }
        .padding(.top, 2)
    }
    
    /// Called only from the shape picker's setter (a user choice), never for presets or loaded configs.

    var nanoindenterCard: some View {
        NanoindenterCardView(config: config)
    }
    
}

// MARK: - Nanoindenter Card View
struct NanoindenterCardView: View {
    @ObservedObject var config: SimulationConfig
    
    var body: some View {
        GroupBox(label: Label("Loading Step: Nanoindenter Contact Tool", systemImage: "arrow.down.to.line.compact")) {
            VStack(alignment: .leading, spacing: 8) {
                Toggle("Enable Nanoindenter Tool", isOn: $config.geometryConfig.indenter.enabled)
                    .font(.caption.bold())
                    .onChange(of: config.geometryConfig.indenter.enabled) { enabled in
                        if enabled {
                            config.geometryConfig.enabled = true
                            config.boundaryCondition = .fixed
                            config.geometryConfig.primary_stress_component = "indentation_load"
                            config.geometryConfig.boundary_rules = [
                                BoundaryZoneRuleModel(region: .bottom, kind: .fixed, thickness_a0: 2.0, ux: 0.0, uy: 0.0),
                                BoundaryZoneRuleModel(region: .left, kind: .rollerY, thickness_a0: 2.0),
                                BoundaryZoneRuleModel(region: .right, kind: .rollerY, thickness_a0: 2.0),
                                BoundaryZoneRuleModel(region: .top, kind: .free, thickness_a0: 1.5),
                                BoundaryZoneRuleModel(region: .holeSurfaces, kind: .free, thickness_a0: 1.5)
                            ]
                        }
                    }
                
                if config.geometryConfig.indenter.enabled {
                    VStack(alignment: .leading, spacing: 8) {
                        Picker("Tip Shape", selection: $config.geometryConfig.indenter.shape) {
                            ForEach(IndenterShapeModel.allCases) { s in
                                Text(s.displayName).tag(s)
                            }
                        }
                        .pickerStyle(.menu)
                        
                        Picker("Contact Enforcement", selection: $config.geometryConfig.indenter.contact_mode) {
                            ForEach(IndenterContactModeModel.allCases) { m in
                                Text(m.displayName).tag(m)
                            }
                        }
                        .pickerStyle(.menu)
                        
                        if config.geometryConfig.indenter.contact_mode == .penalty {
                            HStack {
                                Text("Penalty Stiffness kc:")
                                    .font(.caption2.bold())
                                Spacer()
                                DoubleField(title: "100.0", value: $config.geometryConfig.indenter.penalty_stiffness, width: 60)
                            }
                        }
                        
                        HStack {
                            Text(config.geometryConfig.indenter.shape == .flatPunch ? "Half-Width R (in a₀):" : "Tip Radius / Cap R (in a₀):")
                                .font(.caption2.bold())
                            Spacer()
                            DoubleField(title: "25.0", value: $config.geometryConfig.indenter.radius_a0, width: 60)
                        }
                        
                        if config.geometryConfig.indenter.shape == .wedge {
                            HStack {
                                Text("Wedge Half-Angle θ (°):")
                                    .font(.caption2.bold())
                                Spacer()
                                Slider(value: $config.geometryConfig.indenter.wedge_half_angle_deg, in: 15.0...85.0)
                                    .frame(width: 75)
                                DoubleField(title: "70.3", value: $config.geometryConfig.indenter.wedge_half_angle_deg, width: 48, minValue: 15.0, maxValue: 85.0)
                            }
                        }
                        
                        HStack {
                            Text("Indenter Center X:")
                                .font(.caption2.bold())
                            Spacer()
                            Slider(value: $config.geometryConfig.indenter.cx, in: 0.1...0.9)
                                .frame(width: 80)
                            DoubleField(title: "0.50", value: $config.geometryConfig.indenter.cx, width: 50)
                        }
                        
                        HStack {
                            Text("Max Depth δ_max (in a₀):")
                                .font(.caption2.bold())
                            Spacer()
                            DoubleField(title: "5.0", value: $config.geometryConfig.indenter.max_depth_a0, width: 60)
                        }
                        
                        Toggle("Subsurface Cushion Buffer", isOn: $config.geometryConfig.indenter.cushion_subsurface)
                            .font(.caption2)
                        
                        if config.geometryConfig.indenter.cushion_subsurface {
                            HStack {
                                Text("Cushion Offset (in a₀):")
                                    .font(.caption2)
                                Spacer()
                                DoubleField(title: "0.20", value: $config.geometryConfig.indenter.cushion_offset_a0, width: 60)
                            }
                        }
                        
                        Divider()
                        
                        HStack {
                            VStack(alignment: .leading, spacing: 2) {
                                Text("Save VTK every N steps:")
                                    .font(.caption2.bold())
                                Text("Snapshots for defect nucleation")
                                    .font(.system(size: 8.5))
                                    .foregroundColor(.secondary)
                            }
                            Spacer()
                            IntField(title: "50", value: $config.saveVTKInterval, width: 60)
                        }
                    }
                    .padding(6)
                    .background(BlueHour.midnight.opacity(0.45), in: RoundedRectangle(cornerRadius: 6))
                }
            }
            .padding(6)
        }
    }
}
