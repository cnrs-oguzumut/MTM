import SwiftUI
import AppKit

// MARK: - "Blue Hour" Color Palette
// Swatches from darkest to lightest:
// 1. Abyss     #111622 / #0D1623 (RGB:  13,  22,  35)
// 2. Midnight  #1E293B / #1D293E (RGB:  29,  41,  62)
// 3. Slate     #31435F           (RGB:  49,  67,  95)
// 4. Steel     #586C89           (RGB:  88, 108, 137)
// 5. Mist      #97A8C0           (RGB: 151, 168, 192)
// 6. Ice       #D2E0ED           (RGB: 210, 224, 237)

public enum BlueHour {
    // Dynamic Light/Dark adaptive palette forwarded from AppTheme so all legacy & new views adapt automatically
    public static let abyss    = AppTheme.windowBackground
    public static let midnight = AppTheme.controlSurface
    public static let slate    = AppTheme.elevatedSurface
    public static let steel    = AppTheme.textSecondary
    public static let mist     = AppTheme.textSecondary
    public static let ice      = AppTheme.textPrimary

    // Semantic surface & UI tokens
    public static let windowBackground  = AppTheme.windowBackground
    public static let canvasBackground  = AppTheme.canvasBackground
    public static let sidebarBackground = AppTheme.sidebarBackground
    public static let controlSurface    = AppTheme.controlSurface
    public static let cardSurface       = AppTheme.cardSurface
    public static let elevatedSurface   = AppTheme.elevatedSurface
    public static let pillSurface       = AppTheme.elevatedSurface.opacity(0.65)
    public static let border            = AppTheme.border
    public static let accent            = AppTheme.accent
    public static let brightAccent      = AppTheme.textSecondary
    public static let textPrimary       = AppTheme.textPrimary
    public static let textSecondary     = AppTheme.textSecondary

    // High-contrast interactive state tokens
    public static let activeAccent      = AppTheme.accent
    public static let tabTrack          = AppTheme.tabTrack
    public static let activeTabFill     = Color(red: 0.08, green: 0.50, blue: 0.46)
    public static let activeTabBorder   = Color(red: 0.25, green: 0.80, blue: 0.72)

    // Semantic metric tab fills & borders (>= 4.5:1 white text contrast)
    public static let stressTabFill     = Color(red: 0.13, green: 0.39, blue: 0.82)
    public static let stressTabBorder   = Color(red: 0.45, green: 0.73, blue: 1.00)
    public static let energyTabFill     = Color(red: 0.43, green: 0.22, blue: 0.78)
    public static let energyTabBorder   = Color(red: 0.74, green: 0.58, blue: 1.00)
    public static let eigenTabFill      = Color(red: 0.06, green: 0.48, blue: 0.45)
    public static let eigenTabBorder    = Color(red: 0.35, green: 0.92, blue: 0.84)
    public static let gbTabFill         = Color(red: 0.09, green: 0.50, blue: 0.27)
    public static let gbTabBorder       = Color(red: 0.43, green: 0.91, blue: 0.61)

    // NSColor counterparts for AppKit window configuration
    public static let nsAbyss = AppTheme.nsWindowBackground
    public static let nsMidnight = AppTheme.nsControlSurface
}

// MARK: - High-Contrast Segmented Picker & Toggle Chip Controls

public enum BlueHourControlScale {
    case micro      // Tight inline cells (e.g. Free | Fix | Drive)
    case compact    // Toolbars & sub-headers
    case regular    // Primary sidebar & chart tabs
    case prominent  // Global workspace switcher

    var fontSize: CGFloat {
        switch self {
        case .micro:     return 9.5
        case .compact:   return 10.5
        case .regular:   return 11.5
        case .prominent: return 12.0
        }
    }

    var iconSize: CGFloat {
        switch self {
        case .micro:     return 8.5
        case .compact:   return 9.5
        case .regular:   return 10.5
        case .prominent: return 11.5
        }
    }

    var hPadding: CGFloat {
        switch self {
        case .micro:     return 5
        case .compact:   return 8
        case .regular:   return 10
        case .prominent: return 13
        }
    }

    var vPadding: CGFloat {
        switch self {
        case .micro:     return 3
        case .compact:   return 4
        case .regular:   return 5
        case .prominent: return 5.5
        }
    }

    var cornerRadius: CGFloat {
        switch self {
        case .micro:     return 5
        case .compact:   return 6
        case .regular:   return 7
        case .prominent: return 8
        }
    }
}

public struct BlueHourTabItem<Value: Hashable>: Identifiable {
    public var id: Value { value }
    public let value: Value
    public let title: String
    public var icon: String?
    public var badge: String?
    public var hasData: Bool
    public var liveDotColor: Color?
    public var activeFill: Color
    public var activeBorder: Color
    public var helpText: String?

    public init(
        _ value: Value,
        title: String,
        icon: String? = nil,
        badge: String? = nil,
        hasData: Bool = true,
        liveDotColor: Color? = nil,
        activeFill: Color = BlueHour.activeTabFill,
        activeBorder: Color = BlueHour.activeTabBorder,
        helpText: String? = nil
    ) {
        self.value = value
        self.title = title
        self.icon = icon
        self.badge = badge
        self.hasData = hasData
        self.liveDotColor = liveDotColor
        self.activeFill = activeFill
        self.activeBorder = activeBorder
        self.helpText = helpText
    }
}

public struct BlueHourSegmentedPicker<Value: Hashable>: View {
    @Binding public var selection: Value
    public let items: [BlueHourTabItem<Value>]
    public var scale: BlueHourControlScale
    public var expandEqually: Bool

    @State private var hoveredValue: Value? = nil

    public init(
        selection: Binding<Value>,
        items: [BlueHourTabItem<Value>],
        scale: BlueHourControlScale = .regular,
        expandEqually: Bool = false
    ) {
        self._selection = selection
        self.items = items
        self.scale = scale
        self.expandEqually = expandEqually
    }

    public var body: some View {
        HStack(spacing: 2) {
            ForEach(items) { item in
                let isSelected = (selection == item.value)
                let isHovered = (hoveredValue == item.value)

                Button {
                    withAnimation(.easeOut(duration: 0.13)) {
                        selection = item.value
                    }
                } label: {
                    HStack(spacing: 4.5) {
                        if let dotColor = item.liveDotColor {
                            Circle()
                                .fill(isSelected ? Color.white : dotColor)
                                .frame(width: 6, height: 6)
                                .shadow(color: dotColor.opacity(0.65), radius: 2)
                        }
                        if let icon = item.icon {
                            Image(systemName: icon)
                                .font(.system(size: scale.iconSize, weight: isSelected ? .bold : .medium))
                        }
                        Text(item.title)
                            .font(.system(size: scale.fontSize, weight: isSelected ? .bold : .medium))
                            .lineLimit(1)
                            .fixedSize(horizontal: !expandEqually, vertical: true)
                        if let badge = item.badge, !badge.isEmpty {
                            Text(badge)
                                .font(.system(size: max(8.5, scale.fontSize - 2.0), weight: .bold, design: .monospaced))
                                .padding(.horizontal, 4.5)
                                .padding(.vertical, 1)
                                .background(
                                    Capsule()
                                        .fill(isSelected ? Color.black.opacity(0.28) : BlueHour.slate.opacity(0.65))
                                )
                                .foregroundColor(isSelected ? .white : BlueHour.ice)
                        }
                    }
                    .foregroundColor(
                        isSelected
                        ? .white
                        : (item.hasData
                           ? (isHovered ? BlueHour.ice : BlueHour.mist)
                           : (isHovered ? BlueHour.mist.opacity(0.78) : BlueHour.mist.opacity(0.45)))
                    )
                    .padding(.horizontal, scale.hPadding)
                    .padding(.vertical, scale.vPadding)
                    .frame(maxWidth: expandEqually ? .infinity : nil)
                    .contentShape(RoundedRectangle(cornerRadius: scale.cornerRadius, style: .continuous))
                    .background(
                        RoundedRectangle(cornerRadius: scale.cornerRadius, style: .continuous)
                            .fill(
                                isSelected
                                ? item.activeFill
                                : (isHovered ? BlueHour.slate.opacity(0.38) : Color.clear)
                            )
                    )
                    .overlay(
                        RoundedRectangle(cornerRadius: scale.cornerRadius, style: .continuous)
                            .strokeBorder(
                                isSelected
                                ? item.activeBorder
                                : (isHovered ? BlueHour.steel.opacity(0.45) : Color.clear),
                                lineWidth: isSelected ? 1.25 : 0.8
                            )
                    )
                    .shadow(color: isSelected ? item.activeFill.opacity(0.38) : .clear, radius: 3, y: 1)
                }
                .buttonStyle(.plain)
                .onHover { hovering in
                    if hovering {
                        hoveredValue = item.value
                    } else if hoveredValue == item.value {
                        hoveredValue = nil
                    }
                }
                .help(item.helpText ?? item.title)
            }
        }
        .padding(2.5)
        .background(
            RoundedRectangle(cornerRadius: scale.cornerRadius + 2.5, style: .continuous)
                .fill(BlueHour.tabTrack)
        )
        .overlay(
            RoundedRectangle(cornerRadius: scale.cornerRadius + 2.5, style: .continuous)
                .strokeBorder(BlueHour.steel.opacity(0.42), lineWidth: 1)
        )
    }
}

public struct BlueHourToggleChip: View {
    public let title: String
    public var icon: String?
    public var badge: String?
    @Binding public var isOn: Bool
    public var showsCheckmark: Bool
    public var activeFill: Color
    public var activeBorder: Color
    public var scale: BlueHourControlScale
    public var helpText: String?

    @State private var isHovered: Bool = false

    public init(
        _ title: String,
        icon: String? = nil,
        badge: String? = nil,
        isOn: Binding<Bool>,
        showsCheckmark: Bool = true,
        activeFill: Color = BlueHour.activeTabFill,
        activeBorder: Color = BlueHour.activeTabBorder,
        scale: BlueHourControlScale = .compact,
        helpText: String? = nil
    ) {
        self.title = title
        self.icon = icon
        self.badge = badge
        self._isOn = isOn
        self.showsCheckmark = showsCheckmark
        self.activeFill = activeFill
        self.activeBorder = activeBorder
        self.scale = scale
        self.helpText = helpText
    }

    public var body: some View {
        Button {
            withAnimation(.easeOut(duration: 0.12)) {
                isOn.toggle()
            }
        } label: {
            HStack(spacing: 4.5) {
                if showsCheckmark {
                    Image(systemName: isOn ? "checkmark.circle.fill" : "circle")
                        .font(.system(size: scale.iconSize + 0.5, weight: .semibold))
                        .foregroundColor(isOn ? activeBorder : BlueHour.steel)
                }
                if let icon = icon {
                    Image(systemName: icon)
                        .font(.system(size: scale.iconSize, weight: isOn ? .bold : .medium))
                }
                Text(title)
                    .font(.system(size: scale.fontSize, weight: isOn ? .bold : .medium))
                    .lineLimit(1)
                    .fixedSize(horizontal: true, vertical: true)
                if let badge = badge, !badge.isEmpty {
                    Text(badge)
                        .font(.system(size: max(8.5, scale.fontSize - 2.0), weight: .bold, design: .monospaced))
                        .padding(.horizontal, 4)
                        .padding(.vertical, 0.5)
                        .background(
                            Capsule()
                                .fill(isOn ? Color.black.opacity(0.28) : BlueHour.slate.opacity(0.55))
                        )
                        .foregroundColor(isOn ? .white : BlueHour.mist)
                }
            }
            .foregroundColor(isOn ? .white : (isHovered ? BlueHour.ice : BlueHour.mist))
            .padding(.horizontal, scale.hPadding)
            .padding(.vertical, scale.vPadding)
            .background(
                RoundedRectangle(cornerRadius: scale.cornerRadius + 1, style: .continuous)
                    .fill(isOn ? activeFill.opacity(0.88) : (isHovered ? BlueHour.slate.opacity(0.45) : BlueHour.tabTrack))
            )
            .overlay(
                RoundedRectangle(cornerRadius: scale.cornerRadius + 1, style: .continuous)
                    .strokeBorder(
                        isOn ? activeBorder : (isHovered ? BlueHour.steel.opacity(0.65) : BlueHour.steel.opacity(0.38)),
                        lineWidth: isOn ? 1.2 : 1.0
                    )
            )
        }
        .buttonStyle(.plain)
        .onHover { isHovered = $0 }
        .help(helpText ?? title)
    }
}

// MARK: - Custom GroupBox Style for Blue Hour Palette
public struct BlueHourGroupBoxStyle: GroupBoxStyle {
    public init() {}

    public func makeBody(configuration: Configuration) -> some View {
        VStack(alignment: .leading, spacing: 6) {
            configuration.label
                .font(.system(size: 12, weight: .semibold))
                .foregroundColor(BlueHour.ice)
                .tint(BlueHour.mist)

            configuration.content
                .padding(6)
                .frame(maxWidth: .infinity, alignment: .leading)
                .background(
                    RoundedRectangle(cornerRadius: 10, style: .continuous)
                        .fill(BlueHour.cardSurface.opacity(0.92))
                )
                .overlay(
                    RoundedRectangle(cornerRadius: 10, style: .continuous)
                        .strokeBorder(BlueHour.border, lineWidth: 1)
                )
        }
    }
}

