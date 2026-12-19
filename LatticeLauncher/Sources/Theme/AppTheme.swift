import SwiftUI
import AppKit

// MARK: - Appearance Preference (System / Light / Dark)

public enum AppAppearancePreference: String, CaseIterable, Identifiable {
    case system = "system"
    case light = "light"
    case dark = "dark"

    public var id: String { rawValue }

    public var title: String {
        switch self {
        case .system: return "System"
        case .light: return "Light"
        case .dark: return "Dark"
        }
    }

    public var icon: String {
        switch self {
        case .system: return "circle.lefthalf.filled"
        case .light: return "sun.max"
        case .dark: return "moon"
        }
    }

    public var colorScheme: ColorScheme? {
        switch self {
        case .system: return nil
        case .light: return .light
        case .dark: return .dark
        }
    }

    public var nsAppearance: NSAppearance? {
        switch self {
        case .system: return nil
        case .light: return NSAppearance(named: .aqua)
        case .dark: return NSAppearance(named: .darkAqua)
        }
    }

    public static func apply(_ preference: AppAppearancePreference) {
        NSApplication.shared.appearance = preference.nsAppearance
    }
}

public enum ViewportCanvasAppearance: String, CaseIterable, Identifiable {
    case auto = "auto"
    case alwaysDark = "dark"

    public var id: String { rawValue }

    public var title: String {
        switch self {
        case .auto: return "Match App"
        case .alwaysDark: return "Dark Canvas"
        }
    }
}

// MARK: - Native macOS Adaptive Semantic Theme

public enum AppTheme {
    private static func dynamic(light: NSColor, dark: NSColor, name: String) -> Color {
        Color(nsColor: NSColor(name: NSColor.Name(name)) { appearance in
            let match = appearance.bestMatch(from: [.aqua, .darkAqua])
            return (match == .darkAqua) ? dark : light
        })
    }

    private static func dynamicNS(light: NSColor, dark: NSColor, name: String) -> NSColor {
        NSColor(name: NSColor.Name(name)) { appearance in
            let match = appearance.bestMatch(from: [.aqua, .darkAqua])
            return (match == .darkAqua) ? dark : light
        }
    }

    // Core surfaces matching native macOS Light/Dark HIG
    public static let windowBackground = dynamic(
        light: NSColor(srgbRed: 0.96, green: 0.965, blue: 0.975, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.085, green: 0.105, blue: 0.135, alpha: 1.0),
        name: "MTM.windowBackground"
    )
    public static let sidebarBackground = dynamic(
        light: NSColor(srgbRed: 0.935, green: 0.945, blue: 0.96, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.11, green: 0.135, blue: 0.175, alpha: 1.0),
        name: "MTM.sidebarBackground"
    )
    public static let canvasBackground = dynamic(
        light: NSColor(srgbRed: 0.985, green: 0.988, blue: 0.995, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.055, green: 0.075, blue: 0.105, alpha: 1.0),
        name: "MTM.canvasBackground"
    )
    public static let controlSurface = dynamic(
        light: NSColor(srgbRed: 1.0, green: 1.0, blue: 1.0, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.135, green: 0.165, blue: 0.215, alpha: 1.0),
        name: "MTM.controlSurface"
    )
    public static let cardSurface = dynamic(
        light: NSColor(srgbRed: 1.0, green: 1.0, blue: 1.0, alpha: 0.94),
        dark:  NSColor(srgbRed: 0.145, green: 0.18, blue: 0.235, alpha: 0.94),
        name: "MTM.cardSurface"
    )
    public static let elevatedSurface = dynamic(
        light: NSColor(srgbRed: 0.90, green: 0.92, blue: 0.945, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.195, green: 0.245, blue: 0.32, alpha: 1.0),
        name: "MTM.elevatedSurface"
    )
    public static let tabTrack = dynamic(
        light: NSColor(srgbRed: 0.895, green: 0.91, blue: 0.935, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.06, green: 0.08, blue: 0.115, alpha: 1.0),
        name: "MTM.tabTrack"
    )
    public static let border = dynamic(
        light: NSColor(srgbRed: 0.72, green: 0.76, blue: 0.82, alpha: 0.65),
        dark:  NSColor(srgbRed: 0.35, green: 0.43, blue: 0.55, alpha: 0.48),
        name: "MTM.border"
    )
    public static let textPrimary = dynamic(
        light: NSColor(srgbRed: 0.10, green: 0.13, blue: 0.18, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.88, green: 0.92, blue: 0.96, alpha: 1.0),
        name: "MTM.textPrimary"
    )
    public static let textSecondary = dynamic(
        light: NSColor(srgbRed: 0.35, green: 0.41, blue: 0.49, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.60, green: 0.67, blue: 0.77, alpha: 1.0),
        name: "MTM.textSecondary"
    )
    public static let accent = dynamic(
        light: NSColor(srgbRed: 0.04, green: 0.48, blue: 0.46, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.18, green: 0.78, blue: 0.70, alpha: 1.0),
        name: "MTM.accent"
    )
    public static let nsWindowBackground = dynamicNS(
        light: NSColor(srgbRed: 0.96, green: 0.965, blue: 0.975, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.085, green: 0.105, blue: 0.135, alpha: 1.0),
        name: "MTM.nsWindowBackground"
    )
    public static let nsControlSurface = dynamicNS(
        light: NSColor(srgbRed: 1.0, green: 1.0, blue: 1.0, alpha: 1.0),
        dark:  NSColor(srgbRed: 0.135, green: 0.165, blue: 0.215, alpha: 1.0),
        name: "MTM.nsControlSurface"
    )

    // Stage semantic accents (WCAG readable in both Light & Dark)
    public static let statusReady   = Color(nsColor: .secondaryLabelColor)
    public static let statusRunning = Color(red: 0.12, green: 0.56, blue: 0.92)
    public static let statusDone    = Color(red: 0.13, green: 0.64, blue: 0.38)
    public static let statusWarning = Color(red: 0.88, green: 0.58, blue: 0.10)
    public static let statusError   = Color(red: 0.86, green: 0.24, blue: 0.22)
}

// MARK: - Clean Native macOS Card Modifier

public struct ProCardModifier: ViewModifier {
    var cornerRadius: CGFloat = 10
    var padding: CGFloat = 12

    public func body(content: Content) -> some View {
        content
            .padding(padding)
            .frame(maxWidth: .infinity, alignment: .leading)
            .background(
                RoundedRectangle(cornerRadius: cornerRadius, style: .continuous)
                    .fill(AppTheme.cardSurface)
            )
            .overlay(
                RoundedRectangle(cornerRadius: cornerRadius, style: .continuous)
                    .strokeBorder(AppTheme.border, lineWidth: 0.75)
            )
    }
}

public extension View {
    func proCard(cornerRadius: CGFloat = 10, padding: CGFloat = 12) -> some View {
        modifier(ProCardModifier(cornerRadius: cornerRadius, padding: padding))
    }
}
