import SwiftUI

// MARK: - Reliable Numeric Input Helpers
public struct DoubleField: View {
    public let title: String
    @Binding public var value: Double
    public var width: CGFloat?
    public var minValue: Double?
    public var maxValue: Double?
    @State private var text: String = ""
    @FocusState private var isFocused: Bool
    
    public init(title: String, value: Binding<Double>, width: CGFloat? = 80, minValue: Double? = nil, maxValue: Double? = nil) {
        self.title = title
        self._value = value
        self.width = width
        self.minValue = minValue
        self.maxValue = maxValue
    }
    
    public static func formatDecimal(_ v: Double) -> String {
        if v.isNaN || v.isInfinite { return "" }
        if v == 0 { return "0" }
        let av = abs(v)
        if av >= 1e-8 && av < 1e7 {
            if v.truncatingRemainder(dividingBy: 1) == 0 {
                return String(format: "%.0f", locale: Locale(identifier: "en_US_POSIX"), v)
            }
            let decimals = av < 1e-4 ? 9 : (av < 1e-2 ? 7 : 6)
            var s = String(format: "%.\(decimals)f", locale: Locale(identifier: "en_US_POSIX"), v)
            while s.contains(".") && s.hasSuffix("0") { s.removeLast() }
            if s.hasSuffix(".") { s.removeLast() }
            return s == "-0" ? "0" : s
        }
        return String(format: "%.6g", locale: Locale(identifier: "en_US_POSIX"), v)
            .replacingOccurrences(of: ",", with: ".")
    }

    public static func parseDecimal(_ raw: String) -> Double? {
        let trimmed = raw.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !trimmed.isEmpty else { return nil }
        let clean = trimmed
            .replacingOccurrences(of: "−", with: "-")
            .replacingOccurrences(of: "–", with: "-")
            .replacingOccurrences(of: ",", with: ".")
            .replacingOccurrences(of: " ", with: "")
        guard let v = Double(clean), v.isFinite else { return nil }
        return v
    }

    private static func formatValue(_ v: Double) -> String {
        formatDecimal(v)
    }

    public var body: some View {
        TextField(title, text: $text)
            .textFieldStyle(.roundedBorder)
            .frame(width: width, alignment: .leading)
            .frame(maxWidth: width == nil ? .infinity : nil)
            .focused($isFocused)
            .onAppear {
                text = Self.formatDecimal(value)
            }
            .onChange(of: value) { _, newVal in
                if isFocused {
                    if let cur = Self.parseDecimal(text),
                       abs(cur - newVal) > 1e-12 * max(1.0, abs(newVal)) {
                        text = Self.formatDecimal(newVal)
                    }
                } else {
                    text = Self.formatDecimal(newVal)
                }
            }
            .onChange(of: text) { _, newText in
                if let parsed = Self.parseDecimal(newText) {
                    if let minV = minValue, parsed < minV { return }
                    if let maxV = maxValue, parsed > maxV { return }
                    value = parsed
                }
            }
            .onChange(of: isFocused) { _, focused in
                if !focused {
                    commitText()
                }
            }
            .onSubmit {
                commitText()
            }
    }

    private func commitText() {
        if let parsed = Self.parseDecimal(text) {
            var clamped = parsed
            if let minV = minValue { clamped = max(minV, clamped) }
            if let maxV = maxValue { clamped = min(maxV, clamped) }
            value = clamped
            text = Self.formatDecimal(clamped)
        } else {
            text = Self.formatDecimal(value)
        }
    }
}

public struct IntField: View {
    public let title: String
    @Binding public var value: Int
    public var width: CGFloat?
    public var minValue: Int?
    public var maxValue: Int?
    @State private var text: String = ""
    @FocusState private var isFocused: Bool
    
    public init(title: String, value: Binding<Int>, width: CGFloat? = 70, minValue: Int? = nil, maxValue: Int? = nil) {
        self.title = title
        self._value = value
        self.width = width
        self.minValue = minValue
        self.maxValue = maxValue
    }
    
    public var body: some View {
        TextField(title, text: $text)
            .textFieldStyle(.roundedBorder)
            .frame(width: width, alignment: .leading)
            .frame(maxWidth: width == nil ? .infinity : nil)
            .focused($isFocused)
            .onAppear {
                text = String(value)
            }
            .onChange(of: value) { _, newVal in
                if !isFocused {
                    text = String(newVal)
                }
            }
            .onChange(of: text) { _, newText in
                let filtered = newText.filter { "-0123456789".contains($0) }
                if filtered != newText {
                    text = filtered
                }
                if let parsed = Int(filtered) {
                    if let minV = minValue, parsed < minV { return }
                    if let maxV = maxValue, parsed > maxV { return }
                    value = parsed
                }
            }
            .onChange(of: isFocused) { _, focused in
                if !focused {
                    if let parsed = Int(text) {
                        var clamped = parsed
                        if let minV = minValue { clamped = max(minV, clamped) }
                        if let maxV = maxValue { clamped = min(maxV, clamped) }
                        value = clamped
                        text = String(clamped)
                    } else {
                        text = String(value)
                    }
                }
            }
            .onSubmit {
                if let parsed = Int(text) {
                    var clamped = parsed
                    if let minV = minValue { clamped = max(minV, clamped) }
                    if let maxV = maxValue { clamped = min(maxV, clamped) }
                    value = clamped
                    text = String(clamped)
                } else {
                    text = String(value)
                }
            }
    }
}
