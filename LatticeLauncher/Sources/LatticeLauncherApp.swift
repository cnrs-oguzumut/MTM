import SwiftUI
import AppKit

@main
struct LatticeLauncherApp: App {
    @StateObject private var config = SimulationConfig()
    @StateObject private var runner = ProcessRunner()
    @AppStorage("appAppearance") private var appAppearanceRaw: String = AppAppearancePreference.system.rawValue

    private var appAppearance: AppAppearancePreference {
        AppAppearancePreference(rawValue: appAppearanceRaw) ?? .system
    }
    
    init() {
        let raw = UserDefaults.standard.string(forKey: "appAppearance") ?? AppAppearancePreference.system.rawValue
        AppAppearancePreference.apply(AppAppearancePreference(rawValue: raw) ?? .system)
        
        // Set Dock icon dynamically
        if let iconPath = Bundle.main.path(forResource: "AppIcon", ofType: "icns"),
           let iconImg = NSImage(contentsOfFile: iconPath) {
            NSApplication.shared.applicationIconImage = iconImg
        }
    }
    
    var body: some Scene {
        WindowGroup {
            ContentView(config: config)
                .environmentObject(runner)
                .environment(\.locale, Locale(identifier: "en_US_POSIX"))
                .preferredColorScheme(appAppearance.colorScheme)
                .tint(AppTheme.accent)
                .groupBoxStyle(BlueHourGroupBoxStyle())
                .background(AppTheme.windowBackground)
                .frame(minWidth: 920, idealWidth: 1320, minHeight: 640, idealHeight: 860)
                .onChange(of: appAppearanceRaw) { _ in
                    AppAppearancePreference.apply(appAppearance)
                }
        }
        .windowStyle(.titleBar)
        .windowToolbarStyle(.unified)
        .commands {
            // 1. Experiment Menu
            CommandMenu("Experiment") {
                Button("Run Simulation") {
                    NotificationCenter.default.post(name: .runSimulationCommand, object: nil)
                }
                .keyboardShortcut("r", modifiers: [.command])
                
                Button("Stop Simulation") {
                    NotificationCenter.default.post(name: .stopSimulationCommand, object: nil)
                }
                .keyboardShortcut(".", modifiers: [.command])
                
                Divider()
                
                Menu("Load Sample Experiment") {
                    ForEach(SampleExperimentPreset.allCases) { preset in
                        Button(preset.title) {
                            NotificationCenter.default.post(name: .applySampleExperiment, object: preset.rawValue)
                        }
                    }
                }
                
                Divider()
                
                Button("Open Output Folder in Finder") {
                    NotificationCenter.default.post(name: .openWorkflowOutputFolder, object: nil)
                }
                .keyboardShortcut("o", modifiers: [.command, .shift])
                
                Button("Open VTK Snapshot…") {
                    NotificationCenter.default.post(name: .openWorkflowVTKPicker, object: nil)
                }
                .keyboardShortcut("v", modifiers: [.command, .shift])
            }
            
            // 2. View Menu Shortcuts
            CommandGroup(after: .toolbar) {
                Divider()
                Button("Workflow Workspace") {
                    NotificationCenter.default.post(name: .switchMainDisplayTab, object: "workflow")
                }
                .keyboardShortcut("1", modifiers: [.command])
                
                Button("Batch Parameter Sweep") {
                    NotificationCenter.default.post(name: .switchMainDisplayTab, object: "batch")
                }
                .keyboardShortcut("2", modifiers: [.command])
                
                Button("Acoustic Study") {
                    NotificationCenter.default.post(name: .switchMainDisplayTab, object: "acoustic")
                }
                .keyboardShortcut("3", modifiers: [.command])
                
                Button("Stiffness Study") {
                    NotificationCenter.default.post(name: .switchMainDisplayTab, object: "stiffness")
                }
                .keyboardShortcut("4", modifiers: [.command])
                
                Button("VTK Snapshot Viewer") {
                    NotificationCenter.default.post(name: .switchMainDisplayTab, object: "snapshots")
                }
                .keyboardShortcut("5", modifiers: [.command])
                
                Divider()
                
                Menu("Appearance") {
                    ForEach(AppAppearancePreference.allCases) { pref in
                        Button {
                            appAppearanceRaw = pref.rawValue
                            AppAppearancePreference.apply(pref)
                        } label: {
                            Label(pref.title, systemImage: appAppearance == pref ? "checkmark" : pref.icon)
                        }
                    }
                }
                Divider()
                Button("Show / Hide Console") {
                    NotificationCenter.default.post(name: .toggleConsoleDrawer, object: nil)
                }
                .keyboardShortcut("j", modifiers: [.command])
                
                Button("Toggle Guided / Expert Hints") {
                    NotificationCenter.default.post(name: .toggleComplexityMode, object: nil)
                }
                .keyboardShortcut("e", modifiers: [.command, .option])
            }
            
            // 3. Help Menu (Mac App Store compliant Help & Onboarding)
            CommandGroup(replacing: .help) {
                Button("Welcome & Quick-Start Tour…") {
                    NotificationCenter.default.post(name: .showWelcomeTour, object: nil)
                }
                
                Button("Lattice Launcher Documentation & Physics Guide…") {
                    NotificationCenter.default.post(name: .showDocumentationCenter, object: DocumentationTopic.quickStart.rawValue)
                }
                .keyboardShortcut("?", modifiers: [.command])
                
                Divider()
                
                Button("Guide: How to Install Dislocations (2M Periodic & Volterra)…") {
                    NotificationCenter.default.post(name: .showDocumentationCenter, object: DocumentationTopic.installingDislocations.rawValue)
                }
                
                Button("Guide: Bicrystals, Voronoi & CSL Rationalizer…") {
                    NotificationCenter.default.post(name: .showDocumentationCenter, object: DocumentationTopic.grainBoundariesCSL.rawValue)
                }
                
                Button("Guide: Two-Stage Boundary Conditions & Nanoindenter…") {
                    NotificationCenter.default.post(name: .showDocumentationCenter, object: DocumentationTopic.boundaryConditionsIndenter.rawValue)
                }
                
                Button("Guide: Thermal Annealing, Langevin & Subgrains…") {
                    NotificationCenter.default.post(name: .showDocumentationCenter, object: DocumentationTopic.thermalLangevin.rawValue)
                }

                Button("Glossary of Physical Symbols & Parameters…") {
                    NotificationCenter.default.post(name: .showDocumentationCenter, object: DocumentationTopic.parameterGlossary.rawValue)
                }
            }
        }
    }
}
