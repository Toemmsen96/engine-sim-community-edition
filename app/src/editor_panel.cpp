#include "../include/editor_panel.h"

#include "../include/engine_sim_application.h"

#include "imgui/imgui.h"
#include "imgui/backends/imgui_impl_opengl3.h"
#include "imgui/backends/imgui_impl_sdl2.h"
#include "imgui/misc/cpp/imgui_stdlib.h"

#include <SDL.h>
#if defined(SDL_VIDEO_DRIVER_X11) && __has_include(<X11/Xlib.h>)
#include <SDL_syswm.h>
#define ENGINE_SIM_X11
#endif

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <set>

namespace fs = std::filesystem;

namespace {
    const ImVec4 Red(0.94f, 0.27f, 0.27f, 1.0f);
    const ImVec4 Green(0.74f, 0.85f, 0.41f, 1.0f);
    const ImVec4 Grey(0.6f, 0.62f, 0.65f, 1.0f);

    // The inputs that only matter to the sound.
    bool isSound(const std::string &name) {
        static const std::set<std::string> names = {
            "mechanical_volume", "timing_chain_teeth", "timing_chain_rollers", "timing_gear_teeth", "accessory_volume",
            "valve_lash", "valves_per_port", "valve_mass", "valvetrain_stiffness", "injector_needle_mass",
            "piston_clearance", "rotor_gear_teeth",
            "combustion_variation", "hf_gain", "noise", "jitter", "audio_volume",
            "intake_tube_length", "intake_tube_diameter", "airbox_length", "airbox_diameter", "airbox_absorption",
            "snorkel_length", "snorkel_diameter", "pipe_diameter", "front_pipe_length", "catalyst_length",
            "catalyst_diameter", "resonator_length", "resonator_diameter", "mid_pipe_length", "muffler_length",
            "muffler_diameter", "muffler_absorption", "tailpipe_length", "nonlinearity",
            "sound_attenuation", "simulation_frequency", "volume" };
        return names.count(name) != 0;
    }

    std::string spaced(std::string s) {
        std::replace(s.begin(), s.end(), '_', ' ');
        return s;
    }

    // "exhaust_system_parameters es_params" shown as "exhaust es_params", "engine engine" as "engine".
    std::string title(std::string s) {
        for (const char *extra : { "_parameters", "_system" }) {
            const size_t at = s.find(extra);
            if (at != std::string::npos && at < s.find(' ')) s.erase(at, std::string(extra).size());
        }
        const size_t space = s.find(' ');
        return (space != std::string::npos && s.substr(0, space) == s.substr(space + 1)) ? s.substr(0, space) : s;
    }

    std::string lower(std::string s) {
        for (char &c : s) c = (char)std::tolower((unsigned char)c);
        return s;
    }

    // "* units.mm" shown as "mm".
    std::string shortUnit(std::string s) {
        for (size_t at; (at = s.find("units.")) != std::string::npos;) s.erase(at, 6);
        return (s.size() > 18) ? s.substr(0, 16) + ".." : s;
    }

    std::string read(const std::string &path) {
        std::ifstream file(path, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    }

    void tip(const char *text) {
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayNormal)) ImGui::SetTooltip("%s", text);
    }

    bool toggleButton(const char *label, bool on, float width) {
        if (on) ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.55f, 0.16f, 0.16f, 1.0f));
        const bool pressed = ImGui::Button(label, ImVec2(width, 0));
        if (on) ImGui::PopStyleColor();
        return pressed;
    }

    // A choice of the pipe model: the script's, or one of the three. True if it changed.
    bool pipeChoice(const char *label, bool *sets, PipeModel *model) {
        static const char *names[] = {
            "As the script says", "Euler: the gas simulated (slow)", "Waveguide: pressure waves (fast)",
            "Lumped: no pipes, filters (fastest)" };
        int choice = *sets ? 1 + static_cast<int>(*model) : 0;
        if (!ImGui::Combo(label, &choice, names, IM_ARRAYSIZE(names))) return false;
        *sets = choice > 0;
        if (*sets) *model = static_cast<PipeModel>(choice - 1);
        return true;
    }

    // How finely the engine is simulated: the steps a second and the gas's steps within each. Returns whether
    // either changed. scriptFrequency is what the script sets, shown with "as the script says".
    bool resolutionChoice(SimulationSettings *settings, double scriptFrequency, float width) {
        static const double frequencies[] = { 0, 10000, 15000, 20000, 25000, 30000, 40000 };
        static const int steps[] = { 0, 1, 2, 3, 4, 6, 8 };
        bool changed = false;

        char script[64];
        snprintf(script, sizeof(script), "As the script says (%.0f)", scriptFrequency);
        int f = 0;
        for (int i = 0; i < IM_ARRAYSIZE(frequencies); ++i) if (frequencies[i] == settings->frequency) f = i;
        ImGui::SetNextItemWidth(width);
        char shown[64];
        snprintf(shown, sizeof(shown), "%.0f", frequencies[f]);
        if (ImGui::BeginCombo("Steps a second", f == 0 ? script : shown)) {
            for (int i = 0; i < IM_ARRAYSIZE(frequencies); ++i) {
                char name[64];
                if (i == 0) snprintf(name, sizeof(name), "%s", script);
                else snprintf(name, sizeof(name), "%.0f%s", frequencies[i], frequencies[i] < 20000 ? ": less treble" : "");
                if (ImGui::Selectable(name, i == f) && i != f) {
                    settings->frequency = frequencies[i];
                    changed = true;
                }
            }
            ImGui::EndCombo();
        }
        tip("The engine's steps, and the sound's samples: above 0.4 of this the treble is cut off, so below\n"
            "20000 a second the sound gets duller. More steps cost more time.");

        int s = 0;
        for (int i = 0; i < IM_ARRAYSIZE(steps); ++i) if (steps[i] == settings->fluidSteps) s = i;
        ImGui::SetNextItemWidth(width);
        snprintf(shown, sizeof(shown), "%d", steps[s]);
        if (ImGui::BeginCombo("Gas steps in each", s == 0 ? "4, as usual" : shown)) {
            for (int i = 0; i < IM_ARRAYSIZE(steps); ++i) {
                snprintf(shown, sizeof(shown), "%d", steps[i]);
                if (ImGui::Selectable(i == 0 ? "4, as usual" : shown, i == s) && i != s) {
                    settings->fluidSteps = steps[i];
                    changed = true;
                }
            }
            ImGui::EndCombo();
        }
        tip("The valves, the cylinders' gas and the pipes step this many times within each step. The waveguide\n"
            "costs about half as much with 2 as with 4, and loses some treble at high revs. The Euler model's\n"
            "pipes take the steps they need either way.");

        const double frequency = settings->frequency > 0 ? settings->frequency : scriptFrequency;
        const int fluid = settings->fluidSteps > 0 ? settings->fluidSteps : 4;
        ImGui::TextColored(Grey, "The gas steps %.0f thousand times a second", frequency * fluid / 1000);
        return changed;
    }

    // "1 min 20 s", "35 s", "0.8 s".
    std::string duration(double seconds) {
        char text[32];
        if (seconds < 10) snprintf(text, sizeof(text), "%.1f s", seconds);
        else if (seconds < 60) snprintf(text, sizeof(text), "%.0f s", seconds);
        else snprintf(text, sizeof(text), "%d min %02d s", (int)(seconds / 60), (int)std::fmod(seconds, 60.0));
        return text;
    }

    float columnWidth(int columns) {
        return (ImGui::GetContentRegionAvail().x - (columns - 1) * ImGui::GetStyle().ItemSpacing.x) / columns;
    }
}

void EditorPanel::initialize(EngineSimApplication *app) {
    m_app = app;
    const char *home = std::getenv("HOME");
    m_home = (fs::path(home != nullptr ? home : ".") / "engine-sim").string();
    m_renderFolder = m_home + "/sounds";

    ImGui::CreateContext();
    ImGuiIO &io = ImGui::GetIO();
    io.IniFilename = nullptr;
    io.Fonts->AddFontFromFileTTF((engine_loader::dataPath() + "/app/assets/RobotoCondensed-Regular.ttf").c_str(), 18.0f);
    m_codeFont = io.Fonts->AddFontDefault();
    ImGui_ImplSDL2_InitForOpenGL(app->getEngine()->GetWindow(), app->getEngine()->GetContext());
    ImGui_ImplOpenGL3_Init("#version 330 core");

    ImGuiStyle &style = ImGui::GetStyle();
    ImGui::StyleColorsDark();
    style.WindowBorderSize = 0;
    style.FrameRounding = style.GrabRounding = 2;
    style.ItemSpacing = ImVec2(8, 6);
    ImVec4 *colors = style.Colors;
    colors[ImGuiCol_WindowBg] = colors[ImGuiCol_PopupBg] = ImVec4(0.075f, 0.085f, 0.095f, 1.0f);
    colors[ImGuiCol_FrameBg] = ImVec4(0.15f, 0.165f, 0.18f, 1.0f);
    colors[ImGuiCol_FrameBgHovered] = colors[ImGuiCol_FrameBgActive] = ImVec4(0.2f, 0.215f, 0.235f, 1.0f);
    colors[ImGuiCol_Button] = colors[ImGuiCol_Header] = ImVec4(0.18f, 0.2f, 0.22f, 1.0f);
    colors[ImGuiCol_ButtonHovered] = colors[ImGuiCol_HeaderHovered] = ImVec4(0.27f, 0.29f, 0.32f, 1.0f);
    colors[ImGuiCol_ButtonActive] = colors[ImGuiCol_HeaderActive] = ImVec4(0.35f, 0.37f, 0.4f, 1.0f);
    colors[ImGuiCol_TitleBgActive] = ImVec4(0.55f, 0.16f, 0.16f, 1.0f);
    colors[ImGuiCol_Tab] = colors[ImGuiCol_Button];
    colors[ImGuiCol_TabHovered] = colors[ImGuiCol_ButtonHovered];
    colors[ImGuiCol_TabSelected] = ImVec4(0.55f, 0.16f, 0.16f, 1.0f);
    colors[ImGuiCol_SliderGrab] = colors[ImGuiCol_CheckMark] = colors[ImGuiCol_PlotHistogram] = Red;
    colors[ImGuiCol_SliderGrabActive] = ImVec4(1.0f, 0.45f, 0.45f, 1.0f);

    findEngines();
}

void EditorPanel::destroy() {
    m_browser.close();
    if (m_app == nullptr) return;
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplSDL2_Shutdown();
    ImGui::DestroyContext();
    m_app = nullptr;
}

void EditorPanel::processEvent(const SDL_Event &event) {
    // Tab changes the dashboard's screen; it would also step through the panel's fields.
    const bool isTab = (event.type == SDL_KEYDOWN || event.type == SDL_KEYUP) && event.key.keysym.sym == SDLK_TAB;
    if (!isTab || ImGui::GetIO().WantTextInput) ImGui_ImplSDL2_ProcessEvent(&event);
}

void EditorPanel::render() {
    ImGui::Render();
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

bool EditorPanel::mayQuit() const {
    return m_app->getDocument().isUntouched() || m_discard;
}

void EditorPanel::findEngines() {
    m_engines.clear();
    const auto add = [this](const std::string &folder, const std::string &prefix) {
        std::error_code error;
        std::vector<EngineFile> found;
        for (fs::recursive_directory_iterator it(folder, error), end; !error && it != end; it.increment(error)) {
            const fs::path &path = it->path();
            if (path.extension() != ".mr" || EngineDocument::findEntry(read(path.string())).empty()) continue;
            found.push_back({ path.string(), prefix + fs::relative(path, folder, error).replace_extension().string() });
        }
        std::sort(found.begin(), found.end(), [](const EngineFile &a, const EngineFile &b) { return a.label < b.label; });
        m_engines.insert(m_engines.end(), found.begin(), found.end());
    };
    add(m_home + "/engines", "My engines: ");
    add(engine_loader::dataPath() + "/assets/engines", "");
}

std::string EditorPanel::shorten(const std::string &path) const {
    for (const EngineFile &file : m_engines) {
        if (file.path == path) return file.label;
    }
    // One from elsewhere: its name first, as the list is too narrow for a whole path.
    const fs::path from = path;
    return from.has_parent_path() ? from.stem().string() + " (" + from.parent_path().string() + ")" : path;
}

void EditorPanel::update() {
    dbasic::DeltaEngine *engine = m_app->getEngine();
    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplSDL2_NewFrame();
    ImGui::NewFrame();

    const int width = m_open ? std::clamp(engine->GetWindowWidth() * 27 / 100, 380, 560) : 0;
    engine->SetPanelWidth(width);

    if (m_app->isQuitting() && !mayQuit()) {
        m_open = true;
        m_askToSave = !ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel);
        m_pendingPath.clear();
    }

    if (m_open) {
        ImGui::SetNextWindowPos(ImVec2((float)(engine->GetWindowWidth() - width), 0));
        ImGui::SetNextWindowSize(ImVec2((float)width, (float)engine->GetScreenHeight()));
        ImGui::Begin("Panel", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove
            | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoBringToFrontOnFocus);
        updateFile();
        ImGui::Separator();
        updateDrive();
        ImGui::Spacing();
        if (ImGui::BeginTabBar("tabs")) {
            const auto tab = [this](const char *name, void (EditorPanel::*content)()) {
                if (!ImGui::BeginTabItem(name)) return;
                ImGui::BeginChild(name);
                (this->*content)();
                ImGui::EndChild();
                ImGui::EndTabItem();
            };
            tab("Tune", &EditorPanel::updateTune);
            tab("Script", &EditorPanel::updateScript);
            tab("Mix", &EditorPanel::updateMix);
            tab("Render sound", &EditorPanel::updateRender);
            ImGui::EndTabBar();
        }
        updatePopups();
        ImGui::End();
    }

    std::string picked, failure;
    if (m_browser.take(&picked, &failure)) {
        if (!failure.empty()) m_message = failure;
        if (!picked.empty()) open(picked);
    }

    const ImGuiIO &io = ImGui::GetIO();
    if (io.KeyCtrl && ImGui::IsKeyPressed(ImGuiKey_S, false)) save();
    if (io.KeyCtrl && ImGui::IsKeyPressed(ImGuiKey_O, false)) browse();
    if (io.KeyCtrl && !io.WantTextInput) {
        const bool redo = ImGui::IsKeyPressed(ImGuiKey_Y) || (io.KeyShift && ImGui::IsKeyPressed(ImGuiKey_Z));
        EngineDocument &document = m_app->getDocument();
        if (redo && document.canRedo()) {
            document.redo();
            m_app->requestLoad();
        }
        else if (!redo && ImGui::IsKeyPressed(ImGuiKey_Z) && (document.canUndo())) {
            document.undo();
            m_app->requestLoad();
        }
    }

    // The driving keys keep working after a click on the panel, but not while typing.
    engine->SetInputBlocked(io.WantTextInput || ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopup), io.WantCaptureMouse);
}

void EditorPanel::updateFile() {
    EngineDocument &document = m_app->getDocument();
    const float browseWidth = 90;
    ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x - browseWidth - ImGui::GetStyle().ItemSpacing.x);
    if (ImGui::BeginCombo("##engine", shorten(document.getPath()).c_str(), ImGuiComboFlags_HeightLarge)) {
        if (ImGui::IsWindowAppearing()) findEngines();
        ImGui::SetNextItemWidth(-1);
        if (ImGui::InputTextWithHint("##path", "Another file: its path, then Enter", &m_enginePath,
            ImGuiInputTextFlags_EnterReturnsTrue))
        {
            open(m_enginePath);
            ImGui::CloseCurrentPopup();
        }
        for (const EngineFile &file : m_engines) {
            if (ImGui::Selectable(file.label.c_str(), file.path == document.getPath())) open(file.path);
        }
        ImGui::EndCombo();
    }
    ImGui::SameLine();
    ImGui::BeginDisabled(m_browser.isOpen());
    if (ImGui::Button("Browse...", ImVec2(browseWidth, 0))) browse();
    ImGui::EndDisabled();
    tip("Open any engine's script, with the desktop's file browser (Ctrl+O).");

    const float width = columnWidth(5);
    ImGui::BeginDisabled(!document.canUndo());
    if (ImGui::Button("Undo", ImVec2(width, 0))) {
        document.undo();
        m_app->requestLoadNow();
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::BeginDisabled(!document.canRedo());
    if (ImGui::Button("Redo", ImVec2(width, 0))) {
        document.redo();
        m_app->requestLoadNow();
    }
    ImGui::EndDisabled();
    ImGui::SameLine();
    ImGui::BeginDisabled(!document.isModified());
    if (ImGui::Button("Save", ImVec2(width, 0))) save();
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (ImGui::Button("Save as", ImVec2(width, 0))) m_askWhereToSave = true;
    ImGui::SameLine();
    if (ImGui::Button("Reopen", ImVec2(width, 0))) open(std::string(document.getPath()));
    tip("Go back to the file as it was saved");

    const std::string &errors = m_app->getLoadErrors();
    if (m_app->isLoading()) ImGui::TextColored(Grey, "Updating the engine...");
    else if (!errors.empty()) ImGui::TextColored(Red, "The script has a problem:");
    else if (!m_message.empty()) ImGui::TextColored(Grey, "%s", m_message.c_str());
    else ImGui::TextColored(Green, document.isUntouched() ? "Running" : "Running, with unsaved changes");
    if (!errors.empty()) {
        ImGui::BeginChild("errors", ImVec2(0, 90), ImGuiChildFlags_Borders);
        ImGui::TextWrapped("%s", errors.c_str());
        ImGui::EndChild();
    }
}

void EditorPanel::updateDrive() {
    Simulator *simulator = m_app->getSimulator();
    if (simulator == nullptr) return;
    Engine *engine = simulator->getEngine();

    const float width = columnWidth(4);
    const bool ignition = engine->getIgnitionModule()->m_enabled;
    if (toggleButton(ignition ? "Stop" : "Start", ignition, width)) m_app->startEngine(!ignition);
    tip("Ignition and starter (keys A and S)");
    ImGui::SameLine();
    if (toggleButton("Dyno", simulator->m_dyno.m_enabled, width)) simulator->m_dyno.m_enabled = !simulator->m_dyno.m_enabled;
    tip("Loads the engine, more and more, and measures its torque on the way up (D)");
    ImGui::SameLine();
    if (toggleButton("Hold rpm", simulator->m_dyno.m_enabled && simulator->m_dyno.m_hold, width)) {
        const bool hold = !(simulator->m_dyno.m_enabled && simulator->m_dyno.m_hold);
        simulator->m_dyno.m_enabled = simulator->m_dyno.m_hold = hold;
        if (hold) m_app->setDynoSpeed(engine->getSpeed());
    }
    tip("Keeps the engine at the speed below, whatever the throttle (D and H)");
    ImGui::SameLine();
    ImGui::AlignTextToFramePadding();
    ImGui::Text("%.0f rpm", engine->getRpm());

    float throttle = 100 * m_app->getHeldThrottle();
    ImGui::SetNextItemWidth(-90);
    if (ImGui::SliderFloat("Throttle", &throttle, 0, 100, "%.0f %%", ImGuiSliderFlags_AlwaysClamp)) {
        m_app->setHeldThrottle(throttle / 100);
    }
    tip("Stays where it is left; the keys Q, W, E and R press it further");
    float speed = (float)units::toRpm(m_app->getDynoSpeed());
    ImGui::SetNextItemWidth(-90);
    ImGui::BeginDisabled(!simulator->m_dyno.m_hold);
    if (ImGui::SliderFloat("Held at", &speed, (float)units::toRpm(engine->getDynoMinSpeed()),
        (float)units::toRpm(engine->getDynoMaxSpeed()), "%.0f rpm", ImGuiSliderFlags_AlwaysClamp))
    {
        m_app->setDynoSpeed(units::rpm(speed));
    }
    ImGui::EndDisabled();
    ImGui::Checkbox("Keep it idling", &m_app->getIdleControl());
    tip("Opens the throttle a little when the engine is about to stall");

    SimulationSettings live = m_app->getLiveSimulation();
    ImGui::SetNextItemWidth(-90);
    bool changed = pipeChoice("Pipes", &live.setsPipes, &live.pipes);
    tip("How the running engine's pipes carry the gas and the sound. Only the Euler model's are what the\n"
        "script's sound is made with, but they run several times slower than real time.");
    if (ImGui::TreeNode("Resolution")) {
        changed |= resolutionChoice(&live, m_app->getScriptFrequency(), -150);
        ImGui::TreePop();
    }
    if (changed) m_app->setLiveSimulation(live);
}

void EditorPanel::updateTune() {
    EngineDocument &document = m_app->getDocument();
    const std::vector<EngineDocument::Parameter> &parameters = document.getParameters();

    if (ImGui::Button("Add full sound")) {
        if (document.addFullSound()) m_app->requestLoadNow();
        else m_message = "The script already sets the full sound";
    }
    tip("Writes the settings of the pipes, silencers, intake and engine noises into the script, where it has none");
    ImGui::SameLine();
    ImGui::Checkbox("when opening", &m_fullSound);
    ImGui::SetNextItemWidth(-1);
    ImGui::InputTextWithHint("##search", "Find a setting", &m_search);
    ImGui::TextColored(Grey, "Ctrl+click a slider to type any value.");

    // What only the sound needs comes first, then the engine itself, both in the script's order.
    std::vector<std::string> groups;
    std::vector<std::vector<int>> members;
    const std::string search = lower(m_search);
    for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i < (int)parameters.size(); ++i) {
            const EngineDocument::Parameter &p = parameters[i];
            const bool sound = isSound(p.name) && p.group.compare(0, 5, "node ") != 0;
            if (sound != (pass == 0)) continue;
            const std::string group = (sound ? "Sound: " : "") + spaced(title(p.group));
            if (!search.empty() && lower(group + " " + spaced(p.name)).find(search) == std::string::npos) continue;
            size_t g = std::find(groups.begin(), groups.end(), group) - groups.begin();
            if (g == groups.size()) {
                groups.push_back(group);
                members.emplace_back();
            }
            members[g].push_back(i);
        }
    }

    int changed = -1;
    double value = 0;
    for (size_t g = 0; g < groups.size(); ++g) {
        const bool sound = groups[g].compare(0, 6, "Sound:") == 0;
        if (!search.empty()) ImGui::SetNextItemOpen(true);
        if (!ImGui::CollapsingHeader(groups[g].c_str(), sound ? ImGuiTreeNodeFlags_DefaultOpen : 0)) continue;
        ImGui::PushID((int)g);
        for (int i : members[g]) {
            const EngineDocument::Parameter &p = parameters[i];
            ImGui::PushID(i);
            double v = p.value;
            // Up to three times what it was, or 1 for what was off.
            const double end = (p.base == 0) ? 1.0 : 3 * p.base;
            const double low = std::min(0.0, end), high = std::max(0.0, end);
            const std::string unit = shortUnit(p.unit);
            const std::string format = std::string(p.integer ? "%.0f" : (std::abs(end) < 10 ? "%.3f" : "%.2f"))
                + (unit.empty() ? "" : " ");
            // The unit is the script's own text, so it can't go into the format.
            char shown[96];
            snprintf(shown, sizeof(shown), format.c_str(), v);
            std::string label = std::string(shown) + unit;
            for (size_t at = 0; (at = label.find('%', at)) != std::string::npos; at += 2) label.insert(at, "%");
            ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.52f);
            if (ImGui::SliderScalar("##value", ImGuiDataType_Double, &v, &low, &high, label.c_str(),
                ImGuiSliderFlags_NoRoundToFormat))
            {
                // To a few digits: the script stays readable.
                char digits[32];
                snprintf(digits, sizeof(digits), "%.4g", v);
                changed = i;
                value = ImGui::GetIO().WantTextInput ? v : std::atof(digits);
            }
            if (ImGui::IsItemDeactivatedAfterEdit()) document.commit();
            ImGui::SameLine();
            const bool moved = p.value != p.base;
            if (moved) ImGui::TextColored(Red, "%s", spaced(p.name).c_str());
            else ImGui::TextUnformatted(spaced(p.name).c_str());
            if (moved) {
                ImGui::SameLine();
                if (ImGui::SmallButton("reset")) {
                    changed = i;
                    value = p.base;
                }
            }
            ImGui::PopID();
        }
        ImGui::PopID();
    }

    if (changed >= 0) {
        // Only now: it makes the list of parameters anew.
        document.setParameter(changed, value);
        if (!ImGui::IsAnyItemActive()) document.commit();
        m_message.clear();
        m_app->requestLoad();
    }
}

void EditorPanel::updateScript() {
    EngineDocument &document = m_app->getDocument();
    std::string text = document.getText();
    ImGui::TextColored(Grey, "The engine follows a moment after you stop typing.");
    ImGui::PushFont(m_codeFont, 15.0f);
    if (ImGui::InputTextMultiline("##script", &text, ImVec2(-1, -1), ImGuiInputTextFlags_AllowTabInput)) {
        document.setText(text);
        m_message.clear();
        m_app->requestLoad();
    }
    if (ImGui::IsItemDeactivatedAfterEdit()) document.commit();
    ImGui::PopFont();
}

void EditorPanel::updateMix() {
    SoundMix &mix = m_app->getMix();
    Simulator *simulator = m_app->getSimulator();
    if (simulator == nullptr) return;
    if (!m_app->hasSoundCard()) ImGui::TextColored(Red, "There is no sound card to play to.");

    Synthesizer::AudioParameters audio = simulator->synthesizer().getAudioParameters();
    const auto slider = [](const char *label, float *value, float high) {
        ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.52f);
        return ImGui::SliderFloat(label, value, 0, high, "%.3f");
    };
    ImGui::SeparatorText("Loudness");
    bool changed = slider("Volume", &audio.volume, 1);
    slider("Exhaust", &mix.exhaust, 2);
    slider("Engine bay", &mix.engineBay, 2);
    if (ImGui::Checkbox("Even out the loudness", &mix.automaticLevel)) {
        // From where it is now, so that it doesn't jump.
        if (!mix.automaticLevel) mix.gain = (float)simulator->synthesizer().getLevelerGain();
        changed = true;
    }
    tip("Makes idling as loud as full throttle. Without it the engine has its real dynamics, at a fixed gain.");
    if (mix.automaticLevel) changed |= slider("Most gain", &mix.maxGain, 20);
    ImGui::BeginDisabled(mix.automaticLevel);
    ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.52f);
    changed |= ImGui::SliderFloat("Gain", &mix.gain, 0.001f, 10, "%.4f", ImGuiSliderFlags_Logarithmic);
    ImGui::EndDisabled();

    ImGui::SeparatorText("Tone");
    ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.52f);
    changed |= ImGui::SliderFloat("Treble let in", &audio.inputLowPassCutoff, 500, 10000, "%.0f Hz");
    tip("Above about 0.4 of the simulation frequency, noise of the simulation comes through");
    ImGui::TextColored(Grey, "For exhausts without simulated pipes:");
    changed |= slider("Impulse response", &audio.convolution, 1);
    changed |= slider("High frequencies", &audio.dF_F_mix, 0.2f);
    changed |= slider("Low noise", &audio.airNoise, 1);
    changed |= slider("High noise", &audio.inputSampleNoise, 1);

    if (changed) {
        engine_loader::applyMix(mix, &audio);
        simulator->synthesizer().setAudioParameters(audio);
    }
}

void EditorPanel::updateRender() {
    Simulator *simulator = m_app->getSimulator();
    SoundRenderer &renderer = m_app->getRenderer();
    if (simulator == nullptr) return;
    Engine *engine = simulator->getEngine();

    if (m_job.scriptPath != m_app->getDocument().getPath()) {
        // Speeds that suit the engine.
        m_job.scriptPath = m_app->getDocument().getPath();
        const double redline = units::toRpm(engine->getRedline());
        m_job.rpm = std::round(0.3 * redline / 100) * 100;
        m_job.endRpm = std::round(0.97 * redline / 100) * 100;
    }

    const float width = ImGui::GetContentRegionAvail().x * 0.52f;
    ImGui::TextWrapped("Writes what you have now to a sound file, with the same mix, without disturbing what you hear.");
    ImGui::SeparatorText("Scene");
    static const char *scenes[] = {
        "Start-up, then idle", "Idle", "Idle and revs", "Steady speed under load", "Pull through the revs" };
    int scene = (int)m_job.scene;
    ImGui::SetNextItemWidth(-1);
    if (ImGui::Combo("##scene", &scene, scenes, (int)SoundRenderer::Scene::Count)) m_job.scene = (SoundRenderer::Scene)scene;

    const auto number = [width](const char *label, double *value, double low, double high, const char *format) {
        float v = (float)*value;
        ImGui::SetNextItemWidth(width);
        if (ImGui::SliderFloat(label, &v, (float)low, (float)high, format, ImGuiSliderFlags_AlwaysClamp)) *value = v;
    };
    const double top = units::toRpm(engine->getRedline());
    number("Length", &m_job.seconds, 1, 60, "%.1f s");
    const bool pull = m_job.scene == SoundRenderer::Scene::Pull;
    if (pull || m_job.scene == SoundRenderer::Scene::Steady) number(pull ? "From" : "Speed", &m_job.rpm, 500, top, "%.0f rpm");
    if (pull) number("To", &m_job.endRpm, 500, top, "%.0f rpm");
    if (pull || m_job.scene == SoundRenderer::Scene::Steady || m_job.scene == SoundRenderer::Scene::Revs) {
        double percent = 100 * m_job.throttle;
        number("Throttle", &percent, 0, 100, "%.0f %%");
        m_job.throttle = percent / 100;
    }
    if (pull) ImGui::Checkbox("Lift off at the end", &m_job.liftOff);
    ImGui::SetNextItemWidth(width);
    pipeChoice("Pipes", &m_job.simulation.setsPipes, &m_job.simulation.pipes);
    tip("How the pipes carry the gas and the sound in the file, whatever the running engine uses");
    resolutionChoice(&m_job.simulation, m_app->getScriptFrequency(), width);
    updateEstimate();

    ImGui::SeparatorText("File");
    ImGui::Checkbox("Exhaust and engine bay in files of their own too", &m_job.stems);
    ImGui::SetNextItemWidth(width);
    ImGui::InputText("Folder", &m_renderFolder);

    if (renderer.isRunning()) {
        // From how fast it has gone so far, once that says something; before, from the estimate.
        const float progress = renderer.getProgress();
        const double elapsed = renderer.getElapsed();
        const double expected = renderer.getEstimate(m_job);
        const double left = progress > 0.03f ? elapsed * (1 - progress) / progress
            : (expected > 0 ? std::max(expected - elapsed, 0.0) : -1);
        const std::string text = left >= 0 ? duration(left) + " left" : "";
        ImGui::ProgressBar(progress, ImVec2(-90, 0), text.empty() ? nullptr : text.c_str());
        ImGui::SameLine();
        if (ImGui::Button("Cancel", ImVec2(-1, 0))) renderer.cancel();
        m_wasRendering = true;
    }
    else {
        if (m_wasRendering) {
            m_wasRendering = false;
            const std::vector<std::string> files = renderer.getFiles();
            m_files.insert(m_files.begin(), files.begin(), files.end());
        }
        if (ImGui::Button("Render", ImVec2(-1, 34))) {
            SoundRenderer::Job job = m_job;
            job.script = m_app->getDocument().getText();
            job.name = m_app->getDocument().getName();
            job.folder = m_renderFolder;
            job.audio = simulator->synthesizer().getAudioParameters();
            job.mix = m_app->getMix();
            job.idleControl = m_app->getIdleControl();
            renderer.start(job);
        }
        const std::string error = renderer.getError();
        if (!error.empty()) {
            ImGui::PushTextWrapPos();
            ImGui::TextColored(Red, "%s", error.c_str());
            ImGui::PopTextWrapPos();
        }
    }

    ImGui::SeparatorText("Or record as you drive");
    if (!m_app->isRecordingLive()) {
        if (ImGui::Button("Record", ImVec2(-1, 0))) m_app->startLiveRecording();
    }
    else {
        char label[64];
        snprintf(label, sizeof(label), "Stop and save: %.1f s###stop", m_app->getLiveRecordingLength());
        if (toggleButton(label, true, -1)) {
            const std::vector<std::string> files = m_app->stopLiveRecording(m_job.stems, m_renderFolder);
            m_files.insert(m_files.begin(), files.begin(), files.end());
            m_message = files.empty() ? "Can't write to " + m_renderFolder : "Recorded";
        }
    }

    if (m_files.empty()) return;
    ImGui::SeparatorText("Rendered");
    if (m_app->isPlaying() && ImGui::Button("Stop playing", ImVec2(-1, 0))) m_app->stopPlaying();
    for (size_t i = 0; i < m_files.size(); ++i) {
        ImGui::PushID((int)i);
        if (ImGui::SmallButton("Play")) m_app->playFile(m_files[i]);
        ImGui::SameLine();
        ImGui::TextUnformatted(fs::path(m_files[i]).filename().string().c_str());
        tip(m_files[i].c_str());
        ImGui::PopID();
    }
}

void EditorPanel::updateEstimate() {
    SoundRenderer &renderer = m_app->getRenderer();
    // Measured again once the script or the simulation's settings have stayed the same for a moment.
    const std::string key = m_app->getDocument().getText() + "|" + std::to_string((int)m_job.simulation.setsPipes)
        + std::to_string((int)m_job.simulation.pipes) + "|" + std::to_string(m_job.simulation.frequency) + "|"
        + std::to_string(m_job.simulation.fluidSteps) + "|" + std::to_string((int)m_job.scene);
    const double now = ImGui::GetTime();
    if (key != m_estimateKey) {
        m_estimateKey = key;
        m_estimateWanted = now + 1.5;
    }
    if (m_estimateWanted > 0 && now >= m_estimateWanted && !renderer.isBusy()) {
        m_estimateWanted = 0;
        SoundRenderer::Job job = m_job;
        job.script = m_app->getDocument().getText();
        job.scriptPath = m_app->getDocument().getPath();
        renderer.estimate(job);
    }

    const double expected = renderer.getEstimate(m_job);
    if (renderer.isEstimating() || m_estimateWanted > 0) {
        ImGui::TextColored(Grey, expected > 0 ? "About %s; measuring again..." : "Measuring how long it takes...",
            duration(expected).c_str());
    }
    else if (expected > 0) {
        ImGui::Text("About %s", duration(expected).c_str());
        ImGui::SameLine();
        ImGui::TextColored(Grey, "(%.2f s for each second simulated, %.0f s of it)",
            renderer.getEstimatedCost(), SoundRenderer::simulatedSeconds(m_job));
    }
    tip("Measured by running the engine for a moment, as the render would, with the cores it would use.\n"
        "Pulls to high revs take a little longer than this.");
}

void EditorPanel::open(const std::string &path) {
    m_message.clear();
    if (!m_app->getDocument().isUntouched()) {
        m_pendingPath = path;
        m_askToSave = true;
    }
    else if (!m_app->openEngine(path)) {
        m_message = "Can't read " + path;
    }
}

void EditorPanel::browse() {
    if (m_browser.isOpen()) return;
    m_message.clear();
    unsigned long window = 0;
#ifdef ENGINE_SIM_X11
    // So that the dialog stays in front of it.
    SDL_SysWMinfo info;
    SDL_VERSION(&info.version);
    if (SDL_GetWindowWMInfo(m_app->getEngine()->GetWindow(), &info) && info.subsystem == SDL_SYSWM_X11) {
        window = info.info.x11.window;
    }
#endif
    m_browser.open(m_app->getDocument().getPath(), window);
}

void EditorPanel::save() {
    EngineDocument &document = m_app->getDocument();
    // The engines that come with the simulator stay as they are.
    const std::string stock = engine_loader::dataPath() + "/assets/";
    std::error_code error;
    if (fs::absolute(document.getPath(), error).lexically_normal().string().compare(0, stock.size(), stock) == 0) {
        m_askWhereToSave = true;
    }
    else if (document.save(document.getPath())) {
        m_message = "Saved";
    }
    else {
        m_message = "Can't write " + document.getPath();
    }
}

void EditorPanel::updatePopups() {
    EngineDocument &document = m_app->getDocument();
    if (m_askWhereToSave) {
        m_askWhereToSave = false;
        m_saveAsPath = m_home + "/engines/" + document.getName() + ".mr";
        ImGui::OpenPopup("Save the engine as");
    }
    else if (m_askToSave && !ImGui::IsPopupOpen("Save the engine as")) {
        m_askToSave = false;
        ImGui::OpenPopup("Unsaved changes");
    }

    const auto proceed = [this] {
        // What was being done when there were changes to save.
        if (m_app->isQuitting()) m_discard = true;
        else if (!m_pendingPath.empty() && !m_app->openEngine(m_pendingPath)) m_message = "Can't read " + m_pendingPath;
        m_pendingPath.clear();
    };
    const auto giveUp = [this] {
        m_app->cancelQuit();
        m_pendingPath.clear();
        ImGui::CloseCurrentPopup();
    };

    const ImVec2 center = ImGui::GetMainViewport()->GetCenter();
    ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    if (ImGui::BeginPopupModal("Save the engine as", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::SetNextItemWidth(620);
        if (ImGui::IsWindowAppearing()) ImGui::SetKeyboardFocusHere();
        const bool entered = ImGui::InputText("##path", &m_saveAsPath, ImGuiInputTextFlags_EnterReturnsTrue);
        std::error_code error;
        const bool exists = fs::exists(m_saveAsPath, error);
        if (exists) ImGui::TextColored(Red, "This file exists and will be replaced.");
        if (ImGui::Button(exists ? "Replace" : "Save", ImVec2(120, 0)) || (entered && !exists)) {
            fs::path path = m_saveAsPath;
            if (path.extension() != ".mr") path += ".mr";
            fs::create_directories(path.parent_path(), error);
            if (document.save(path.string())) {
                m_message = "Saved";
                findEngines();
                proceed();
            }
            else {
                m_message = "Can't write " + path.string();
                m_app->cancelQuit();
                m_pendingPath.clear();
            }
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel", ImVec2(120, 0)) || ImGui::IsKeyPressed(ImGuiKey_Escape)) giveUp();
        ImGui::EndPopup();
    }

    ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
    if (ImGui::BeginPopupModal("Unsaved changes", nullptr, ImGuiWindowFlags_AlwaysAutoResize)) {
        ImGui::Text("%s has changes that aren't saved.", document.getName().c_str());
        if (ImGui::Button("Save", ImVec2(120, 0))) {
            save();
            if (!m_askWhereToSave) {
                if (document.isUntouched()) proceed();
                else giveUp();
            }
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Discard", ImVec2(120, 0))) {
            proceed();
            ImGui::CloseCurrentPopup();
        }
        ImGui::SameLine();
        if (ImGui::Button("Cancel", ImVec2(120, 0)) || ImGui::IsKeyPressed(ImGuiKey_Escape)) giveUp();
        ImGui::EndPopup();
    }
}
