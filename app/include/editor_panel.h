#ifndef ATG_ENGINE_SIM_EDITOR_PANEL_H
#define ATG_ENGINE_SIM_EDITOR_PANEL_H

#include "file_browser.h"
#include "sound_renderer.h"

#include <string>
#include <vector>

class EngineSimApplication;
union SDL_Event;
struct ImFont;

// The panel beside the dashboard: the engine's numbers as sliders and its script as text, the controls to run
// it, the sound's mix and recording it to files.
class EditorPanel {
    public:
        void initialize(EngineSimApplication *app);
        void destroy();
        static void processEvent(const SDL_Event &event);

        // Builds this frame's panel; render then draws it.
        void update();
        void render();
        void toggle() { m_open = !m_open; }

        bool addsFullSound() const { return m_fullSound; }
        // Whether nothing would be lost by quitting, or the user doesn't mind.
        bool mayQuit() const;

    private:
        struct EngineFile { std::string path, label; };

        void findEngines();
        void updateFile();
        void updateDrive();
        void updateTune();
        void updateScript();
        void updateRender();
        void updatePopups();
        void updateMix();
        // How long the render will take, measured again whenever what it depends on changes.
        void updateEstimate();

        void open(const std::string &path);
        void browse();
        void save();
        std::string shorten(const std::string &path) const;

        EngineSimApplication *m_app = nullptr;
        ImFont *m_codeFont = nullptr;
        std::string m_home;
        std::vector<EngineFile> m_engines;
        bool m_open = true;
        bool m_fullSound = true;

        FileBrowser m_browser;

        std::string m_search, m_enginePath, m_saveAsPath, m_message;
        std::string m_pendingPath;      // to open once the user has decided about the changes
        bool m_askToSave = false, m_askWhereToSave = false, m_discard = false;

        SoundRenderer::Job m_job;
        std::string m_renderFolder;
        std::vector<std::string> m_files;
        bool m_wasRendering = false;
        // What the render's estimate was measured for, and when to measure again (0: not wanted).
        std::string m_estimateKey;
        double m_estimateWanted = 0;
};

#endif /* ATG_ENGINE_SIM_EDITOR_PANEL_H */
