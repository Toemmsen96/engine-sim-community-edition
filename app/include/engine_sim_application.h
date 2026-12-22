#ifndef ATG_ENGINE_SIM_ENGINE_SIM_APPLICATION_H
#define ATG_ENGINE_SIM_ENGINE_SIM_APPLICATION_H

#include "geometry_generator.h"
#include "simulator.h"
#include "engine.h"
#include "simulation_object.h"
#include "ui_manager.h"
#include "dynamometer.h"
#include "oscilloscope.h"
#include "convolution_filter.h"
#include "shaders.h"
#include "engine_view.h"
#include "right_gauge_cluster.h"
#include "cylinder_temperature_gauge.h"
#include "synthesizer.h"
#include "oscilloscope_cluster.h"
#include "performance_cluster.h"
#include "load_simulation_cluster.h"
#include "mixer_cluster.h"
#include "info_cluster.h"
#include "application_settings.h"
#include "transmission.h"
#include "pipe_model.h"

#include "delta.h"
#include "editor_panel.h"
#include "engine_document.h"
#include "engine_loader.h"
#include "sound_renderer.h"

#include <future>
#include <memory>
#include <string>
#include <vector>

class EngineSimApplication {
    private:
        static std::string s_buildVersion;

    public:
        EngineSimApplication();
        virtual ~EngineSimApplication();

        static std::string getBuildVersion() { return s_buildVersion; }

        // Opens the window with this engine, or the default one. Returns false, having said why, if it can't.
        bool initialize(const std::string &enginePath);
        void run();
        void destroy();

        // Reads another engine's script, then loads it.
        bool openEngine(const std::string &path);
        // Loads the document as it now is, in the background, and swaps it for the running engine, at the
        // same speed. Not at once: a slider being dragged asks for it many times a second.
        void requestLoad() { m_loadRequested = true; m_timeSinceRequest = 0; }
        void requestLoadNow() { m_loadRequested = true; m_timeSinceRequest = 1; }
        bool isLoading() const { return m_loadRequested || m_loading.valid(); }
        const std::string &getLoadErrors() const { return m_loadErrors; }

        EngineDocument &getDocument() { return m_document; }
        SoundMix &getMix() { return m_mix; }
        SoundRenderer &getRenderer() { return m_renderer; }

        // Records what is heard, until stopped.
        void startLiveRecording();
        std::vector<std::string> stopLiveRecording(bool stems, const std::string &folder);
        bool isRecordingLive() const { return m_recordingLive; }
        double getLiveRecordingLength() const { return m_liveRecording.seconds(); }

        // Plays a file in the engine's place.
        void playFile(const std::string &path);
        void stopPlaying() { m_playing.clear(); }
        bool isPlaying() const { return !m_playing.empty(); }

        // Turns the ignition on and the starter too, until it runs; or the ignition off.
        void startEngine(bool start);
        // What the throttle goes back to when no key is pressed.
        void setHeldThrottle(float throttle) { m_heldThrottle = throttle; }
        float getHeldThrottle() const { return (float)m_heldThrottle; }
        bool &getIdleControl() { return m_idleControlled; }
        // How the running engine is simulated, in place of what its script says. Changing it reloads the
        // engine at the same speed.
        void setLiveSimulation(const SimulationSettings &settings) {
            if (settings == m_liveSimulation) return;
            m_liveSimulation = settings;
            requestLoadNow();
        }
        const SimulationSettings &getLiveSimulation() const { return m_liveSimulation; }
        // The steps a second the script sets, or 0 with no engine.
        double getScriptFrequency() const { return m_loaded != nullptr ? m_loaded->scriptFrequency : 0; }
        void setDynoSpeed(double speed) { m_dynoSpeed = speed; }
        double getDynoSpeed() const { return m_dynoSpeed; }

        bool hasSoundCard() const { return m_hasSoundCard; }
        void log(const std::string &message);
        // Asks first if there are changes to lose.
        void quit() { m_quitting = true; }
        void cancelQuit() { m_quitting = false; }
        bool isQuitting() const { return m_quitting; }
        void drawGenerated(
                const GeometryGenerator::GeometryIndices &indices,
                int layer = 0);
        void drawGeneratedUi(
                const GeometryGenerator::GeometryIndices &indices,
                int layer = 0);
        void drawGenerated(
                const GeometryGenerator::GeometryIndices &indices,
                int layer,
                dbasic::StageEnableFlags flags);
        void configure(const ApplicationSettings &settings);
        GeometryGenerator *getGeometryGenerator() { return &m_geometryGenerator; }

        Shaders *getShaders() { return &m_shaders; }
        dbasic::TextRenderer *getTextRenderer() { return &m_textRenderer; }

        void createObjects(Engine *engine);
        void destroyObjects();
        dbasic::DeltaEngine *getEngine() { return &m_engine; }

        float pixelsToUnits(float pixels) const;
        float unitsToPixels(float units) const;

        ysVector getBackgroundColor() const { return m_background; }
        ysVector getForegroundColor() const { return m_foreground; }
        ysVector getHightlight1Color() const { return m_highlight1; }
        ysVector getPink() const { return m_pink; }
        ysVector getGreen() const { return m_green; }
        ysVector getYellow() const { return m_yellow; }
        ysVector getRed() const { return m_red; }
        ysVector getOrange() const { return m_orange; }
        ysVector getBlue() const { return m_blue; }

        const SimulationObject::ViewParameters &getViewParameters() const;
        void setViewLayer(int view) { m_viewParameters.Layer0 = view; }

        dbasic::AssetManager *getAssetManager() { return &m_assetManager; }

        int getScreenWidth() const { return m_screenWidth; }
        int getScreenHeight() const { return m_screenHeight; }

        Simulator *getSimulator() { return m_simulator; }
        InfoCluster *getInfoCluster() { return m_infoCluster; }
        ApplicationSettings* getAppSettings() { return &m_applicationSettings; }

    protected:
        void updateLoading(float dt);
        void installEngine(std::unique_ptr<LoadedEngine> loaded);
        void outputAudio();
        void updateLayout();
        void processEngineInput();
        void renderScene();

        void refreshUserInterface();

    protected:
        double m_speedSetting = 1.0;
        double m_targetSpeedSetting = 1.0;

        IdleControl m_idleControl;
        StarterControl m_starterControl;
        bool m_idleControlled = true;
        // Driven live, the waveguide's pipes keep up with real time where the Euler model's don't: with two
        // steps of the gas in each, the M50 took 0.6 s for a second of sound on one core (four: 1.0 s).
        SimulationSettings m_liveSimulation = { .setsPipes = true, .pipes = PipeModel::Waveguide, .fluidSteps = 2 };
        double m_heldThrottle = 0.0;
        double m_startingTime = 0.0;    // left to try for

        double m_clutchPressure = 1.0;
        double m_targetClutchPressure = 1.0;
        int m_lastMouseWheel = 0;

    protected:
        virtual void process(float dt);
        virtual void render();

        float m_displayAngle;
        float m_displayHeight;
        int m_gameWindowHeight;
        int m_screenWidth;
        int m_screenHeight;
        
        ApplicationSettings m_applicationSettings;
        Shaders m_shaders;

        dbasic::DeltaEngine m_engine;
        dbasic::AssetManager m_assetManager;

        GeometryGenerator m_geometryGenerator;
        dbasic::TextRenderer m_textRenderer;

        std::vector<SimulationObject *> m_objects;
        Engine *m_iceEngine;
        Vehicle *m_vehicle;
        Transmission *m_transmission;
        Simulator *m_simulator;
        double m_dynoSpeed;
        double m_torque;

        UiManager m_uiManager;
        EngineView *m_engineView;
        RightGaugeCluster *m_rightGaugeCluster;
        OscilloscopeCluster *m_oscCluster;
        CylinderTemperatureGauge *m_temperatureGauge;
        PerformanceCluster *m_performanceCluster;
        LoadSimulationCluster *m_loadSimulationCluster;
        MixerCluster *m_mixerCluster;
        InfoCluster *m_infoCluster;
        SimulationObject::ViewParameters m_viewParameters;

        ysVector m_background;
        ysVector m_foreground;
        ysVector m_shadow;
        ysVector m_highlight1;
        ysVector m_highlight2;

        ysVector m_pink;
        ysVector m_orange;
        ysVector m_yellow;
        ysVector m_red;
        ysVector m_green;
        ysVector m_blue;

        // The sound is played from a loop that is written this far ahead of the sound card, in samples.
        static constexpr int AudioLength = 44100;
        // Gaps in the sound since m_gapsSince (s), written to stderr every 5 s.
        int m_gaps = 0;
        double m_gapsSince = 0;
        static constexpr int AudioLead = AudioLength / 10;
        ysAudioLoop m_audio;
        int m_audioWritePosition;
        bool m_hasSoundCard;
        uint64_t m_audioClock;          // stands in for a sound card that isn't there
        int m_oscillatorSampleOffset;
        int m_screen;

        EditorPanel m_panel;
        EngineDocument m_document;
        SoundMix m_mix;
        SoundRenderer m_renderer;
        std::unique_ptr<LoadedEngine> m_loaded;
        std::future<std::unique_ptr<LoadedEngine>> m_loading;
        bool m_loadRequested, m_loadingOther, m_requestIsOther;
        float m_timeSinceRequest, m_timeSinceDiskCheck;
        std::string m_loadErrors;
        Synthesizer::AudioParameters m_engineAudio;     // what the running engine's script asks for
        bool m_recordingLive;
        Recording m_liveRecording;
        std::vector<int16_t> m_playing;
        size_t m_playPosition;
        bool m_quitting;
};

#endif /* ATG_ENGINE_SIM_ENGINE_SIM_APPLICATION_H */
