#include "../include/engine_sim_application.h"

#include "../include/piston_object.h"
#include "../include/connecting_rod_object.h"
#include "../include/constants.h"
#include "../include/units.h"
#include "../include/crankshaft_object.h"
#include "../include/cylinder_bank_object.h"
#include "../include/cylinder_head_object.h"
#include "../include/ui_button.h"
#include "../include/combustion_chamber_object.h"
#include "../include/exhaust_system.h"
#include "../include/utilities.h"

#include "../include/wave_file.h"

#include <SDL.h>

#include <chrono>
#include <cstdio>
#include <filesystem>
#include <sstream>

std::string EngineSimApplication::s_buildVersion = "0.1.12a";

EngineSimApplication::EngineSimApplication() {
    m_background = ysColor::srgbiToLinear(0x0E1012);
    m_foreground = ysColor::srgbiToLinear(0xFFFFFF);
    m_shadow = ysColor::srgbiToLinear(0x0E1012);
    m_highlight1 = ysColor::srgbiToLinear(0xEF4545);
    m_highlight2 = ysColor::srgbiToLinear(0xFFFFFF);
    m_pink = ysColor::srgbiToLinear(0xF394BE);
    m_red = ysColor::srgbiToLinear(0xEE4445);
    m_orange = ysColor::srgbiToLinear(0xF4802A);
    m_yellow = ysColor::srgbiToLinear(0xFDBD2E);
    m_blue = ysColor::srgbiToLinear(0x77CEE0);
    m_green = ysColor::srgbiToLinear(0xBDD869);

    m_displayHeight = (float)units::distance(2.0, units::foot);

    m_torque = 0;
    m_dynoSpeed = 0;

    m_simulator = nullptr;
    m_engineView = nullptr;
    m_rightGaugeCluster = nullptr;
    m_temperatureGauge = nullptr;
    m_oscCluster = nullptr;
    m_performanceCluster = nullptr;
    m_loadSimulationCluster = nullptr;
    m_mixerCluster = nullptr;
    m_infoCluster = nullptr;
    m_iceEngine = nullptr;

    m_vehicle = nullptr;
    m_transmission = nullptr;

    m_oscillatorSampleOffset = 0;
    m_gameWindowHeight = 256;
    m_screenWidth = 256;
    m_screenHeight = 256;
    m_screen = 0;
    m_viewParameters.Layer0 = 0;
    m_viewParameters.Layer1 = 0;

    m_displayAngle = 0.0f;

    m_audioWritePosition = 0;
    m_hasSoundCard = false;
    m_audioClock = 0;
    m_loadRequested = m_loadingOther = m_requestIsOther = false;
    m_timeSinceRequest = m_timeSinceDiskCheck = 0;
    m_recordingLive = false;
    m_playPosition = 0;
    m_quitting = false;
}

EngineSimApplication::~EngineSimApplication() {
    /* void */
}

bool EngineSimApplication::initialize(const std::string &enginePath) {
    const std::string assets = engine_loader::dataPath() + "/assets";
    if (!m_assetManager.LoadSceneFile(assets + "/assets.ysce")) {
        fprintf(stderr, "Can't read %s/assets.ysce\n", assets.c_str());
        return false;
    }

    const std::string error = m_engine.CreateGameWindow(
        "Engine Sim | v" + s_buildVersion, 1920, 1080, engine_loader::dataPath() + "/app/assets/slkscr.ttf");
    if (!error.empty()) {
        fprintf(stderr, "%s\n", error.c_str());
        return false;
    }

    m_shaders.Initialize(&m_engine);
    m_textRenderer.SetEngine(&m_engine);
    m_geometryGenerator.initialize(100000, 200000);
    m_panel.initialize(this);

    m_hasSoundCard = m_audio.open(AudioLength, AudioLength);
    if (!m_hasSoundCard) fprintf(stderr, "No sound: %s\n", SDL_GetError());
    m_audioWritePosition = AudioLead;
    m_audioClock = SDL_GetPerformanceCounter();
    m_audio.setPlaying(true);

    if (!openEngine(enginePath.empty() ? engine_loader::defaultEngine() : enginePath)) {
        fprintf(stderr, "Can't read %s\n", enginePath.c_str());
        return false;
    }

    return true;
}

bool EngineSimApplication::openEngine(const std::string &path) {
    const bool other = path != m_document.getPath();
    if (!m_document.open(path)) return false;
    if (m_panel.addsFullSound()) m_document.addFullSound();
    m_document.setUntouched();
    m_requestIsOther = m_requestIsOther || other;
    requestLoadNow();
    return true;
}

void EngineSimApplication::process(float frame_dt) {
    frame_dt = static_cast<float>(clamp(frame_dt, 1 / 200.0f, 1 / 30.0f));

    double speed = 1.0 / 1.0;
    if (m_engine.IsKeyDown(ysKey::Code::N1)) {
        speed = 1 / 10.0;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::N2)) {
        speed = 1 / 100.0;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::N3)) {
        speed = 1 / 200.0;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::N4)) {
        speed = 1 / 500.0;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::N5)) {
        speed = 1 / 1000.0;
    }

    if (m_engine.IsKeyDown(ysKey::Code::F1)) {
        m_displayAngle += frame_dt * 1.0f;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::F2)) {
        m_displayAngle -= frame_dt * 1.0f;
    }
    else if (m_engine.ProcessKeyDown(ysKey::Code::F3)) {
        m_displayAngle = 0.0f;
    }

    m_simulator->setSimulationSpeed(speed);
    m_simulator->setPipeThreads(m_renderer.isBusy() ? 1 : engine_loader::pipeThreads());

    const double avgFramerate = clamp(m_engine.GetAverageFramerate(), 30.0f, 1000.0f);
    m_simulator->startFrame(1 / avgFramerate);

    auto proc_t0 = std::chrono::steady_clock::now();
    const int iterationCount = m_simulator->getFrameIterationCount();
    while (m_simulator->simulateStep()) {
        m_oscCluster->sample();
    }

    auto proc_t1 = std::chrono::steady_clock::now();

    m_simulator->endFrame();

    auto duration = proc_t1 - proc_t0;
    if (iterationCount > 0) {
        m_performanceCluster->addTimePerTimestepSample(
            (duration.count() / 1E9) / iterationCount);
    }

    outputAudio();

    m_performanceCluster->addInputBufferUsageSample(
        (double)m_simulator->getSynthesizerInputLatency() / m_simulator->getSynthesizerInputLatencyTarget());
}

void EngineSimApplication::outputAudio() {
    int position;
    if (m_hasSoundCard) {
        position = m_audio.getWritePosition();
    }
    else {
        const double seconds = (double)(SDL_GetPerformanceCounter() - m_audioClock) / SDL_GetPerformanceFrequency();
        position = (int)(std::fmod(seconds, 1.0) * AudioLength);
    }

    // How far ahead what has been written reaches. Half the loop or more means that it was overtaken.
    int lead = (m_audioWritePosition - position + AudioLength) % AudioLength;
    if (lead > AudioLength / 2) {
        // The sound card played silence where the simulation hadn't got to yet: it is heard as a gap.
        if (m_simulator != nullptr && m_playing.empty()) ++m_gaps;
        lead = AudioLead / 2;
        m_audioWritePosition = (position + lead) % AudioLength;
    }
    const double now = (double)SDL_GetPerformanceCounter() / SDL_GetPerformanceFrequency();
    if (now - m_gapsSince > 5) {
        if (m_gaps > 0) fprintf(stderr, "The simulation fell behind the sound card %d times in the last 5 s\n", m_gaps);
        m_gaps = 0;
        m_gapsSince = now;
    }

    int count = std::max(0, AudioLead - lead);
    std::vector<int16_t> samples(count);
    if (!m_playing.empty()) {
        count = (int)std::min<size_t>(count, m_playing.size() - m_playPosition);
        std::copy_n(m_playing.begin() + m_playPosition, count, samples.begin());
        m_playPosition += count;
        if (m_playPosition >= m_playing.size()) stopPlaying();
    }
    else if (m_simulator != nullptr) {
        Recording heard;
        heard.exhaust.resize(count);
        heard.engineBay.resize(count);
        count = m_simulator->synthesizer().readAudioOutput(count, heard.exhaust.data(), heard.engineBay.data());
        samples = heard.mix(m_mix);
        if (m_recordingLive) {
            const auto append = [count](std::vector<int16_t> *to, const std::vector<int16_t> &from) {
                to->insert(to->end(), from.begin(), from.begin() + count);
            };
            append(&m_liveRecording.exhaust, heard.exhaust);
            append(&m_liveRecording.engineBay, heard.engineBay);
        }
    }
    else {
        count = 0;
    }

    if (m_oscCluster != nullptr) {
        for (int i = 0; i < count; ++i) {
            if (m_oscillatorSampleOffset % 4 == 0) {
                m_oscCluster->getAudioWaveformOscilloscope()->addDataPoint(
                    m_oscillatorSampleOffset, samples[i] / (float)(INT16_MAX));
            }
            m_oscillatorSampleOffset = (m_oscillatorSampleOffset + 1) % (AudioLength / 10);
        }
        m_performanceCluster->addAudioLatencySample((lead + count) / (double)AudioLead);
    }

    if (count > 0 && m_hasSoundCard) m_audio.write(m_audioWritePosition, samples.data(), count);
    m_audioWritePosition = (m_audioWritePosition + count) % AudioLength;
}

void EngineSimApplication::startLiveRecording() {
    m_liveRecording = Recording();
    m_recordingLive = true;
}

std::vector<std::string> EngineSimApplication::stopLiveRecording(bool stems, const std::string &folder) {
    m_recordingLive = false;
    const Recording recording = std::move(m_liveRecording);
    m_liveRecording = Recording();
    return SoundRenderer::write(recording, m_mix, stems, folder, m_document.getName() + "-live");
}

void EngineSimApplication::playFile(const std::string &path) {
    m_playing = wave_file::read(path);
    m_playPosition = 0;
}

void EngineSimApplication::startEngine(bool start) {
    m_iceEngine->getIgnitionModule()->m_enabled = start;
    m_starterControl = StarterControl();
    m_startingTime = start ? 5.0 : 0.0;
}

void EngineSimApplication::log(const std::string &message) {
    if (m_infoCluster != nullptr) m_infoCluster->setLogMessage(message);
}

void EngineSimApplication::render() {
    for (SimulationObject *object : m_objects) {
        object->generateGeometry();
    }

    m_viewParameters.Sublayer = 0;
    for (SimulationObject *object : m_objects) {
        object->render(&getViewParameters());
    }

    m_viewParameters.Sublayer = 1;
    for (SimulationObject *object : m_objects) {
        object->render(&getViewParameters());
    }

    m_viewParameters.Sublayer = 2;
    for (SimulationObject *object : m_objects) {
        object->render(&getViewParameters());
    }

    m_uiManager.render();
}

float EngineSimApplication::pixelsToUnits(float pixels) const {
    const float f = m_displayHeight / m_engineView->m_bounds.height();
    return pixels * f;
}

float EngineSimApplication::unitsToPixels(float units) const {
    const float f = m_engineView->m_bounds.height() / m_displayHeight;
    return units * f;
}

void EngineSimApplication::run() {
    while (true) {
        m_engine.StartFrame(EditorPanel::processEvent);
        const float dt = m_engine.GetFrameLength();
        if (!m_engine.IsOpen() || m_engine.ProcessKeyDown(ysKey::Code::Escape)) {
            m_engine.KeepOpen();
            quit();
        }
        if (m_quitting && m_panel.mayQuit()) break;

        if (m_engine.ProcessKeyDown(ysKey::Code::Return)) {
            if (m_document.isUntouched()) openEngine(std::string(m_document.getPath()));
            else requestLoadNow();
        }

        if (m_engine.ProcessKeyDown(ysKey::Code::Tab)) {
            m_screen++;
            if (m_screen > 2) m_screen = 0;
        }

        if (m_engine.ProcessKeyDown(ysKey::Code::F)) {
            m_engine.ToggleFullscreen();
            log(m_engine.IsFullscreen() ? "Entered fullscreen mode" : "Exited fullscreen mode");
        }

        if (m_engine.ProcessKeyDown(ysKey::Code::F4)) m_panel.toggle();

        updateLoading(dt);

        if (m_simulator != nullptr) {
            processEngineInput();
            if (isPlaying()) outputAudio();
            else process(dt);
            updateLayout();
            m_uiManager.update(dt);
        }
        else {
            outputAudio();
        }

        m_panel.update();
        renderScene();
        m_engine.DrawFrame(m_assetManager.m_vertices, m_assetManager.m_indices,
            m_geometryGenerator.getVertexData(), m_geometryGenerator.getCurrentVertexCount(),
            m_geometryGenerator.getIndexData(), m_geometryGenerator.getCurrentIndexCount());
        m_panel.render();
        m_engine.Present();
    }
}

void EngineSimApplication::destroy() {
    m_renderer.cancel();
    m_renderer.wait();
    if (m_loading.valid()) m_loading.wait();
    m_audio.close();
    destroyObjects();
    if (m_simulator != nullptr) m_uiManager.destroy();
    m_loaded.reset();
    m_geometryGenerator.destroy();
    m_panel.destroy();
    m_engine.Destroy();
}

void EngineSimApplication::updateLoading(float dt) {
    // Another program's changes to the script are taken over, unless there are some here.
    m_timeSinceDiskCheck += dt;
    if (m_timeSinceDiskCheck > 0.5f) {
        m_timeSinceDiskCheck = 0;
        if (m_document.isUntouched() && m_document.hasChangedOnDisk()) openEngine(std::string(m_document.getPath()));
    }

    if (m_loading.valid() && m_loading.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        std::unique_ptr<LoadedEngine> loaded = m_loading.get();
        m_loadErrors = loaded->errors;
        if (loaded->errors.empty()) {
            m_loadErrors = loaded->warnings;
            installEngine(std::move(loaded));
        }
        else {
            log("ERROR IN THE SCRIPT");
        }
    }

    m_timeSinceRequest += dt;
    if (m_loadRequested && m_timeSinceRequest > 0.15f && !m_loading.valid()) {
        m_loadRequested = false;
        m_loadingOther = m_requestIsOther;
        m_requestIsOther = false;
        // A changed engine is brought up to the speed of the running one before it takes over, so that all
        // there is to hear is the change. Another engine starts from a standstill.
        const bool running = !m_loadingOther && m_iceEngine != nullptr;
        const double rpm = running ? m_iceEngine->getRpm() : 0;
        const double throttle = m_speedSetting;
        const bool ignition = running && m_iceEngine->getIgnitionModule()->m_enabled;
        const Synthesizer::AudioParameters audio = running
            ? m_simulator->synthesizer().getAudioParameters()
            : Synthesizer::AudioParameters();
        const SoundMix mix = m_mix;
        const SimulationSettings simulation = m_liveSimulation;
        m_loading = std::async(std::launch::async,
            [text = m_document.getText(), path = m_document.getPath(), rpm, throttle, ignition, audio, mix, simulation] {
                engine_loader::lowerPriority();
                std::unique_ptr<LoadedEngine> loaded = engine_loader::load(text, path, simulation);
                if (loaded->errors.empty() && std::isfinite(rpm) && rpm > 50) {
                    loaded->engine->getIgnitionModule()->m_enabled = ignition;
                    Synthesizer::AudioParameters warm = loaded->simulator->synthesizer().getAudioParameters();
                    warm.volume = audio.volume;
                    engine_loader::applyMix(mix, &warm);
                    loaded->simulator->synthesizer().setAudioParameters(warm);
                    engine_loader::warmUp(loaded.get(), rpm, throttle, 1.0, nullptr, 0.12);
                }
                return loaded;
            });
    }
}

void EngineSimApplication::installEngine(std::unique_ptr<LoadedEngine> loaded) {
    Synthesizer::AudioParameters audio = loaded->simulator->synthesizer().getAudioParameters();
    const Synthesizer::AudioParameters asked = engine_loader::defaultAudio(*loaded);

    if (m_simulator != nullptr) {
        const Synthesizer::AudioParameters now = m_simulator->synthesizer().getAudioParameters();
        audio.volume = now.volume;
        if (!m_loadingOther) {
            // What was set by hand stays, unless the script now asks for something else.
            audio.convolution = now.convolution;
            if (asked.dF_F_mix == m_engineAudio.dF_F_mix) audio.dF_F_mix = now.dF_F_mix;
            if (asked.airNoise == m_engineAudio.airNoise) audio.airNoise = now.airNoise;
            if (asked.inputSampleNoise == m_engineAudio.inputSampleNoise) audio.inputSampleNoise = now.inputSampleNoise;

            Simulator *next = loaded->simulator;
            const bool cw = m_iceEngine->isSpinningCw();
            for (int i = 0; i < loaded->engine->getCrankshaftCount(); ++i) {
                loaded->engine->getCrankshaft(i)->m_body.v_theta = (cw ? -1 : 1) * m_iceEngine->getSpeed();
            }
            loaded->engine->setSpeedControl(m_speedSetting);
            loaded->engine->getIgnitionModule()->m_enabled = m_iceEngine->getIgnitionModule()->m_enabled;
            next->m_dyno.m_enabled = m_simulator->m_dyno.m_enabled;
            next->m_dyno.m_hold = m_simulator->m_dyno.m_hold;
            next->m_dyno.m_rotationSpeed = m_simulator->m_dyno.m_rotationSpeed;
            next->m_starterMotor.m_enabled = m_simulator->m_starterMotor.m_enabled;
            loaded->transmission->changeGear(m_transmission->getGear());
            loaded->transmission->setClutchPressure(m_clutchPressure);
            loaded->vehicle->setSpeed(m_vehicle->getSpeed(), cw);
        }
    }

    if (m_loadingOther) m_startingTime = 0;
    m_engineAudio = asked;
    engine_loader::applyMix(m_mix, &audio);
    loaded->simulator->synthesizer().setAudioParameters(audio);

    destroyObjects();
    const std::unique_ptr<LoadedEngine> previous = std::move(m_loaded);
    m_loaded = std::move(loaded);
    m_iceEngine = m_loaded->engine;
    m_vehicle = m_loaded->vehicle;
    m_transmission = m_loaded->transmission;
    m_simulator = m_loaded->simulator;

    createObjects(m_iceEngine);
    m_viewParameters.Layer1 = m_iceEngine->getMaxDepth();
    if (m_loadingOther || m_viewParameters.Layer0 >= m_viewParameters.Layer1) m_viewParameters.Layer0 = 0;
    configure(m_loaded->settings);
    refreshUserInterface();
    m_simulator->startAudioRenderingThread();
    log(m_loadingOther ? "Loaded " + m_document.getName() : "UPDATED");
}

void EngineSimApplication::drawGenerated(
    const GeometryGenerator::GeometryIndices &indices,
    int layer)
{
    drawGenerated(indices, layer, m_shaders.GetRegularFlags());
}

void EngineSimApplication::drawGeneratedUi(
    const GeometryGenerator::GeometryIndices &indices,
    int layer)
{
    drawGenerated(indices, layer, m_shaders.GetUiFlags());
}

void EngineSimApplication::drawGenerated(
    const GeometryGenerator::GeometryIndices &indices,
    int layer,
    dbasic::StageEnableFlags flags)
{
    m_engine.DrawGeneric(
        flags,
        indices.BaseIndex,
        indices.BaseVertex,
        indices.FaceCount,
        layer);
}

void EngineSimApplication::configure(const ApplicationSettings &settings) {
    m_applicationSettings = settings;

    if (settings.startFullscreen && m_loadingOther && !m_engine.IsFullscreen()) {
        m_engine.ToggleFullscreen();
    }

    m_background = ysColor::srgbiToLinear(m_applicationSettings.colorBackground);
    m_foreground = ysColor::srgbiToLinear(m_applicationSettings.colorForeground);
    m_shadow = ysColor::srgbiToLinear(m_applicationSettings.colorShadow);
    m_highlight1 = ysColor::srgbiToLinear(m_applicationSettings.colorHighlight1);
    m_highlight2 = ysColor::srgbiToLinear(m_applicationSettings.colorHighlight2);
    m_pink = ysColor::srgbiToLinear(m_applicationSettings.colorPink);
    m_red = ysColor::srgbiToLinear(m_applicationSettings.colorRed);
    m_orange = ysColor::srgbiToLinear(m_applicationSettings.colorOrange);
    m_yellow = ysColor::srgbiToLinear(m_applicationSettings.colorYellow);
    m_blue = ysColor::srgbiToLinear(m_applicationSettings.colorBlue);
    m_green = ysColor::srgbiToLinear(m_applicationSettings.colorGreen);
}

void EngineSimApplication::createObjects(Engine *engine) {
    for (int i = 0; i < engine->getCylinderCount(); ++i) {
        ConnectingRodObject *rodObject = new ConnectingRodObject;
        rodObject->initialize(this);
        rodObject->m_connectingRod = engine->getConnectingRod(i);
        m_objects.push_back(rodObject);

        PistonObject *pistonObject = new PistonObject;
        pistonObject->initialize(this);
        pistonObject->m_piston = engine->getPiston(i);
        m_objects.push_back(pistonObject);

        CombustionChamberObject *ccObject = new CombustionChamberObject;
        ccObject->initialize(this);
        ccObject->m_chamber = m_iceEngine->getChamber(i);
        m_objects.push_back(ccObject);
    }

    for (int i = 0; i < engine->getCrankshaftCount(); ++i) {
        CrankshaftObject *crankshaftObject = new CrankshaftObject;
        crankshaftObject->initialize(this);
        crankshaftObject->m_crankshaft = engine->getCrankshaft(i);
        m_objects.push_back(crankshaftObject);
    }

    for (int i = 0; i < engine->getCylinderBankCount(); ++i) {
        CylinderBankObject *cbObject = new CylinderBankObject;
        cbObject->initialize(this);
        cbObject->m_bank = engine->getCylinderBank(i);
        cbObject->m_head = engine->getHead(i);
        m_objects.push_back(cbObject);

        CylinderHeadObject *chObject = new CylinderHeadObject;
        chObject->initialize(this);
        chObject->m_head = engine->getHead(i);
        chObject->m_engine = engine;
        m_objects.push_back(chObject);
    }
}

void EngineSimApplication::destroyObjects() {
    for (SimulationObject *object : m_objects) {
        object->destroy();
        delete object;
    }

    m_objects.clear();
}

const SimulationObject::ViewParameters &
    EngineSimApplication::getViewParameters() const
{
    return m_viewParameters;
}

void EngineSimApplication::processEngineInput() {
    if (m_iceEngine == nullptr) {
        return;
    }

    const float dt = m_engine.GetFrameLength();
    const bool fineControlMode = m_engine.IsKeyDown(ysKey::Code::Space);

    const int mouseWheel = m_engine.GetMouseWheel();
    const int mouseWheelDelta = mouseWheel - m_lastMouseWheel;
    m_lastMouseWheel = mouseWheel;

    bool fineControlInUse = false;
    if (m_engine.IsKeyDown(ysKey::Code::Z)) {
        const double rate = fineControlMode
            ? 0.001
            : 0.01;

        Synthesizer::AudioParameters audioParams = m_simulator->synthesizer().getAudioParameters();
        audioParams.volume = clamp(audioParams.volume + mouseWheelDelta * rate * dt);

        m_simulator->synthesizer().setAudioParameters(audioParams);
        fineControlInUse = true;

        m_infoCluster->setLogMessage("[Z] - Set volume to " + std::to_string(audioParams.volume));
    }
    else if (m_engine.IsKeyDown(ysKey::Code::X)) {
        const double rate = fineControlMode
            ? 0.001
            : 0.01;

        Synthesizer::AudioParameters audioParams = m_simulator->synthesizer().getAudioParameters();
        audioParams.convolution = clamp(audioParams.convolution + mouseWheelDelta * rate * dt);

        m_simulator->synthesizer().setAudioParameters(audioParams);
        fineControlInUse = true;

        m_infoCluster->setLogMessage("[X] - Set convolution level to " + std::to_string(audioParams.convolution));
    }
    else if (m_engine.IsKeyDown(ysKey::Code::C)) {
        const double rate = fineControlMode
            ? 0.00001
            : 0.001;

        Synthesizer::AudioParameters audioParams = m_simulator->synthesizer().getAudioParameters();
        audioParams.dF_F_mix = clamp(audioParams.dF_F_mix + mouseWheelDelta * rate * dt);

        m_simulator->synthesizer().setAudioParameters(audioParams);
        fineControlInUse = true;

        m_infoCluster->setLogMessage("[C] - Set high freq. gain to " + std::to_string(audioParams.dF_F_mix));
    }
    else if (m_engine.IsKeyDown(ysKey::Code::V)) {
        const double rate = fineControlMode
            ? 0.001
            : 0.01;

        Synthesizer::AudioParameters audioParams = m_simulator->synthesizer().getAudioParameters();
        audioParams.airNoise = clamp(audioParams.airNoise + mouseWheelDelta * rate * dt);

        m_simulator->synthesizer().setAudioParameters(audioParams);
        fineControlInUse = true;

        m_infoCluster->setLogMessage("[V] - Set low freq. noise to " + std::to_string(audioParams.airNoise));
    }
    else if (m_engine.IsKeyDown(ysKey::Code::B)) {
        const double rate = fineControlMode
            ? 0.001
            : 0.01;

        Synthesizer::AudioParameters audioParams = m_simulator->synthesizer().getAudioParameters();
        audioParams.inputSampleNoise = clamp(audioParams.inputSampleNoise + mouseWheelDelta * rate * dt);

        m_simulator->synthesizer().setAudioParameters(audioParams);
        fineControlInUse = true;

        m_infoCluster->setLogMessage("[B] - Set high freq. noise to " + std::to_string(audioParams.inputSampleNoise));
    }
    else if (m_engine.IsKeyDown(ysKey::Code::N)) {
        const double rate = fineControlMode
            ? 10.0
            : 100.0;

        const double newSimulationFrequency = clamp(
            m_simulator->getSimulationFrequency() + mouseWheelDelta * rate * dt,
            Simulator::MinSimulationFrequency, Simulator::MaxSimulationFrequency);

        m_simulator->setSimulationFrequency(newSimulationFrequency);
        fineControlInUse = true;

        m_infoCluster->setLogMessage("[N] - Set simulation freq to " + std::to_string(m_simulator->getSimulationFrequency()));
    }
    else if (m_engine.IsKeyDown(ysKey::Code::G) && m_simulator->m_dyno.m_hold) {
        if (mouseWheelDelta > 0) {
            m_dynoSpeed += m_iceEngine->getDynoHoldStep();
        }
        else if (mouseWheelDelta < 0) {
            m_dynoSpeed -= m_iceEngine->getDynoHoldStep();
        }

        m_dynoSpeed = clamp(m_dynoSpeed, m_iceEngine->getDynoMinSpeed(), m_iceEngine->getDynoMaxSpeed());

        m_infoCluster->setLogMessage("[G] - Set dyno speed to " + std::to_string(units::toRpm(m_dynoSpeed)));
        fineControlInUse = true;
    }

    const double prevTargetThrottle = m_targetSpeedSetting;
    m_targetSpeedSetting = fineControlMode ? m_targetSpeedSetting : std::max(m_heldThrottle, m_startingTime > 0 ? 0.05 : 0.0);
    if (m_engine.IsKeyDown(ysKey::Code::Q)) {
        m_targetSpeedSetting = 0.01;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::W)) {
        m_targetSpeedSetting = 0.1;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::E)) {
        m_targetSpeedSetting = 0.2;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::R)) {
        m_targetSpeedSetting = 1.0;
    }
    else if (fineControlMode && !fineControlInUse) {
        m_targetSpeedSetting = clamp(m_targetSpeedSetting + mouseWheelDelta * 0.0001);
    }

    if (prevTargetThrottle != m_targetSpeedSetting) {
        m_infoCluster->setLogMessage("Speed control set to " + std::to_string(m_targetSpeedSetting));
    }

    m_speedSetting = m_targetSpeedSetting * 0.5 + 0.5 * m_speedSetting;

    m_iceEngine->setSpeedControl(
        m_idleControlled ? m_idleControl.update(m_iceEngine, m_speedSetting, dt) : m_speedSetting);
    if (m_engine.ProcessKeyDown(ysKey::Code::M)) {
        const int currentLayer = getViewParameters().Layer0;
        if (currentLayer + 1 < m_iceEngine->getMaxDepth()) {
            setViewLayer(currentLayer + 1);
        }

        m_infoCluster->setLogMessage("[M] - Set render layer to " + std::to_string(getViewParameters().Layer0));
    }

    if (m_engine.ProcessKeyDown(ysKey::Code::OEM_Comma)) {
        if (getViewParameters().Layer0 - 1 >= 0)
            setViewLayer(getViewParameters().Layer0 - 1);

        m_infoCluster->setLogMessage("[,] - Set render layer to " + std::to_string(getViewParameters().Layer0));
    }

    if (m_engine.ProcessKeyDown(ysKey::Code::D)) {
        m_simulator->m_dyno.m_enabled = !m_simulator->m_dyno.m_enabled;

        const std::string msg = m_simulator->m_dyno.m_enabled
            ? "DYNOMOMETER ENABLED"
            : "DYNOMOMETER DISABLED";
        m_infoCluster->setLogMessage(msg);
    }

    if (m_engine.ProcessKeyDown(ysKey::Code::H)) {
        m_simulator->m_dyno.m_hold = !m_simulator->m_dyno.m_hold;

        const std::string msg = m_simulator->m_dyno.m_hold
            ? m_simulator->m_dyno.m_enabled ? "HOLD ENABLED" : "HOLD ON STANDBY [ENABLE DYNO. FOR HOLD]"
            : "HOLD DISABLED";
        m_infoCluster->setLogMessage(msg);
    }

    if (m_simulator->m_dyno.m_enabled) {
        if (!m_simulator->m_dyno.m_hold) {
            if (m_simulator->getFilteredDynoTorque() > units::torque(1.0, units::ft_lb)) {
                m_dynoSpeed += units::rpm(500) * dt;
            }
            else {
                m_dynoSpeed *= (1 / (1 + dt));
            }

            if (m_dynoSpeed > m_iceEngine->getRedline()) {
                m_simulator->m_dyno.m_enabled = false;
                m_dynoSpeed = units::rpm(0);
            }
        }
    }
    else {
        if (!m_simulator->m_dyno.m_hold) {
            m_dynoSpeed = units::rpm(0);
        }
    }

    m_dynoSpeed = clamp(m_dynoSpeed, m_iceEngine->getDynoMinSpeed(), m_iceEngine->getDynoMaxSpeed());
    m_simulator->m_dyno.m_rotationSpeed = m_dynoSpeed;

    const bool prevStarterEnabled = m_simulator->m_starterMotor.m_enabled;
    m_startingTime = std::max(0.0, m_startingTime - dt);
    if (m_startingTime > 0) m_starterControl.update(m_simulator, dt);
    else m_simulator->m_starterMotor.m_enabled = false;
    if (m_starterControl.hasStarted()) m_startingTime = 0;
    if (m_engine.IsKeyDown(ysKey::Code::S)) m_simulator->m_starterMotor.m_enabled = true;

    if (prevStarterEnabled != m_simulator->m_starterMotor.m_enabled) {
        const std::string msg = m_simulator->m_starterMotor.m_enabled
            ? "STARTER ENABLED"
            : "STARTER DISABLED";
        m_infoCluster->setLogMessage(msg);
    }

    if (m_engine.ProcessKeyDown(ysKey::Code::A)) {
        m_simulator->getEngine()->getIgnitionModule()->m_enabled =
            !m_simulator->getEngine()->getIgnitionModule()->m_enabled;

        const std::string msg = m_simulator->getEngine()->getIgnitionModule()->m_enabled
            ? "IGNITION ENABLED"
            : "IGNITION DISABLED";
        m_infoCluster->setLogMessage(msg);
    }

    if (m_engine.ProcessKeyDown(ysKey::Code::Up)) {
        m_simulator->getTransmission()->changeGear(m_simulator->getTransmission()->getGear() + 1);

        m_infoCluster->setLogMessage(
            "UPSHIFTED TO " + std::to_string(m_simulator->getTransmission()->getGear() + 1));
    }
    else if (m_engine.ProcessKeyDown(ysKey::Code::Down)) {
        m_simulator->getTransmission()->changeGear(m_simulator->getTransmission()->getGear() - 1);

        if (m_simulator->getTransmission()->getGear() != -1) {
            m_infoCluster->setLogMessage(
                "DOWNSHIFTED TO " + std::to_string(m_simulator->getTransmission()->getGear() + 1));
        }
        else {
            m_infoCluster->setLogMessage("SHIFTED TO NEUTRAL");
        }
    }

    if (m_engine.IsKeyDown(ysKey::Code::T)) {
        m_targetClutchPressure -= 0.2 * dt;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::U)) {
        m_targetClutchPressure += 0.2 * dt;
    }
    else if (m_engine.IsKeyDown(ysKey::Code::Shift)) {
        m_targetClutchPressure = 0.0;
        m_infoCluster->setLogMessage("CLUTCH DEPRESSED");
    }
    else if (!m_engine.IsKeyDown(ysKey::Code::Y)) {
        m_targetClutchPressure = 1.0;
    }

    m_targetClutchPressure = clamp(m_targetClutchPressure);

    double clutchRC = 0.001;
    if (m_engine.IsKeyDown(ysKey::Code::Space)) {
        clutchRC = 1.0;
    }

    const double clutch_s = dt / (dt + clutchRC);
    m_clutchPressure = m_clutchPressure * (1 - clutch_s) + m_targetClutchPressure * clutch_s;
    m_simulator->getTransmission()->setClutchPressure(m_clutchPressure);
}

void EngineSimApplication::updateLayout() {
    const int screenWidth = m_screenWidth = m_engine.GetScreenWidth();
    const int screenHeight = m_screenHeight = m_gameWindowHeight = m_engine.GetScreenHeight();

    if (m_screen == 0) {
        Bounds windowBounds((float)screenWidth, (float)screenHeight, { 0, (float)screenHeight });
        Grid grid;
        grid.v_cells = 2;
        grid.h_cells = 3;
        Grid grid3x3;
        grid3x3.v_cells = 3;
        grid3x3.h_cells = 3;
        m_engineView->setDrawFrame(true);
        m_engineView->setBounds(grid.get(windowBounds, 1, 0, 1, 1));
        m_engineView->setLocalPosition({ 0, 0 });

        m_rightGaugeCluster->m_bounds = grid.get(windowBounds, 2, 0, 1, 2);
        m_oscCluster->m_bounds = grid.get(windowBounds, 1, 1);
        m_performanceCluster->m_bounds = grid3x3.get(windowBounds, 0, 1);
        m_loadSimulationCluster->m_bounds = grid3x3.get(windowBounds, 0, 2);

        Grid grid1x3;
        grid1x3.v_cells = 3;
        grid1x3.h_cells = 1;
        m_mixerCluster->m_bounds = grid1x3.get(grid3x3.get(windowBounds, 0, 0), 0, 2);
        m_infoCluster->m_bounds = grid1x3.get(grid3x3.get(windowBounds, 0, 0), 0, 0, 1, 2);

        m_engineView->setVisible(true);
        m_rightGaugeCluster->setVisible(true);
        m_oscCluster->setVisible(true);
        m_performanceCluster->setVisible(true);
        m_loadSimulationCluster->setVisible(true);
        m_mixerCluster->setVisible(true);
        m_infoCluster->setVisible(true);

        m_oscCluster->activate();
    }
    else if (m_screen == 1) {
        Bounds windowBounds((float)screenWidth, (float)screenHeight, { 0, (float)screenHeight });
        m_engineView->setDrawFrame(false);
        m_engineView->setBounds(windowBounds);
        m_engineView->setLocalPosition({ 0, 0 });
        m_engineView->activate();

        m_engineView->setVisible(true);
        m_rightGaugeCluster->setVisible(false);
        m_oscCluster->setVisible(false);
        m_performanceCluster->setVisible(false);
        m_loadSimulationCluster->setVisible(false);
        m_mixerCluster->setVisible(false);
        m_infoCluster->setVisible(false);
    }
    else if (m_screen == 2) {
        Bounds windowBounds((float)screenWidth, (float)screenHeight, { 0, (float)screenHeight });
        Grid grid;
        grid.v_cells = 1;
        grid.h_cells = 3;
        m_engineView->setDrawFrame(true);
        m_engineView->setBounds(grid.get(windowBounds, 0, 0, 2, 1));
        m_engineView->setLocalPosition({ 0, 0 });
        m_engineView->activate();

        m_rightGaugeCluster->m_bounds = grid.get(windowBounds, 2, 0, 1, 1);

        m_engineView->setVisible(true);
        m_rightGaugeCluster->setVisible(true);
        m_oscCluster->setVisible(false);
        m_performanceCluster->setVisible(false);
        m_loadSimulationCluster->setVisible(false);
        m_mixerCluster->setVisible(false);
        m_infoCluster->setVisible(false);
    }
}

void EngineSimApplication::renderScene() {
    getShaders()->ResetBaseColor();
    getShaders()->SetObjectTransform(ysMath::LoadIdentity());

    m_textRenderer.SetColor(ysColor::linearToSrgb(m_foreground));
    m_shaders.SetClearColor(ysColor::linearToSrgb(m_shadow));
    m_geometryGenerator.reset();
    m_shaders.CalculateUiCamera((float)m_engine.GetScreenWidth(), (float)m_engine.GetScreenHeight());
    if (m_simulator == nullptr) return;

    const Point cameraPos = m_engineView->getCameraPosition();
    m_shaders.m_cameraPosition = ysMath::LoadVector(cameraPos.x, cameraPos.y);

    const float cameraAspectRatio =
        m_engineView->m_bounds.width() / m_engineView->m_bounds.height();
    m_shaders.CalculateCamera(
        cameraAspectRatio * m_displayHeight / m_engineView->m_zoom,
        m_displayHeight / m_engineView->m_zoom,
        m_engineView->m_bounds,
        m_displayAngle);

    render();
}

void EngineSimApplication::refreshUserInterface() {
    // An engine that was only changed is looked at from where the last one was.
    const bool keepView = m_engineView != nullptr && !m_loadingOther;
    const Point pan = keepView ? m_engineView->m_pan : Point();
    const float zoom = keepView ? m_engineView->m_zoom : 1.0f;

    m_uiManager.destroy();
    m_uiManager.initialize(this);

    m_engineView = m_uiManager.getRoot()->addElement<EngineView>();
    m_rightGaugeCluster = m_uiManager.getRoot()->addElement<RightGaugeCluster>();
    m_oscCluster = m_uiManager.getRoot()->addElement<OscilloscopeCluster>();
    m_performanceCluster = m_uiManager.getRoot()->addElement<PerformanceCluster>();
    m_loadSimulationCluster = m_uiManager.getRoot()->addElement<LoadSimulationCluster>();
    m_mixerCluster = m_uiManager.getRoot()->addElement<MixerCluster>();
    m_infoCluster = m_uiManager.getRoot()->addElement<InfoCluster>();

    if (keepView) {
        m_engineView->m_pan = pan;
        m_engineView->m_zoom = zoom;
    }

    m_infoCluster->setEngine(m_iceEngine);
    m_rightGaugeCluster->m_simulator = m_simulator;
    m_rightGaugeCluster->setEngine(m_iceEngine);
    m_oscCluster->setSimulator(m_simulator);
    if (m_iceEngine != nullptr) {
        m_oscCluster->setDynoMaxRange(units::toRpm(m_iceEngine->getRedline()));
    }
    m_performanceCluster->setSimulator(m_simulator);
    m_loadSimulationCluster->setSimulator(m_simulator);
    m_mixerCluster->setSimulator(m_simulator);
}
