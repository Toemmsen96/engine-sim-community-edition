#include "../include/engine_loader.h"

#include "../include/engine_document.h"
#include "../include/wave_file.h"

#include "constants.h"
#include "exhaust_system.h"
#include "impulse_response.h"
#include "scripting/include/compiler.h"
#include "units.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <mutex>
#include <sys/resource.h>
#include <thread>
#include <unistd.h>

namespace fs = std::filesystem;

namespace {
    std::string s_dataPath;

    // The compiler keeps its output in a static.
    std::mutex s_compiler;

    std::string read(const fs::path &path) {
        std::ifstream file(path, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    }

    // The quoted path in the line of assets/main.mr that imports an engine.
    bool findEngineImport(const std::string &main, size_t *begin, size_t *end) {
        *begin = main.find("\"engines/");
        if (*begin == std::string::npos) return false;
        *end = main.find('"', *begin + 1);
        if (*end == std::string::npos) return false;
        ++*end;
        return true;
    }

    // assets/main.mr, but running this engine instead.
    std::string wrapper(const std::string &enginePath, const std::string &entry) {
        std::string main = read(fs::path(s_dataPath) / "assets/main.mr");
        size_t begin, end;
        if (findEngineImport(main, &begin, &end)) {
            main.replace(begin, end - begin, "\"" + enginePath + "\"");
            const size_t call = main.rfind("main()");
            if (call != std::string::npos) return main.replace(call, 6, entry);
        }

        return "import \"engine_sim.mr\"\nimport \"themes/default.mr\"\nimport \"" + enginePath
            + "\"\n\nuse_default_theme()\n" + entry + "\n";
    }

    // A folder for one compilation's scripts, gone afterwards.
    struct TemporaryFolder {
        TemporaryFolder() {
            static std::atomic<int> count = 0;
            std::error_code error;
            path = fs::temp_directory_path(error)
                / ("engine-sim-" + std::to_string(getpid()) + "-" + std::to_string(count++));
            fs::create_directories(path, error);
        }
        ~TemporaryFolder() {
            std::error_code error;
            fs::remove_all(path, error);
        }
        fs::path path;
    };

    Vehicle *defaultVehicle() {
        Vehicle::Parameters params;
        params.mass = units::mass(1597, units::kg);
        params.diffRatio = 3.42;
        params.tireRadius = units::distance(10, units::inch);
        params.dragCoefficient = 0.25;
        params.crossSectionArea = units::distance(6.0, units::foot) * units::distance(6.0, units::foot);
        params.rollingResistance = 2000.0;
        Vehicle *vehicle = new Vehicle;
        vehicle->initialize(params);
        return vehicle;
    }

    Transmission *defaultTransmission() {
        const double gearRatios[] = { 2.97, 2.07, 1.43, 1.00, 0.84, 0.56 };
        Transmission::Parameters params;
        params.GearCount = 6;
        params.GearRatios = gearRatios;
        params.MaxClutchTorque = units::torque(1000.0, units::ft_lb);
        Transmission *transmission = new Transmission;
        transmission->initialize(params);
        return transmission;
    }

    // Of the idle control: over how long it takes the speed (s), how far it looks ahead (s), and how much of the air for
    // idling it adds, at once and in each second, for a speed that is a whole idle too low. Tried on the engines of touge2k.
    constexpr double Smooth = 0.03, Ahead = 1.0, Quickly = 1.5, Slowly = 0.4;
}

double IdleControl::update(Engine *engine, double throttle, double dt) {
    // Below a quarter of that speed it is being started, or it has stopped.
    const double idle = 0.1 * engine->getRedline();
    const double speed = engine->getSpeed();
    if (!engine->getIgnitionModule()->m_enabled || speed < 0.25 * idle || !std::isfinite(speed)) {
        m_air = 1;
        m_speed = speed;
        return throttle;
    }

    // By where its speed is heading, without the ups and downs of each cycle: the air takes some tenths of a second
    // through the plenum and the cylinders.
    const double change = (speed - m_speed) / Smooth;
    m_speed += change * std::min(dt, Smooth);
    const double error = std::min(1.0, 1 - (m_speed + Ahead * change) / idle);
    m_air = std::clamp(m_air + Slowly * error * dt, 0.0, 3.0);

    // In parts of the air that fills a third of the cylinders at that speed, about what an engine needs to idle. The
    // throttle of a powerful engine lets that through when it has hardly moved, and any more sent its speed up and down.
    const double third = units::pressure(1.0, units::atm) / (constants::R * units::celcius(25.0))
        * engine->getDisplacement() / 3 * idle / (4 * constants::pi);
    return std::max(throttle, engine->speedControlForAir(third * std::clamp(m_air + Quickly * error, 0.0, 6.0)));
}

void StarterControl::update(Simulator *simulator, double dt) {
    Engine *engine = simulator->getEngine();
    const double speed = engine->getSpeed();
    const double starterSpeed = std::abs(engine->getStarterSpeed());
    m_stuckTime = (speed < 0.2 * starterSpeed) ? m_stuckTime + dt : 0;
    if (m_stuckTime > 0.5) simulator->m_starterMotor.m_maxTorque *= 1 + 2 * dt;

    const bool running = speed > std::max(0.07 * engine->getRedline(), 1.3 * starterSpeed);
    m_runningTime = running ? m_runningTime + dt : 0;
    simulator->m_starterMotor.m_enabled = !running;
}

LoadedEngine::~LoadedEngine() {
    if (simulator != nullptr) {
        simulator->releaseSimulation();
        delete simulator;
    }

    delete vehicle;
    delete transmission;
    if (engine != nullptr) {
        engine->destroy();
        delete engine;
    }
}

bool LoadedEngine::hasPipes() const {
    for (int i = 0; engine != nullptr && i < engine->getExhaustSystemCount(); ++i) {
        if (!engine->getExhaustSystem(i)->getMufflerSections().empty()) return true;
    }

    return false;
}

const std::string &engine_loader::dataPath() {
    return s_dataPath;
}

bool engine_loader::findDataPath(const char *executable) {
    std::error_code error;
    std::vector<fs::path> candidates;
    if (const char *set = getenv("ENGINE_SIM_DATA")) candidates.push_back(set);
    fs::path folder = fs::read_symlink("/proc/self/exe", error).parent_path();
    if (error) folder = fs::absolute(executable, error).parent_path();
    for (int i = 0; i < 4 && !folder.empty(); ++i, folder = folder.parent_path()) candidates.push_back(folder);
    candidates.push_back(fs::current_path(error));
#ifdef ENGINE_SIM_SOURCE_DIR
    candidates.push_back(ENGINE_SIM_SOURCE_DIR);
#endif
    for (const fs::path &path : candidates) {
        if (fs::exists(path / "es/engine_sim.mr", error) && fs::exists(path / "assets/assets.ysce", error)) {
            s_dataPath = fs::absolute(path, error).lexically_normal().string();
            return true;
        }
    }

    return false;
}

std::string engine_loader::defaultEngine() {
    const fs::path assets = fs::path(s_dataPath) / "assets";
    const std::string main = read(assets / "main.mr");
    size_t begin, end;
    if (findEngineImport(main, &begin, &end)) {
        const fs::path path = assets / main.substr(begin + 1, end - begin - 2);
        std::error_code error;
        if (fs::exists(path, error)) return path.string();
    }

    return (assets / "engines/atg-video-2/01_subaru_ej25_eh.mr").string();
}

std::unique_ptr<LoadedEngine> engine_loader::load(
    const std::string &text, const std::string &path, const SimulationSettings &settings)
{
    auto loaded = std::make_unique<LoadedEngine>();
    const std::string entry = EngineDocument::findEntry(text);
    if (entry.empty()) {
        loaded->errors = "There is no engine to run in this script: it needs a \"node main\" that sets one, or a "
            "node with \"alias output __out: engine\".";
        return loaded;
    }

    {
        std::lock_guard<std::mutex> lock(s_compiler);
        TemporaryFolder folder;
        // Under its own name, which is how the compiler's errors call it.
        const fs::path script = folder.path / "engine" / fs::path(path).filename().replace_extension(".mr");
        const fs::path main = folder.path / "run_engine.mr";
        std::error_code error;
        fs::create_directories(script.parent_path(), error);
        std::ofstream(script, std::ios::binary) << text;
        std::ofstream(main, std::ios::binary) << wrapper(script.string(), entry);

        es_script::Compiler compiler;
        compiler.setLogPath("");
        compiler.initialize();
        const std::string assets = s_dataPath + "/assets/";
        compiler.addSearchPath(s_dataPath + "/es/");
        compiler.addSearchPath(assets);
        compiler.addSearchPath(fs::absolute(path, error).parent_path().string() + "/");

        es_script::Compiler::Output *output = es_script::Compiler::output();
        *output = es_script::Compiler::Output();
        if (compiler.compile(main.string())) {
            compiler.execute();
            loaded->engine = output->engine;
            loaded->vehicle = output->vehicle;
            loaded->transmission = output->transmission;
            loaded->settings = output->applicationSettings;
            *output = es_script::Compiler::Output();
            const std::string &failure = compiler.getErrors();
            if (loaded->engine == nullptr) {
                loaded->errors = failure.empty() ? "The script ran, but set no engine." : failure;
            }
            else if (!failure.empty()) {
                loaded->warnings += "The script stopped after it set its engine: " + failure + "\n";
            }
        }
        else {
            loaded->errors = compiler.getErrors();
            if (loaded->errors.empty()) loaded->errors = "The script can't be compiled.";
        }
        compiler.destroy();
    }

    if (!loaded->errors.empty()) return loaded;
    if (loaded->vehicle == nullptr) loaded->vehicle = defaultVehicle();
    if (loaded->transmission == nullptr) loaded->transmission = defaultTransmission();

    Engine *engine = loaded->engine;
    if (engine->getCrankshaftCount() == 0 || engine->getExhaustSystemCount() == 0 || engine->getIntakeCount() == 0) {
        loaded->errors = "The engine needs a crankshaft, an exhaust system and an intake.";
        return loaded;
    }

    for (int i = 0; i < engine->getCylinderCount(); ++i) {
        const ConnectingRod *rod = engine->getConnectingRod(i);
        if (rod->getMasterRod() != nullptr || rod->getCrankshaft() != nullptr) continue;
        loaded->errors = "The connecting rod of cylinder " + std::to_string(i + 1)
            + " is on a rod journal that no crankshaft has: add it with add_rod_journal.";
        return loaded;
    }

    // The solver divides by these: with none, everything comes out as no number, and the pipes were blamed for it.
    const auto isMissing = [&](double value, const std::string &what) {
        if (value > 0) return false;
        loaded->errors = "The " + what + " has to be more than 0.";
        return true;
    };
    for (int i = 0; i < engine->getCrankshaftCount(); ++i) {
        const Crankshaft *crankshaft = engine->getCrankshaft(i);
        const std::string whose = " of crankshaft " + std::to_string(i + 1);
        if (isMissing(crankshaft->getMass() + crankshaft->getFlywheelMass(), "mass" + whose)
            || isMissing(crankshaft->getMomentOfInertia(), "moment_of_inertia" + whose)) return loaded;
    }
    for (int i = 0; i < engine->getCylinderCount(); ++i) {
        const Piston *piston = engine->getPiston(i);
        const ConnectingRod *rod = engine->getConnectingRod(i);
        const std::string whose = " of cylinder " + std::to_string(i + 1);
        if (isMissing(piston->getCylinderBank()->getBore(), "bore" + whose)
            || isMissing(piston->getMass(), "piston's mass" + whose)
            || isMissing(rod->getMass(), "connecting rod's mass" + whose)
            || isMissing(rod->getMomentOfInertia(), "connecting rod's moment_of_inertia" + whose)) return loaded;
    }

    // Millimeters given as meters, for one: the pipes would take all the memory there is.
    const auto isUnfit = [&](double length, const std::string &what) {
        if (length >= 0 && length <= ExhaustSystem::LongestPipe) return false;
        loaded->errors = (length > 0)
            ? what + " is " + std::to_string(std::llround(std::min(length, 1e15))) + " m long. Pipes can be "
                + std::to_string(std::lround(ExhaustSystem::LongestPipe)) + " m at most: is its unit right?"
            : what + " has a length or volume below 0.";
        return true;
    };
    const auto lengthOf = [](const std::vector<DuctFilter::Section> &sections) {
        double length = 0;
        for (const DuctFilter::Section &section : sections) length += std::max(section.length, 0.0);
        return length;
    };
    for (int i = 0; i < engine->getExhaustSystemCount(); ++i) {
        const ExhaustSystem *exhaust = engine->getExhaustSystem(i);
        const std::string whose = " of exhaust system " + std::to_string(i + 1);
        if (isUnfit(exhaust->getLength(), "The collector" + whose)
            || isUnfit(exhaust->getPrimaryTubeLength(), "The primary tube" + whose)
            || isUnfit(lengthOf(exhaust->getMufflerSections()), "The pipe" + whose)) return loaded;
    }
    for (int i = 0; i < engine->getIntakeCount(); ++i) {
        const Intake *intake = engine->getIntake(i);
        const std::string whose = " of intake " + std::to_string(i + 1);
        if (isUnfit(intake->getRunnerLength(), "The runner" + whose)
            || isUnfit(lengthOf(intake->getAirboxSections()), "The airbox" + whose)) return loaded;
    }

    // From each valve on: the head's runner with the intake's, and with the primary.
    for (int i = 0; i < engine->getCylinderCount(); ++i) {
        const Piston *piston = engine->getPiston(i);
        const CylinderHead *head = engine->getHead(piston->getCylinderBank()->getIndex());
        const int at = piston->getCylinderIndex();
        const std::string whose = " of cylinder " + std::to_string(i + 1);
        const double in = head->getIntakeRunnerCrossSectionArea(), out = head->getExhaustRunnerCrossSectionArea();
        if (isMissing(in, "intake runner's cross section" + whose) || isMissing(out, "exhaust runner's cross section" + whose)
            || isUnfit(head->getIntakeRunnerVolume() / in + head->getIntake(at)->getRunnerLength(), "The intake runner" + whose)
            || isUnfit(head->getHeaderPrimaryLength(at), "The primary" + whose)
            || isUnfit(head->getExhaustRunnerVolume() / out + head->getExhaustSystem(at)->getPrimaryTubeLength()
                + head->getHeaderPrimaryLength(at), "The primary tube" + whose)) return loaded;
    }

    if (!engine->getUnknownPipeModel().empty()) {
        loaded->warnings += "There is no pipe model \"" + engine->getUnknownPipeModel()
            + "\": the pipes are \"euler\". The models are \"euler\", \"waveguide\" and \"lumped\".\n";
    }
    for (int i = 0; i < engine->getCylinderCount(); ++i) {
        // A slave rod turns with its master rod, not with the crankshaft alone.
        const ConnectingRod *rod = engine->getConnectingRod(i);
        if (rod->getMasterRod() != nullptr) continue;
        if (rod->getLength() <= rod->getCrankshaft()->getThrow()) {
            loaded->warnings += "The connecting rod of cylinder " + std::to_string(i + 1)
                + " is shorter than its crankshaft's throw: the engine can't turn.\n";
            break;
        }
    }
    loaded->scriptFrequency = engine->getSimulationFrequency();
    if (!(loaded->scriptFrequency >= Simulator::MinSimulationFrequency
          && loaded->scriptFrequency <= Simulator::MaxSimulationFrequency)) {
        loaded->warnings += "simulation_frequency goes from 400 to 400000: the closest of them is taken.\n";
    }
    if (settings.setsPipes) engine->setPipeModel(settings.pipes);
    if (settings.frequency > 0) engine->setSimulationFrequency(settings.frequency);
    if (settings.fluidSteps > 0) engine->setFluidSteps(settings.fluidSteps);
    engine->calculateDisplacement();
    loaded->simulator = engine->createSimulator(loaded->vehicle, loaded->transmission);
    loaded->simulator->synthesizer().setAudioParameters(defaultAudio(*loaded));

    for (int i = 0; i < engine->getExhaustSystemCount(); ++i) {
        const ExhaustSystem *exhaust = engine->getExhaustSystem(i);
        const ImpulseResponse *response = exhaust->getImpulseResponse();
        if (!exhaust->getMufflerSections().empty()) continue;   // simulated pipes take its place
        const std::vector<int16_t> samples = (response != nullptr)
            ? wave_file::read(response->getFilename())
            : std::vector<int16_t>();
        if (!samples.empty()) {
            loaded->simulator->synthesizer().initializeImpulseResponse(
                samples.data(), (unsigned int)samples.size(), (float)response->getVolume(), i);
        }
        else {
            loaded->warnings += "Can't read the impulse response "
                + (response != nullptr ? response->getFilename() : std::string("(none set)")) + "\n";
        }
    }

    return loaded;
}

Synthesizer::AudioParameters engine_loader::defaultAudio(const LoadedEngine &loaded) {
    Synthesizer::AudioParameters parameters;
    parameters.inputSampleNoise = static_cast<float>(loaded.engine->getInitialJitter());
    parameters.airNoise = static_cast<float>(loaded.engine->getInitialNoise());
    parameters.dF_F_mix = static_cast<float>(loaded.engine->getInitialHighFrequencyGain());
    // Simulated pipes shape the treble themselves, so all of it that the simulation gets right is let in.
    if (loaded.hasPipes()) {
        parameters.inputLowPassCutoff =
            static_cast<float>(std::clamp(0.4 * loaded.engine->getSimulationFrequency(), 1900.0, 8000.0));
    }

    return parameters;
}

void engine_loader::applyMix(const SoundMix &mix, Synthesizer::AudioParameters *parameters) {
    const Synthesizer::AudioParameters defaults;
    parameters->levelerMinGain = mix.automaticLevel ? defaults.levelerMinGain : mix.gain;
    parameters->levelerMaxGain = mix.automaticLevel ? mix.maxGain : mix.gain;
}

double engine_loader::runFrame(Simulator *simulator) {
    simulator->startFrame(1 / 60.0);
    while (simulator->simulateStep()) { /* void */ }
    simulator->endFrame();
    if (simulator->simulationSteps() > 0) simulator->synthesizer().renderAudio();
    return simulator->simulationSteps() * simulator->getTimestep();
}

void engine_loader::warmUp(
    LoadedEngine *loaded, double rpm, double throttle, double seconds, const std::atomic<bool> *cancel,
    double keptSeconds)
{
    Engine *engine = loaded->engine;
    Simulator *simulator = loaded->simulator;
    // The way the starter would turn it.
    const double direction = (engine->getStarterSpeed() < 0) ? 1 : -1;
    for (int i = 0; i < engine->getCrankshaftCount(); ++i) {
        engine->getCrankshaft(i)->m_body.v_theta = direction * units::rpm(rpm);
    }

    engine->setSpeedControl(throttle);
    simulator->m_dyno.m_enabled = simulator->m_dyno.m_hold = true;
    simulator->m_dyno.m_rotationSpeed = units::rpm(rpm);
    std::vector<int16_t> heard(44100), front(44100);
    // The pipes get as hot as they will be at this speed, but for the last tenth, when their walls are as slow as
    // they stay. At their own pace heat takes 10 s through a catalyst, cell by cell, and the sound changed as long.
    constexpr double FastWalls = 0.02;
    simulator->setWallFollowTime(FastWalls);
    for (double t = 0; t < seconds && (cancel == nullptr || !*cancel);) {
        if (t > 0.9 * seconds) simulator->setWallFollowTime(GasPipe::WallFollowTime);
        t += runFrame(simulator);
        if (t > seconds - keptSeconds) continue;
        simulator->synthesizer().readAudioOutput((int)heard.size(), heard.data(), front.data());
    }
    simulator->setWallFollowTime(GasPipe::WallFollowTime);
    simulator->m_dyno.m_enabled = simulator->m_dyno.m_hold = false;
}

int engine_loader::pipeThreads() {
    // Two hardware threads to a core: the pipes gain nothing from the second (8 threads on 8 cores took 3.4 s
    // for a second of the M50's sound, 16 took 5.1).
    const unsigned threads = std::thread::hardware_concurrency();
    return std::max(1, static_cast<int>(threads / 2));
}

void engine_loader::lowerPriority() {
    // On Linux this is the thread's alone, for all that it says process.
    setpriority(PRIO_PROCESS, 0, 10);
}
