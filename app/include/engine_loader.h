#ifndef ATG_ENGINE_SIM_ENGINE_LOADER_H
#define ATG_ENGINE_SIM_ENGINE_LOADER_H

#include "pipe_model.h"
#include "application_settings.h"
#include "engine.h"
#include "simulator.h"
#include "transmission.h"
#include "vehicle.h"

#include <atomic>
#include <memory>
#include <string>

// How the sound is mixed, for the speakers and for a file alike.
struct SoundMix {
    float exhaust = 1.5f;       // the car's back
    float engineBay = 0.5f;     // its front: the intake and the engine itself, louder from up close
    // Rides the volume so that every engine is about as loud, idling or not. Otherwise the gain is fixed.
    bool automaticLevel = true;
    float maxGain = 6.0f;       // and no further than this, so that silence stays silent
    float gain = 0.5f;
};

// Opens the throttle a little when an engine drops below a tenth of its redline, as an engine's electronics or a
// carburettor's idle screw would: some of the scripted ones stall otherwise.
class IdleControl {
    public:
        // Returns the throttle to set, for the one asked for.
        double update(Engine *engine, double throttle, double dt);

    private:
        // The air it lets in, in parts of what an engine needs to idle, and the speed without its ups and downs.
        double m_air = 1;
        double m_speed = 0;
};

// Keeps the starter on until the engine has run by itself for a moment: a first cough isn't enough.
class StarterControl {
    public:
        // Turns the starter on or off. One too weak for its engine gets stronger until it turns it over.
        void update(Simulator *simulator, double dt);
        bool hasStarted() const { return m_runningTime > 0.4; }

    private:
        double m_runningTime = 0;
        double m_stuckTime = 0;
};

// How an engine is simulated, in place of what its script says.
struct SimulationSettings {
    bool setsPipes = false;     // the pipe model `pipes` instead of the script's
    PipeModel pipes = PipeModel::Euler;
    double frequency = 0;       // steps a second, or 0 for the script's simulation_frequency
    int fluidSteps = 0;         // the gas's steps within each, or 0 for the simulator's own (4)

    bool operator==(const SimulationSettings &other) const {
        return setsPipes == other.setsPipes && pipes == other.pipes && frequency == other.frequency
            && fluidSteps == other.fluidSteps;
    }
};

// An engine with all it needs to run, taken apart in the right order.
struct LoadedEngine {
    LoadedEngine() = default;
    LoadedEngine(const LoadedEngine &) = delete;
    LoadedEngine &operator=(const LoadedEngine &) = delete;
    ~LoadedEngine();

    // Whether the sound goes through simulated pipes rather than an impulse response.
    bool hasPipes() const;

    Engine *engine = nullptr;
    Vehicle *vehicle = nullptr;
    Transmission *transmission = nullptr;
    Simulator *simulator = nullptr;
    ApplicationSettings settings;
    std::string errors;         // empty if it loaded
    std::string warnings;
    double scriptFrequency = 0; // the steps a second its script sets, whatever it runs at
};

namespace engine_loader {
    // The folder that holds es/ and assets/.
    const std::string &dataPath();
    bool findDataPath(const char *executable);

    // The engine that assets/main.mr imports.
    std::string defaultEngine();

    // Compiles a script, given as text; path is where it is from, whose folder its imports are looked up in.
    // Takes most of a second, on any thread. The result's audio thread isn't running yet.
    // `settings` take the place of what the script says of the pipes and the simulation's rate.
    std::unique_ptr<LoadedEngine> load(
        const std::string &text, const std::string &path, const SimulationSettings &settings = {});

    // The engine's own sound settings (hf_gain, jitter, noise) and what else suits it.
    Synthesizer::AudioParameters defaultAudio(const LoadedEngine &loaded);
    void applyMix(const SoundMix &mix, Synthesizer::AudioParameters *parameters);

    // Runs one frame's worth of simulation and its sound, without an audio thread. Returns the seconds
    // simulated; the sound is left in the synthesizer.
    double runFrame(Simulator *simulator);

    // Brings the engine up to speed, warm, with its sound under way, and leaves the dynamometer off. The last of
    // the sound can be kept, for a sound card to go on with.
    void warmUp(LoadedEngine *loaded, double rpm, double throttle, double seconds,
        const std::atomic<bool> *cancel = nullptr, double keptSeconds = 0);

    // Lets everything else go first, from the calling thread: the sound being played must not wait.
    void lowerPriority();

    // The threads that step the gas pipes of the engine being driven: one for each core of the processor
    // (Simulator::setPipeThreads). They spin while they wait, so one simulation at a time gets them all.
    int pipeThreads();
}

#endif /* ATG_ENGINE_SIM_ENGINE_LOADER_H */
