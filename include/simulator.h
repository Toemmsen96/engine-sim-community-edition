#ifndef ATG_ENGINE_SIM_SIMULATOR_H
#define ATG_ENGINE_SIM_SIMULATOR_H

#include "engine.h"
#include "transmission.h"
#include "vehicle.h"
#include "synthesizer.h"
#include "dynamometer.h"
#include "starter_motor.h"
#include "derivative_filter.h"
#include "vehicle_drag_constraint.h"
#include "delay_filter.h"
#include "butterworth_low_pass_filter.h"
#include "mechanical_noise.h"
#include "engine.h"

#include <chrono>
#include <cmath>
#include <vector>

#include "waveguide_pipe.h"

class GasPipe;
class GasPipeBatch;

class Simulator {
public:
    enum class SystemType {
        NsvOptimized,
        Generic
    };

    struct Parameters {
        SystemType systemType = SystemType::NsvOptimized;
    };

    static constexpr int DynoTorqueSamples = 512;

public:
    Simulator();
    virtual ~Simulator();

    virtual void initialize(const Parameters &params);
    void loadSimulation(Engine *engine, Vehicle *vehicle, Transmission *transmission);
    void releaseSimulation();

    virtual void startFrame(double dt);
    bool simulateStep();

    // simulateStep() in parts, so that many simulations can step their pipes together: beginStep(), then
    // for each of fluidStepCount() fluid steps beginFluidStep(i), every pipe of pipes() stepped
    // (GasPipe::run) and endFluidStep(i), then endStep(). beginStep() is false when the frame is done.
    bool beginStep();
    virtual int fluidStepCount() const { return 0; }
    virtual void beginFluidStep(int i) {}
    virtual void endFluidStep(int i) {}
    void endStep();
    // The Euler model's pipes (GasPipe). Those of the waveguide model are stepped by the simulation itself.
    const std::vector<GasPipe *> &pipes() {
        if (!m_pipesCollected) {
            m_pipesCollected = true;
            collectPipes();
        }
        return m_pipes;
    }
    // From the next step on, simulateStep() steps this simulation's pipes on the GPU (GasPipeBatch).
    void setPipesOnGpu(bool on) { m_pipesOnGpu = on; }
    // From the next step on, simulateStep() steps this simulation's pipes on up to this many threads, the
    // caller's among them (PipeThreads, WaveguideBank); 1 steps them on the caller's alone.
    void setPipeThreads(int threads) { m_pipeThreadCount = threads; }
    // How long the walls of the simulated pipes take to follow their gas (s, GasPipe::WallFollowTime): shorter
    // while the engine settles, an exhaust gets as hot in a moment as it would in ten seconds.
    void setWallFollowTime(double seconds);
    virtual double getTotalExhaustFlow() const;
    int readAudioOutput(int samples, int16_t *target);
    virtual void endFrame();
    virtual void destroy();

    // Sets up the sound of each exhaust's pipes again, as its sections now are: after
    // ExhaustSystem::setGasTemperature, say. What was travelling through them is lost.
    void initializeExhaustSound();

    void startAudioRenderingThread();
    void endAudioRenderingThread();

    int getFrameIterationCount() const { return m_steps; }

    Synthesizer &synthesizer() { return m_synthesizer; }

    Engine *getEngine() const { return m_engine; }
    Transmission *getTransmission() const { return m_transmission; }
    Vehicle *getVehicle() const { return m_vehicle; }
    atg_scs::RigidBodySystem *getSystem() { return m_system; }

    // Between these, whatever a script asks for: with less than one step a second the simulation never got anywhere.
    static constexpr double MinSimulationFrequency = 400.0, MaxSimulationFrequency = 400000.0;
    void setSimulationFrequency(double frequency) {
        m_simulationFrequency = static_cast<int>(
            std::fmin(std::fmax(frequency, MinSimulationFrequency), MaxSimulationFrequency));
    }
    int getSimulationFrequency() const { return m_simulationFrequency; }

    double getTimestep() const { return 1.0 / m_simulationFrequency; }

    void setTargetSynthesizerLatency(double latency) { m_targetSynthesizerLatency = latency; }
    double getTargetSynthesizerLatency() const { return m_targetSynthesizerLatency; }
    double getSynthesizerInputLatency() const { return m_synthesizer.getLatency(); }
    double getSynthesizerInputLatencyTarget() const;

    void setSimulationSpeed(double simSpeed) { m_simulationSpeed = simSpeed; }
    double getSimulationSpeed() const { return m_simulationSpeed; }
    int getCurrentIteration() const { return m_currentIteration; }
    double getAverageProcessingTime() const { return m_physicsProcessingTime; }

    int simulationSteps() const { return m_steps; }

    virtual double getFilteredDynoTorque() const;
    virtual double getDynoPower() const;
    virtual double getAverageOutputSignal() const;

    double filteredEngineSpeed() const { return m_filteredEngineSpeed; }

    // Ticks of a real engine's valvetrain, recorded at idle at recordedRpm: each valve that closes plays the
    // next of them, at level times how much faster the engine turns than it did then (see
    // Synthesizer::setTicks). Without them the valves are simulated, as they are by default.
    void setRecordedTicks(const std::vector<std::vector<float>> &ticks, double recordedRpm, double level);

    // Its mix is for hearing one source of the mechanical noise alone.
    MechanicalNoise &mechanicalNoise() { return m_mechanicalNoise; }

    Dynamometer m_dyno;
    StarterMotor m_starterMotor;

protected:
    void initializeSynthesizer();

    // The forces inside the engine that make its mechanical noise, on its last channels.
    MechanicalNoise m_mechanicalNoise;
    double m_mechanicalFine[MechanicalNoise::Fine] = {};
    double m_lastCompressor = 0;
    ButterworthLowPassFilter<double> m_compressorFilter;
    // The sound pressure of the engine's parts, 1 m away (Pa).
    double mechanicalSound(double attenuation, double compressor = 0);
    // The same in smaller steps, for the synthesizer.
    const double *mechanicalFine() const { return m_mechanicalFine; }
    // See setRecordedTicks.
    double m_tickRpm = 0;
    double m_tickLevel = 0;
    virtual void simulateStep_();
    // The parts of a step before and after its fluid steps; by default the whole of simulateStep_().
    virtual void beginStep_() { simulateStep_(); }
    virtual void endStep_() {}
    // Fills m_pipes with the simulation's gas pipes, and m_waveguides with its waveguides.
    virtual void collectPipes() {}
    // The simulated pipes, which each fluid step prepares and steps.
    std::vector<GasPipe *> m_pipes;
    WaveguideBank m_waveguides;
    bool m_pipesCollected = false;
    bool m_pipesOnGpu = false;
    GasPipeBatch *m_pipeBatch = nullptr;
    int m_pipeThreadCount = 1;
    class PipeThreads *m_pipeThreads = nullptr;
    virtual void writeToSynthesizer() = 0;
    // The ducts an intake's sound passes through, from where it starts, and how much of what comes back
    // that end reflects. By default it starts at the plenum: its tube, airbox and snorkel.
    virtual std::vector<DuctFilter::Section> intakeSoundSections(int intake) const;
    virtual double intakeSoundSourceReflection() const { return -0.5; }

    atg_scs::RigidBodySystem *m_system;

private:
    void updateFilteredEngineSpeed(double dt);

private:
    atg_scs::RigidBody m_vehicleMass;
    VehicleDragConstraint m_vehicleDrag;

    Synthesizer m_synthesizer;

    std::chrono::steady_clock::time_point m_simulationStart;
    std::chrono::steady_clock::time_point m_simulationEnd;
    int m_currentIteration;

    Engine *m_engine;
    Transmission *m_transmission;
    Vehicle *m_vehicle;

    double m_physicsProcessingTime;

    int m_simulationFrequency;

    double m_targetSynthesizerLatency;
    double m_simulationSpeed;

    double *m_dynoTorqueSamples;
    int m_lastDynoTorqueSample;

    double m_filteredEngineSpeed;

    int m_steps;
};

#endif /* ATG_ENGINE_SIM_SIMULATOR_H */
