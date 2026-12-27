#include "../include/simulator.h"

#include "../include/gas_pipe.h"
#include "../include/gas_pipe_gpu.h"
#include "../include/pipe_threads.h"

#include <algorithm>
#include <cmath>

Simulator::Simulator() {
    m_engine = nullptr;
    m_vehicle = nullptr;
    m_transmission = nullptr;
    m_system = nullptr;

    m_physicsProcessingTime = 0;

    m_simulationSpeed = 1.0;
    m_targetSynthesizerLatency = 0.1;
    m_simulationFrequency = 10000;
    m_steps = 0;

    m_currentIteration = 0;

    m_filteredEngineSpeed = 0.0;
    m_dynoTorqueSamples = nullptr;
    m_lastDynoTorqueSample = 0;
}

Simulator::~Simulator() {
    assert(m_system == nullptr);
    assert(m_dynoTorqueSamples == nullptr);
}

void Simulator::initialize(const Parameters &params) {
    if (params.systemType == SystemType::NsvOptimized) {
        atg_scs::OptimizedNsvRigidBodySystem *system =
            new atg_scs::OptimizedNsvRigidBodySystem;
        system->initialize(
            new atg_scs::GaussSeidelSleSolver);
        m_system = system;
    }
    else {
        atg_scs::GenericRigidBodySystem *system =
            new atg_scs::GenericRigidBodySystem;
        system->initialize(
            new atg_scs::GaussianEliminationSleSolver,
            new atg_scs::NsvOdeSolver);
        m_system = system;
    }

    m_dynoTorqueSamples = new double[DynoTorqueSamples];
    for (int i = 0; i < DynoTorqueSamples; ++i) {
        m_dynoTorqueSamples[i] = 0.0;
    }
}

void Simulator::loadSimulation(Engine *engine, Vehicle *vehicle, Transmission *transmission) {
    m_engine = engine;
    m_vehicle = vehicle;
    m_transmission = transmission;
}

void Simulator::releaseSimulation() {
    m_synthesizer.endAudioRenderingThread();
    if (m_system != nullptr) m_system->reset();

    destroy();
}

void Simulator::startFrame(double dt) {
    if (m_engine == nullptr) {
        m_steps = 0;
        return;
    }

    m_simulationStart = std::chrono::steady_clock::now();
    m_currentIteration = 0;
    m_synthesizer.setInputSampleRate(m_simulationFrequency * m_simulationSpeed);

    const double timestep = getTimestep();
    m_steps = (int)std::round((dt * m_simulationSpeed) / timestep);

    const double targetLatency = getSynthesizerInputLatencyTarget();
    if (m_synthesizer.getLatency() < targetLatency) {
        m_steps = static_cast<int>((m_steps + 1) * 1.1);
    }
    else if (m_synthesizer.getLatency() > targetLatency) {
        m_steps = static_cast<int>((m_steps - 1) * 0.9);
        if (m_steps < 0) {
            m_steps = 0;
        }
    }

    if (m_steps > 0) {
        for (int i = 0; i < m_engine->getIntakeCount(); ++i) {
            m_engine->getIntake(i)->m_flowRate = 0;
        }
    }
}

void Simulator::setWallFollowTime(double seconds) {
    for (GasPipe *pipe : pipes()) pipe->setWallFollowTime(seconds);
    m_waveguides.setWallFollowTime(seconds);
}

bool Simulator::simulateStep() {
    if (!beginStep()) return false;
    if (m_pipesOnGpu && m_pipeBatch == nullptr && !m_pipes.empty()) {
        m_pipeBatch = new GasPipeBatch;
        m_pipeBatch->add(m_pipes);
    }
    if (m_pipeThreads != nullptr && m_pipeThreads->requested() != m_pipeThreadCount) {
        delete m_pipeThreads;
        m_pipeThreads = nullptr;
    }
    if (m_pipeThreads == nullptr && m_pipeThreadCount > 1 && !m_pipes.empty()) {
        m_pipeThreads = new PipeThreads(m_pipes, m_pipeThreadCount);
    }
    m_waveguides.setThreads(m_pipeThreadCount);
    for (int i = 0; i < fluidStepCount(); ++i) {
        beginFluidStep(i);
        if (m_pipeBatch != nullptr) {
            m_pipeBatch->run();
        }
        else if (m_pipeThreads != nullptr) {
            m_pipeThreads->run();
        }
        else {
            for (GasPipe *pipe : m_pipes) pipe->run();
        }
        m_waveguides.run();
        endFluidStep(i);
    }
    endStep();
    return true;
}

bool Simulator::beginStep() {
    if (getCurrentIteration() >= simulationSteps()) {
        auto s1 = std::chrono::steady_clock::now();

        const long long lastFrame =
            std::chrono::duration_cast<std::chrono::microseconds>(s1 - m_simulationStart).count();
        m_physicsProcessingTime = m_physicsProcessingTime * 0.98 + 0.02 * lastFrame;

        return false;
    }

    const double timestep = getTimestep();
    m_system->process(timestep, 1);

    m_engine->update(timestep);
    m_vehicle->update(timestep);
    m_transmission->update(timestep);

    updateFilteredEngineSpeed(timestep);

    Crankshaft *outputShaft = m_engine->getOutputCrankshaft();
    outputShaft->resetAngle();

    for (int i = 0; i < m_engine->getCrankshaftCount(); ++i) {
        Crankshaft *shaft = m_engine->getCrankshaft(i);

        // Correct drift (temporary hack)
        shaft->m_body.theta = outputShaft->m_body.theta;
    }

    // Wrapped into the ring: an angle at or past the end of the cycle would write outside it.
    const double cycleAngle = outputShaft->getCycleAngle();
    const int index = std::isfinite(cycleAngle)
        ? ((static_cast<int>(std::floor(DynoTorqueSamples * cycleAngle / outputShaft->getCycleLength()))
            % DynoTorqueSamples) + DynoTorqueSamples) % DynoTorqueSamples
        : (m_lastDynoTorqueSample < 0 ? 0 : m_lastDynoTorqueSample);
    const int step = m_engine->isSpinningCw() ? 1 : -1;
    m_dynoTorqueSamples[index] = m_dyno.getTorque();

    if (m_lastDynoTorqueSample != index) {
        for (int i = m_lastDynoTorqueSample + step; i != index; i += step) {
            if (i >= DynoTorqueSamples) {
                i = -1;
                continue;
            }
            else if (i < 0) {
                i = DynoTorqueSamples;
                continue;
            }

            m_dynoTorqueSamples[i] = m_dyno.getTorque();
        }

        m_lastDynoTorqueSample = index;
    }

    beginStep_();
    return true;
}

void Simulator::endStep() {
    endStep_();
    writeToSynthesizer();
    ++m_currentIteration;
}

double Simulator::getTotalExhaustFlow() const {
    return 0.0;
}

int Simulator::readAudioOutput(int samples, int16_t *target) {
    return m_synthesizer.readAudioOutput(samples, target);
}

void Simulator::endFrame() {
    m_synthesizer.endInputBlock();
}

void Simulator::destroy() {
    m_synthesizer.destroy();
    delete m_pipeBatch;
    m_pipeBatch = nullptr;
    delete m_pipeThreads;
    m_pipeThreads = nullptr;
    delete[] m_dynoTorqueSamples;
    m_dynoTorqueSamples = nullptr;
}

void Simulator::startAudioRenderingThread() {
    m_synthesizer.startAudioRenderingThread();
}

void Simulator::endAudioRenderingThread() {
    m_synthesizer.endAudioRenderingThread();
}

double Simulator::getSynthesizerInputLatencyTarget() const {
    return m_targetSynthesizerLatency;
}

double Simulator::getFilteredDynoTorque() const {
    if (m_dynoTorqueSamples == nullptr) return 0;

    double averageTorque = 0;
    for (int i = 0; i < DynoTorqueSamples; ++i) {
        averageTorque += m_dynoTorqueSamples[i];
    }

    return averageTorque / DynoTorqueSamples;
}

double Simulator::getDynoPower() const {
    return (m_engine != nullptr)
        ? getFilteredDynoTorque() * m_engine->getSpeed()
        : 0;
}

double Simulator::getAverageOutputSignal() const {
    return 0.0;
}

void Simulator::setRecordedTicks(const std::vector<std::vector<float>> &ticks, double recordedRpm, double level) {
    m_synthesizer.setTicks(ticks);
    m_tickRpm = recordedRpm;
    m_tickLevel = level;
}

void Simulator::initializeSynthesizer() {
    Synthesizer::Parameters synthParams;
    synthParams.audioBufferSize = 44100;
    synthParams.audioSampleRate = 44100;
    synthParams.inputBufferSize = 44100;
    // A channel for each exhaust system, then one for each intake, then one for the engine's mechanical noise.
    const int exhaustCount = m_engine->getExhaustSystemCount();
    const int intakeCount = m_engine->getIntakeCount();
    synthParams.inputChannelCount = exhaustCount + intakeCount + 1;
    synthParams.inputSampleRate = static_cast<float>(getSimulationFrequency());
    m_synthesizer.initialize(synthParams);

    // Exhaust gas is hot, so sound travels faster in it than in the intake air. The exhaust sound enters
    // from the collector, which reflects some back; the intake's from the plenum, a larger volume.
    initializeExhaustSound();
    for (int i = 0; i < intakeCount; ++i) {
        if (m_engine->getIntake(i)->simulatesPipes()) {
            m_synthesizer.setChannelDirect(exhaustCount + i, Synthesizer::SamplePerPascal);
        }
        else {
            m_synthesizer.initializeDuct(exhaustCount + i, intakeSoundSections(i), 345.0, intakeSoundSourceReflection());
        }
        m_synthesizer.setChannelBus(exhaustCount + i, Synthesizer::FrontBus);
    }

    const int mechanical = exhaustCount + intakeCount;
    m_synthesizer.setChannelDirect(mechanical, Synthesizer::SamplePerPascal);
    m_synthesizer.setChannelBus(mechanical, Synthesizer::FrontBus);
    m_synthesizer.setChannelFine(mechanical, MechanicalNoise::Fine);
    m_mechanicalNoise.initialize(m_engine, getSimulationFrequency());
    const double fineRate = MechanicalNoise::Fine * getSimulationFrequency();
    m_compressorFilter.setCutoffFrequency(0.4 * getSimulationFrequency(), fineRate);
    m_lastCompressor = 0;
}

double Simulator::mechanicalSound(double attenuation, double compressor) {
    const double volume = m_engine->getMechanicalVolume() * attenuation;
    const double before = m_lastCompressor;
    double mean = 0;
    std::fill(m_mechanicalFine, m_mechanicalFine + MechanicalNoise::Fine, 0.0);
    if (volume > 0) {
        if (m_tickRpm > 0) m_mechanicalNoise.mix.valves = 0;
        mean = volume * m_mechanicalNoise.step(getTimestep(), m_mechanicalFine);
    }
    // The compressor's sound comes once a step. It goes evenly from one to the next, and the filter takes the mirror image
    // of its whistle that this leaves above half the simulation's rate.
    m_lastCompressor = compressor;
    for (int i = 0; i < MechanicalNoise::Fine; ++i) {
        m_mechanicalFine[i] = volume * m_mechanicalFine[i]
            + m_compressorFilter.fast_f(before + (compressor - before) * (i + 1) / MechanicalNoise::Fine);
    }
    return mean + compressor;
}

std::vector<DuctFilter::Section> Simulator::intakeSoundSections(int intake) const {
    return m_engine->getIntake(intake)->getAirboxSections();
}

void Simulator::initializeExhaustSound() {
    for (int i = 0; i < m_engine->getExhaustSystemCount(); ++i) {
        const ExhaustSystem *exhaust = m_engine->getExhaustSystem(i);
        const auto &sections = exhaust->getMufflerSections();
        if (exhaust->simulatesPipes()) {
            // The gas simulation itself carries the sound to the tailpipe: the channel is its sound
            // pressure at 1 m.
            m_synthesizer.setChannelDirect(i, Synthesizer::SamplePerPascal);
        }
        else if (!sections.empty()) {
            m_synthesizer.initializeDuct(
                i, sections, 500.0, 0.5, exhaust->getNonlinearity());
        }
    }
}

void Simulator::simulateStep_() {
}

void Simulator::updateFilteredEngineSpeed(double dt) {
    const double alpha = dt / (100 + dt);
    m_filteredEngineSpeed = alpha * m_filteredEngineSpeed + (1 - alpha) * m_engine->getRpm();
}
