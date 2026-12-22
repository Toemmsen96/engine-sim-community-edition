#include "../include/wankel_engine_simulator.h"

#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <assert.h>

WankelEngineSimulator::WankelEngineSimulator() {
    m_engine = nullptr;
    m_transmission = nullptr;
    m_vehicle = nullptr;
    m_delayFilters = nullptr;

    m_crankConstraints = nullptr;
    m_crankshaftLinks = nullptr;
    m_crankshaftFrictionConstraints = nullptr;
    m_rotorJournalConstraints = nullptr;
    m_pinionConstraints = nullptr;

    m_exhaustFlowStagingBuffer = nullptr;
    m_delayFilterFrequency = 0;

    m_fluidSimulationSteps = 8;
}

WankelEngineSimulator::~WankelEngineSimulator() {
    assert(m_crankConstraints == nullptr);
    assert(m_rotorJournalConstraints == nullptr);
    assert(m_pinionConstraints == nullptr);
    assert(m_exhaustFlowStagingBuffer == nullptr);
    assert(m_delayFilters == nullptr);
}

void WankelEngineSimulator::loadSimulation(WankelEngine *engine, Vehicle *vehicle, Transmission *transmission) {
    Simulator::loadSimulation(engine, vehicle, transmission);

    m_engine = engine;
    m_vehicle = vehicle;
    m_transmission = transmission;

    const int crankCount = m_engine->getCrankshaftCount();
    const int rotorCount = m_engine->getRotorCount();

    if (crankCount <= 0) return;

    m_crankConstraints = new atg_scs::FixedPositionConstraint[crankCount];
    m_crankshaftFrictionConstraints = new atg_scs::RotationFrictionConstraint[crankCount];
    m_crankshaftLinks = new atg_scs::ClutchConstraint[crankCount - 1];
    m_rotorJournalConstraints = new atg_scs::LinkConstraint[rotorCount];
    m_pinionConstraints = new WankelPinionConstraint[rotorCount];
    m_delayFilters = new DelayFilter[rotorCount];

    const double ks = 5000;
    const double kd = 10;

    Crankshaft *outputShaft = m_engine->getCrankshaft(0);
    for (int i = 0; i < crankCount; ++i) {
        Crankshaft *crankshaft = m_engine->getCrankshaft(i);

        m_crankConstraints[i].setBody(&crankshaft->m_body);
        m_crankConstraints[i].setWorldPosition(crankshaft->getPosX(), crankshaft->getPosY());
        m_crankConstraints[i].setLocalPosition(0.0, 0.0);
        m_crankConstraints[i].m_kd = kd;
        m_crankConstraints[i].m_ks = ks;

        crankshaft->m_body.p_x = crankshaft->getPosX();
        crankshaft->m_body.p_y = crankshaft->getPosY();
        crankshaft->m_body.theta = 0;
        crankshaft->m_body.m = crankshaft->getMass() + crankshaft->getFlywheelMass();
        crankshaft->m_body.I = crankshaft->getMomentOfInertia();

        m_crankshaftFrictionConstraints[i].m_minTorque = -crankshaft->getFrictionTorque();
        m_crankshaftFrictionConstraints[i].m_maxTorque = crankshaft->getFrictionTorque();
        m_crankshaftFrictionConstraints[i].setBody(&crankshaft->m_body);

        m_system->addRigidBody(&crankshaft->m_body);
        m_system->addConstraint(&m_crankConstraints[i]);
        m_system->addConstraint(&m_crankshaftFrictionConstraints[i]);

        if (crankshaft != outputShaft) {
            atg_scs::ClutchConstraint *crankLink = &m_crankshaftLinks[i - 1];
            crankLink->setBody1(&outputShaft->m_body);
            crankLink->setBody2(&crankshaft->m_body);

            m_system->addConstraint(crankLink);
        }
    }

    m_transmission->addToSystem(m_system, &m_vehicleMass, m_vehicle, m_engine);
    m_vehicle->addToSystem(m_system, &m_vehicleMass);

    m_vehicleDrag.initialize(&m_vehicleMass, m_vehicle);
    m_system->addConstraint(&m_vehicleDrag);

    m_vehicleMass.reset();
    m_vehicleMass.m = 1.0;
    m_vehicleMass.I = 1.0;
    m_system->addRigidBody(&m_vehicleMass);

    for (int i = 0; i < rotorCount; ++i) {
        WankelRotor *rotor = m_engine->getRotor(i);
        Crankshaft *crankshaft = rotor->getCrankshaft();

        double journal_x, journal_y;
        crankshaft->getRodJournalPositionLocal(rotor->getRodJournal(), &journal_x, &journal_y);

        m_rotorJournalConstraints[i].setBody1(&rotor->m_body);
        m_rotorJournalConstraints[i].setBody2(&crankshaft->m_body);
        m_rotorJournalConstraints[i].setLocalPosition1(0.0, 0.0);
        m_rotorJournalConstraints[i].setLocalPosition2(journal_x, journal_y);

        m_pinionConstraints[i].setBodies(&crankshaft->m_body, &rotor->m_body);

        rotor->m_body.theta = rotor->getAngle();
        rotor->m_body.m = rotor->getMass();
        rotor->m_body.I = rotor->getMomentOfInertia();

        m_system->addRigidBody(&rotor->m_body);
        m_system->addConstraint(&m_rotorJournalConstraints[i]);
        m_system->addConstraint(&m_pinionConstraints[i]);
        m_system->addForceGenerator(m_engine->getRotorChamber(i));
    }

    m_dyno.connectCrankshaft(m_engine->getOutputCrankshaft());
    m_system->addConstraint(&m_dyno);

    m_starterMotor.connectCrankshaft(m_engine->getOutputCrankshaft());
    m_starterMotor.m_maxTorque = m_engine->getStarterTorque();
    m_starterMotor.m_rotationSpeed = -m_engine->getStarterSpeed();
    m_system->addConstraint(&m_starterMotor);

    placeAndInitialize();
    initializeSynthesizer();
}

void WankelEngineSimulator::placeAndInitialize() {
    const int rotorCount = m_engine->getRotorCount();
    for (int i = 0; i < rotorCount; ++i) {
        WankelRotor *rotor = m_engine->getRotor(i);
        rotor->getCrankshaft()->getRodJournalPositionGlobal(
            rotor->getRodJournal(), &rotor->m_body.p_x, &rotor->m_body.p_y);
    }
    initializeDelayFilters();

    m_engine->getIgnitionModule()->reset();

    const int exhaustCount = m_engine->getExhaustSystemCount();
    const int intakeCount = m_engine->getIntakeCount();
    m_exhaustFlowStagingBuffer = new double[exhaustCount + intakeCount + 3];
    m_intakeStepFlow.assign(intakeCount, 0.0);
    m_turbulenceFilter.assign(2 * rotorCount, 0.0);
    m_waveFilter.assign(2 * rotorCount, 0.0);
    m_intakeWaveFilter.assign(2 * intakeCount, 0.0);
    m_mechanicalFilter.assign(4, 0.0);
    m_outletMach.assign(exhaustCount, 0.0);
    m_lastPressure.assign(3 * rotorCount, 0.0);
    m_lastPressureRate.assign(3 * rotorCount, 0.0);
}

void WankelEngineSimulator::initializeDelayFilters() {
    m_delayFilterFrequency = getSimulationFrequency();
    for (int i = 0; i < m_engine->getRotorCount(); ++i) {
        WankelCombustionChamber *chamber = m_engine->getRotorChamber(i);
        ExhaustSystem *exhaust = chamber->getExhaustSystem();

        double delay;
        if (!exhaust->getMufflerSections().empty()) {
            delay = chamber->getPrimaryLength() / (550.0 * units::m / units::sec);
        }
        else {
            delay = (chamber->getPrimaryLength() + exhaust->getLength()) / (343.0 * units::m / units::sec);
        }
        m_delayFilters[i].initialize(delay, m_delayFilterFrequency);
    }
}

double WankelEngineSimulator::getAverageOutputSignal() const {
    double sum = 0.0;
    for (int i = 0; i < m_engine->getExhaustSystemCount(); ++i) {
        sum += m_engine->getExhaustSystem(i)->getSystem()->pressure();
    }

    return sum / m_engine->getExhaustSystemCount();
}

void WankelEngineSimulator::simulateStep_() {
    const double timestep = getTimestep();
    IgnitionModule *im = m_engine->getIgnitionModule();
    im->update(timestep);

    const int rotorCount = m_engine->getRotorCount();
    for (int i = 0; i < rotorCount; ++i) {
        WankelRotor *rotor = m_engine->getRotor(i);
        rotor->m_body.theta = rotor->getAngle();
    }

    for (int i = 0; i < rotorCount; ++i) {
        WankelCombustionChamber *chamber = m_engine->getRotorChamber(i);
        if (im->getIgnitionEvent(i)) {
            chamber->ignite();
        }

        chamber->update(timestep);
    }

    for (int i = 0; i < rotorCount; ++i) {
        m_engine->getRotorChamber(i)->resetLastTimestepExhaustFlow();
        m_engine->getRotorChamber(i)->resetLastTimestepIntakeFlow();
    }

    const int exhaustSystemCount = m_engine->getExhaustSystemCount();
    const int intakeCount = m_engine->getIntakeCount();
    const double fluidTimestep = timestep / m_fluidSimulationSteps;
    std::fill(m_intakeStepFlow.begin(), m_intakeStepFlow.end(), 0.0);
    for (int i = 0; i < m_fluidSimulationSteps; ++i) {
        for (int j = 0; j < exhaustSystemCount; ++j) {
            m_engine->getExhaustSystem(j)->process(fluidTimestep);
        }

        for (int j = 0; j < intakeCount; ++j) {
            m_engine->getIntake(j)->process(fluidTimestep);
            m_engine->getIntake(j)->m_flowRate += m_engine->getIntake(j)->m_flow;
            m_intakeStepFlow[j] += m_engine->getIntake(j)->m_flow;
        }

        for (int j = 0; j < rotorCount; ++j) {
            m_engine->getRotorChamber(j)->flow(fluidTimestep);
        }
    }

    im->resetIgnitionEvents();
}

double WankelEngineSimulator::getTotalExhaustFlow() const {
    double totalFlow = 0.0;
    for (int i = 0; i < m_engine->getRotorCount(); ++i) {
        totalFlow += m_engine->getRotorChamber(i)->getLastTimestepTotalExhaustFlow();
    }

    return totalFlow;
}

void WankelEngineSimulator::endFrame() {
    Simulator::endFrame();

    if (m_engine == nullptr) {
        return;
    }

    const double frameTimestep = simulationSteps() * getTimestep();
    for (int i = 0; i < m_engine->getIntakeCount(); ++i) {
        m_engine->getIntake(i)->m_flowRate /= frameTimestep;
    }
}

void WankelEngineSimulator::destroy() {
    if (m_system != nullptr) m_system->reset();

    delete[] m_crankConstraints;
    delete[] m_crankshaftLinks;
    delete[] m_crankshaftFrictionConstraints;
    delete[] m_rotorJournalConstraints;
    delete[] m_pinionConstraints;
    delete[] m_exhaustFlowStagingBuffer;
    delete[] m_delayFilters;
    delete m_system;

    m_crankConstraints = nullptr;
    m_crankshaftLinks = nullptr;
    m_crankshaftFrictionConstraints = nullptr;
    m_rotorJournalConstraints = nullptr;
    m_pinionConstraints = nullptr;
    m_exhaustFlowStagingBuffer = nullptr;
    m_delayFilters = nullptr;
    m_system = nullptr;

    m_vehicle = nullptr;
    m_transmission = nullptr;
    m_engine = nullptr;

    Simulator::destroy();
}

namespace {

// Uniform noise from -1 to 1.
double whiteNoise() {
    static thread_local uint32_t state = 0x2545F491u;
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state * (2.0 / 4294967295.0) - 1.0;
}

}

// A rotary has no valves or pistons to knock: its mechanical noise is the combustion knocking the
// housings through the rotor and shaft (channel). The valvetrain channel (channel + 1) stays silent.
void WankelEngineSimulator::writeMechanicalNoise(int channel, double attenuation) {
    double &block = m_exhaustFlowStagingBuffer[channel];
    double &valvetrain = m_exhaustFlowStagingBuffer[channel + 1];
    block = valvetrain = 0;

    const double volume = m_engine->getMechanicalVolume() * attenuation;
    const double timestep = getTimestep();
    const double speed = std::abs(m_engine->getRpm()) / 1000.0;

    for (int i = 0; i < m_engine->getRotorCount(); ++i) {
        WankelCombustionChamber *chamber = m_engine->getRotorChamber(i);
        for (int j = 0; j < 3; ++j) {
            const int k = 3 * i + j;
            const double pressure = chamber->m_chambers[j].pressure();
            const double pressureRate = (pressure - m_lastPressure[k]) / timestep;
            // As in PistonEngineSimulator::writeMechanicalNoise.
            block += (pressureRate - m_lastPressureRate[k]) * 6e-8 / (std::max(speed, 0.8) / 4.0);
            m_lastPressure[k] = pressure;
            m_lastPressureRate[k] = pressureRate;
        }
    }

    block = contact(&m_mechanicalFilter[0], block * volume, BlockContact);
    m_exhaustFlowStagingBuffer[channel + 2] =
        DriveWhine::Level * volume * m_driveWhine.next(m_engine->getRpm(), m_engine->getThrottle(), timestep);
}

double WankelEngineSimulator::contact(double *state, double force, double frequency) const {
    const double alpha = 1.0 - std::exp(-2 * constants::pi * frequency * getTimestep());
    state[0] += alpha * (force - state[0]);
    state[1] += alpha * (state[0] - state[1]);
    return state[1];
}

// See PistonEngineSimulator::smoothWave.
double WankelEngineSimulator::smoothWave(double *state, double wave) const {
    const double alpha = 1.0 - std::exp(-2 * constants::pi * WaveCutoff * getTimestep());
    state[0] += alpha * (wave - state[0]);
    state[1] += alpha * (state[0] - state[1]);
    return state[1];
}

// As PistonEngineSimulator::writeToSynthesizer, with each rotor's exhaust runner in place of a
// cylinder's.
void WankelEngineSimulator::writeToSynthesizer() {
    if (m_delayFilterFrequency != getSimulationFrequency()) {
        initializeDelayFilters();
    }

    const int exhaustSystemCount = m_engine->getExhaustSystemCount();
    const int intakeCount = m_engine->getIntakeCount();
    for (int i = 0; i < exhaustSystemCount + intakeCount; ++i) {
        m_exhaustFlowStagingBuffer[i] = 0;
    }

    const double attenuation = std::min(std::abs(filteredEngineSpeed()), 40.0) / 40.0;
    const double attenuation_3 = attenuation * attenuation * attenuation;

    const double timestep = getTimestep();
    const double flowNoise = m_engine->getInitialFlowNoise();
    const int rotorCount = m_engine->getRotorCount();
    for (int i = 0; i < rotorCount; ++i) {
        WankelCombustionChamber *chamber = m_engine->getRotorChamber(i);
        ExhaustSystem *exhaust = chamber->getExhaustSystem();
        const GasSystem &runner = chamber->m_exhaustRunner;

        const double dynamicPressure = runner.dynamicPressure(1.0, 0.0) + runner.dynamicPressure(-1.0, 0.0);

        const double runnerArea = chamber->getExhaustCrossSectionArea();
        const double runnerDiameter = std::sqrt(4 * runnerArea / constants::pi);
        const double runnerSpeed =
            std::abs(chamber->getLastTimestepCollectorFlow() / timestep)
            * constants::R * runner.temperature()
            / (std::max(runner.pressure(), 1000.0) * runnerArea);
        const double turbulenceCutoff = std::clamp(0.2 * runnerSpeed / runnerDiameter, 50.0, 8000.0);
        const double turbulenceAlpha = 1.0 - std::exp(-2 * constants::pi * turbulenceCutoff * timestep);
        double &stage0 = m_turbulenceFilter[2 * i];
        double &stage1 = m_turbulenceFilter[2 * i + 1];
        const double noiseIn = whiteNoise() / std::sqrt(std::max(turbulenceAlpha, 1e-6) * 0.5);
        stage0 += turbulenceAlpha * (noiseIn - stage0);
        stage1 += turbulenceAlpha * (stage0 - stage1);
        const double turbulence = flowNoise * dynamicPressure * stage1;

        double sample;
        if (!exhaust->getMufflerSections().empty()) {
            constexpr double exhaustMolarMass = 0.0286;
            const double molarFlow = chamber->getLastTimestepCollectorFlow() / timestep;
            const GasSystem &moving = molarFlow >= 0 ? runner : *exhaust->getSystem();
            const double speedOfSound = std::sqrt(
                moving.heatCapacityRatio() * constants::R * moving.temperature() / exhaustMolarMass);
            const double wave = smoothWave(
                &m_waveFilter[2 * i],
                exhaustMolarMass * speedOfSound * molarFlow / exhaust->getPipeArea());
            sample = m_delayFilters[i].fast_f(wave + turbulence);
        }
        else {
            const double exhaustLength = chamber->getPrimaryLength() + exhaust->getLength();
            const double pulse =
                1600 * (
                    1.0 * (runner.pressure() - units::pressure(1.0, units::atm))
                    + 0.1 * dynamicPressure
                    + turbulence);
            sample = m_delayFilters[i].fast_f(pulse) / rotorCount / (exhaustLength * exhaustLength);
        }

        m_exhaustFlowStagingBuffer[exhaust->getIndex()] +=
            attenuation_3 * chamber->getSoundAttenuation() * exhaust->getAudioVolume() * sample;
    }

    for (int i = 0; i < exhaustSystemCount; ++i) {
        ExhaustSystem *exhaust = m_engine->getExhaustSystem(i);
        const auto &sections = exhaust->getMufflerSections();
        if (sections.empty()) continue;

        const DuctFilter::Section &tail = sections.back();
        // At the speed of sound the jet's rush was set for, however hot the gas (see DuctFilter).
        const double c = DuctFilter::ReferenceEndSpeed;
        constexpr double exhaustGasConstant = constants::R / 0.0286;
        constexpr double exhaustHeatCapacityRatio = 1.35;
        const double tailTemperature = c * c / (exhaustHeatCapacityRatio * exhaustGasConstant);
        const double molarRate = std::max(-exhaust->getFlow(), 0.0) / (timestep / m_fluidSimulationSteps);
        const double speed = molarRate * constants::R * tailTemperature
            / (units::pressure(1.0, units::atm) * tail.area);
        const double alpha = 1.0 - std::exp(-timestep / 0.03);
        m_outletMach[i] += alpha * (speed / c - m_outletMach[i]);
        synthesizer().setDuctOutletMach(i, static_cast<float>(m_outletMach[i]));
    }

    for (int i = 0; i < intakeCount; ++i) {
        Intake *intake = m_engine->getIntake(i);
        if (intake->getAudioVolume() == 0) continue;

        constexpr double airMolarMass = 0.029;
        constexpr double airSpeedOfSound = 345.0;
        constexpr double airMolarVolume = 0.0245;
        constexpr double airDensity = 1.18;
        const double tubeArea = intake->getAirboxSections().front().area;
        const double molarFlow = m_intakeStepFlow[i] / timestep;
        const double wave =
            smoothWave(&m_intakeWaveFilter[2 * i], -airMolarMass * airSpeedOfSound * molarFlow / tubeArea);

        const double tubeSpeed = std::abs(molarFlow) * airMolarVolume / tubeArea;
        const double drop = std::max(0.0, units::pressure(1.0, units::atm) - intake->m_system.pressure());
        const double hiss =
            intake->getThrottleNoise() * tubeSpeed * std::sqrt(airDensity * drop / 2) * whiteNoise();

        m_exhaustFlowStagingBuffer[exhaustSystemCount + i] =
            attenuation_3 * intake->getAudioVolume() * (wave + hiss);
    }

    writeMechanicalNoise(exhaustSystemCount + intakeCount, attenuation_3);

    synthesizer().writeInput(m_exhaustFlowStagingBuffer);
}
