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
    m_exhaustFlowStagingBuffer = new double[exhaustCount + intakeCount + 1];
    m_intakeStepFlow.assign(intakeCount, 0.0);
    m_waveFilter.assign(2 * rotorCount, 0.0);
    m_intakeWaveFilter.assign(2 * intakeCount, 0.0);
    m_outletMach.assign(exhaustCount, 0.0);
    m_radiatedFlow.assign(exhaustCount, 0.0);
    m_mouthFlow.assign(intakeCount, 0.0);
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

void WankelEngineSimulator::beginStep_() {
    pipes();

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

    std::fill(m_intakeStepFlow.begin(), m_intakeStepFlow.end(), 0.0);
}

// As in PistonEngineSimulator, every part prepares its pipes before any of them moves.
void WankelEngineSimulator::beginFluidStep(int) {
    const double fluidTimestep = getTimestep() / m_fluidSimulationSteps;
    for (int j = 0; j < m_engine->getExhaustSystemCount(); ++j) m_engine->getExhaustSystem(j)->beginProcess(fluidTimestep);
    for (int j = 0; j < m_engine->getIntakeCount(); ++j) m_engine->getIntake(j)->beginProcess(fluidTimestep);
    for (int j = 0; j < m_engine->getRotorCount(); ++j) m_engine->getRotorChamber(j)->beginFlow(fluidTimestep);
}

void WankelEngineSimulator::endFluidStep(int) {
    const double fluidTimestep = getTimestep() / m_fluidSimulationSteps;
    for (int j = 0; j < m_engine->getExhaustSystemCount(); ++j) m_engine->getExhaustSystem(j)->endProcess(fluidTimestep);
    for (int j = 0; j < m_engine->getIntakeCount(); ++j) {
        Intake *intake = m_engine->getIntake(j);
        intake->endProcess(fluidTimestep);
        intake->m_flowRate += intake->m_flow;
        m_intakeStepFlow[j] += intake->m_flow;
    }
    for (int j = 0; j < m_engine->getRotorCount(); ++j) m_engine->getRotorChamber(j)->endFlow(fluidTimestep);
    m_engine->stepCompressors(fluidTimestep);
}

void WankelEngineSimulator::endStep_() {
    // A supercharger holds the crank back as friction does.
    const double held = m_engine->getOutputCrankshaft()->getFrictionTorque()
        + std::fmax(m_engine->takeSuperchargerTorque(), 0.0);
    m_crankshaftFrictionConstraints[0].m_minTorque = -held;
    m_crankshaftFrictionConstraints[0].m_maxTorque = held;
    m_engine->getIgnitionModule()->resetIgnitionEvents();
}

void WankelEngineSimulator::collectPipes() {
    for (int j = 0; j < m_engine->getExhaustSystemCount(); ++j) {
        ExhaustSystem *exhaust = m_engine->getExhaustSystem(j);
        if (exhaust->isPiped()) m_pipes.push_back(&exhaust->getPipe());
        else if (exhaust->getPipeModel() == PipeModel::Waveguide) m_waveguides.add(&exhaust->getWaveguide());
    }
    for (int j = 0; j < m_engine->getIntakeCount(); ++j) {
        Intake *intake = m_engine->getIntake(j);
        if (intake->isPiped()) m_pipes.push_back(&intake->getPipe());
        else if (intake->getPipeModel() == PipeModel::Waveguide) m_waveguides.add(&intake->getWaveguide());
    }
    for (int j = 0; j < m_engine->getRotorCount(); ++j) {
        m_engine->getRotorChamber(j)->addPipes(m_pipes);
        m_engine->getRotorChamber(j)->addWaveguides(m_waveguides);
    }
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

// See PistonEngineSimulator::smoothWave.
double WankelEngineSimulator::smoothWave(double *state, double wave) const {
    const double alpha = 1.0 - std::exp(-2 * constants::pi * WaveCutoffShare);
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
    const int rotorCount = m_engine->getRotorCount();
    for (int i = 0; i < rotorCount; ++i) {
        WankelCombustionChamber *chamber = m_engine->getRotorChamber(i);
        ExhaustSystem *exhaust = chamber->getExhaustSystem();
        const GasSystem &runner = chamber->m_exhaustRunner;

        const double dynamicPressure = runner.dynamicPressure(1.0, 0.0) + runner.dynamicPressure(-1.0, 0.0);

        double sample;
        if (exhaust->simulatesPipes()) {
            // Its sound leaves the tailpipe (below).
            continue;
        }
        else if (!exhaust->getMufflerSections().empty()) {
            constexpr double exhaustMolarMass = 0.0286;
            const double molarFlow = chamber->getLastTimestepCollectorFlow() / timestep;
            const GasSystem &moving = molarFlow >= 0 ? runner : *exhaust->getSystem();
            const double speedOfSound = std::sqrt(
                moving.heatCapacityRatio() * constants::R * moving.temperature() / exhaustMolarMass);
            const double wave = smoothWave(
                &m_waveFilter[2 * i],
                exhaustMolarMass * speedOfSound * molarFlow / exhaust->getPipeArea());
            sample = m_delayFilters[i].fast_f(wave);
        }
        else {
            const double exhaustLength = chamber->getPrimaryLength() + exhaust->getLength();
            const double pulse =
                1600 * (
                    1.0 * (runner.pressure() - units::pressure(1.0, units::atm))
                    + 0.1 * dynamicPressure);
            sample = m_delayFilters[i].fast_f(pulse) / rotorCount / (exhaustLength * exhaustLength);
        }

        m_exhaustFlowStagingBuffer[exhaust->getIndex()] +=
            attenuation_3 * chamber->getSoundAttenuation() * exhaust->getAudioVolume() * sample;
    }

    // What the simulated tailpipes radiate, as in PistonEngineSimulator.
    for (int i = 0; i < exhaustSystemCount; ++i) {
        ExhaustSystem *exhaust = m_engine->getExhaustSystem(i);
        if (!exhaust->simulatesPipes()) continue;
        const double flow = exhaust->takeRadiatedMass() / timestep;
        const double sound = (flow - m_radiatedFlow[i]) / timestep / (4 * constants::pi);
        m_radiatedFlow[i] = flow;
        m_exhaustFlowStagingBuffer[i] += attenuation_3 * exhaust->getAudioVolume() * sound;
    }

    for (int i = 0; i < exhaustSystemCount; ++i) {
        ExhaustSystem *exhaust = m_engine->getExhaustSystem(i);
        const auto &sections = exhaust->getMufflerSections();
        if (sections.empty() || exhaust->simulatesPipes()) continue;

        const DuctFilter::Section &tail = sections.back();
        // At the speed of sound the radiation was set for, however hot the gas (see DuctFilter).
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
        if (intake->simulatesPipes()) {
            const double flow = intake->takeMouthMass() / timestep;
            const double sound = (flow - m_mouthFlow[i]) / timestep / (4 * constants::pi);
            m_mouthFlow[i] = flow;
            m_exhaustFlowStagingBuffer[exhaustSystemCount + i] = attenuation_3 * intake->getAudioVolume() * sound;
            continue;
        }
        if (intake->getAudioVolume() == 0) continue;

        constexpr double airMolarMass = 0.029;
        constexpr double airSpeedOfSound = 345.0;
        const double tubeArea = intake->getAirboxSections().front().area;
        const double molarFlow = m_intakeStepFlow[i] / timestep;
        const double wave =
            smoothWave(&m_intakeWaveFilter[2 * i], -airMolarMass * airSpeedOfSound * molarFlow / tubeArea);

        m_exhaustFlowStagingBuffer[exhaustSystemCount + i] = attenuation_3 * intake->getAudioVolume() * wave;
    }

    m_exhaustFlowStagingBuffer[exhaustSystemCount + intakeCount] =
        mechanicalSound(attenuation_3, attenuation_3 * m_engine->takeCompressorSound());

    synthesizer().writeInput(m_exhaustFlowStagingBuffer, mechanicalFine());
}
