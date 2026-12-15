#include "../include/piston_engine_simulator.h"

#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <assert.h>
#include <chrono>
#include <set>

PistonEngineSimulator::PistonEngineSimulator() {
    m_engine = nullptr;
    m_transmission = nullptr;
    m_vehicle = nullptr;
    m_delayFilters = nullptr;

    m_crankConstraints = nullptr;
    m_cylinderWallConstraints = nullptr;
    m_linkConstraints = nullptr;
    m_crankshaftFrictionConstraints = nullptr;
    m_crankshaftLinks = nullptr;

    m_exhaustFlowStagingBuffer = nullptr;
    m_delayFilterFrequency = 0;

    m_derivativeFilter.m_dt = 1.0;
    m_fluidSimulationSteps = 8;
}

PistonEngineSimulator::~PistonEngineSimulator() {
    assert(m_crankConstraints == nullptr);
    assert(m_cylinderWallConstraints == nullptr);
    assert(m_linkConstraints == nullptr);
    assert(m_crankshaftFrictionConstraints == nullptr);
    assert(m_exhaustFlowStagingBuffer == nullptr);
    assert(m_delayFilters == nullptr);
    assert(m_antialiasingFilters == nullptr);
}

void PistonEngineSimulator::loadSimulation(Engine *engine, Vehicle *vehicle, Transmission *transmission) {
    Simulator::loadSimulation(engine, vehicle, transmission);

    m_engine = engine;
    m_vehicle = vehicle;
    m_transmission = transmission;

    const int crankCount = m_engine->getCrankshaftCount();
    const int cylinderCount = m_engine->getCylinderCount();
    const int linkCount = cylinderCount * 2;

    if (crankCount <= 0) return;

    m_crankConstraints = new atg_scs::FixedPositionConstraint[crankCount];
    m_cylinderWallConstraints = new atg_scs::LineConstraint[cylinderCount];
    m_linkConstraints = new atg_scs::LinkConstraint[linkCount];
    m_crankshaftFrictionConstraints = new atg_scs::RotationFrictionConstraint[crankCount];
    m_crankshaftLinks = new atg_scs::ClutchConstraint[crankCount - 1];
    m_delayFilters = new DelayFilter[cylinderCount];

    const double ks = 5000;
    const double kd = 10;

    for (int i = 0; i < crankCount; ++i) {
        Crankshaft *outputShaft = m_engine->getCrankshaft(0);
        Crankshaft *crankshaft = m_engine->getCrankshaft(i);

        m_crankConstraints[i].setBody(&crankshaft->m_body);
        m_crankConstraints[i].setWorldPosition(
            crankshaft->getPosX(),
            crankshaft->getPosY());
        m_crankConstraints[i].setLocalPosition(0.0, 0.0);
        m_crankConstraints[i].m_kd = kd;
        m_crankConstraints[i].m_ks = ks;

        crankshaft->m_body.p_x = crankshaft->getPosX();
        crankshaft->m_body.p_y = crankshaft->getPosY();
        crankshaft->m_body.theta = 0;
        crankshaft->m_body.m =
            crankshaft->getMass() + crankshaft->getFlywheelMass();
        crankshaft->m_body.I = crankshaft->getMomentOfInertia();

        m_crankshaftFrictionConstraints[i].m_minTorque = -crankshaft->getFrictionTorque();
        m_crankshaftFrictionConstraints[i].m_maxTorque = crankshaft->getFrictionTorque();
        m_crankshaftFrictionConstraints[i].setBody(&m_engine->getCrankshaft(i)->m_body);

        m_system->addRigidBody(&m_engine->getCrankshaft(i)->m_body);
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

    for (int i = 0; i < cylinderCount; ++i) {
        Piston *piston = m_engine->getPiston(i);
        ConnectingRod *connectingRod = piston->getRod();

        CylinderBank *bank = piston->getCylinderBank();
        const double dx = std::cos(bank->getAngle() + constants::pi / 2);
        const double dy = std::sin(bank->getAngle() + constants::pi / 2);

        m_cylinderWallConstraints[i].setBody(&piston->m_body);
        m_cylinderWallConstraints[i].m_dx = dx;
        m_cylinderWallConstraints[i].m_dy = dy;
        m_cylinderWallConstraints[i].m_local_x = 0.0;
        m_cylinderWallConstraints[i].m_local_y = piston->getWristPinLocation();
        m_cylinderWallConstraints[i].m_p0_x = bank->getX();
        m_cylinderWallConstraints[i].m_p0_y = bank->getY();
        m_cylinderWallConstraints[i].m_ks = ks;
        m_cylinderWallConstraints[i].m_kd = kd;

        piston->setCylinderConstraint(&m_cylinderWallConstraints[i]);

        m_linkConstraints[i * 2 + 0].setBody1(&connectingRod->m_body);
        m_linkConstraints[i * 2 + 0].setBody2(&piston->m_body);
        m_linkConstraints[i * 2 + 0]
            .setLocalPosition1(0.0, connectingRod->getLittleEndLocal());
        m_linkConstraints[i * 2 + 0].setLocalPosition2(0.0, piston->getWristPinLocation());
        m_linkConstraints[i * 2 + 0].m_ks = ks;
        m_linkConstraints[i * 2 + 0].m_kd = kd;

        double journal_x = 0.0, journal_y = 0.0;
        if (connectingRod->getMasterRod() == nullptr) {
            Crankshaft *crankshaft = connectingRod->getCrankshaft();
            crankshaft->getRodJournalPositionLocal(
                connectingRod->getJournal(),
                &journal_x,
                &journal_y);
            m_linkConstraints[i * 2 + 1].setBody2(&crankshaft->m_body);
        }
        else {
            connectingRod->getMasterRod()->getRodJournalPositionLocal(
                connectingRod->getJournal(),
                &journal_x,
                &journal_y);
            m_linkConstraints[i * 2 + 1].setBody2(&connectingRod->getMasterRod()->m_body);
        }

        m_linkConstraints[i * 2 + 1].setBody1(&connectingRod->m_body);
        m_linkConstraints[i * 2 + 1]
            .setLocalPosition1(0.0, connectingRod->getBigEndLocal());
        m_linkConstraints[i * 2 + 1]
            .setLocalPosition2(journal_x, journal_y);
        m_linkConstraints[i * 2 + 1].m_ks = ks;
        m_linkConstraints[i * 2 + 0].m_kd = kd;

        piston->m_body.m = piston->getMass();
        piston->m_body.I = 1.0;

        connectingRod->m_body.m = connectingRod->getMass();
        connectingRod->m_body.I = connectingRod->getMomentOfInertia();

        m_system->addRigidBody(&piston->m_body);
        m_system->addRigidBody(&connectingRod->m_body);
        m_system->addConstraint(&m_linkConstraints[i * 2 + 0]);
        m_system->addConstraint(&m_linkConstraints[i * 2 + 1]);
        m_system->addConstraint(&m_cylinderWallConstraints[i]);
        m_system->addForceGenerator(m_engine->getChamber(i));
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

double PistonEngineSimulator::getAverageOutputSignal() const {
    double sum = 0.0;
    for (int i = 0; i < m_engine->getExhaustSystemCount(); ++i) {
        sum += m_engine->getExhaustSystem(i)->getSystem()->pressure();
    }

    return sum / m_engine->getExhaustSystemCount();
}

void PistonEngineSimulator::placeAndInitialize() {
    const int cylinderCount = m_engine->getCylinderCount();
    for (int i = 0; i < cylinderCount; ++i) {
        ConnectingRod *rod = m_engine->getConnectingRod(i);

        if (rod->getRodJournalCount() != 0) {
            placeCylinder(i);
        }
    }

    for (int i = 0; i < cylinderCount; ++i) {
        placeCylinder(i);
    }

    for (int i = 0; i < cylinderCount; ++i) {
        m_engine->getChamber(i)->m_system.initialize(
            units::pressure(1.0, units::atm),
            m_engine->getChamber(i)->getVolume(),
            units::celcius(25.0)
        );

    }
    initializeDelayFilters();

    m_engine->getIgnitionModule()->reset();

    m_exhaustFlowStagingBuffer =
        new double[m_engine->getExhaustSystemCount() + m_engine->getIntakeCount() + 3];
    m_mechanical.assign(m_engine->getCylinderCount(), MechanicalState());
    for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
        // Fixed for each cylinder, from its index, so the same engine sounds the same every time, and
        // spread by the golden ratio so that neighbouring cylinders differ.
        const auto spread = [i](double offset) {
            const double x = 0.618034 * (i + 1) + offset;
            return 0.6 + 0.8 * (x - std::floor(x));
        };
        m_mechanical[i].intakeLash = spread(0.13);
        m_mechanical[i].exhaustLash = spread(0.57);
        m_mechanical[i].knock = spread(0.81);
        // Less than the valves': a runner a fifth stronger than the next already beats clearly. The
        // offset leaves out a beat once a turn in the usual firing orders of four and six cylinders, which
        // real intakes hardly have, and keeps the beats at half and one and a half times a turn.
        m_mechanical[i].breath = 1 + 0.5 * (spread(0.8) - 1);
    }
    m_intakeStepFlow.assign(m_engine->getIntakeCount(), 0.0);
    m_turbulenceFilter.assign(2 * m_engine->getCylinderCount(), 0.0);
    m_waveFilter.assign(2 * m_engine->getCylinderCount(), 0.0);
    m_intakeWaveFilter.assign(2 * m_engine->getIntakeCount(), 0.0);
    m_mechanicalFilter.assign(6, 0.0);
    m_portNoiseFilter.assign(3 * m_engine->getCylinderCount(), 0.0);
    m_valveJetFilter.assign(3 * m_engine->getCylinderCount(), 0.0);
    m_outletMach.assign(m_engine->getExhaustSystemCount(), 0.0);
}

void PistonEngineSimulator::initializeDelayFilters() {
    // Each exhaust pulse reaches the collector after travelling down its primary. The delays are counted in
    // simulation steps, so they follow the simulation frequency, which the host may change after setup.
    m_delayFilterFrequency = getSimulationFrequency();
    for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
        Piston *piston = m_engine->getChamber(i)->getPiston();
        CylinderHead *head = m_engine->getChamber(i)->getCylinderHead();
        ExhaustSystem *exhaust = head->getExhaustSystem(piston->getCylinderIndex());
        const double primaryLength = head->getHeaderPrimaryLength(piston->getCylinderIndex());

        double delay;
        if (!exhaust->getMufflerSections().empty()) {
            // The rest of the way is simulated as waves, in gas at about 600 C.
            delay = primaryLength / (550.0 * units::m / units::sec);
        }
        else {
            // As engine-sim always did: the whole way, at the speed of sound in cold air.
            delay = (primaryLength + exhaust->getLength()) / (343.0 * units::m / units::sec);
        }
        m_delayFilters[i].initialize(delay, m_delayFilterFrequency);
    }
}

void PistonEngineSimulator::placeCylinder(int i) {
    ConnectingRod *rod = m_engine->getConnectingRod(i);
    Piston *piston = m_engine->getPiston(i);
    CylinderBank *bank = piston->getCylinderBank();

    double p_x, p_y;
    if (rod->getMasterRod() != nullptr) {
        rod->getMasterRod()->getRodJournalPositionGlobal(rod->getJournal(), &p_x, &p_y);
    }
    else {
        rod->getCrankshaft()->getRodJournalPositionGlobal(rod->getJournal(), &p_x, &p_y);
    }

    // (bank->m_x + bank->m_dx * s - p_x)^2 + (bank->m_y + bank->m_dy * s - p_y)^2 = (rod->m_length)^2
    const double a = bank->getDx() * bank->getDx() + bank->getDy() * bank->getDy();
    const double b = -2 * bank->getDx() * (p_x - bank->getX()) - 2 * bank->getDy() * (p_y - bank->getY());
    const double c =
        (p_x - bank->getX()) * (p_x - bank->getX())
        + (p_y - bank->getY()) * (p_y - bank->getY())
        - rod->getLength() * rod->getLength();

    const double det = b * b - 4 * a * c;
    if (det < 0) return;

    const double sqrt_det = std::sqrt(det);
    const double s0 = (-b + sqrt_det) / (2 * a);
    const double s1 = (-b - sqrt_det) / (2 * a);

    const double s = std::max(s0, s1);
    if (s < 0) return;

    const double e_x = s * bank->getDx() + bank->getX();
    const double e_y = s * bank->getDy() + bank->getY();

    const double theta = ((e_y - p_y) > 0)
        ? std::acos((e_x - p_x) / rod->getLength())
        : 2 * constants::pi - std::acos((e_x - p_x) / rod->getLength());
    rod->m_body.theta = theta - constants::pi / 2;

    double cl_x, cl_y;
    rod->m_body.localToWorld(0, rod->getBigEndLocal(), &cl_x, &cl_y);
    rod->m_body.p_x += p_x - cl_x;
    rod->m_body.p_y += p_y - cl_y;

    piston->m_body.p_x = e_x;
    piston->m_body.p_y = e_y;
    piston->m_body.theta = bank->getAngle() + constants::pi;
}

void PistonEngineSimulator::simulateStep_() {
    const double timestep = getTimestep();
    IgnitionModule *im = m_engine->getIgnitionModule();
    im->update(timestep);

    const int cylinderCount = m_engine->getCylinderCount();
    for (int i = 0; i < cylinderCount; ++i) {
        if (im->getIgnitionEvent(i)) {
            m_engine->getChamber(i)->ignite();
        }

        m_engine->getChamber(i)->update(timestep);
    }

    for (int i = 0; i < cylinderCount; ++i) {
        m_engine->getChamber(i)->resetLastTimestepExhaustFlow();
        m_engine->getChamber(i)->resetLastTimestepIntakeFlow();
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

        for (int j = 0; j < cylinderCount; ++j) {
            m_engine->getChamber(j)->flow(fluidTimestep);
        }
    }

    im->resetIgnitionEvents();
}

double PistonEngineSimulator::getTotalExhaustFlow() const {
    double totalFlow = 0.0;
    for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
        totalFlow += m_engine->getChamber(i)->getLastTimestepExhaustFlow();
    }

    return totalFlow;
}

void PistonEngineSimulator::endFrame() {
    Simulator::endFrame();

    if (m_engine == nullptr) {
        return;
    }

    const double frameTimestep = simulationSteps() * getTimestep();
    const int cylinderCount = m_engine->getCylinderCount();
    for (int i = 0; i < m_engine->getIntakeCount(); ++i) {
        m_engine->getIntake(i)->m_flowRate /= frameTimestep;
    }
}

void PistonEngineSimulator::destroy() {
    if (m_system != nullptr) m_system->reset();

    if (m_crankConstraints != nullptr) delete[] m_crankConstraints;
    if (m_cylinderWallConstraints != nullptr) delete[] m_cylinderWallConstraints;
    if (m_linkConstraints != nullptr) delete[] m_linkConstraints;
    if (m_crankshaftFrictionConstraints != nullptr) delete[] m_crankshaftFrictionConstraints;
    if (m_exhaustFlowStagingBuffer != nullptr) delete[] m_exhaustFlowStagingBuffer;
    if (m_system != nullptr) delete m_system;
    if (m_delayFilters != nullptr) delete[] m_delayFilters;

    m_crankConstraints = nullptr;
    m_cylinderWallConstraints = nullptr;
    m_linkConstraints = nullptr;
    m_crankshaftFrictionConstraints = nullptr;
    m_exhaustFlowStagingBuffer = nullptr;
    m_system = nullptr;

    m_vehicle = nullptr;
    m_transmission = nullptr;
    m_engine = nullptr;
    m_delayFilters = nullptr;
}

namespace {

// Uniform noise from -1 to 1. A small generator of its own, as rand() is shared and locks on some systems.
double whiteNoise() {
    static thread_local uint32_t state = 0x9E3779B9u;
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state * (2.0 / 4294967295.0) - 1.0;
}

}

// The engine's mechanical noise, as the force knocking its block (channel) and its valvetrain
// (channel + 1). Each knock rings the modes set in Simulator::initializeSynthesizer.
void PistonEngineSimulator::writeMechanicalNoise(int channel, double attenuation) {
    double &block = m_exhaustFlowStagingBuffer[channel];
    double &valvetrain = m_exhaustFlowStagingBuffer[channel + 1];
    block = valvetrain = 0;
    double rustle = 0;

    const double volume = m_engine->getMechanicalVolume() * attenuation;

    const double timestep = getTimestep();
    const double rpm = std::abs(m_engine->getRpm());
    // How hard parts are thrown about grows with engine speed.
    const double speed = rpm / 1000.0;

    for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
        MechanicalState &state = m_mechanical[i];
        CombustionChamber *chamber = m_engine->getChamber(i);
        Piston *piston = m_engine->getPiston(i);
        CylinderHead *head = m_engine->getHead(piston->getCylinderBank()->getIndex());
        const int cylinder = piston->getCylinderIndex();

        // Combustion knocks the block as the pressure rises: through the structure, a change in
        // the rate of rise carries further than the rise itself. In bar per ms, per step.
        const double pressure = chamber->m_system.pressure();
        const double pressureRate = (pressure - state.pressure) / timestep;
        // Taken per step, this grows with the square of engine speed, and the modes ring longer than
        // the burn; scaled back by speed, the noise grows about as real combustion noise does
        // (some 5 dB from 4000 to 6000 rpm).
        const double knock =
            (pressureRate - state.pressureRate) * 6e-8 / (std::max(speed, 0.8) / 4.0);
        block += knock * state.knock;

        // Piston slap: at top dead centre the piston is thrown across the bore, as hard as the gas
        // above it pushes, which is hardest after firing.
        const double chamberVolume = chamber->getVolume();
        const double volumeRate = chamberVolume - state.volume;
        if (state.volumeRate < 0 && volumeRate >= 0) {
            block += 0.03 * state.knock * (pressure / 1e5) * (0.5 + 0.5 * speed) * (0.85 + 0.3 * std::abs(whiteNoise()));
        }

        // Valves snap shut onto their seats, faster the faster the engine turns, and each is a
        // little different. An injector clicks as its intake valve opens.
        const double intakeLift = head->intakeValveLift(cylinder);
        const double exhaustLift = head->exhaustValveLift(cylinder);
        if (state.intakeLift > 0 && intakeLift <= 0) {
            valvetrain += 20.0 * state.intakeLash * (0.5 + 0.5 * speed) * (0.8 + 0.4 * std::abs(whiteNoise()));
        }
        if (state.exhaustLift > 0 && exhaustLift <= 0) {
            valvetrain += 20.0 * state.exhaustLash * (0.5 + 0.5 * speed) * (0.8 + 0.4 * std::abs(whiteNoise()));
        }
        // The followers press on the cams as hard as the springs push, which grows with lift.
        constexpr double fullLift = 0.01;  // m
        rustle += (std::max(intakeLift, 0.0) + std::max(exhaustLift, 0.0)) / fullLift;
        if (state.intakeLift <= 0 && intakeLift > 0) {
            valvetrain += 10.0 * (0.9 + 0.2 * std::abs(whiteNoise()));
        }

        state.pressure = pressure;
        state.pressureRate = pressureRate;
        state.volume = chamberVolume;
        state.volumeRate = volumeRate;
        state.intakeLift = intakeLift;
        state.exhaustLift = exhaustLift;
    }

    // A blow from metal on metal lasts a fraction of a millisecond, so it rings the low modes of
    // what it strikes and hardly the high ones; a blow in a single step would ring them all, which
    // ticks.
    block = contact(&m_mechanicalFilter[0], block * volume, BlockContact);
    valvetrain = contact(&m_mechanicalFilter[2], valvetrain * volume, ValvetrainContact);
    // The rustle is noise as loud at any simulation frequency, and grows with how fast things slide.
    rustle *= RustleLevel * (0.5 + 0.5 * speed) * whiteNoise() * std::sqrt(getSimulationFrequency() / 20000.0);
    valvetrain += contact(&m_mechanicalFilter[4], rustle * volume, ValvetrainRustle);
    m_exhaustFlowStagingBuffer[channel + 2] =
        DriveWhine::Level * volume * m_driveWhine.next(rpm, m_engine->getThrottle(), timestep);
}

std::vector<DuctFilter::Section> PistonEngineSimulator::intakeSoundSections(int index) const {
    Intake *intake = m_engine->getIntake(index);
    // The runners of the cylinders on this intake side by side, as one duct as wide as all of them:
    // the same length, so they ring together.
    double runnerArea = 0;
    for (int i = 0; i < m_engine->getCylinderCount(); ++i) {
        Piston *piston = m_engine->getPiston(i);
        CylinderHead *head = m_engine->getHead(piston->getCylinderBank()->getIndex());
        if (head->getIntake(piston->getCylinderIndex()) == intake) {
            runnerArea += head->getIntakeRunnerCrossSectionArea();
        }
    }
    std::vector<DuctFilter::Section> sections;
    if (runnerArea <= 0) return intake->getAirboxSections();
    sections.push_back({ intake->getRunnerLength(), runnerArea, 0.0 });
    const double plenumArea = intake->getPlenumCrossSectionArea();
    if (plenumArea > 0) {
        sections.push_back({ intake->m_system.volume() / plenumArea, plenumArea, 0.0 });
    }
    for (const DuctFilter::Section &section : intake->getAirboxSections()) sections.push_back(section);
    return sections;
}

double PistonEngineSimulator::contact(double *state, double force, double frequency) const {
    const double alpha = 1.0 - std::exp(-2 * constants::pi * frequency * getTimestep());
    state[0] += alpha * (force - state[0]);
    state[1] += alpha * (state[0] - state[1]);
    return state[1];
}

// The flow between two lumped gas volumes chatters from step to step where little flows, and kicks
// for a step when a valve opens or closes: numbers, not sound. Turned into a pressure wave and
// radiated (which takes its rate of change) they click. A real runner can't pass anything that fast
// anyway: what reaches the pipe is smoothed over the time sound takes to cross the runner's mouth.
// Two one-pole low-passes in a row at WaveCutoff take the chatter and kicks out and leave the pulses.
double PistonEngineSimulator::smoothWave(double *state, double wave) const {
    const double alpha = 1.0 - std::exp(-2 * constants::pi * WaveCutoff * getTimestep());
    state[0] += alpha * (wave - state[0]);
    state[1] += alpha * (state[0] - state[1]);
    return state[1];
}

void PistonEngineSimulator::writeToSynthesizer() {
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
    const int cylinderCount = m_engine->getCylinderCount();
    for (int i = 0; i < cylinderCount; ++i) {
        Piston *piston = m_engine->getPiston(i);
        CylinderBank *bank = piston->getCylinderBank();
        CylinderHead *head = m_engine->getHead(bank->getIndex());
        ExhaustSystem *exhaust = head->getExhaustSystem(piston->getCylinderIndex());
        CombustionChamber *chamber = m_engine->getChamber(i);

        const double dynamicPressure =
            chamber->m_exhaustRunnerAndPrimary.dynamicPressure(1.0, 0.0)
            + chamber->m_exhaustRunnerAndPrimary.dynamicPressure(-1.0, 0.0);

        // Real exhaust gas is turbulent as it rushes out, which gives the rasp that the lumped gas model
        // lacks; this noise follows how fast the gas moves, so it bursts with each exhaust pulse.
        // Turbulence in a pipe is loudest around a Strouhal number of 0.2 (f = 0.2 v / D) and falls
        // away above it, so the noise is low-passed there: a rasp of a few hundred Hz to a kHz or so,
        // where white noise would hiss.
        const double runnerArea = head->getExhaustRunnerCrossSectionArea();
        const double runnerDiameter = std::sqrt(4 * runnerArea / constants::pi);
        const double runnerSpeed =
            std::abs(chamber->getLastTimestepCollectorFlow() / timestep)
            * constants::R * chamber->m_exhaustRunnerAndPrimary.temperature()
            / (std::max(chamber->m_exhaustRunnerAndPrimary.pressure(), 1000.0) * runnerArea);
        const double turbulenceCutoff = std::clamp(0.2 * runnerSpeed / runnerDiameter, 50.0, 8000.0);
        const double turbulenceAlpha =
            1.0 - std::exp(-2 * constants::pi * turbulenceCutoff * timestep);
        double &stage0 = m_turbulenceFilter[2 * i];
        double &stage1 = m_turbulenceFilter[2 * i + 1];
        // The low-pass keeps about sqrt(alpha / 2) of white noise's level; the noise going in is
        // raised by that much so the setting means the same at any cutoff. Raising what goes in,
        // rather than what comes out, keeps the level smooth when the cutoff jumps as a valve
        // closes.
        const double noiseIn = whiteNoise() / std::sqrt(std::max(turbulenceAlpha, 1e-6) * 0.5);
        stage0 += turbulenceAlpha * (noiseIn - stage0);
        stage1 += turbulenceAlpha * (stage0 - stage1);
        const double shapedNoise = stage1;
        // The gas also leaves the cylinder as a jet through the gap under the exhaust valve, driven by
        // the pressure across it: near the speed of sound as the valve cracks open on the burnt charge.
        // Eddies as wide as the gap hiss in the kHz, the rasp a tailpipe has over its pulses, where the
        // runner's wide eddies above only rumble. Its noise grows with the jet's dynamic pressure and with
        // the gap, and is high-passed two octaves below its peak, as eddies that size make little sound
        // much below it.
        double jetNoise = 0;
        const double exhaustGap = head->exhaustValveLift(piston->getCylinderIndex());
        if (exhaustGap > 0) {
            constexpr double burntGasConstant = constants::R / 0.0286;  // J/(kg K)
            const double inside = chamber->m_system.pressure();
            const double drop = std::max(inside - chamber->m_exhaustRunnerAndPrimary.pressure(), 0.0);
            const double density = inside / (burntGasConstant * std::max(chamber->m_system.temperature(), 300.0));
            const double soundSpeed = std::sqrt(1.35 * burntGasConstant * std::max(chamber->m_system.temperature(), 300.0));
            const double jetSpeed = std::min(std::sqrt(2 * drop / std::max(density, 1e-3)), soundSpeed);
            const double jetCutoff = std::clamp(0.2 * jetSpeed / std::max(exhaustGap, 0.0005), 500.0, 8000.0);
            const double jetAlpha = 1.0 - std::exp(-2 * constants::pi * jetCutoff * timestep);
            const double jetHighAlpha = 1.0 - std::exp(-2 * constants::pi * 0.25 * jetCutoff * timestep);
            double *jet = &m_valveJetFilter[3 * i];
            jet[0] += jetAlpha * (whiteNoise() / std::sqrt(std::max(jetAlpha, 1e-6) * 0.5) - jet[0]);
            jet[1] += jetAlpha * (jet[0] - jet[1]);
            jet[2] += jetHighAlpha * (jet[1] - jet[2]);
            constexpr double fullLift = 0.01;  // m
            // As the square root of the jet's dynamic pressure, not in proportion: the hiss of a valve
            // at full load would otherwise bury the pulses, which real exhausts keep.
            constexpr double referencePressure = 1e4;  // Pa
            const double jetPressure = 0.5 * density * jetSpeed * jetSpeed;
            jetNoise = ValveJetLevel * m_engine->getValveJet() * std::sqrt(jetPressure * referencePressure)
                * std::min(exhaustGap / fullLift, 1.0) * (jet[1] - jet[2]);
        }
        const double turbulence = flowNoise * (dynamicPressure * shapedNoise + jetNoise);

        double sample;
        if (!exhaust->getMufflerSections().empty()) {
            // The gas flowing from the runner into the collector sends a pressure wave down the pipe:
            // p = rho c Q / A, which for a molar flow n' is M c n' / A. c is the speed of sound in the gas
            // that moves, so hot gas blown down at full load makes far stronger waves than the cool gas
            // drawn back and forth on a closed throttle.
            constexpr double exhaustMolarMass = 0.0286;  // kg/mol, burnt mixture
            const double molarFlow = chamber->getLastTimestepCollectorFlow() / timestep;
            const GasSystem &moving =
                molarFlow >= 0 ? chamber->m_exhaustRunnerAndPrimary : *exhaust->getSystem();
            const double speedOfSound = std::sqrt(
                moving.heatCapacityRatio() * constants::R * moving.temperature() / exhaustMolarMass);
            const double wave = smoothWave(
                &m_waveFilter[2 * i],
                exhaustMolarMass * speedOfSound * molarFlow / exhaust->getPipeArea());
            sample = m_delayFilters[i].fast_f(wave + turbulence);
        }
        else {
            // As engine-sim always made it: the runner's pressure, fading with the exhaust's length.
            const double exhaustLength =
                head->getHeaderPrimaryLength(piston->getCylinderIndex())
                + exhaust->getLength();
            const double pulse =
                1600 * (
                    1.0 * (chamber->m_exhaustRunnerAndPrimary.pressure() - units::pressure(1.0, units::atm))
                    + 0.1 * dynamicPressure
                    + turbulence);
            sample = m_delayFilters[i].fast_f(pulse) / cylinderCount / (exhaustLength * exhaustLength);
        }

        m_exhaustFlowStagingBuffer[exhaust->getIndex()] +=
            attenuation_3
            * head->getSoundAttenuation(piston->getCylinderIndex())
            * exhaust->getAudioVolume()
            * sample;
    }

    // How fast the gas leaves each tailpipe, which damps the sound reflected back off its end. The
    // exhaust's last fluid step stands for the whole step; 30 ms of smoothing leaves the mean flow.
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
        const double molarRate =
            std::max(-exhaust->getFlow(), 0.0) / (timestep / m_fluidSimulationSteps);
        const double speed = molarRate * constants::R * tailTemperature
            / (units::pressure(1.0, units::atm) * tail.area);
        const double alpha = 1.0 - std::exp(-timestep / 0.03);
        m_outletMach[i] += alpha * (speed / c - m_outletMach[i]);
        synthesizer().setDuctOutletMach(i, static_cast<float>(m_outletMach[i]));
    }

    // Intake sound: the air drawn in past the throttle sends a pressure wave out through the airbox (out
    // of the engine is positive there, so drawing in is negative), and the jet past a part-open throttle
    // plate hisses. For that jet, speed sqrt(2 dp / rho) and area Q / speed, the noise scales with
    // its momentum mixed into the tube: v_tube sqrt(rho dp / 2).
    for (int i = 0; i < intakeCount; ++i) {
        Intake *intake = m_engine->getIntake(i);
        if (intake->getAudioVolume() == 0) continue;

        constexpr double airMolarMass = 0.029;  // kg/mol
        constexpr double airSpeedOfSound = 345.0;  // m/s
        constexpr double airMolarVolume = 0.0245;  // m^3/mol at 25 C and 1 atm
        constexpr double airDensity = 1.18;  // kg/m^3
        const double tubeArea = intake->getAirboxSections().front().area;
        const double molarFlow = m_intakeStepFlow[i] / timestep;
        // The wave starts at the valves: each draws in and, as it shuts on air still rushing in, sends
        // the pressure back up its runner. The flow into the plenum is smoothed by its volume and lost
        // those pulses, which are what open trumpets howl with.
        double valveFlow = 0, runnerArea = 0;
        for (int j = 0; j < cylinderCount; ++j) {
            Piston *piston = m_engine->getPiston(j);
            CylinderHead *head = m_engine->getHead(piston->getCylinderBank()->getIndex());
            if (head->getIntake(piston->getCylinderIndex()) != intake) continue;
            valveFlow += m_mechanical[j].breath * m_engine->getChamber(j)->getLastTimestepIntakeFlow() / timestep;
            runnerArea += head->getIntakeRunnerCrossSectionArea();
        }
        const double wave = runnerArea > 0
            ? smoothWave(&m_intakeWaveFilter[2 * i], -airMolarMass * airSpeedOfSound * valveFlow / runnerArea)
            : smoothWave(&m_intakeWaveFilter[2 * i], -airMolarMass * airSpeedOfSound * molarFlow / tubeArea);

        const double tubeSpeed = std::abs(molarFlow) * airMolarVolume / tubeArea;
        const double drop = std::max(0.0, units::pressure(1.0, units::atm) - intake->m_system.pressure());
        const double hiss =
            intake->getThrottleNoise() * tubeSpeed * std::sqrt(airDensity * drop / 2) * whiteNoise();

        m_exhaustFlowStagingBuffer[exhaustSystemCount + i] =
            attenuation_3 * intake->getAudioVolume() * (wave + hiss);
    }

    // The air rushing past each intake valve is turbulent, like the exhaust's, and as loud as the
    // runner's dynamic pressure. Its eddies are about as wide as the gap under the valve, a few
    // millimetres, which puts the rush in the kHz: the roar of open trumpets at full throttle. Eddies
    // that size make little sound much below it, so it is high-passed two octaves down.
    for (int i = 0; i < cylinderCount; ++i) {
        Piston *piston = m_engine->getPiston(i);
        CylinderHead *head = m_engine->getHead(piston->getCylinderBank()->getIndex());
        Intake *intake = head->getIntake(piston->getCylinderIndex());
        if (intake->getPortNoise() == 0 || intake->getAudioVolume() == 0) continue;

        CombustionChamber *chamber = m_engine->getChamber(i);
        constexpr double airDensity = 1.18;  // kg/m^3
        constexpr double airMolarVolume = 0.0245;  // m^3/mol at 25 C and 1 atm
        constexpr double valveGap = 0.006;  // m
        const double runnerArea = head->getIntakeRunnerCrossSectionArea();
        const double speed =
            std::abs(chamber->getLastTimestepIntakeFlow() / timestep) * airMolarVolume / runnerArea;
        const double cutoff = std::clamp(0.2 * speed / valveGap, 200.0, 8000.0);
        const double alpha = 1.0 - std::exp(-2 * constants::pi * cutoff * timestep);
        const double highAlpha = 1.0 - std::exp(-2 * constants::pi * 0.25 * cutoff * timestep);
        double &stage0 = m_portNoiseFilter[3 * i];
        double &stage1 = m_portNoiseFilter[3 * i + 1];
        double &low = m_portNoiseFilter[3 * i + 2];
        const double noiseIn = whiteNoise() / std::sqrt(std::max(alpha, 1e-6) * 0.5);
        stage0 += alpha * (noiseIn - stage0);
        stage1 += alpha * (stage0 - stage1);
        low += highAlpha * (stage1 - low);

        const double dynamicPressure = 0.5 * airDensity * speed * speed;
        int channel = 0;
        while (m_engine->getIntake(channel) != intake) ++channel;
        m_exhaustFlowStagingBuffer[exhaustSystemCount + channel] +=
            attenuation_3 * intake->getAudioVolume() * intake->getPortNoise() * dynamicPressure * (stage1 - low);
    }

    writeMechanicalNoise(exhaustSystemCount + intakeCount, attenuation_3);

    synthesizer().writeInput(m_exhaustFlowStagingBuffer);
}
