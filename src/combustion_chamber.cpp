#include "../include/combustion_chamber.h"

#include "../include/constants.h"
#include "../include/units.h"
#include "../include/piston.h"
#include "../include/connecting_rod.h"
#include "../include/utilities.h"
#include "../include/exhaust_system.h"
#include "../include/cylinder_bank.h"
#include "../include/engine.h"
#include "../include/wall_heat.h"

#include <algorithm>
#include <cmath>

CombustionChamber::CombustionChamber() {
    m_crankcasePressure = 0.0;
    m_piston = nullptr;
    m_head = nullptr;
    m_engine = nullptr;
    m_pistonSpeed = nullptr;
    m_pressure = nullptr;
    m_lit = false;
    m_litLastFrame = false;
    m_peakTemperature = 0;

    m_meanPistonSpeedToTurbulence = nullptr;
    m_nBurntFuel = 0;

    m_manifoldToRunnerFlowRate = 0;
    m_primaryToCollectorFlowRate = 0;
    m_cylinderWidthApproximation = 0;
    m_cylinderCrossSectionSurfaceArea = 0;

    m_lastTimestepTotalExhaustFlow = 0;
    m_lastTimestepTotalIntakeFlow = 0;
    m_exhaustFlow = 0;
    m_lastTimestepCollectorFlow = 0;
    m_exhaustFlowRate = 0;
    m_intakeFlowRate = 0;

    m_fuel = nullptr;
}

CombustionChamber::~CombustionChamber() {
    assert(m_pistonSpeed == nullptr);
    assert(m_pressure == nullptr);
}

void CombustionChamber::initialize(const Parameters &params) {
    m_piston = params.Piston;
    m_head = params.Head;
    m_fuel = params.Fuel;
    m_random.seed(0x9e3779b9u + 7919u * static_cast<unsigned int>(m_piston->getCylinderIndex()));
    m_crankcasePressure = params.CrankcasePressure;
    m_meanPistonSpeedToTurbulence = params.MeanPistonSpeedToTurbulence;

    m_pistonSpeed = new double[StateSamples];
    m_pressure = new double[StateSamples];
    for (int i = 0; i < StateSamples; ++i) {
        m_pistonSpeed[i] = 0;
        m_pressure[i] = 0;
    }
    m_pistonSpeedSum = 0;

    Intake *intake = m_head->getIntake(m_piston->getCylinderIndex());
    ExhaustSystem *exhaust = m_head->getExhaustSystem(m_piston->getCylinderIndex());

    m_manifoldToRunnerFlowRate = intake->getRunnerFlowRate();
    m_primaryToCollectorFlowRate = exhaust->getPrimaryFlowRate();

    const double bore_r = m_head->getCylinderBank()->getBore() / 2.0;
    m_cylinderCrossSectionSurfaceArea = constants::pi * bore_r * bore_r;
    m_cylinderWidthApproximation = std::sqrt(m_cylinderCrossSectionSurfaceArea);

    const double height = getVolume() / m_cylinderCrossSectionSurfaceArea;
    m_system.setGeometry(
        m_cylinderWidthApproximation,
        height,
        1.0,
        0.0);

    const double intakeRunnerCrossSection = m_head->getIntakeRunnerCrossSectionArea();
    const double intakeRunnerWidth = std::sqrt(intakeRunnerCrossSection);
    const double manifoldRunnerLength = intake->getRunnerLength();
    const double manifoldRunnerVolume = intakeRunnerCrossSection * manifoldRunnerLength;
    const double totalIntakeRunnerVolume = m_head->getIntakeRunnerVolume() + manifoldRunnerVolume;
    const double overallIntakeRunnerLength = totalIntakeRunnerVolume / intakeRunnerCrossSection;
    m_intakeRunnerAndManifold.initialize(
        units::pressure(1.0, units::atm),
        totalIntakeRunnerVolume,
        units::celcius(25.0));
    m_intakeRunnerAndManifold.setGeometry(
        overallIntakeRunnerLength,
        intakeRunnerWidth,
        1.0,
        0.0);

    const double exhaustRunnerCrossSection = m_head->getExhaustRunnerCrossSectionArea();
    const double exhaustRunnerWidth = std::sqrt(exhaustRunnerCrossSection);
    const double exhaustTubeLength =
        exhaust->getPrimaryTubeLength() + m_head->getHeaderPrimaryLength(m_piston->getCylinderIndex());
    const double exhaustTubeVolume = exhaustRunnerCrossSection * exhaustTubeLength;
    const double totalExhaustRunnerVolume = m_head->getExhaustRunnerVolume() + exhaustTubeVolume;
    const double overallExhaustRunnerLength = totalExhaustRunnerVolume / exhaustRunnerCrossSection;
    m_exhaustRunnerAndPrimary.initialize(
        units::pressure(1.0, units::atm),
        totalExhaustRunnerVolume,
        units::celcius(25.0));
    m_exhaustRunnerLength = overallExhaustRunnerLength;
    m_exhaustRunnerDiameter = std::sqrt(4 * exhaustRunnerCrossSection / constants::pi);
    m_exhaustRunnerAndPrimary.setGeometry(
        overallExhaustRunnerLength,
        exhaustRunnerWidth,
        1.0,
        0.0);

    m_intakeRunnerLength = overallIntakeRunnerLength;
    initializePipes();
}

// The runner and the primary as pipes, where the intake and the exhaust have them, in their pipe model.
void CombustionChamber::initializePipes() {
    Intake *intake = m_head->getIntake(m_piston->getCylinderIndex());
    ExhaustSystem *exhaust = m_head->getExhaustSystem(m_piston->getCylinderIndex());
    const double overallIntakeRunnerLength = m_intakeRunnerLength;
    const double intakeRunnerCrossSection = m_head->getIntakeRunnerCrossSectionArea();
    const double overallExhaustRunnerLength = m_exhaustRunnerLength;
    const double exhaustRunnerCrossSection = m_head->getExhaustRunnerCrossSectionArea();

    // The loader refuses such an engine (see LongestPipe).
    if (std::max(overallIntakeRunnerLength, overallExhaustRunnerLength) > ExhaustSystem::LongestPipe) return;

    m_pipedRunner = intake->simulatesPipes();
    m_wavedRunner = intake->getPipeModel() == PipeModel::Waveguide;
    if (m_wavedRunner) {
        WaveguidePipe::Section runner;
        runner.length = overallIntakeRunnerLength;
        runner.area = intakeRunnerCrossSection;
        WaveguidePipe::Parameters params;
        params.sections = { runner };
        params.temperature = units::celcius(25.0);
        params.wallTemperature = units::celcius(60.0);
        params.followsHotGas = true;
        m_runnerWave.initialize(params);
    }
    else if (m_pipedRunner) {
        GasPipe::Section runner;
        runner.length = overallIntakeRunnerLength;
        runner.area = intakeRunnerCrossSection;
        GasPipe::Parameters params;
        params.sections = { runner };
        params.cellLength = GasPipe::CellLength;
        params.temperature = units::celcius(25.0);
        params.wallTemperature = units::celcius(60.0);
        m_intakeRunner.initialize(params);
    }

    m_pipedPrimary = exhaust->simulatesPipes();
    m_wavedPrimary = exhaust->getPipeModel() == PipeModel::Waveguide;
    if (m_wavedPrimary) {
        WaveguidePipe::Section primary;
        primary.length = overallExhaustRunnerLength;
        primary.area = exhaustRunnerCrossSection;
        WaveguidePipe::Parameters params;
        params.sections = { primary };
        params.temperature = units::celcius(25.0);
        params.wallTemperature = 700.0;
        m_primaryWave.initialize(params);
    }
    else if (m_pipedPrimary) {
        GasPipe::Section primary;
        primary.length = overallExhaustRunnerLength;
        primary.area = exhaustRunnerCrossSection;
        GasPipe::Parameters params;
        params.sections = { primary };
        params.cellLength = GasPipe::CellLength;
        params.temperature = units::celcius(25.0);
        params.wallTemperature = 700.0;
        m_primary.initialize(params);
    }
}

void CombustionChamber::destroy() {
    if (m_pistonSpeed != nullptr) delete[] m_pistonSpeed;
    if (m_pressure != nullptr) delete[] m_pressure;

    m_pistonSpeed = nullptr;
    m_pressure = nullptr;
}

double CombustionChamber::getVolume() const {
    const double combustionPortVolume = m_head->getCombustionChamberVolume();
    const CylinderBank *bank = m_head->getCylinderBank();

    const double area = bank->boreSurfaceArea();
    const double s =
        m_piston->relativeX() * bank->getDx()
        + m_piston->relativeY() * bank->getDy();
    const double sweep =
        area * (bank->getDeckHeight() - s - m_piston->getCompressionHeight());

    return sweep + combustionPortVolume - m_piston->getDisplacement();
}

double CombustionChamber::pistonSpeed() const {
    const CylinderBank *bank = m_head->getCylinderBank();
    return
        m_piston->m_body.v_x * bank->getDx()
        + m_piston->m_body.v_y * bank->getDy();
}

double CombustionChamber::calculateMeanPistonSpeed() const {
    return std::fmax(m_pistonSpeedSum, 0.0) / StateSamples;
}

double CombustionChamber::calculateFiringPressure() const {
    double firingPressure = 0;
    for (int i = 0; i < StateSamples; ++i) {
        if (m_pressure[i] > firingPressure) {
            firingPressure = m_pressure[i];
        }
    }

    return firingPressure;
}

bool CombustionChamber::popLitLastFrame() {
    const bool lit = m_litLastFrame;
    m_litLastFrame = false;

    return lit;
}

void CombustionChamber::ignite() {
    if (!m_lit) {
        if (m_system.mix().p_fuel == 0) return;

        const double afr = m_system.mix().p_o2 / m_system.mix().p_fuel;
        const double equivalenceRatio = afr / m_fuel->getMolecularAfr();
        if (equivalenceRatio < 0.5) return;
        else if (equivalenceRatio > 1.9) return;

        const double idealInert = m_system.mix().p_o2 / 0.7;
        const double dilution = (m_system.mix().p_inert / idealInert) - 1;

        m_flameEvent.lastVolume = getVolume();
        m_flameEvent.travel_x = 0;
        m_flameEvent.travel_y = 0;
        m_flameEvent.lit_n = 0;
        m_flameEvent.total_n = m_system.n();
        m_flameEvent.percentageLit = 0;
        m_flameEvent.globalMix = m_system.mix();
        m_lit = true;
        m_litLastFrame = true;

        const double randomness =
            m_fuel->getBurningEfficiencyRandomness();
        const double lowEfficiencyAttenuation =
            m_fuel->getLowEfficiencyAttenuation();
        const double maxBurningEfficiency =
            m_fuel->getMaxBurningEfficiency();
        const double maxTurbulenceEffect =
            m_fuel->getMaxTurbulenceEffect();
        const double maxDilutionEffect =
            m_fuel->getMaxDilutionEffect();

        const double variation = m_engine->getCombustionVariation();
        const double turbulence =
            m_meanPistonSpeedToTurbulence->sampleTriangle(calculateMeanPistonSpeed())
            * ((variation > 0) ? std::exp(variation * m_normal(m_random)) : 1.0);
        const double mixingFactor =
            1.0 - (
                clamp(turbulence / maxTurbulenceEffect)
                * clamp(1 - dilution / maxDilutionEffect));
        const double rand_s =
            lowEfficiencyAttenuation
            * ((1 - randomness) + randomness * m_uniform(m_random));
        const double efficiencyAttenuation =
            (mixingFactor * rand_s + (1 - mixingFactor));
        m_flameEvent.efficiency =
            efficiencyAttenuation * maxBurningEfficiency;
        m_flameEvent.turbulence = turbulence;
        m_flameEvent.afr = afr;
        m_flameEvent.ignitionTemperature = m_system.temperature();
        m_flameEvent.ignitionPressure = m_system.pressure();
        m_flameEvent.massBurned = 0;
        m_flameEvent.heatPerMol =
            std::fmin(m_system.mix().p_fuel, m_system.mix().p_o2 / m_fuel->getMolecularAfr())
            * m_fuel->getMolecularMass() * m_fuel->getEnergyDensity() * m_flameEvent.efficiency;
        m_flameEvent.flameSpeed = m_fuel->flameSpeed(
            turbulence,
            afr,
            m_system.temperature(),
            m_system.pressure(),
            calculateFiringPressure(),
            units::pressure(160, units::psi));
    }
}

void CombustionChamber::update(double dt) {
    m_system.setVolume(getVolume());

    updateCycleStates();

    m_intakeFlowRate = m_head->intakeFlowRate(m_piston->getCylinderIndex());
    m_exhaustFlowRate = m_head->exhaustFlowRate(m_piston->getCylinderIndex());
}

void CombustionChamber::flow(double dt) {
    beginFlow(dt);
    if (m_wavedRunner) m_runnerWave.runAlone();
    else if (m_pipedRunner) m_intakeRunner.run();
    if (m_wavedPrimary) m_primaryWave.runAlone();
    else if (m_pipedPrimary) m_primary.run();
    endFlow(dt);
}

void CombustionChamber::beginFlow(double dt) {
    if (m_system.temperature() > m_peakTemperature) {
        m_peakTemperature = m_system.temperature();
    }

    const double volume = getVolume();
    const double cylinderHeight = volume / m_cylinderCrossSectionSurfaceArea;
    const double cylinderSurfaceArea =
        cylinderHeight * constants::pi * m_head->getCylinderBank()->getBore()
        + m_cylinderCrossSectionSurfaceArea * 2;

    const double cylinderHeatTransfer = m_engine->getCylinderHeatTransfer();
    if (cylinderHeatTransfer > 0) {
        const double h = cylinderHeatTransfer * wall_heat::woschni(
            m_head->getCylinderBank()->getBore(),
            m_system.pressure(),
            m_system.temperature(),
            calculateMeanPistonSpeed());
        wall_heat::exchange(
            &m_system, h, cylinderSurfaceArea, m_engine->getCylinderWallTemperature(), dt);
    }
    else {
        const double dT = m_engine->getCylinderWallTemperature() - m_system.temperature();
        m_system.changeEnergy(dT * cylinderSurfaceArea * 100 * dt);
    }
    m_system.flow(m_piston->getBlowbyK(), dt, m_crankcasePressure, units::celcius(25.0));

    Intake *intake = m_head->getIntake(m_piston->getCylinderIndex());
    ExhaustSystem *exhaust = m_head->getExhaustSystem(m_piston->getCylinderIndex());

    const double start_n = m_system.n();

    GasSystem::FlowParameters flowParams;
    flowParams.dt = dt;

    double intakeFlow;
    if (m_pipedRunner) {
        // The runner opens from the plenum and ends at the valve. The charge in it is the plenum's, but what the cylinder
        // pushed back into it lies at the valve and is drawn in first.
        GasPipe::End plenum;
        plenum.type = GasPipe::End::Type::Volume;
        plenum.volume = &intake->m_system;
        plenum.mix = intake->m_system.mix();
        GasPipe::End valve;
        valve.type = GasPipe::End::Type::Orifice;
        valve.volume = &m_system;
        valve.flowK = m_intakeFlowRate;
        valve.mix = (m_blownBack.moles > 0) ? m_blownBack.mix : plenum.mix;
        if (m_wavedRunner) m_runnerWave.prepare(dt, plenum, valve);
        else m_intakeRunner.prepare(dt, plenum, valve);
        intakeFlow = 0.0;
    }
    else {
        flowParams.k_flow = m_manifoldToRunnerFlowRate;
        flowParams.crossSectionArea_0 = intake->getPlenumCrossSectionArea();
        flowParams.crossSectionArea_1 = m_head->getIntakeRunnerCrossSectionArea();
        flowParams.direction_x = 1.0;
        flowParams.direction_y = 0.0;
        flowParams.system_0 = &intake->m_system;
        flowParams.system_1 = &m_intakeRunnerAndManifold;
        GasSystem::flow(flowParams);

        m_intakeRunnerAndManifold.dissipateExcessVelocity();

        flowParams.k_flow = m_intakeFlowRate;
        flowParams.crossSectionArea_0 = m_head->getIntakeRunnerCrossSectionArea();
        flowParams.crossSectionArea_1 = volume / cylinderHeight;
        flowParams.direction_x = 1.0;
        flowParams.direction_y = 0.0;
        flowParams.system_0 = &m_intakeRunnerAndManifold;
        flowParams.system_1 = &m_system;
        intakeFlow = GasSystem::flow(flowParams);

        m_intakeRunnerAndManifold.dissipateExcessVelocity();
        m_system.dissipateExcessVelocity();
    }

    m_pendingVolume = volume;
    m_pendingIntakeFlow = intakeFlow;
    if (m_pipedPrimary) {
        // The valve opens from the cylinder into the primary, which ends in the collector. Gas pushed back
        // into the cylinder is burnt gas.
        GasPipe::End valve;
        valve.type = GasPipe::End::Type::Orifice;
        valve.volume = &m_system;
        valve.flowK = m_exhaustFlowRate;
        GasPipe::End collector;
        collector.type = GasPipe::End::Type::Volume;
        collector.volume = exhaust->getSystem();
        if (m_wavedPrimary) m_primaryWave.prepare(dt, valve, collector);
        else m_primary.prepare(dt, valve, collector);
        return;
    }

    flowParams.k_flow = m_exhaustFlowRate;
    flowParams.crossSectionArea_0 = volume / cylinderHeight;
    flowParams.crossSectionArea_1 = m_head->getExhaustRunnerCrossSectionArea();
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.system_0 = &m_system;
    flowParams.system_1 = &m_exhaustRunnerAndPrimary;
    const double exhaustFlow = GasSystem::flow(flowParams);

    m_system.dissipateExcessVelocity();
    m_exhaustRunnerAndPrimary.dissipateExcessVelocity();

    flowParams.k_flow = m_primaryToCollectorFlowRate;
    flowParams.crossSectionArea_0 = m_head->getExhaustRunnerCrossSectionArea();
    flowParams.crossSectionArea_1 = exhaust->getCollectorCrossSectionArea();
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.system_0 = &m_exhaustRunnerAndPrimary;
    flowParams.system_1 = exhaust->getSystem();
    const double collectorFlow = GasSystem::flow(flowParams);
    m_lastTimestepCollectorFlow += collectorFlow;

    const double exhaustHeatTransfer = m_engine->getExhaustHeatTransfer();
    m_exhaustHeatFlow += 0.5 * (std::abs(exhaustFlow) + std::abs(collectorFlow));
    if (exhaustHeatTransfer > 0 && ++m_exhaustHeatStep >= wall_heat::PipeStepInterval) {
        const double stepTime = dt * m_exhaustHeatStep;
        const double molarRate = m_exhaustHeatFlow / stepTime;
        m_exhaustHeatStep = 0;
        m_exhaustHeatFlow = 0;
        const double h = exhaustHeatTransfer * wall_heat::pipe(
            &m_exhaustRunnerAndPrimary,
            molarRate,
            m_head->getExhaustRunnerCrossSectionArea(),
            m_exhaustRunnerDiameter);
        wall_heat::exchange(
            &m_exhaustRunnerAndPrimary,
            h,
            constants::pi * m_exhaustRunnerDiameter * m_exhaustRunnerLength,
            m_engine->getExhaustWallTemperature(),
            stepTime);
    }

    m_pendingExhaustFlow = exhaustFlow;
}

void CombustionChamber::addPipes(std::vector<GasPipe *> &pipes) {
    if (m_pipedRunner && !m_wavedRunner) pipes.push_back(&m_intakeRunner);
    if (m_pipedPrimary && !m_wavedPrimary) pipes.push_back(&m_primary);
}

void CombustionChamber::addWaveguides(WaveguideBank &bank) {
    if (m_wavedRunner) bank.add(&m_runnerWave);
    if (m_wavedPrimary) bank.add(&m_primaryWave);
}

void CombustionChamber::endFlow(double dt) {
    double intakeFlow = m_pendingIntakeFlow, exhaustFlow = m_pendingExhaustFlow;
    if (m_wavedRunner) {
        m_runnerWave.finish();
        intakeFlow = m_runnerWave.endMass() / GasPipe::molarMass();
        m_blownBack.count(intakeFlow, m_system.mix(), m_runnerWave.totalMass() / GasPipe::molarMass());
        m_system.dissipateExcessVelocity();
    }
    else if (m_pipedRunner) {
        m_intakeRunner.finish();
        intakeFlow = m_intakeRunner.endMass() / GasPipe::molarMass();
        m_blownBack.count(intakeFlow, m_system.mix(), m_intakeRunner.totalMass() / GasPipe::molarMass());
        m_system.dissipateExcessVelocity();
    }
    if (m_pipedPrimary) {
        if (m_wavedPrimary) m_primaryWave.finish();
        else m_primary.finish();
        exhaustFlow = -(m_wavedPrimary ? m_primaryWave.startMass() : m_primary.startMass()) / GasPipe::molarMass();
        const double collectorFlow = (m_wavedPrimary ? m_primaryWave.endMass() : m_primary.endMass()) / GasPipe::molarMass();
        m_lastTimestepCollectorFlow += collectorFlow;
        m_system.dissipateExcessVelocity();
    }
    finishFlow(dt, intakeFlow, exhaustFlow, m_pendingVolume);
}

void CombustionChamber::BlownBack::count(double flow, const GasSystem::Mix &cylinder, double room) {
    if (flow >= 0) {
        // The step that draws in the last of it takes a little more of its mix.
        moles = std::max(moles - flow, 0.0);
        return;
    }
    const double share = moles / (moles - flow);
    moles -= flow;
    mix.p_fuel = cylinder.p_fuel + share * (mix.p_fuel - cylinder.p_fuel);
    mix.p_inert = cylinder.p_inert + share * (mix.p_inert - cylinder.p_inert);
    mix.p_o2 = cylinder.p_o2 + share * (mix.p_o2 - cylinder.p_o2);
    // The rest has gone on into the plenum.
    moles = std::min(moles, std::max(room, 0.0));
}

// After the gas has moved: the flame, and what each step reports.
void CombustionChamber::finishFlow(double dt, double intakeFlow, double exhaustFlow, double volume) {
    m_intakeRunnerAndManifold.updateVelocity(dt, m_head->getIntake(m_piston->getCylinderIndex())->getVelocityDecay());
    m_system.updateVelocity(dt, 0.5);
    if (!m_pipedPrimary) {
        m_exhaustRunnerAndPrimary.updateVelocity(dt, m_head->getExhaustSystem(m_piston->getCylinderIndex())->getVelocityDecay());
    }

    if (std::abs(intakeFlow) > 1E-9 && m_lit) {
        m_lit = false;
    }

    m_exhaustFlow = exhaustFlow;
    m_lastTimestepTotalExhaustFlow += exhaustFlow;
    m_lastTimestepTotalIntakeFlow += intakeFlow;

    if (m_lit) {
        CylinderBank *bank = m_head->getCylinderBank();
        const double totalTravel_x = bank->getBore() / 2;
        const double totalTravel_y = volume / bank->boreSurfaceArea();
        const double expansion = volume / m_flameEvent.lastVolume;
        const double lastTravel_x = m_flameEvent.travel_x;
        const double lastTravel_y = m_flameEvent.travel_y * expansion;

        // The unburned mixture ahead of the flame, compressed without loss since the spark,
        // sets how fast the flame eats into it.
        const double gamma = m_system.heatCapacityRatio();
        const double P = m_system.pressure();
        const double T_unburned = m_flameEvent.ignitionTemperature
            * std::pow(std::fmax(P, 1.0) / m_flameEvent.ignitionPressure, (gamma - 1) / gamma);
        const double burningVelocity = m_fuel->flameSpeed(
            m_flameEvent.turbulence,
            m_flameEvent.afr,
            T_unburned,
            P,
            calculateFiringPressure(),
            units::pressure(160, units::psi));
        m_flameEvent.flameSpeed = burningVelocity;

        // Burnt gas takes up several times the room the mixture did (densityRatio), so the
        // flame front, which bounds the burnt gas, is pushed out faster than it burns: up to
        // densityRatio times while most of the chamber is still unburned. The heat capacity
        // here is that of hot combustion products, about 4.5 R per mole.
        const double densityRatio = std::clamp(
            1.0 + m_flameEvent.heatPerMol / (4.5 * constants::R * T_unburned), 1.0, 8.0);
        const double burnedVolumeShare = clamp(
            (lastTravel_x * lastTravel_x * constants::pi * lastTravel_y) / volume);
        const double flameSpeed =
            burningVelocity * (1.0 + (densityRatio - 1.0) * (1.0 - burnedVolumeShare));

        m_flameEvent.travel_x =
            std::fmin(lastTravel_x + dt * flameSpeed, totalTravel_x);
        m_flameEvent.travel_y =
            std::fmin(lastTravel_y + dt * flameSpeed, totalTravel_y);

        if (lastTravel_x < m_flameEvent.travel_x || lastTravel_y < m_flameEvent.travel_y) {
            const double burnedVolume =
                m_flameEvent.travel_x * m_flameEvent.travel_x
                * constants::pi * m_flameEvent.travel_y;
            const double prevBurnedVolume =
                lastTravel_x * lastTravel_x * constants::pi * lastTravel_y;
            const double litVolume = burnedVolume - prevBurnedVolume;

            // The share burnt by mass, from the share of the chamber the burnt gas fills.
            const double y_b = clamp(burnedVolume / volume);
            const double massBurned = y_b / (densityRatio - y_b * (densityRatio - 1.0));
            const double n =
                std::fmax(massBurned - m_flameEvent.massBurned, 0.0) * m_flameEvent.total_n;
            m_flameEvent.massBurned = std::fmax(massBurned, m_flameEvent.massBurned);

            const double fuelBurned =
                m_system.react(n * m_flameEvent.efficiency, m_flameEvent.globalMix);
            const double massFuelBurned = fuelBurned * m_fuel->getMolecularMass();
            m_system.changeEnergy(
                massFuelBurned * m_fuel->getEnergyDensity());

            m_flameEvent.lit_n += n;
            m_flameEvent.percentageLit += litVolume / volume;

            m_nBurntFuel += massFuelBurned;
        }
        else {
            m_lit = false;
        }

        m_flameEvent.lastVolume = volume;
    }
}

double CombustionChamber::lastEventAfr() const {
    const double totalFuel = m_flameEvent.globalMix.p_fuel * m_flameEvent.total_n;
    const double totalOxygen = m_flameEvent.globalMix.p_o2 * m_flameEvent.total_n;
    const double totalInert = m_flameEvent.globalMix.p_inert * m_flameEvent.total_n;

    constexpr double octaneMolarMass = units::mass(114.23, units::g);
    constexpr double oxygenMolarMass = units::mass(31.9988, units::g);
    constexpr double nitrogenMolarMass = units::mass(28.014, units::g);

    if (totalFuel == 0) return 0;
    else {
        return
            (oxygenMolarMass * totalOxygen + totalInert * nitrogenMolarMass)
            / (totalFuel * octaneMolarMass);
    }
}

double CombustionChamber::calculateFrictionForce(double v_s) const {
    const double cylinderWallForce = m_piston->calculateCylinderWallForce();

    const double F_coul = m_frictionModel.frictionCoeff * cylinderWallForce;
    const double v_st = m_frictionModel.breakawayFrictionVelocity * constants::root_2;
    const double v_coul = m_frictionModel.breakawayFrictionVelocity / 10;
    const double F_brk = m_frictionModel.breakawayFriction;
    const double v = std::abs(v_s);

    const double F_0 = constants::root_2 * constants::e * (F_brk - F_coul);
    const double F_1 = v / v_st;
    const double F_2 = std::exp(-F_1 * F_1) * F_1;
    const double F_3 = F_coul * std::tanh(v / v_coul);
    const double F_4 = m_frictionModel.viscousFrictionCoefficient * v;

    return F_0 * F_2 + F_3 + F_4;
}

void CombustionChamber::updateCycleStates() {
    double crankAngle = m_engine->getOutputCrankshaft()->getCycleAngle();
    if (std::isnan(crankAngle) || std::isinf(crankAngle)) {
        crankAngle = 0.0;
    }

    const int i = (int)std::round((crankAngle / (4 * constants::pi)) * (StateSamples - 1.0));

    const double speed = std::abs(pistonSpeed());
    m_pistonSpeedSum += speed - m_pistonSpeed[i];
    m_pistonSpeed[i] = speed;
    m_pressure[i] = m_system.pressure();
}

void CombustionChamber::apply(atg_scs::SystemState *system) {
    CylinderBank *bank = m_head->getCylinderBank();
    const double area = (bank->getBore() * bank->getBore() / 4.0) * constants::pi;
    const double v_x = system->v_x[m_piston->m_body.index];
    const double v_y = system->v_y[m_piston->m_body.index];

    const double v_s =
        v_x * bank->getDx() + v_y * bank->getDy();

    const double pressureDifferential = m_system.pressure() - m_crankcasePressure;
    const double force = -area * pressureDifferential;

    if (std::isnan(force) || std::isinf(force)) {
        assert(false);
    }

    constexpr double limit = 1E-3;
    const double abs_v_s = std::fmin(std::abs(v_s), limit);
    const double attenuation = abs_v_s / limit;

    const double F = calculateFrictionForce(v_s) * attenuation;
    const double F_fric = (v_s > 0)
        ? -F
        : F;

    system->applyForce(
        0.0,
        0.0,
        (force + F_fric) * bank->getDx(),
        (force + F_fric) * bank->getDy(),
        m_piston->m_body.index);
}

double CombustionChamber::getFrictionForce() const {
    CylinderBank *bank = m_head->getCylinderBank();
    const double v_x = m_piston->m_body.v_x;
    const double v_y = m_piston->m_body.v_y;

    const double v_s =
        v_x * bank->getDx() + v_y * bank->getDy();

    return calculateFrictionForce(v_s);
}
