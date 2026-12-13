#include "../include/wankel_combustion_chamber.h"

#include "../include/wankel_engine.h"
#include "../include/wankel_rotor.h"
#include "../include/wankel_rotor_housing.h"
#include "../include/constants.h"
#include "../include/units.h"
#include "../include/utilities.h"
#include "../include/wall_heat.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

WankelCombustionChamber::WankelCombustionChamber() {
    m_engine = nullptr;
    m_intake = nullptr;
    m_exhaust = nullptr;
    m_fuel = nullptr;
    m_rotor = nullptr;
    m_housing = nullptr;

    for (int i = 0; i < 3; ++i) {
        m_lastTimestepExhaustFlow[i] = 0;
        m_lastTimestepIntakeFlow[i] = 0;
        m_lit[i] = false;
    }
    m_lastTimestepCollectorFlow = 0;

    m_intakeRunnerCrossSectionArea = 0;
    m_exhaustCrossSectionArea = 0;
    m_exhaustRunnerLength = 0;
    m_exhaustRunnerDiameter = 0;
    m_exhaustHeatStep = 0;
    m_exhaustHeatFlow = 0;
    m_primaryLength = 0;
    m_soundAttenuation = 1.0;
    m_sparkPlugAngle = 0;
    m_nBurntFuel = 0;

    m_flankSpeed = nullptr;
    m_flankSpeedSum = 0;
}

WankelCombustionChamber::~WankelCombustionChamber() {
    /* void */
}

void WankelCombustionChamber::initialize(const Parameters &params) {
    m_intake = params.intake;
    m_rotor = params.rotor;
    m_housing = params.housing;
    m_exhaust = params.exhaust;
    m_fuel = params.fuel;
    m_engine = params.engine;
    m_intakeRunnerCrossSectionArea = params.intakeRunnerCrossSectionArea;
    m_exhaustCrossSectionArea = params.exhaustCrossSectionArea;
    m_primaryLength = params.primaryLength;
    m_soundAttenuation = params.soundAttenuation;
    m_sparkPlugAngle = params.sparkPlugAngle;
    m_random.seed(0x9e3779b9u + 7919u * static_cast<unsigned int>(params.index));

    for (int i = 0; i < 3; ++i) {
        m_chambers[i].initialize(
            params.startingPressure,
            std::fmax(m_rotor->getChamberVolume(i), 1e-7),
            params.startingTemperature);
        m_chambers[i].setGeometry(0.5, 0.5, 1.0, 0.0);
    }

    const double runnerLength = m_intake->getRunnerLength();
    m_intakeRunner.initialize(
        units::pressure(1.0, units::atm),
        m_intakeRunnerCrossSectionArea * runnerLength,
        units::celcius(25.0));
    m_intakeRunner.setGeometry(runnerLength, std::sqrt(m_intakeRunnerCrossSectionArea), 1.0, 0.0);

    m_exhaustRunnerLength = m_exhaust->getPrimaryTubeLength() + m_primaryLength;
    m_exhaustRunnerDiameter = std::sqrt(4 * m_exhaustCrossSectionArea / constants::pi);
    m_exhaustRunner.initialize(
        units::pressure(1.0, units::atm),
        m_exhaustCrossSectionArea * m_exhaustRunnerLength,
        units::celcius(25.0));
    m_exhaustRunner.setGeometry(m_exhaustRunnerLength, std::sqrt(m_exhaustCrossSectionArea), 1.0, 0.0);

    m_flankSpeed = new double[StateSamples]();
    m_flankSpeedSum = 0;
}

void WankelCombustionChamber::destroy() {
    delete[] m_flankSpeed;
    m_flankSpeed = nullptr;
}

void WankelCombustionChamber::apply(atg_scs::SystemState *system) {
    // The gas presses on each flank; an even pressure all round cancels.
    double f_x = 0, f_y = 0;
    for (int i = 0; i < 3; ++i) {
        double n_x, n_y;
        m_rotor->getFlankNormal(i, &n_x, &n_y);

        const double P = m_chambers[i].pressure();
        f_x -= P * n_x * m_rotor->getFlankArea();
        f_y -= P * n_y * m_rotor->getFlankArea();
    }

    system->applyForce(0.0, 0.0, f_x, f_y, m_rotor->m_body.index);
}

void WankelCombustionChamber::getApexAngles(double *angles) const {
    double x[3], y[3], h_x, h_y;
    m_rotor->getApexPositions(x, y);
    m_rotor->getHousingCenter(&h_x, &h_y);

    for (int i = 0; i < 3; ++i) {
        angles[i] = vectorAngle(x[i] - h_x, y[i] - h_y);
    }
}

void WankelCombustionChamber::resetLastTimestepExhaustFlow() {
    for (int i = 0; i < 3; ++i) m_lastTimestepExhaustFlow[i] = 0;
    m_lastTimestepCollectorFlow = 0;
}

void WankelCombustionChamber::resetLastTimestepIntakeFlow() {
    for (int i = 0; i < 3; ++i) m_lastTimestepIntakeFlow[i] = 0;
}

double WankelCombustionChamber::getLastTimestepTotalExhaustFlow() const {
    return m_lastTimestepExhaustFlow[0] + m_lastTimestepExhaustFlow[1] + m_lastTimestepExhaustFlow[2];
}

// Fires whichever chamber faces the spark plug.
void WankelCombustionChamber::ignite() {
    double apex[3];
    getApexAngles(apex);

    int c = -1;
    for (int i = 0; i < 3; ++i) {
        if (positiveAngularDistance(apex[i], m_sparkPlugAngle) <= 2 * constants::pi / 3) {
            c = i;
            break;
        }
    }

    if (c == -1 || m_lit[c]) return;

    GasSystem &gas = m_chambers[c];
    const GasSystem::Mix mix = gas.mix();
    if (mix.p_fuel == 0) return;

    const double afr = mix.p_o2 / mix.p_fuel;
    const double equivalenceRatio = afr / m_fuel->getMolecularAfr();
    if (equivalenceRatio < 0.5 || equivalenceRatio > 1.9) return;

    const double idealInert = mix.p_o2 / 0.7;
    const double dilution = (mix.p_inert / idealInert) - 1;

    // The rotor sweeps the charge along the chamber, which stirs it as a piston's motion does.
    const double meanFlankSpeed = m_flankSpeedSum / StateSamples;
    const double variation = m_engine->getCombustionVariation();
    const double turbulence =
        meanFlankSpeed * ((variation > 0) ? std::exp(variation * m_normal(m_random)) : 1.0);

    const double randomness = m_fuel->getBurningEfficiencyRandomness();
    const double mixingFactor =
        1.0 - (
            clamp(turbulence / m_fuel->getMaxTurbulenceEffect())
            * clamp(1 - dilution / m_fuel->getMaxDilutionEffect()));
    const double rand_s =
        m_fuel->getLowEfficiencyAttenuation()
        * ((1 - randomness) + randomness * ((double)rand() / RAND_MAX));

    FlameEvent &flame = m_flameEvents[c];
    flame.total_n = gas.n();
    flame.globalMix = mix;
    flame.efficiency = (mixingFactor * rand_s + (1 - mixingFactor)) * m_fuel->getMaxBurningEfficiency();
    flame.turbulence = turbulence;
    flame.afr = afr;
    flame.ignitionTemperature = gas.temperature();
    flame.ignitionPressure = gas.pressure();
    flame.heatPerMol =
        std::fmin(mix.p_fuel, mix.p_o2 / m_fuel->getMolecularAfr())
        * m_fuel->getMolecularMass() * m_fuel->getEnergyDensity() * flame.efficiency;
    flame.along = flame.across = flame.deep = 0;
    flame.massBurned = 0;
    m_lit[c] = true;
}

void WankelCombustionChamber::update(double dt) {
    Crankshaft *crankshaft = m_rotor->getCrankshaft();
    double cycleAngle = crankshaft->getCycleAngle();
    if (!std::isfinite(cycleAngle)) cycleAngle = 0;

    const int sample = std::clamp(
        (int)std::round((cycleAngle / crankshaft->getCycleLength()) * (StateSamples - 1.0)),
        0, StateSamples - 1);
    const double speed = std::hypot(m_rotor->m_body.v_x, m_rotor->m_body.v_y);
    m_flankSpeedSum += speed - m_flankSpeed[sample];
    m_flankSpeed[sample] = speed;

    const double flankArea = m_rotor->getFlankArea();
    const double depth = m_rotor->getDepth();
    for (int i = 0; i < 3; ++i) {
        GasSystem &gas = m_chambers[i];
        const double volume = m_rotor->getChamberVolume(i);
        if (volume > 0) gas.setVolume(volume);

        double n_x, n_y;
        m_rotor->getFlankNormal(i, &n_x, &n_y);
        gas.setGeometry(flankArea, depth, n_y, -n_x);

        if (m_lit[i]) burn(i, dt);
    }
}

// The flame spreads from the plug along the chamber, across the rotor's width and down to the
// flank, as in this fork's cylinders: at the speed the compressed mixture burns, pushed on by the
// burnt gas expanding behind it.
void WankelCombustionChamber::burn(int chamber, double dt) {
    GasSystem &gas = m_chambers[chamber];
    FlameEvent &flame = m_flameEvents[chamber];

    const double volume = gas.volume();
    const double flankArea = m_rotor->getFlankArea();
    const double depth = m_rotor->getDepth();
    // The plug sits partway along the chamber, so the flame runs both ways, as it does across.
    const double along = 0.5 * flankArea / depth;
    const double across = 0.5 * depth;
    const double deep = volume / flankArea;

    const double gamma = gas.heatCapacityRatio();
    const double P = gas.pressure();
    const double T_unburned = flame.ignitionTemperature
        * std::pow(std::fmax(P, 1.0) / flame.ignitionPressure, (gamma - 1) / gamma);
    const double burningVelocity = m_fuel->flameSpeed(
        flame.turbulence, flame.afr, T_unburned, P, 0.0, units::pressure(160, units::psi));

    const double densityRatio = std::clamp(
        1.0 + flame.heatPerMol / (4.5 * constants::R * T_unburned), 1.0, 8.0);
    const double burnedVolumeShare = flame.along * flame.across * flame.deep;
    const double flameSpeed =
        burningVelocity * (1.0 + (densityRatio - 1.0) * (1.0 - burnedVolumeShare));
    const double step = dt * flameSpeed;

    flame.along = std::fmin(flame.along + step / along, 1.0);
    flame.across = std::fmin(flame.across + step / across, 1.0);
    flame.deep = std::fmin(flame.deep + step / std::fmax(deep, 1e-4), 1.0);
    const double y_b = flame.along * flame.across * flame.deep;

    // The share burnt by mass, from the share of the chamber the burnt gas fills.
    const double massBurned = y_b / (densityRatio - y_b * (densityRatio - 1.0));
    const double n = std::fmax(massBurned - flame.massBurned, 0.0) * flame.total_n;
    flame.massBurned = std::fmax(massBurned, flame.massBurned);

    const double fuelBurned = gas.react(n * flame.efficiency, flame.globalMix);
    const double massFuelBurned = fuelBurned * m_fuel->getMolecularMass();
    gas.changeEnergy(massFuelBurned * m_fuel->getEnergyDensity());
    m_nBurntFuel += massFuelBurned;

    if (y_b >= 1.0) m_lit[chamber] = false;
}

void WankelCombustionChamber::flow(double dt) {
    GasSystem::FlowParameters flowParams;
    flowParams.dt = dt;
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;

    flowParams.k_flow = m_intake->getRunnerFlowRate();
    flowParams.crossSectionArea_0 = m_intake->getPlenumCrossSectionArea();
    flowParams.crossSectionArea_1 = m_intakeRunnerCrossSectionArea;
    flowParams.system_0 = &m_intake->m_system;
    flowParams.system_1 = &m_intakeRunner;
    GasSystem::flow(flowParams);
    m_intakeRunner.dissipateExcessVelocity();

    double apex[3];
    getApexAngles(apex);

    double exhaustFlow = 0;
    for (int i = 0; i < 3; ++i) {
        const double a0 = apex[i], a1 = apex[(i + 1) % 3];
        const double span = positiveAngularDistance(a0, a1);

        for (int j = 0; j < m_housing->getPortCount(); ++j) {
            const WankelPeripheralPort *port = m_housing->getPort(j);
            const double overlap = angularOverlap(a0, a1, port->getStartAngle(), port->getEndAngle());
            if (overlap == 0) continue;

            const bool exhaust = port->getRunner() == &m_exhaustRunner;
            port->getDirection(&flowParams.direction_x, &flowParams.direction_y);
            flowParams.k_flow = port->getFlowRate()->sampleLinear(overlap / span);
            flowParams.crossSectionArea_0 = m_rotor->getFlankArea();
            flowParams.crossSectionArea_1 = exhaust ? m_exhaustCrossSectionArea : m_intakeRunnerCrossSectionArea;
            flowParams.system_0 = &m_chambers[i];
            flowParams.system_1 = port->getRunner();

            const double flow = GasSystem::flow(flowParams);
            m_chambers[i].dissipateExcessVelocity();
            port->getRunner()->dissipateExcessVelocity();
            if (exhaust) {
                m_lastTimestepExhaustFlow[i] += flow;
                exhaustFlow += flow;
            }
            else {
                m_lastTimestepIntakeFlow[i] -= flow;
            }
        }
    }

    flowParams.k_flow = m_exhaust->getPrimaryFlowRate();
    flowParams.crossSectionArea_0 = m_exhaustCrossSectionArea;
    flowParams.crossSectionArea_1 = m_exhaust->getCollectorCrossSectionArea();
    flowParams.direction_x = 1.0;
    flowParams.direction_y = 0.0;
    flowParams.system_0 = &m_exhaustRunner;
    flowParams.system_1 = m_exhaust->getSystem();
    const double collectorFlow = GasSystem::flow(flowParams);
    m_lastTimestepCollectorFlow += collectorFlow;

    // Heat lost to the walls of the exhaust runner, as in the cylinders' runners.
    const double exhaustHeatTransfer = m_engine->getExhaustHeatTransfer();
    m_exhaustHeatFlow += 0.5 * (std::abs(exhaustFlow) + std::abs(collectorFlow));
    if (exhaustHeatTransfer > 0 && ++m_exhaustHeatStep >= wall_heat::PipeStepInterval) {
        const double stepTime = dt * m_exhaustHeatStep;
        const double molarRate = m_exhaustHeatFlow / stepTime;
        m_exhaustHeatStep = 0;
        m_exhaustHeatFlow = 0;
        const double h = exhaustHeatTransfer * wall_heat::pipe(
            &m_exhaustRunner, molarRate, m_exhaustCrossSectionArea, m_exhaustRunnerDiameter);
        wall_heat::exchange(
            &m_exhaustRunner,
            h,
            constants::pi * m_exhaustRunnerDiameter * m_exhaustRunnerLength,
            m_engine->getExhaustWallTemperature(),
            stepTime);
    }

    m_intakeRunner.updateVelocity(dt, m_intake->getVelocityDecay());
    m_exhaustRunner.updateVelocity(dt, m_exhaust->getVelocityDecay());
    for (int i = 0; i < 3; ++i) {
        m_chambers[i].updateVelocity(dt, 0.5);
        m_chambers[i].dissipateExcessVelocity();
    }

    // Heat lost to the housing and the rotor's faces.
    const double h = m_engine->getHeatTransferCoefficient();
    const double T_block = m_engine->getBlockTemperature();
    for (int i = 0; i < 3; ++i) {
        wall_heat::exchange(&m_chambers[i], h, m_rotor->getChamberPerimeter(i), T_block, dt);
    }
}
