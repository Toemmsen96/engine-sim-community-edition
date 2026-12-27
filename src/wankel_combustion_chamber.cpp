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
    m_trailingPlugAngle = 0;
    m_trailingPlugDelay = -1;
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
    m_trailingPlugAngle = params.trailingPlugAngle;
    m_trailingPlugDelay = params.trailingPlugDelay;
    m_random.seed(0x9e3779b9u + 7919u * static_cast<unsigned int>(params.index));

    for (int i = 0; i < 3; ++i) {
        m_chambers[i].initialize(
            params.startingPressure,
            std::fmax(m_rotor->getChamberVolume(i), 1e-7),
            params.startingTemperature);
        m_chambers[i].setGeometry(0.5, 0.5, 1.0, 0.0);
    }

    initializePipes();
    findIntakeTdc();

    m_flankSpeed = new double[StateSamples]();
    m_flankSpeedSum = 0;
}

void WankelCombustionChamber::initializePipes() {
    // How much of the way from the chamber to the runner's end the port takes: what stands in it joins the chambers
    // that it is open to.
    constexpr double PortLength = units::distance(3.0, units::cm);

    const double atmosphere = units::pressure(1.0, units::atm);
    const auto setUp = [&](RunnerPipe &pipe, GasSystem &gas, PipeModel model, double length, double area, double wall, bool intake) {
        double inPort = length;
        if (model != PipeModel::Lumped) {
            inPort = std::min(PortLength, 0.5 * length);
            pipe.initialize(model, length - inPort, area, wall, intake);
        }
        else {
            pipe.initialize(model, 0, area, wall, intake);
        }
        gas.initialize(atmosphere, area * inPort, units::celcius(25.0));
        gas.setGeometry(inPort, std::sqrt(area), 1.0, 0.0);
    };

    setUp(m_intakePipe, m_intakeRunner, m_intake->getPipeModel(), m_intake->getRunnerLength(),
        m_intakeRunnerCrossSectionArea, units::celcius(60.0), true);
    m_exhaustRunnerLength = m_exhaust->getPrimaryTubeLength() + m_primaryLength;
    m_exhaustRunnerDiameter = std::sqrt(4 * m_exhaustCrossSectionArea / constants::pi);
    setUp(m_exhaustPipe, m_exhaustRunner, m_exhaust->getPipeModel(), m_exhaustRunnerLength,
        m_exhaustCrossSectionArea, 700.0, false);
}

// Each chamber is smallest twice in its cycle: once facing the spark plug, where it fires, and once at the other side
// of the housing, between the exhaust and the intake.
void WankelCombustionChamber::findIntakeTdc() {
    Crankshaft *crankshaft = m_rotor->getCrankshaft();
    const double shaftAngle = crankshaft->m_body.theta, rotorAngle = m_rotor->m_body.theta;
    const double x = m_rotor->m_body.p_x, y = m_rotor->m_body.p_y;

    double least = 1e9;
    constexpr int Samples = 1080;
    for (int i = 0; i < Samples; ++i) {
        crankshaft->m_body.theta = -i * crankshaft->getCycleLength() / Samples + crankshaft->getTdc();
        m_rotor->m_body.theta = m_rotor->getAngle();
        crankshaft->getRodJournalPositionGlobal(m_rotor->getRodJournal(), &m_rotor->m_body.p_x, &m_rotor->m_body.p_y);

        double apex[3];
        getApexAngles(apex);
        const double span = positiveAngularDistance(apex[0], apex[1]);
        if (positiveAngularDistance(apex[0], m_sparkPlugAngle) <= span) continue;

        const double volume = m_rotor->getChamberVolume(0);
        if (volume < least) {
            least = volume;
            m_intakeTdc = crankshaft->getCycleAngle();
        }
    }

    crankshaft->m_body.theta = shaftAngle;
    m_rotor->m_body.theta = rotorAngle;
    m_rotor->m_body.p_x = x;
    m_rotor->m_body.p_y = y;
}

// Where along the chamber a plug faces it: 0 at its first apex, 1 at the next.
double WankelCombustionChamber::plugPosition(const double *apex, int chamber, double plugAngle) const {
    const double span = positiveAngularDistance(apex[chamber], apex[(chamber + 1) % 3]);
    const double at = positiveAngularDistance(apex[chamber], plugAngle);
    // Just outside the chamber on either side counts as at its end.
    return (at <= span) ? at / span : (at - span < 2 * constants::pi - at) ? 1.0 : 0.0;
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
        * ((1 - randomness) + randomness * m_uniform(m_random));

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
    flame.plug[0] = plugPosition(apex, c, m_sparkPlugAngle);
    flame.reach[0] = flame.reach[1] = 0;
    flame.plugLit[0] = true;
    flame.plugLit[1] = false;
    flame.untilTrailing = m_trailingPlugDelay;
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
    // The flame runs both ways along the chamber from each plug, as it does across.
    const double along = flankArea / depth;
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

    if (m_trailingPlugDelay >= 0 && !flame.plugLit[1]) {
        flame.untilTrailing -= std::abs(m_rotor->getCrankshaft()->m_body.v_theta) * dt;
        if (flame.untilTrailing <= 0) {
            double apex[3];
            getApexAngles(apex);
            flame.plug[1] = plugPosition(apex, chamber, m_trailingPlugAngle);
            flame.plugLit[1] = true;
        }
    }
    double from[2] = { 0, 0 }, to[2] = { 0, 0 };
    for (int i = 0; i < 2; ++i) {
        if (!flame.plugLit[i]) continue;
        flame.reach[i] += step / along;
        from[i] = std::fmax(flame.plug[i] - flame.reach[i], 0.0);
        to[i] = std::fmin(flame.plug[i] + flame.reach[i], 1.0);
    }
    const double both = std::fmax(std::fmin(to[0], to[1]) - std::fmax(from[0], from[1]), 0.0);
    flame.along = std::fmin((to[0] - from[0]) + (to[1] - from[1]) - both, 1.0);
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
    beginFlow(dt);
    if (m_intakePipe.isPiped()) m_intakePipe.runAlone();
    if (m_exhaustPipe.isPiped()) m_exhaustPipe.runAlone();
    endFlow(dt);
}

void WankelCombustionChamber::beginFlow(double dt) {
    if (m_intakePipe.isPiped()) {
        // From the plenum to the port. The charge in it is the plenum's, but what a chamber pushed back into it lies at
        // the port and is drawn in first.
        GasPipe::End plenum;
        plenum.type = GasPipe::End::Type::Volume;
        plenum.volume = &m_intake->m_system;
        plenum.mix = m_intake->m_system.mix();
        GasPipe::End port;
        port.type = GasPipe::End::Type::Volume;
        port.volume = &m_intakeRunner;
        port.mix = (m_blownBack.moles > 0) ? m_blownBack.mix : plenum.mix;
        m_intakePipe.prepare(dt, plenum, port);
    }
    else {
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
    }

    if (m_exhaustPipe.isPiped()) {
        GasPipe::End port;
        port.type = GasPipe::End::Type::Volume;
        port.volume = &m_exhaustRunner;
        GasPipe::End collector;
        collector.type = GasPipe::End::Type::Volume;
        collector.volume = m_exhaust->getSystem();
        m_exhaustPipe.prepare(dt, port, collector);
    }
}

void WankelCombustionChamber::endFlow(double dt) {
    if (m_intakePipe.isPiped()) {
        m_intakePipe.finish();
        m_blownBack.count(m_intakePipe.outOfEnd(), m_intakeRunner.mix(), m_intakePipe.moles());
        m_intakeRunner.dissipateExcessVelocity();
    }
    if (m_exhaustPipe.isPiped()) {
        m_exhaustPipe.finish();
        m_lastTimestepCollectorFlow += m_exhaustPipe.outOfEnd();
        m_exhaustRunner.dissipateExcessVelocity();
    }

    portFlow(dt);

    if (!m_exhaustPipe.isPiped()) {
        GasSystem::FlowParameters flowParams;
        flowParams.dt = dt;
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
        m_exhaustHeatFlow += 0.5 * (std::abs(m_portExhaustFlow) + std::abs(collectorFlow));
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
    }

    m_intakeRunner.updateVelocity(dt, m_intake->getVelocityDecay());
    m_exhaustRunner.updateVelocity(dt, m_exhaust->getVelocityDecay());
    for (int i = 0; i < 3; ++i) {
        m_chambers[i].updateVelocity(dt, 0.5);
        m_chambers[i].dissipateExcessVelocity();
    }

    loseHeat(dt);
}

// Through the ports, and past the apex seals.
void WankelCombustionChamber::portFlow(double dt) {
    GasSystem::FlowParameters flowParams;
    flowParams.dt = dt;

    double apex[3];
    getApexAngles(apex);
    const double cycle = m_rotor->getCrankshaft()->getCycleLength();
    const double cycleAngle = m_rotor->getCrankshaft()->getCycleAngle();

    m_portExhaustFlow = 0;
    for (int i = 0; i < 3; ++i) {
        const double a0 = apex[i], a1 = apex[(i + 1) % 3];
        const double span = positiveAngularDistance(a0, a1);

        for (int j = 0; j < m_housing->getPortCount(); ++j) {
            const WankelPeripheralPort *port = m_housing->getPort(j);
            if (port->isSide()) {
                flowParams.k_flow = port->sideFlowRate(positiveMod(cycleAngle - m_intakeTdc - i * 2 * constants::pi, cycle));
                m_rotor->getFlankNormal(i, &flowParams.direction_x, &flowParams.direction_y);
            }
            else {
                const double overlap = angularOverlap(a0, a1, port->getStartAngle(), port->getEndAngle());
                flowParams.k_flow = (overlap == 0) ? 0 : port->getFlowRate()->sampleLinear(overlap / span);
                port->getDirection(&flowParams.direction_x, &flowParams.direction_y);
            }
            if (flowParams.k_flow <= 0) continue;

            const bool exhaust = port->getRunner() == &m_exhaustRunner;
            flowParams.crossSectionArea_0 = m_rotor->getFlankArea();
            flowParams.crossSectionArea_1 = exhaust ? m_exhaustCrossSectionArea : m_intakeRunnerCrossSectionArea;
            flowParams.system_0 = &m_chambers[i];
            flowParams.system_1 = port->getRunner();

            const double flow = GasSystem::flow(flowParams);
            m_chambers[i].dissipateExcessVelocity();
            port->getRunner()->dissipateExcessVelocity();
            if (exhaust) {
                m_lastTimestepExhaustFlow[i] += flow;
                m_portExhaustFlow += flow;
            }
            else {
                m_lastTimestepIntakeFlow[i] -= flow;
            }
        }
    }

    // The apex seals leak from each chamber into the next.
    const double leakage = m_engine->getApexSealLeakage();
    if (leakage <= 0) return;
    for (int i = 0; i < 3; ++i) {
        flowParams.k_flow = leakage;
        flowParams.direction_x = 1.0;
        flowParams.direction_y = 0.0;
        flowParams.crossSectionArea_0 = flowParams.crossSectionArea_1 = m_rotor->getFlankArea();
        flowParams.system_0 = &m_chambers[i];
        flowParams.system_1 = &m_chambers[(i + 1) % 3];
        GasSystem::flow(flowParams);
    }
}

// Heat lost to the housing and the rotor's faces.
void WankelCombustionChamber::loseHeat(double dt) {
    const double T_block = m_engine->getBlockTemperature();
    const double heatTransfer = m_engine->getCylinderHeatTransfer();
    for (int i = 0; i < 3; ++i) {
        // Woschni's correlation, as in a cylinder: the rotor's width for the bore, and the speed of its centre, which
        // sweeps the gas along as a piston would.
        const double h = (heatTransfer > 0)
            ? heatTransfer * wall_heat::woschni(
                m_rotor->getDepth(), m_chambers[i].pressure(), m_chambers[i].temperature(), m_flankSpeedSum / StateSamples)
            : m_engine->getHeatTransferCoefficient();
        wall_heat::exchange(&m_chambers[i], h, m_rotor->getChamberPerimeter(i), T_block, dt);
    }
}
