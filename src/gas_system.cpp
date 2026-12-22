#include "../include/gas_system.h"

#include "../include/units.h"
#include "../include/utilities.h"

#include <cmath>
#include <cassert>

void GasSystem::setGeometry(double width, double height, double dx, double dy) {
    m_width = width;
    m_height = height;
    m_inverseWidth = 1 / width;
    m_inverseHeight = 1 / height;
    m_dx = dx;
    m_dy = dy;
}

void GasSystem::initialize(double P, double V, double T, const Mix &mix, int degreesOfFreedom) {
    m_degreesOfFreedom = degreesOfFreedom;
    m_state.n_mol = P * V / (constants::R * T);
    m_state.V = V;
    m_inverseVolume = (V != 0) ? 1 / V : 0;
    m_state.E_k = m_state.n_mol * internalEnergyPerMol(T);
    m_state.mix = mix;
    m_state.momentum[0] = m_state.momentum[1] = 0;

    m_chokedFlowLimit = chokedFlowLimit(degreesOfFreedom);
    m_chokedFlowFactorCached = chokedFlowRate(degreesOfFreedom);
}

void GasSystem::reset(double P, double T, const Mix &mix) {
    m_state.n_mol = P * volume() / (constants::R * T);
    m_state.E_k = m_state.n_mol * internalEnergyPerMol(T);
    m_state.mix = mix;
    m_state.momentum[0] = m_state.momentum[1] = 0;
}

void GasSystem::setVolume(double V) {
    return changeVolume(V - m_state.V);
}

void GasSystem::setN(double n) {
    m_state.E_k = kineticEnergy(n);
    m_state.n_mol = n;
}

void GasSystem::changeVolume(double dV) {
    const double W = -dV * pressure();

    m_state.V += dV;
    m_inverseVolume = (m_state.V != 0) ? 1 / m_state.V : 0;
    m_state.E_k += W;
}

void GasSystem::changePressure(double dP) {
    if (n() <= 0) return;
    const double T = (pressure() + dP) * volume() / (n() * constants::R);
    m_state.E_k = n() * internalEnergyPerMol(std::fmax(T, 0.0));
}

void GasSystem::changeTemperature(double dT) {
    changeTemperature(dT, n());
}

void GasSystem::changeEnergy(double dE) {
    m_state.E_k += dE;
}

void GasSystem::changeMix(const Mix &mix) {
    m_state.mix = mix;
}

void GasSystem::injectFuel(double n) {
    const double n_fuel = this->n_fuel() + n;
    const double p_fuel = n_fuel / this->n();
    m_state.mix.p_fuel = p_fuel;
}

void GasSystem::changeTemperature(double dT, double n) {
    const double T = temperature();
    m_state.E_k += n * (internalEnergyPerMol(std::fmax(T + dT, 0.0)) - internalEnergyPerMol(T));
}

double GasSystem::react(double n, const Mix &mix) {
    const double l_n_fuel = mix.p_fuel * n;
    const double l_n_o2 = mix.p_o2 * n;

    const double system_n_fuel = n_fuel();
    const double system_n_o2 = n_o2();
    const double system_n_inert = n_inert();
    const double system_n = this->n();

    // Assuming the following reaction:
    // 25[O2] + 2[C8H16] -> 16[CO2] + 18[H2O]
    constexpr double ideal_o2_ratio = 25.0 / 2;
    constexpr double ideal_fuel_ratio = 2.0 / 25;
    constexpr double output_input_ratio = (16.0 + 18.0) / (25 + 2);

    const double ideal_fuel_n = ideal_fuel_ratio * l_n_o2;
    const double ideal_o2_n = ideal_o2_ratio * l_n_fuel;
    
    const double a_n_fuel = std::fmin(
        std::fmin(system_n_fuel, l_n_fuel),
        ideal_fuel_n);
    const double a_n_o2 = std::fmin(
        std::fmin(system_n_o2, l_n_o2),
        ideal_o2_n);

    const double reactants_n = a_n_fuel + a_n_o2;
    const double products_n = output_input_ratio * reactants_n;
    const double dn = products_n - reactants_n;

    m_state.n_mol += dn;

    // Adjust mix
    const double new_system_n_fuel = system_n_fuel - a_n_fuel;
    const double new_system_n_o2 = system_n_o2 - a_n_o2;
    const double new_system_n_inert = system_n_inert + products_n;
    const double new_system_n = system_n + dn;

    if (new_system_n != 0) {
        m_state.mix.p_fuel = new_system_n_fuel / new_system_n;
        m_state.mix.p_inert = new_system_n_inert / new_system_n;
        m_state.mix.p_o2 = new_system_n_o2 / new_system_n;
    }
    else {
        m_state.mix.p_fuel = m_state.mix.p_inert = m_state.mix.p_o2 = 0;
    }

    return a_n_fuel;
}

double GasSystem::flowConstant(
    double targetFlowRate,
    double P,
    double pressureDrop,
    double T,
    double hcr)
{
    const double T_0 = T;
    const double p_0 = P, p_T = P - pressureDrop; // p_0 = upstream pressure

    const double chokedFlowLimit =
        std::pow((2.0 / (hcr + 1)), hcr / (hcr - 1));
    const double p_ratio = p_T / p_0;

    double flowRate = 0;
    if (p_ratio <= chokedFlowLimit) {
        // Choked flow
        flowRate = std::sqrt(hcr);
        flowRate *= std::pow(2 / (hcr + 1), (hcr + 1) / (2 * (hcr - 1)));
    }
    else {
        flowRate = (2 * hcr) / (hcr - 1);
        flowRate *= (1 - std::pow(p_ratio, (hcr - 1) / hcr));
        flowRate = std::sqrt(flowRate);
        flowRate *= std::pow(p_ratio, 1 / hcr);
    }

    flowRate *= p_0 / std::sqrt(constants::R * T_0);

    return targetFlowRate / flowRate;
}

double GasSystem::k_28inH2O(double flowRateScfm) {
    return flowConstant(
        units::flow(flowRateScfm, units::scfm),
        units::pressure(1.0, units::atm),
        units::pressure(28.0, units::inH2O),
        units::celcius(25),
        heatCapacityRatio(5)
    );
}

double GasSystem::k_carb(double flowRateScfm) {
    return flowConstant(
        units::flow(flowRateScfm, units::scfm),
        units::pressure(1.0, units::atm),
        units::pressure(1.5, units::inHg),
        units::celcius(25),
        heatCapacityRatio(5)
    );
}

double GasSystem::flowRate(
    double k_flow,
    double P0,
    double P1,
    double T0,
    double T1,
    double hcr,
    double chokedFlowLimit,
    double chokedFlowRateCached)
{
    if (k_flow == 0) return 0;

    double direction;
    double T_0;
    double p_0, p_T; // p_0 = upstream pressure
    if (P0 > P1) {
        direction = 1.0;
        T_0 = T0;
        p_0 = P0;
        p_T = P1;
    }
    else {
        direction = -1.0;
        T_0 = T1;
        p_0 = P1;
        p_T = P0;
    }

    const double p_ratio = p_T / p_0;
    double flowRate = 0;
    if (p_ratio <= chokedFlowLimit) {
        // Choked flow
        flowRate = chokedFlowRateCached;
        flowRate /= std::sqrt(constants::R * T_0);
    }
    else {
        const double s = (p_ratio > 0.45)
            ? pressureRatioPower(p_ratio, 1 / hcr)
            : std::pow(p_ratio, 1 / hcr);

        flowRate = (2 * hcr) / (hcr - 1);
        flowRate *= s * (s - p_ratio);
        flowRate = std::sqrt(std::fmax(flowRate, 0.0) / (constants::R * T_0));
    }

    flowRate *= direction * p_0;

    return flowRate * k_flow;
}

double GasSystem::loseN(double dn, double E_k_per_mol) {
    m_state.E_k -= E_k_per_mol * dn;
    m_state.n_mol -= dn;

    if (m_state.n_mol < 0) {
        m_state.n_mol = 0;
    }

    return dn;
}

double GasSystem::gainN(double dn, double E_k_per_mol, const Mix &mix) {
    const double next_n = m_state.n_mol + dn;

    m_state.E_k += dn * E_k_per_mol;
    m_state.n_mol = next_n;

    if (next_n != 0) {
        const double share = dn / next_n;
        m_state.mix.p_fuel += (mix.p_fuel - m_state.mix.p_fuel) * share;
        m_state.mix.p_inert += (mix.p_inert - m_state.mix.p_inert) * share;
        m_state.mix.p_o2 += (mix.p_o2 - m_state.mix.p_o2) * share;
    }
    else {
        m_state.mix.p_fuel = m_state.mix.p_inert = m_state.mix.p_o2 = 0;
    }

    return -dn;
}

void GasSystem::dissipateExcessVelocity() {
    if (n() == 0) return;

    if (m_state.momentum[0] == 0 && m_state.momentum[1] == 0) return;

    const double inv_m = derived().inverseN * (1 / units::AirMolecularMass);
    const double v_x = m_state.momentum[0] * inv_m;
    const double v_y = m_state.momentum[1] * inv_m;
    const double v_squared = v_x * v_x + v_y * v_y;
    if (isClearlySubsonic(v_squared)) return;

    const double c_squared = cSquared();
    if (c_squared >= v_squared || v_squared == 0) {
        return;
    }

    const double k_squared = c_squared / v_squared;
    const double k = std::sqrt(k_squared);

    m_state.momentum[0] *= k;
    m_state.momentum[1] *= k;

    m_state.E_k += 0.5 * mass() * (v_squared - c_squared);

    if (m_state.E_k < 0) m_state.E_k = 0;
}

void GasSystem::updateVelocity(double dt, double beta) {
    if (n() == 0) return;

    if (m_state.E_k > 0 && (m_state.momentum[0] != 0 || m_state.momentum[1] != 0)) {
        const double m = mass();
        const double inv_m = derived().inverseN * (1 / units::AirMolecularMass);
        const double v0_x = m_state.momentum[0] * inv_m;
        const double v0_y = m_state.momentum[1] * inv_m;

        // The gas pushes on the walls it moves towards, one of each pair of opposite walls.
        const auto push = [this](double v) {
            if (v == 0) return 0.0;
            const double p = dynamicPressureAt(v);  // which depends on v^2 only
            return (v > 0) ? p : -p;
        };
        const double along = push(m_dx * v0_x + m_dy * v0_y) * volume() * m_inverseWidth;
        const double across = push(m_dy * v0_x + m_dx * v0_y) * volume() * m_inverseHeight;

        m_state.momentum[0] -= (along * m_dx + across * m_dy) * dt * beta;
        m_state.momentum[1] -= (along * m_dy + across * m_dx) * dt * beta;

        const double v1_x = m_state.momentum[0] * inv_m;
        const double v1_y = m_state.momentum[1] * inv_m;

        m_state.E_k -= 0.5 * m * ((v1_x * v1_x - v0_x * v0_x) + (v1_y * v1_y - v0_y * v0_y));
    }

    if (m_state.E_k < 0) m_state.E_k = 0;
}

void GasSystem::dissipateVelocity(double dt, double timeConstant) {
    if (n() == 0) return;

    const double invMass = 1.0 / mass();
    const double velocity_x = m_state.momentum[0] * invMass;
    const double velocity_y = m_state.momentum[1] * invMass;
    const double velocity_squared =
        velocity_x * velocity_x + velocity_y * velocity_y;

    const double s = dt / (dt + timeConstant);
    m_state.momentum[0] = m_state.momentum[0] * (1 - s);
    m_state.momentum[1] = m_state.momentum[1] * (1 - s);

    const double newVelocity_x = m_state.momentum[0] * invMass;
    const double newVelocity_y = m_state.momentum[1] * invMass;
    const double newVelocity_squared =
        newVelocity_x * newVelocity_x + newVelocity_y * newVelocity_y;

    const double dE_k = 0.5 * mass() * (velocity_squared - newVelocity_squared);
    m_state.E_k += dE_k;
}

double GasSystem::flow(const FlowParameters &params) {
    // A closed valve: nothing moves, and nothing changes.
    if (params.k_flow == 0) return 0;

    GasSystem *source = nullptr, *sink = nullptr;
    double sourcePressure = 0, sinkPressure = 0;
    double dx, dy;
    double sourceCrossSection = 0, sinkCrossSection = 0;
    double direction = 0;

    const double P_0 =
        params.system_0->pressure()
        + params.system_0->dynamicPressure(params.direction_x, params.direction_y);
    const double P_1 =
        params.system_1->pressure()
        + params.system_1->dynamicPressure(-params.direction_x, -params.direction_y);

    if (P_0 > P_1) {
        dx = params.direction_x;
        dy = params.direction_y;
        source = params.system_0;
        sink = params.system_1;
        sourcePressure = P_0;
        sinkPressure = P_1;
        sourceCrossSection = params.crossSectionArea_0;
        sinkCrossSection = params.crossSectionArea_1;
        direction = 1.0;
    }
    else {
        dx = -params.direction_x;
        dy = -params.direction_y;
        source = params.system_1;
        sink = params.system_0;
        sourcePressure = P_1;
        sinkPressure = P_0;
        sourceCrossSection = params.crossSectionArea_1;
        sinkCrossSection = params.crossSectionArea_0;
        direction = -1.0;
    }

    if (source->n() == 0) return 0;

    // As flowRate(), with gamma / (gamma - 1) = cv + 1 for the molar heat capacity cv (over R).
    const Derived gas = source->derived();
    const double inverseHcr = gas.cv / (gas.cv + 1);
    const double p_ratio = sinkPressure / sourcePressure;
    double flow = params.dt * params.k_flow * sourcePressure;
    // Above 0.59 it can't be choked, for any gamma from 1.1 up.
    if (p_ratio > 0.59 || p_ratio > chokedFlowLimitFor(1 + 1 / gas.cv)) {
        const double s = pressureRatioPower(p_ratio, inverseHcr);
        flow *= std::sqrt(
            2 * (gas.cv + 1) * std::fmax(s * (s - p_ratio), 0.0) / (constants::R * gas.T));
    }
    else {
        flow *= chokedFlowRateFor(1 + 1 / gas.cv) / std::sqrt(constants::R * gas.T);
    }

    // Each mole leaving takes gamma times its share of the energy, so cap the share that
    // can leave in one step to keep the source's energy positive.
    flow = clamp(flow, 0.0, 0.9 * inverseHcr * source->n());

    if (flow != 0) {
        // The gas's bulk kinetic energy, p^2 / 2m, comes out of its internal energy, or goes back into it.
        // First a fraction of the gas moves from source to sink, taking its energy and momentum with it;
        // then both gases are pushed along at the speed it flows through each one's opening.
        constexpr double M = units::AirMolecularMass;
        const auto squared = [](const double *p) { return p[0] * p[0] + p[1] * p[1]; };
        double *p_source = source->m_state.momentum;
        double *p_sink = sink->m_state.momentum;

        const double fraction = flow * gas.inverseN;
        const double fractionVolumeRate = fraction * source->volume() / params.dt;
        const double fractionMass = flow * M;

        const double E_bulk_moved = fraction * squared(p_source) * gas.inverseN * (0.5 / M);
        const double E_bulk_sink0 =
            (sink->n() > 0) ? squared(p_sink) * sink->derived().inverseN * (0.5 / M) : 0.0;

        const double enthalpyPerMol = source->m_state.E_k * gas.inverseN + constants::R * gas.T;
        sink->gainN(flow, enthalpyPerMol, source->m_state.mix);
        source->loseN(flow, enthalpyPerMol);

        p_sink[0] += p_source[0] * fraction;
        p_sink[1] += p_source[1] * fraction;
        p_source[0] -= p_source[0] * fraction;
        p_source[1] -= p_source[1] * fraction;

        // For p^2 / 2m now.
        const double toSourceEnergy = 0.5 / source->mass();
        const double toSinkEnergy = 0.5 / sink->mass();
        const double E_bulk_source1 = squared(p_source) * toSourceEnergy;
        const double E_bulk_sink1 = squared(p_sink) * toSinkEnergy;
        sink->m_state.E_k += E_bulk_moved + E_bulk_sink0 - E_bulk_sink1;

        // Speed through an opening, no faster than sound.
        const auto momentumThrough = [&](const GasSystem *system, double crossSection) {
            if (crossSection == 0) return 0.0;
            const double v = fractionVolumeRate / crossSection;
            return fractionMass * (system->isClearlySubsonic(v * v) ? v : std::fmin(v, system->c()));
        };
        const double dp_sink = momentumThrough(sink, sinkCrossSection);
        const double dp_source = momentumThrough(source, sourceCrossSection);

        p_sink[0] += dp_sink * dx;
        p_sink[1] += dp_sink * dy;
        p_source[0] += dp_source * dx;
        p_source[1] += dp_source * dy;

        source->m_state.E_k -= squared(p_source) * toSourceEnergy - E_bulk_source1;
        sink->m_state.E_k -= squared(p_sink) * toSinkEnergy - E_bulk_sink1;
    }

    if (sink->m_state.E_k < 0) {
        sink->m_state.E_k = 0;
    }

    if (source->m_state.E_k < 0) {
        source->m_state.E_k = 0;
    }

    return flow * direction;
}

double GasSystem::flow(double k_flow, double dt, double P_env, double T_env, const Mix &mix) {
    if (k_flow == 0) return 0;

    const double hcr = heatCapacityRatio();
    const double maxFlow = pressureEquilibriumMaxFlow(P_env, T_env);
    double flow = dt * flowRate(
        k_flow,
        pressure(),
        P_env,
        temperature(),
        T_env,
        hcr,
        chokedFlowLimitFor(hcr),
        chokedFlowRateFor(hcr));

    if (std::abs(flow) > std::abs(maxFlow)) {
        flow = maxFlow;
    }

    if (flow < 0) {
        const double bulk_E_k_0 = bulkKineticEnergy();
        gainN(
            -flow,
            internalEnergyPerMol(T_env) + constants::R * T_env,
            mix);
        const double bulk_E_k_1 = bulkKineticEnergy();

        m_state.E_k += (bulk_E_k_1 - bulk_E_k_0);
    }
    else {
        // All of a step's outflow leaves with the enthalpy the gas has at its start, so in a long step the
        // gas left behind cools further than it would and its pressure can fall below P_env, which the
        // limit above (taken at the present temperature) doesn't foresee. Take out no more than leaves P_env.
        // Losing a share f of the gas takes about gamma f off its pressure, so with gamma below 1.45, half
        // the limit never goes that far.
        const double h = enthalpyPerMol();
        if (flow > 0.5 * maxFlow) {
            // At P_env, n T is X = P_env V / R, and the energy left, E - h (n - N) with N moles left, is
            // that of N moles at T = X / N: R X (CvA + CvB X / 2N). A quadratic in N.
            const double X = P_env * volume() / constants::R;
            const double b = m_state.E_k - h * n() - constants::R * CvA * X;
            const double c = 0.5 * constants::R * CvB * X * X;
            const double N = (std::sqrt(b * b + 4 * h * c) - b) / (2 * h);
            flow = std::fmin(flow, std::fmax(n() - N, 0.0));
        }
        const double starting_n = n();
        loseN(flow, h);

        m_state.momentum[0] -= (flow / starting_n) * m_state.momentum[0];
        m_state.momentum[1] -= (flow / starting_n) * m_state.momentum[1];
    }

    return flow;
}

double GasSystem::pressureEquilibriumMaxFlow(const GasSystem *b) const {
    // pressure_a = (kineticEnergy() + n * b->kineticEnergyPerMol()) / (0.5 * degreesOfFreedom * volume())
    // pressure_b = (b->kineticEnergy() - n *  / (0.5 * b->degreesOfFreedom * b->volume())
    // pressure_a = pressure_b

    // E_a = kineticEnergy()
    // E_b = b->kineticEnergy()
    // D_a = E_a / n()
    // D_b = E_b / b->n()
    // Q_a = 1 / (0.5 * degreesOfFreedom * volume())
    // Q_b = 1 / (0.5 * b->degreesOfFreedom * b->volume())
    // pressure_a = Q_a * (E_a + dn * D_b)
    // pressure_b = Q_b * (E_b - dn * D_b)

    if (pressure() > b->pressure()) {
        const double maxFlow =
                (b->volume() * kineticEnergy() - volume() * b->kineticEnergy()) /
                (b->volume() * kineticEnergyPerMol() + volume() * kineticEnergyPerMol());
        return std::fmax(0.0, std::fmin(maxFlow, n()));
    }
    else {
        const double maxFlow =
                (b->volume() * kineticEnergy() - volume() * b->kineticEnergy()) /
                (b->volume() * b->kineticEnergyPerMol() + volume() * b->kineticEnergyPerMol());
        return std::fmin(0.0, std::fmax(maxFlow, -b->n()));
    }
}

double GasSystem::pressureEquilibriumMaxFlow(double P_env, double T_env) const {
    // Moles that would bring the pressure to P_env at the temperature the gas has now.
    const double T = (pressure() > P_env) ? temperature() : T_env;
    if (T <= 0) return 0;
    return (pressure() - P_env) * volume() / (constants::R * T);
}
