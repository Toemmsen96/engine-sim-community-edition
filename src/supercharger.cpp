#include "../include/supercharger.h"

#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>

namespace {
    constexpr double AirMass = 0.029;       // kg/mol
    // What the lobes leave of a pocket's volume at the end.
    constexpr double Clearance = 0.015;

    // From 0 to 1, starting and ending gently: several of these, each a half or a third later, always rise by the same.
    double ramp(double x) {
        x = std::clamp(x, 0.0, 1.0);
        return x - std::sin(2 * constants::pi * x) / (2 * constants::pi);
    }

    // Through an opening of this area, from the one to the other or back. What goes to `to` has the given mix.
    double exchange(GasSystem *from, GasSystem *to, double area, double dt, const GasSystem::Mix *mix, double kept = 1) {
        if (area <= 0) return 0;
        const bool forward = from->pressure() >= to->pressure();
        GasSystem *source = forward ? from : to, *sink = forward ? to : from;
        const double hcr = source->heatCapacityRatio();
        double moles = dt * std::abs(GasSystem::flowRate(
            area / std::sqrt(AirMass), source->pressure(), sink->pressure(), source->temperature(), sink->temperature(),
            hcr, GasSystem::chokedFlowLimitFor(hcr), GasSystem::chokedFlowRateFor(hcr)));
        // It slows down as the two even out. Cut off there instead, it overshot in one step and came back in the next,
        // which was heard as a hiss.
        const double evens = (source->pressure() - sink->pressure()) / (constants::R * hcr)
            / (source->temperature() / source->volume() + source->temperature() / sink->volume());
        moles = (evens > 0) ? moles * evens / (moles + evens) : 0;
        const double enthalpy = source->enthalpyPerMol();
        const GasSystem::Mix with = (forward && mix != nullptr) ? *mix : source->mix();
        source->loseN(moles, enthalpy);
        sink->gainN(moles, forward ? enthalpy * kept : enthalpy, with);
        return forward ? moles : -moles;
    }
}

// It fills while two pockets pass, is carried round shut, opens to the outlet and is emptied while two more pass.
double Supercharger::fillingOf(double turn) const {
    const double pass = 2.0 / m_pockets.size();
    if (turn < 1 - pass) return ramp(turn / pass);
    return 1 - ramp((turn - 1 + pass) / pass);
}

double Supercharger::pocketVolume(double turn) const {
    return m_params.displacement / m_pockets.size() * (Clearance + fillingOf(turn));
}

void Supercharger::initialize(const Parameters &params) {
    m_params = params;
    m_params.opening = std::clamp(m_params.opening, 0.005, 0.15);
    m_pockets.assign(2 * std::max(m_params.lobes, 2), GasSystem());
    for (size_t i = 0; i < m_pockets.size(); ++i) {
        m_pockets[i].initialize(
            units::pressure(1.0, units::atm), pocketVolume(static_cast<double>(i) / m_pockets.size()), units::celcius(25.0));
        m_pockets[i].setGeometry(0.05, 0.05, 1.0, 0.0);
    }
    m_hose.initialize(std::fmax(m_params.hoseDiameter, 0.01), m_params.hoseLength);
    m_turn = 0;
    m_airFlow = 0;
    m_restMoles = m_restEnergy = 0;
}

double Supercharger::step(const Gas &gas, double speed, double dt) {
    const double turning = std::abs(speed) * m_params.driveRatio;
    const double turned = turning * dt / (2 * constants::pi);
    const double port = 0.25 * std::pow(m_params.displacement, 2.0 / 3.0);
    const double outside = units::celcius(25.0);

    const double pass = 2.0 / m_pockets.size();
    const double inletShuts = pass, outletOpens = std::fmax(1 - pass - m_params.opening, pass);

    double work = 0, moved = 0;
    for (size_t i = 0; i < m_pockets.size(); ++i) {
        GasSystem &pocket = m_pockets[i];
        const double at = std::fmod(m_turn + static_cast<double>(i) / m_pockets.size(), 1.0);
        const double after = std::fmod(at + turned, 1.0);
        const double change = pocketVolume(after) - pocket.volume();
        work -= pocket.pressure() * change;
        pocket.changeVolume(change);

        if (after < at) {
            // The lobes mesh and press out what is left. What gets past them is the leakage below: from a pocket this
            // small it would come as a crack.
            m_restMoles += pocket.n();
            m_restEnergy += pocket.kineticEnergy();
            pocket.reset(gas.inlet->pressure(), gas.inlet->temperature());
            m_restMoles -= pocket.n();
            m_restEnergy -= pocket.kineticEnergy();
        }
        else if (at < inletShuts) {
            const double open = std::fmin(0.2 + std::fmin(at, inletShuts - at) / m_params.opening, 1.0);
            exchange(gas.inlet, &pocket, port * open, dt, nullptr);
        }
        else if (at > outletOpens) {
            const double open = std::fmin(
                std::fmin((at - outletOpens) / m_params.opening, (1 - at) / 0.02), 1.0);
            // The intercooler takes its share of the heat from what gets out.
            const double T = pocket.temperature();
            const double kept = 1 - gas.intercooler * std::fmax(T - outside, 0.0) / T;
            moved += exchange(&pocket, gas.charge, port * open, dt, &gas.mix, kept);
        }
    }
    const double pressed = std::fmin(turned / 0.05, 1.0);
    if (m_restMoles > 0 && m_restEnergy > 0) {
        gas.charge->gainN(pressed * m_restMoles, m_restEnergy / m_restMoles, gas.mix);
        moved += pressed * m_restMoles;
        m_restEnergy *= 1 - pressed;
        m_restMoles *= 1 - pressed;
    }
    moved -= exchange(gas.charge, gas.inlet, m_params.leakage, dt, nullptr);
    m_turn = std::fmod(m_turn + turned, 1.0);

    const double flow = moved * AirMass / dt;
    m_airFlow += (flow - m_airFlow) * std::fmin(dt / 0.05, 1.0);
    // The outlet's pulses are waves in what follows it, on top of the pressure of the whole charge.
    if (m_params.hoseDiameter > 0) {
        const double sound = std::sqrt(1.4 * constants::R * gas.charge->temperature() / AirMass);
        const double duct = constants::pi / 4 * m_params.hoseDiameter * m_params.hoseDiameter;
        m_hose.step(gas.charge->pressure() + sound * (flow - m_airFlow) / duct, dt);
    }

    // The gas that fills a pocket pushes the rotors on, and that which is pushed out holds them back.
    const double torque = turning > 1e-3 ? work / dt / turning + m_params.friction : 0;
    return torque * m_params.driveRatio;
}
