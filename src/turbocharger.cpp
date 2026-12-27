#include "../include/turbocharger.h"

#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>

namespace {
    constexpr double AirMass = 0.029, ExhaustMass = 0.0286;    // kg/mol
    constexpr double AirHeat = 1005.0;                          // J/(kg K)
    // The head at the top of the compressor's curve, and with nothing flowing.
    constexpr double TopHead = 0.52, ShutHead = 0.36;
    constexpr double TurbineEfficiency = 0.72, BestSpeedRatio = 0.65;
    constexpr double Slowest = 50.0;
    // The hose behind the compressor: 5 mm of silicone rubber, how much of its length swings together, and how much
    // of its swing it loses.
    constexpr double HoseMass = 6.0, HoseLength = 0.25, HoseSound = 65.0, HoseLoss = 0.15;

    double cubic(double x) { return x * x * x; }

    double spread(int i) {
        const double x = (i + 1) * 0.6180339887498949;
        return 2 * (x - std::floor(x)) - 1;
    }

    // How strong the flow swells once in a turn, twice and so on, from blades that differ this much. Pairs of the
    // cosine's and the sine's share. All alike, only the last one would be left, the passing of the blades itself.
    std::vector<double> harmonicsOf(int blades, double difference) {
        std::vector<double> result;
        for (int h = 1; h <= blades; ++h) {
            double c = 0, s = 0;
            for (int i = 0; i < blades; ++i) {
                const double at = 2 * constants::pi * h * i / blades;
                const double strength = difference * spread(3 * i + blades) + (h == blades ? 2 * difference : 0);
                c += strength * std::cos(at);
                s += strength * std::sin(at);
            }
            result.push_back(2 * c / blades);
            result.push_back(2 * s / blades);
        }
        return result;
    }
}

void Turbocharger::initialize(const Parameters &params) {
    m_params = params;
    const double D = m_params.compressorDiameter;
    if (m_params.turbineDiameter <= 0) m_params.turbineDiameter = 0.92 * D;
    // A nozzle that lets the design's flow through at some 1.2 bar of back pressure and 780 C.
    if (m_params.turbineArea <= 0) m_params.turbineArea = 0.135 * D * D;
    if (m_params.wastegateArea <= 0) m_params.wastegateArea = 0.6 * m_params.turbineArea;
    if (m_params.inertia <= 0) m_params.inertia = 2.6e-5 * std::pow(D / 0.06, 5.0);
    m_compressorHarmonics = harmonicsOf(std::max(m_params.compressorBlades, 1), m_params.bladeSpread);
    m_turbineHarmonics = harmonicsOf(std::max(m_params.turbineBlades, 1), m_params.bladeSpread);
    // About where it turns while the engine idles.
    m_speed = 40.0 / D;
    m_angle = 0;
    m_airFlow = 0;
    m_wastegate = 0;
    m_hoseOut = m_hoseSpeed = m_hoseMean = 0;
    takeSound();
}

// Both after the maps of common wheels of 50 to 60 mm.
double Turbocharger::topFlowOf(double bladeSpeed) {
    const double fast = std::fmin(bladeSpeed / 350, 1.3);
    return 0.030 + 0.038 * fast * fast;
}

// Where it gives no head at all any more.
double Turbocharger::chokedFlowOf(double bladeSpeed) {
    const double fast = std::fmin(bladeSpeed / 350, 1.3);
    return 0.160 + 0.040 * fast * fast;
}

double Turbocharger::headOf(double flow, double bladeSpeed) {
    if (flow < 0) return ShutHead + 25.0 * flow * flow;
    const double top = topFlowOf(bladeSpeed);
    if (flow > top) return TopHead * (1 - std::pow((flow - top) / (chokedFlowOf(bladeSpeed) - top), 2.0));
    const double x = 2 * flow / top - 1;
    return ShutHead + 0.5 * (TopHead - ShutHead) * (1 + 1.5 * x - 0.5 * cubic(x));
}

// How much more than the mean flows just now. What the steps are too coarse for is left out.
double Turbocharger::wheelRipple(const std::vector<double> &harmonics, double dt) const {
    double sum = 0;
    for (size_t i = 0; i + 1 < harmonics.size(); i += 2) {
        const double order = i / 2 + 1.0;
        if (order * m_speed / (2 * constants::pi) > std::fmin(8000.0, 0.2 / dt)) break;
        sum += harmonics[i] * std::cos(order * m_angle) + harmonics[i + 1] * std::sin(order * m_angle);
    }
    return sum;
}

// Gives the torque on the shaft.
double Turbocharger::turbineStep(const Gas &gas, double dt) {
    GasSystem *from = gas.manifold, *to = gas.outlet;
    const double p0 = from->pressure(), p1 = to->pressure();
    const bool forward = p0 >= p1;
    if (!forward) std::swap(from, to);
    const double hcr = from->heatCapacityRatio();
    auto through = [&](double area) {
        // The flow constant of GasSystem is for moles.
        return std::abs(GasSystem::flowRate(
            area / std::sqrt(ExhaustMass), from->pressure(), to->pressure(), from->temperature(), to->temperature(),
            hcr, GasSystem::chokedFlowLimitFor(hcr), GasSystem::chokedFlowRateFor(hcr)));
    };

    double wheel = dt * through(m_params.turbineArea * (1 + wheelRipple(m_turbineHarmonics, dt)));
    double past = dt * through(m_params.wastegateArea * m_wastegate);
    // No more than evens the two out, and never most of what is there.
    const double most = 0.3 * std::fmin(from->n(), to->n() + from->n());
    if (wheel + past > most) {
        const double less = most / (wheel + past);
        wheel *= less;
        past *= less;
    }
    if (wheel + past <= 0) return 0;

    double torque = 0, work = 0;
    if (forward) {
        const double heat = hcr * constants::R / ((hcr - 1) * ExhaustMass);
        const double drop = heat * from->temperature() * (1 - std::pow(p1 / p0, (hcr - 1) / hcr));
        const double jet = std::sqrt(2 * std::fmax(drop, 1.0));
        const double radius = m_params.turbineDiameter / 2;
        const double ratio = m_speed * radius / jet;
        const double flow = wheel * ExhaustMass / dt;
        // Efficiency falls to nothing at a standstill and at twice the best speed: written so that the torque stays
        // finite at a standstill.
        torque = flow * drop * TurbineEfficiency * (radius / jet / BestSpeedRatio) * (2 - ratio / BestSpeedRatio);
        work = torque * m_speed * dt;
    }

    const double enthalpy = from->enthalpyPerMol();
    const double moles = wheel + past;
    const GasSystem::Mix mix = from->mix();
    from->loseN(moles, enthalpy);
    to->gainN(moles, enthalpy - std::fmin(work / moles, 0.6 * enthalpy), mix);
    return torque;
}

// Gives the torque that it takes.
double Turbocharger::compressorStep(const Gas &gas, double dt) {
    const double D = m_params.compressorDiameter, face = constants::pi / 4 * D * D;
    const double tip = m_speed * D / 2;
    const double p1 = gas.inlet->pressure(), T1 = gas.inlet->temperature();
    const double density = p1 * AirMass / (constants::R * T1);
    const double coefficient = m_airFlow / (density * face * tip);
    const double head = headOf(coefficient, tip) * tip * tip;
    const double pushed = p1 * std::pow(std::fmax(1 + head / (AirHeat * T1), 0.2), 3.5);

    // The air in the wheel, the diffuser and the scroll, which has to speed up and slow down.
    const double passage = 0.3 * face, length = 5.5 * D;
    // Its own hose and share of the intercooler hold it back: some 5 kPa with much air through it.
    const double much = 0.11 * density * face * 350;
    const double held = 5.0e3 * m_airFlow * std::abs(m_airFlow) / (much * much);
    m_airFlow += passage / length * (pushed - held - gas.charge->pressure()) * dt;
    const double choked = 1.3 * chokedFlowOf(tip) * density * face * std::fmax(tip, 60.0);
    m_airFlow = std::clamp(m_airFlow, -choked, choked);

    const double ripple = m_airFlow * wheelRipple(m_compressorHarmonics, dt);
    // The swell of the flow is a wave in the hose, on top of the pressure that the whole charge has.
    const double sound = std::sqrt(1.4 * constants::R * gas.charge->temperature() / AirMass);
    hoseStep(gas.charge->pressure() + sound * ripple / face, dt);
    const double moles = (m_airFlow + ripple) * dt / AirMass;
    // What the wheel does to the air: less with blades that lean back the more flows.
    const double work = std::fmax(0.72 - 0.75 * std::abs(coefficient), 0.2) * tip * tip;
    if (moles > 0) {
        const double taken = std::fmin(moles, 0.4 * gas.inlet->n());
        const double before = gas.inlet->enthalpyPerMol();
        gas.inlet->loseN(taken, before);
        const double outside = units::celcius(25.0);
        const double hot = T1 + work / AirHeat;
        const double cooled = hot - gas.intercooler * std::fmax(hot - outside, 0.0);
        gas.charge->gainN(taken, before * cooled / T1, gas.mix);
    }
    else if (moles < 0) {
        const double back = std::fmin(-moles, 0.2 * gas.charge->n());
        const double enthalpy = gas.charge->enthalpyPerMol();
        gas.charge->loseN(back, enthalpy);
        gas.inlet->gainN(back, enthalpy);
    }
    return std::abs(m_airFlow) * work / m_speed;
}

// The wall gives way like a ring of rubber: stiff below the frequency at which it breathes, and only heavy above.
void Turbocharger::hoseStep(double pressure, double dt) {
    if (m_hoseMean <= 0) m_hoseMean = pressure;
    m_hoseMean += (pressure - m_hoseMean) * std::fmin(dt / 0.02, 1.0);
    const double radius = m_params.compressorDiameter / 2;
    const double breathing = HoseSound / radius;
    const double push = (pressure - m_hoseMean) / HoseMass
        - 2 * HoseLoss * breathing * m_hoseSpeed - breathing * breathing * m_hoseOut;
    m_hoseSpeed += push * dt;
    m_hoseOut += m_hoseSpeed * dt;
    m_sound += 1.2 * 2 * constants::pi * radius * HoseLength * push / (4 * constants::pi);
    ++m_soundSteps;
}

double Turbocharger::takeSound() {
    const double sound = m_soundSteps > 0 ? m_sound / m_soundSteps : 0;
    m_sound = 0;
    m_soundSteps = 0;
    return sound;
}

void Turbocharger::step(const Gas &gas, double dt) {
    const double drive = turbineStep(gas, dt);
    const double load = compressorStep(gas, dt);
    // Its bearings' oil takes some few percent at full speed.
    const double bearings = 3.0e-6 * cubic(m_params.compressorDiameter / 0.06) * m_speed;
    m_speed = std::fmax(m_speed + (drive - load - bearings) * m_haste / m_params.inertia * dt, Slowest);
    m_angle = std::fmod(m_angle + m_speed * dt, 2 * constants::pi);

    // The boost pushes the wastegate open against its spring, over the last fifth of it.
    const double boost = gas.charge->pressure() - units::pressure(1.0, units::atm);
    const double open = std::clamp((boost / m_params.boost - 0.85) / 0.2, 0.0, 1.0);
    m_wastegate += (open - m_wastegate) * std::fmin(dt / 0.03, 1.0);
}
