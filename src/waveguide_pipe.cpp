#include "../include/waveguide_pipe.h"

#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>

namespace {
    constexpr double R = constants::R;
    // A catalyst's honeycomb lets this share of its face through (as GasPipe has it).
    constexpr double ChannelOpenShare = 0.75;
    // The most a part of a wave may arrive sooner or later than its time, in steps, and how fast that may
    // change: half a step each step, so that the parts of a wave never overtake each other and a front grows
    // steep without becoming a true shock, which sampled would alias into hiss (as in DuctFilter).
    constexpr float MaxShift = 24.0f, MaxShiftRate = 0.5f;
    // The moving part of the wave that sets the shift: smoothed above this, so that the shift follows the pulse
    // and not its hiss, and less its mean below the other. A steady pressure doesn't speed sound up: gas at the
    // same temperature carries it as fast at any pressure, so a runner's vacuum must not slow its waves.
    constexpr double ShiftCutoffHz = 3000.0, MeanCutoffHz = 10.0;
    // How fast a delay glides to where the temperature and the flow put it, in steps per step: the 0.2 % it
    // bends the pitch while it moves is below hearing, and a cold exhaust warms in about half a second.
    constexpr float DelayGlide = 0.002f;
    // Where the read moves, it passes over part of a line's gas, or reads part of it twice: kept, and given
    // back over this time (s). What a front passes over its back mostly reads twice; given back this slowly,
    // the two cancel before they could reshape the pulse, and only what they don't, a little, comes back.
    constexpr double DebtTime = 0.05;
    // The temperatures, walls and delays are worked out again every this many steps.
    constexpr int SettleSteps = 16;
    // The speed of sound and the mean flow the delays follow are smoothed over these times (s): the sound
    // would otherwise be bent by every pulse of hot gas that passes.
    constexpr double SpeedSmoothing = 0.005, FlowSmoothing = 0.02, MachSmoothing = 0.02;
    // The lowest speed of sound a line has room for (m/s), against the mean flow.
    constexpr double SlowestWave = 200.0;
    constexpr double MinTemperature = 200.0, MaxTemperature = 1500.0;
    // A section holds A L (Gamma pa + p) / c^2 of gas, p the mean pressure of its waves about the outside
    // air's pa: the gas law with p / c^2 for what sound compresses. One ratio of heat capacities for all, so
    // that this is the mass the waves keep, from which a section's pressure follows when its gas warms.
    constexpr double Gamma = 1.4;
    // As GasPipe's walls: the time the walls take to follow the gas, and Colburn's factor, Pr^(-2/3) for air's
    // Prandtl number of 0.7.
    constexpr double WallFollowTime = GasPipe::WallFollowTime;
    constexpr double Colburn = 1.2685;

    float lowPassCoefficient(double cutoff, double sampleRate) {
        return static_cast<float>(1.0 - std::exp(-2.0 * constants::pi * cutoff / sampleRate));
    }

    double speedOfSound(double T) {
        return std::sqrt(GasSystem::heatCapacityRatioAt(T) * R * T / GasPipe::molarMass());
    }

    // The nozzle's flow function: a nozzle of flow constant k passes M k p0 psi(r) / sqrt(R T0) kg/s from p0
    // and T0 to r p0 (GasSystem::flowRate), psi^2 = 2 g / (g - 1) (r^(2/g) - r^((g + 1)/g)), the same below the
    // ratio where it chokes. Tabled over r and g, as psi^2, which near r = 1 is close to 2 (1 - r) and so
    // between the table's points nearly straight: the solve at the ends needs no pow.
    struct NozzleTable {
        static constexpr double GammaMin = 1.15, GammaMax = 1.45;
        static constexpr int GammaSteps = 30, RatioSteps = 1024;
        float square[GammaSteps + 1][RatioSteps + 1];

        NozzleTable() {
            for (int j = 0; j <= GammaSteps; ++j) {
                const double g = GammaMin + (GammaMax - GammaMin) * j / GammaSteps;
                const double choked = std::pow(2 / (g + 1), g / (g - 1));
                for (int i = 0; i <= RatioSteps; ++i) {
                    const double r = std::max(static_cast<double>(i) / RatioSteps, choked);
                    square[j][i] = static_cast<float>(
                        std::max(2 * g / (g - 1) * (std::pow(r, 2 / g) - std::pow(r, (g + 1) / g)), 0.0));
                }
            }
        }

        double psi(double r, double g) const {
            const double x = std::clamp(r, 0.0, 1.0) * RatioSteps;
            const double y = (std::clamp(g, GammaMin, GammaMax) - GammaMin) * (GammaSteps / (GammaMax - GammaMin));
            const int i = std::min(static_cast<int>(x), RatioSteps - 1), j = std::min(static_cast<int>(y), GammaSteps - 1);
            const double s = x - i, t = y - j;
            const double low = square[j][i] + (square[j][i + 1] - square[j][i]) * s;
            const double high = square[j + 1][i] + (square[j + 1][i + 1] - square[j + 1][i]) * s;
            return std::sqrt(std::max(low + (high - low) * t, 0.0));
        }
    };

    const NozzleTable &nozzleTable() {
        static const NozzleTable table;
        return table;
    }

    // The loss of a pass along a section: two poles of low-pass, of which a share of the highs gets past all
    // the same (where the waves beam past the packing), with a gain of 1 for the steady part. Rough values for
    // now: they are to be fitted per kind of section against GasPipe.
    struct Loss {
        double cutoff, shelf;
    };

    Loss lossOf(const WaveguidePipe::Section &s) {
        switch (s.kind) {
            case GasPipe::Kind::Packed: {
                const double a = std::clamp(s.packing, 0.0, 1.0);
                return { 60.0 + 1900.0 * (1 - a) * (1 - a), 0.2 * (1 - a) };
            }
            case GasPipe::Kind::Honeycomb:
                return { 1433.0, 0.17 };
            default:
                return { 0.0, 1.0 };
        }
    }

    int ringSize(double samples) {
        int n = 16;
        while (n < samples) n *= 2;
        return n;
    }
}

WaveguidePipe::WaveguidePipe() {
    /* void */
}

WaveguidePipe::~WaveguidePipe() {
    /* void */
}

void WaveguidePipe::initialize(const Parameters &params) {
    m_ambientPressure = params.ambientPressure;
    m_initialPressure = params.pressure;
    m_ambientTemperature = params.ambientTemperature;
    m_ambientDensity = params.ambientPressure * molarMass() / (R * params.ambientTemperature);
    m_heatTransfer = params.heatTransfer;
    m_outsideHeat = params.outsideHeat;
    m_sections.clear();
    for (const Section &s : params.sections) {
        SectionState state;
        state.length = std::max(s.length, 0.01);
        // A honeycomb's channels take only part of its face.
        state.area = (s.kind == Kind::Honeycomb) ? s.area * ChannelOpenShare : s.area;
        state.kind = s.kind;
        state.packing = s.packing;
        state.packingArea = s.packingArea;
        state.diameter = std::sqrt(4 * s.area / constants::pi);
        state.perimeter = (s.kind == Kind::Honeycomb && s.channelDiameter > 0)
            ? 4 * state.area / s.channelDiameter
            : constants::pi * state.diameter;
        state.temperature = params.temperature;
        state.wall = params.wallTemperature;
        state.c = speedOfSound(params.temperature);
        state.pressure = params.pressure;
        state.admittance = state.area / state.c;
        m_sections.push_back(state);
    }
    m_ends[0] = m_ends[1] = EndState();
    reset();
    if (m_bank != nullptr) m_bank->m_dt = 0;
}

void WaveguidePipe::reset() {
    m_startMass = m_endMass = m_endDisplaced = 0;
    m_startMassFlow = m_endMassFlow = 0;
    m_leftMass[0] = m_leftMass[1] = m_leftEnergy[0] = m_leftEnergy[1] = 0;
}

void WaveguidePipe::step(double dt, const End &start, const End &end) {
    if (m_ownBank == nullptr) {
        m_ownBank = std::make_unique<WaveguideBank>();
        m_ownBank->add(this);
    }
    prepare(dt, start, end);
    m_ownBank->run();
    finish();
}

void WaveguidePipe::prepare(double dt, const End &start, const End &end) {
    m_dt = dt;
    m_ends[0].end = start;
    m_ends[1].end = end;
    for (EndState &e : m_ends) {
        End &x = e.end;
        if (x.type == End::Type::Open || x.volume == nullptr) {
            x.pressure = m_ambientPressure;
            x.temperature = m_ambientTemperature;
            x.gamma = GasSystem::heatCapacityRatioAt(m_ambientTemperature);
            x.enthalpyPerMol = GasSystem::internalEnergyPerMol(m_ambientTemperature) + R * m_ambientTemperature;
            continue;
        }
        x.pressure = x.volume->pressure();
        x.temperature = x.volume->temperature();
        x.gamma = x.volume->heatCapacityRatio();
        x.enthalpyPerMol = x.volume->enthalpyPerMol();
    }
    reset();
}

void WaveguidePipe::finish() {
    for (int i = 0; i < 2; ++i) {
        const End &end = m_ends[i].end;
        if (end.volume == nullptr || (end.type != End::Type::Volume && end.type != End::Type::Orifice)) continue;
        const double moles = m_leftMass[i] / molarMass();
        if (moles > 0) {
            end.volume->gainN(moles, m_leftEnergy[i] / moles, end.mix);
        }
        else if (moles < 0) {
            end.volume->loseN(-moles, m_leftEnergy[i] / moles);
        }
    }
}

// The face's pressure p where the pipe meets a volume through a restriction of flow constant k: the wave
// arriving, w, and the one it sends back make p = pa + 2 w + (c / A) m', with m' the mass flow into the pipe,
// and the nozzle passes m'(p) between the volume and the face. The flow falls as p rises, so there is one
// root, between the pressure with the restriction shut (pa + 2 w) and the volume's: bracketed there, and found
// by regula falsi (the Illinois kind) from both ends and the last step's face. Out of the pipe, the gas leaves
// at the face's pressure and the pipe's temperature; into it, from the volume at rest.
double WaveguidePipe::orifice(EndState &e, const SectionState &s, double k, float arriving) const {
    const NozzleTable &table = nozzleTable();
    const double M = molarMass();
    const double pv = e.end.pressure, Tv = e.end.temperature, gv = e.end.gamma;
    const double Tp = s.temperature, gp = GasSystem::heatCapacityRatioAt(Tp);
    const double fromVolume = M * k * pv / std::sqrt(R * Tv), perPipe = M * k / std::sqrt(R * Tp);
    const double shut = m_ambientPressure + 2.0 * arriving;
    const double Y = s.admittance;
    const auto g = [&](double p) {
        const double nozzle = (pv >= p) ? fromVolume * table.psi(p / pv, gv) : -perPipe * p * table.psi(pv / p, gp);
        return Y * (p - shut) - nozzle;
    };

    double a = shut, fa = g(shut), b = pv, fb = Y * (pv - shut);
    if (fa == 0 || a == b) return shut;
    const double tolerance = 1e-3;
    // The last step's face is close: if it lies between, the bracket closes in from it.
    if ((e.guess - a) * (e.guess - b) < 0) {
        const double fg = g(e.guess);
        if (fg == 0) return e.guess;
        if ((fg < 0) == (fa < 0)) { a = e.guess; fa = fg; }
        else { b = e.guess; fb = fg; }
    }
    int side = 0;
    double p = 0.5 * (a + b);
    for (int i = 0; i < 40 && std::abs(b - a) > tolerance; ++i) {
        p = (a * fb - b * fa) / (fb - fa);
        const double fp = g(p);
        if (fp == 0) break;
        if ((fp < 0) == (fa < 0)) {
            a = p;
            fa = fp;
            if (side == -1) fb *= 0.5;
            side = -1;
        }
        else {
            b = p;
            fb = fp;
            if (side == 1) fa *= 0.5;
            side = 1;
        }
    }
    e.guess = p;
    return p;
}

float WaveguidePipe::endWave(EndState &e, const SectionState &s, float arriving, double *flowIn, double *face) const {
    const End &end = e.end;
    if (end.type == End::Type::Closed || (end.type == End::Type::Orifice && end.flowK <= 0)) {
        *flowIn = 0;
        *face = 2.0 * arriving;
        e.guess = m_ambientPressure + 2.0 * arriving;
        return arriving;
    }

    if (end.type == End::Type::Open) {
        // The low frequencies come back inverted; the gas flowing out takes (1 - M) / (1 + M) of them with it.
        e.lowPass += (arriving - e.lowPass) * e.lowPassCoefficient;
        const float mach = static_cast<float>(std::min(e.mach, 0.5));
        const float reflected = -((1 - mach) / (1 + mach)) * e.lowPass;
        *flowIn = -s.admittance * (arriving - reflected);
        *face = arriving + reflected;
        return reflected;
    }

    // Through a restriction into a volume: a valve or the throttle; or into a volume as wide as the pipe.
    const double wide = s.area / std::sqrt(molarMass());
    const double k = (end.type == End::Type::Volume) ? wide : std::min(end.flowK, wide);
    const double p = orifice(e, s, k, arriving);
    *flowIn = s.admittance * (p - m_ambientPressure - 2.0 * arriving);
    *face = p - m_ambientPressure;
    return static_cast<float>(p - m_ambientPressure - arriving);
}

void WaveguidePipe::scatter(const float *arriving, float *leaving) {
    const int n = sectionCount();
    const double dt = m_dt;
    const double M = molarMass();

    double flowIn[2], face[2];
    SectionState &first = m_sections[0], &last = m_sections[n - 1];
    leaving[first.forward] = endWave(m_ends[0], first, arriving[first.backward], &flowIn[0], &face[0]);
    for (int i = 0; i + 1 < n; ++i) {
        // Where the width changes, the pressure is the same on both sides and the mass flow passes on:
        // p = 2 (Y1 a + Y2 b) / (Y1 + Y2), with the admittances Y = A / c. (A / (rho c) would keep the volume
        // flow, which isn't kept where the gas is hotter on one side than on the other.)
        SectionState &l = m_sections[i], &r = m_sections[i + 1];
        const float a = arriving[l.forward], b = arriving[r.backward];
        const double Yl = l.admittance, Yr = r.admittance;
        const float p = static_cast<float>(2 * (Yl * a + Yr * b) / (Yl + Yr));
        leaving[r.forward] = p - b;
        leaving[l.backward] = p - a;
        const double flow = Yl * (2.0f * a - p);
        l.flowOut += flow;
        r.flowIn += flow;
        // The gas that crosses, brought from the mean pressure of the one section to that of the other.
        SectionState &into = (flow > 0) ? r : l;
        const SectionState &from = (flow > 0) ? l : r;
        const double moved = std::abs(flow) * dt;
        into.massIn += moved;
        into.heatIn += moved * from.temperature * (1 + from.kappa * (into.pressure - from.pressure) / from.pressure);
    }
    leaving[last.backward] = endWave(m_ends[1], last, arriving[last.forward], &flowIn[1], &face[1]);
    first.flowIn += flowIn[0];
    last.flowOut -= flowIn[1];

    // What crossed the ends, and with what energy. Through a restriction the gas keeps its enthalpy, so it
    // reaches the end at the temperature of the volume it left, or of the pipe at the end's pressure.
    for (int i = 0; i < 2; ++i) {
        const double in = flowIn[i] * dt;
        SectionState &s = (i == 0) ? first : last;
        const double p = m_ambientPressure + face[i];
        if (in > 0) {
            const double T = (m_ends[i].end.type == End::Type::Open) ? m_ambientTemperature : m_ends[i].end.temperature;
            s.massIn += in;
            s.heatIn += in * T * (1 + s.kappa * (s.pressure - p) / p);
            m_leftEnergy[i] -= in * m_ends[i].end.enthalpyPerMol / M;
        }
        else {
            const double T = s.temperature * (1 + s.kappa * (p - s.pressure) / s.pressure);
            m_leftEnergy[i] -= in * (GasSystem::internalEnergyPerMol(T) + R * T) / M;
        }
        m_leftMass[i] -= in;
    }
    m_startMass -= flowIn[0] * dt;
    m_endMass -= flowIn[1] * dt;
    m_startMassFlow = -flowIn[0];
    m_endMassFlow = -flowIn[1];
    // The outside air pushed away: the gas's volume flow, taken as the outside air's.
    const double density = m_ambientPressure * M / (R * last.temperature);
    m_endDisplaced = -flowIn[1] * dt * m_ambientDensity / density;
    for (int i = 0; i < 2; ++i) {
        EndState &e = m_ends[i];
        if (e.end.type != End::Type::Open) continue;
        const SectionState &s = (i == 0) ? first : last;
        const double speed = std::abs(flowIn[i]) / (s.area * m_ambientPressure * M / (R * s.temperature));
        e.mach += m_bank->m_machRate * (speed / s.c - e.mach);
    }
}

// Every SettleSteps steps: the gas that flowed into each section brings its temperature, the walls take heat
// from it and settle as GasPipe's do, and the speed of sound and the mean flow set the delays to glide to.
void WaveguidePipe::settle(double dt, int steps) {
    WaveguideBank &bank = *m_bank;
    const double interval = dt * steps;
    const double fs = 1 / dt;
    const double M = molarMass();
    const int n = sectionCount();
    const double flowAlpha = bank.m_flowRate, speedAlpha = bank.m_speedRate;
    const double follow = std::min(interval / WallFollowTime, 1.0);

    for (int i = 0; i < n; ++i) {
        SectionState &s = m_sections[i];
        const double in = s.flowIn / steps, out = s.flowOut / steps;
        s.flowIn = s.flowOut = 0;
        s.meanFlow += flowAlpha * (0.5 * (in + out) - s.meanFlow);

        // The gas in it, at the mean pressure of its waves, mixed with what flowed in. Its temperature is that
        // at the mean pressure: the waves warm and cool it about that as they compress it and let it go, and
        // the gas that flowed in has been brought to it the same way.
        const double density = std::max(s.pressure, 1000.0) * M / (R * s.temperature);
        const double mass = density * s.area * s.length;
        if (s.massIn > 0) s.temperature += (s.heatIn - s.massIn * s.temperature) / std::max(mass, s.massIn);
        s.massIn = s.heatIn = 0;

        // The walls: turbulent friction's heat (Colburn), with a floor for still gas.
        if (m_heatTransfer > 0) {
            const double T = s.temperature;
            // Sutherland's law for the viscosity of air.
            const double x = std::max(T, 200.0) / 273.15;
            const double mu = 1.716e-5 * x * std::sqrt(x) * (273.15 + 110.4) / (std::max(T, 200.0) + 110.4);
            const double cp = (GasSystem::molarHeatCapacity(T) + R) / M;
            const double speed = std::abs(s.meanFlow) / (density * s.area);
            const double re = std::max(density * speed * s.diameter / mu, 1.0);
            const double fanning = (re > 2300) ? 0.0791 / std::sqrt(std::sqrt(re)) : 16 / re;
            const double heat = std::max(0.5 * fanning * density * cp * speed * Colburn, 10.0);
            const double inside = m_heatTransfer * heat * s.perimeter;   // W/(m K)
            const double outside = m_outsideHeat * constants::pi
                * ((s.kind == Kind::Packed) ? std::sqrt(4 * (s.area + s.packingArea) / constants::pi) : s.diameter);
            // A step of the gas towards the wall, never past it.
            const double share = inside * s.length * interval / (mass * cp);
            s.temperature += (s.wall - T) * share / (1 + share);
            s.wall += follow * ((inside * T + outside * m_ambientTemperature) / (inside + outside) - s.wall);
        }
        s.temperature = std::clamp(s.temperature, MinTemperature, MaxTemperature);

        // Gas that warms in its section presses harder, and keeps its mass: the waves rise with c^2 (which
        // makes it the pressure the enthalpy that flowed in brings, (Gamma - 1) h dm / V).
        const double c = s.c + speedAlpha * (speedOfSound(s.temperature) - s.c);
        const float rise = static_cast<float>(
            0.5 * (Gamma * m_ambientPressure + bank.m_mean[s.forward] + bank.m_mean[s.backward]) * ((c * c) / (s.c * s.c) - 1));
        if (rise != 0) bank.raise(s.forward, rise), bank.raise(s.backward, rise);
        s.c = c;
        s.admittance = s.area / s.c;
        // The waves ride on the mean flow: downstream faster, upstream slower.
        const double u = std::clamp(s.meanFlow / (density * s.area), -0.5 * s.c, 0.5 * s.c);
        const double gamma = GasSystem::heatCapacityRatioAt(s.temperature);
        s.pressure = std::max(m_ambientPressure + bank.m_mean[s.forward] + bank.m_mean[s.backward], 1000.0);
        s.kappa = (gamma - 1) / gamma;
        const double perPascal = s.length * (gamma + 1) / (2 * gamma) * fs / (s.c * m_ambientPressure);
        for (const int line : { s.forward, s.backward }) {
            const double speed = (line == s.forward) ? s.c + u : s.c - u;
            const double room = bank.m_mask[line] + 1 - MaxShift - 4;
            bank.m_targetDelay[line] = static_cast<float>(std::clamp(s.length * fs / speed, 3.0, room));
            bank.m_samplesPerPascal[line] = static_cast<float>(perPascal);
        }
    }
}

double WaveguidePipe::pressureAt(int section) const {
    const SectionState &s = m_sections[section];
    const WaveguideBank &bank = *m_bank;
    const auto newest = [&](int line) { return bank.m_buffer[bank.m_start[line] + bank.m_write[line]]; };
    return m_ambientPressure + bank.m_arriving[s.backward] + newest(s.forward);
}

double WaveguidePipe::endPressure() const {
    const SectionState &s = m_sections.back();
    const WaveguideBank &bank = *m_bank;
    return m_ambientPressure + bank.m_arriving[s.forward] + bank.m_buffer[bank.m_start[s.backward] + bank.m_write[s.backward]];
}

double WaveguidePipe::flowAt(int section) const {
    const SectionState &s = m_sections[section];
    const WaveguideBank &bank = *m_bank;
    const auto newest = [&](int line) { return bank.m_buffer[bank.m_start[line] + bank.m_write[line]]; };
    return s.admittance * (newest(s.forward) - bank.m_arriving[s.backward]);
}

double WaveguidePipe::totalMass() const {
    // The gas at the outside air's pressure in each section (Gamma above), and what the waves in flight along
    // its lines carry: a step's worth of a wave is A / c dt of it, as it crosses an end.
    const WaveguideBank &bank = *m_bank;
    double mass = 0;
    for (const SectionState &s : m_sections) {
        mass += s.area * s.length * Gamma * m_ambientPressure / (s.c * s.c);
        for (const int line : { s.forward, s.backward }) {
            const int mask = bank.m_mask[line];
            const double age = bank.m_delay[line] - bank.m_shift[line];
            const int whole = static_cast<int>(age);
            // The newest sample is a step old; the read takes part of the one at its age.
            double sum = 0;
            for (int k = 0; k < whole - 1; ++k) sum += bank.m_buffer[bank.m_start[line] + ((bank.m_write[line] - k) & mask)];
            sum += (age - whole + 0.5) * bank.m_buffer[bank.m_start[line] + ((bank.m_write[line] - whole + 1) & mask)];
            mass += s.admittance * m_dt * (sum + bank.m_debt[line]);
        }
    }
    return mass;
}

WaveguideBank::WaveguideBank() {
    /* void */
}

WaveguideBank::~WaveguideBank() {
    for (WaveguidePipe *pipe : m_pipes) {
        if (pipe->m_bank == this) pipe->m_bank = nullptr;
    }
}

void WaveguideBank::add(WaveguidePipe *pipe) {
    m_pipes.push_back(pipe);
    pipe->m_bank = this;
    m_dt = 0;
}

// Lays out the lines of every section of every pipe for steps of dt, each with room for its waves at the
// slowest speed of sound, and sets their delays, steepening and losses. What was in them is lost.
void WaveguideBank::build(double dt) {
    m_dt = dt;
    const double fs = 1 / dt;
    int lines = 0;
    for (WaveguidePipe *pipe : m_pipes) lines += 2 * pipe->sectionCount();
    for (auto *v : { &m_start, &m_mask, &m_write }) v->assign(lines, 0);
    for (auto *v : { &m_delay, &m_targetDelay, &m_shift, &m_samplesPerPascal, &m_maxShift, &m_smoothed, &m_mean,
                     &m_lossCoefficient, &m_lossShelf, &m_low1, &m_low2, &m_arriving, &m_leaving,
                     &m_lastPosition, &m_debt }) {
        v->assign(lines, 0.0f);
    }

    int line = 0, total = 0;
    for (WaveguidePipe *pipe : m_pipes) {
        for (WaveguidePipe::SectionState &s : pipe->m_sections) {
            s.forward = line;
            s.backward = line + 1;
            s.flowIn = s.flowOut = 0;
            const double delay = std::max(s.length * fs / s.c, 3.0);
            const int size = ringSize(s.length * fs / SlowestWave + MaxShift + 8);
            WaveguidePipe::Section section;
            section.kind = s.kind;
            section.packing = s.packing;
            const Loss loss = lossOf(section);
            const double gamma = GasSystem::heatCapacityRatioAt(s.temperature);
            // Gas at rest: half its pressure in each wave.
            const float rest = static_cast<float>(0.5 * (pipe->m_initialPressure - pipe->m_ambientPressure));
            for (int k = 0; k < 2; ++k, ++line) {
                m_smoothed[line] = m_mean[line] = m_low1[line] = m_low2[line] = m_arriving[line] = rest;
                m_leaving[line] = rest;
                m_start[line] = total;
                m_mask[line] = size - 1;
                total += size;
                m_delay[line] = m_targetDelay[line] = static_cast<float>(std::min(delay, size - MaxShift - 4.0));
                m_lastPosition[line] = m_delay[line];
                m_samplesPerPascal[line] = static_cast<float>(
                    s.length * (gamma + 1) / (2 * gamma) * fs / (s.c * pipe->m_ambientPressure));
                // Never so much sooner that it would arrive before the interpolation has its points.
                m_maxShift[line] = std::max(std::min(MaxShift, m_delay[line] - 3.0f), 0.0f);
                m_lossCoefficient[line] = loss.cutoff > 0 ? lowPassCoefficient(loss.cutoff, fs) : 1.0f;
                m_lossShelf[line] = loss.cutoff > 0 ? static_cast<float>(loss.shelf) : 1.0f;
            }
        }
        for (int i = 0; i < 2; ++i) {
            pipe->m_ends[i].guess = pipe->m_initialPressure;
            // An open end reflects wavelengths much longer than its radius and radiates shorter ones.
            const WaveguidePipe::SectionState &s = (i == 0) ? pipe->m_sections.front() : pipe->m_sections.back();
            const double radius = std::sqrt(s.area / constants::pi);
            pipe->m_ends[i].lowPassCoefficient = lowPassCoefficient(s.c / (2 * constants::pi * radius), fs);
            pipe->m_ends[i].lowPass = 0;
        }
    }
    m_buffer.assign(total, 0.0f);
    for (int l = 0; l < lines; ++l) {
        std::fill(m_buffer.begin() + m_start[l], m_buffer.begin() + m_start[l] + m_mask[l] + 1, m_leaving[l]);
    }
    m_smoothing = lowPassCoefficient(ShiftCutoffHz, fs);
    m_meanCoefficient = lowPassCoefficient(MeanCutoffHz, fs);
    m_debtRate = static_cast<float>(1 - std::exp(-dt / DebtTime));
    m_machRate = 1 - std::exp(-dt / MachSmoothing);
    m_flowRate = 1 - std::exp(-dt * SettleSteps / FlowSmoothing);
    m_speedRate = 1 - std::exp(-dt * SettleSteps / SpeedSmoothing);
    m_settleCount = 0;
}

void WaveguideBank::raise(int line, float by) {
    float *__restrict samples = m_buffer.data() + m_start[line];
    for (int k = 0; k <= m_mask[line]; ++k) samples[k] += by;
    m_smoothed[line] += by;
    m_mean[line] += by;
    m_low1[line] += by;
    m_low2[line] += by;
    m_arriving[line] += by;
}

void WaveguideBank::run() {
    if (m_pipes.empty()) return;
    const double dt = m_pipes[0]->m_dt;
    if (dt != m_dt) build(dt);
    const int lines = static_cast<int>(m_start.size());

    // The wave arriving at the far end of every line: read between its samples (four points of Lagrange's
    // interpolation), as much sooner as its moving part steepens it, and less what the section takes.
    float *__restrict buffer = m_buffer.data();
    for (int l = 0; l < lines; ++l) {
        const float position = m_delay[l] - m_shift[l];
        const int whole = static_cast<int>(position);
        const float t = position - whole;
        const int base = m_start[l], mask = m_mask[l], write = m_write[l];
        // The newest sample is one step old.
        const float y0 = buffer[base + ((write - whole + 2) & mask)];
        const float y1 = buffer[base + ((write - whole + 1) & mask)];
        const float y2 = buffer[base + ((write - whole) & mask)];
        const float y3 = buffer[base + ((write - whole - 1) & mask)];
        const float c0 = -t * (t - 1) * (t - 2) * (1.0f / 6), c1 = (t + 1) * (t - 1) * (t - 2) * 0.5f;
        const float c2 = -(t + 1) * t * (t - 2) * 0.5f, c3 = (t + 1) * t * (t - 1) * (1.0f / 6);
        const float raw = c0 * y0 + c1 * y1 + c2 * y2 + c3 * y3;

        // The gas the read passed since the last step, each sample a step wide about its own time, over the
        // step either side of where it reads: a sample's worth while it keeps its pace, more or less where it
        // moves. What it gave instead is owed. (The newest sample is at 0, the read at 1 - position.)
        float from = 0.5f - m_lastPosition[l], passed = 0;
        const float to = 1.5f - position;
        const float sign = (to >= from) ? 1.0f : -1.0f;
        float a = std::min(from, to);
        const float b = std::max(from, to);
        while (a < b) {
            const int m = static_cast<int>(std::floor(a + 0.5f));
            const float edge = std::min(m + 0.5f, b);
            passed += buffer[base + ((write + m) & mask)] * (edge - a);
            a = edge;
        }
        m_debt[l] += sign * passed - raw;
        m_lastPosition[l] = position;
        const float x = raw + m_debtRate * m_debt[l];
        m_debt[l] -= m_debtRate * m_debt[l];

        m_smoothed[l] += (x - m_smoothed[l]) * m_smoothing;
        m_mean[l] += (x - m_mean[l]) * m_meanCoefficient;
        const float target = std::clamp(m_samplesPerPascal[l] * (m_smoothed[l] - m_mean[l]), -MaxShift, m_maxShift[l]);
        m_shift[l] += std::clamp(target - m_shift[l], -MaxShiftRate, MaxShiftRate);
        m_delay[l] += std::clamp(m_targetDelay[l] - m_delay[l], -DelayGlide, DelayGlide);

        m_low1[l] += (x - m_low1[l]) * m_lossCoefficient[l];
        m_low2[l] += (m_low1[l] - m_low2[l]) * m_lossCoefficient[l];
        m_arriving[l] = m_low2[l] + m_lossShelf[l] * (x - m_low2[l]);
    }

    for (WaveguidePipe *pipe : m_pipes) pipe->scatter(m_arriving.data(), m_leaving.data());

    for (int l = 0; l < lines; ++l) {
        m_write[l] = (m_write[l] + 1) & m_mask[l];
        buffer[m_start[l] + m_write[l]] = m_leaving[l];
    }

    if (++m_settleCount == SettleSteps) {
        m_settleCount = 0;
        for (WaveguidePipe *pipe : m_pipes) pipe->settle(dt, SettleSteps);
        for (int l = 0; l < lines; ++l) {
            m_maxShift[l] = std::max(std::min(MaxShift, m_delay[l] - 3.0f), 0.0f);
        }
    }
}
