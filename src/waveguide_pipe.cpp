#include "../include/waveguide_pipe.h"

#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>

namespace {
    constexpr double R = constants::R;
    // A catalyst's honeycomb lets this share of its face through (as GasPipe has it).
    constexpr double ChannelOpenShare = 0.75;
    // The most a part of a wave may arrive sooner or later than its time, in steps, and how fast that may
    // change: half a step each step, so that the parts of a wave never overtake each other and a front grows
    // steep without becoming a true shock, which sampled would alias into hiss (as in DuctFilter).
    constexpr float MaxShift = 24.0f, MaxShiftRate = 0.5f;
    // Later by far more in an intake runner: against air that rushes in at Mach 0.5 a wave takes twice its time. At no more
    // than MaxShift late, the front that ends the suction came 0.8 ms early to the plenum, before it had grown steep. (In
    // exhausts, twice as many blew up of those made up to be extreme.)
    constexpr float MaxLate = 120.0f;
    // Over how much of the room for the gas that came in last its temperature is taken where it leaves, half of that
    // from what has left already: fronts are never sharp.
    constexpr double HotEdge = 0.1;
    // How long the waves keep the room that hotter gas took beyond its mass (s), until the walls and the gas around it
    // have cooled it. Never given back, a runner's waves were pumped up; 3 to 8 ms fit GasPipe about as well.
    constexpr double OwedTime = 0.005;
    // The most of that, as a share of what the piece holds.
    constexpr double MostOwed = 0.5;
    // How much of the delay of an intake runner's mouth is taken off the way there. 0.8 fits GasPipe as well over all, but
    // a runner of a metre, as a 2JZ has, worse.
    constexpr double MouthDelay = 0.65;
    // What each sample counts for in a shock's speed beside how much the wave changes there (Pa).
    constexpr float LeastChange = 0.1f;
    // How far what is read between samples may lie outside them (Pa).
    constexpr float Overshoot = 300.0f;
    // How much the wave it meets slows a wave against how much its own pressure speeds it.
    constexpr float Crossing = 4.0f / 6;
    // The most a wave may change from one written sample to the next (Pa).
    constexpr float FrontJump = 40000.0f;
    // How much of what a front held back is given back in each step.
    constexpr float OwedRate = 1.0f / 32;
    // A silencer is cut into pieces about this long (m), at least 2 and at most MaxPieces.
    constexpr double LinerSpacing = 0.04;
    constexpr int MaxPieces = 16;
    // How much more the flow past a silencer's packing counts for being gathered at the junctions between its pieces,
    // where nearly all of the silencer's width is packing.
    constexpr double Gathered = 0.12;
    // The outside air drawn into an exhaust (Parameters::drawsAir): how far its front is mixed with the gas on either
    // side of it (m): at the open end, how much wider with each metre it has come in, and at most. As it leaves, the flow
    // jumps, which is most of what an exhaust sounds of above 1 kHz at low speeds: with 2 cm there it was 10 to 20 dB too
    // quiet. Further in, a sharp front is heard at each piece it passes (6 dB too much at 2 kHz in a VTEC).
    constexpr double AirMixed = 0.003, AirMixing = 0.3, AirMixedMost = 0.03;
    // How far it may move from one settling to the next before its front is widened (m), by twice what is above it: as
    // sharp at several hundred m/s, twice as many extreme exhausts blew up.
    constexpr double AirAtOnce = 0.008;
    // The longest pieces of the section it comes in through, and how far in it is followed (m).
    constexpr double AirPiece = 0.065, AirReach = 1.0;
    // How fast the delays may glide where it comes and goes, in steps a step.
    constexpr float AirGlide = 0.3f;
    // How much a silencer's pieces differ in length from their mean, at most (a share of it).
    constexpr double PieceSpread = 0.35;
    // The longest piece of any other section (m).
    constexpr double MaxPieceLength = 0.25;
    // The moving part of the wave that sets the shift: smoothed above this, so that the shift follows the pulse
    // and not its hiss, and less its mean below the other. A steady pressure doesn't speed sound up: gas at the
    // same temperature carries it as fast at any pressure, so a runner's vacuum must not slow its waves.
    constexpr double MeanCutoffHz = 10.0;
    // How many times as hot gas gets as its pressure rises to `ratio` times what it was, ratio^kappa: within 1 % from a
    // quarter to four times.
    double adiabatic(double ratio, double kappa) {
        return (2 + (1 + kappa) * (ratio - 1)) / (2 + (1 - kappa) * (ratio - 1));
    }

    // The most of a section's gas that is told apart as having come in last through either of its faces: and in a pipe
    // that hot gas is blown back into (see Parameters::followsHotGas).
    constexpr double SlugShare = 0.4, HotSlugShare = 0.8;
    // Such a pipe is one piece up to the first length (m). A longer one is cut in two, so that waves meet each other about
    // where they do: in one piece, the wave that fills the cylinder came too late, and a 4AGE at 7500 rpm made 15 % too
    // much torque. The piece at the valve is this share of it, for the hot gas to stay within, but no longer than that.
    constexpr double HotWholeLength = 0.24, HotValveShare = 0.8, HotPieceLength = 0.45;
    // How fast a delay glides to where the temperature and the flow put it, in steps per step: the 0.2 % it
    // bends the pitch while it moves is below hearing, and a cold exhaust warms in about half a second.
    constexpr float DelayGlide = 0.002f;
    // The temperatures, walls and delays are worked out again every this many steps.
    // A section holds A L (Gamma pa + p) / c^2 of gas, p the mean pressure of its waves about the outside
    // air's pa: the gas law with p / c^2 for what sound compresses. One ratio of heat capacities for all, so
    // that this is the mass the waves keep, from which a section's pressure follows when its gas warms.
    constexpr double Gamma = 1.4;
    // A square channel's laminar friction, as GasPipe has it: the drop in pressure per metre is this times
    // mu u / d^2.
    constexpr double ChannelFriction = 28.5;
    // The least pressure at a pipe's face (Pa).
    constexpr double MinPressure = 1000;
    // The Fanning friction factor of the walls, as for turbulent flow at a Reynolds number of about 60000.
    constexpr double PipeFanning = 0.005;
    // How often the pipes settle (Hz). What changes then is heard as a line at this rate, however smoothly
    // it is spread: every 16 steps at 40 kHz it screeched at 2.5 kHz, every 8 it stood 11 dB out at 5 kHz.
    // At 10 kHz it is at the top of what the synthesizer passes, for 0.1 s more a second of sound. Most of it was the
    // junctions' losses, which jumped: since they don't, an F20C's stands 4 dB out instead of 8 there, but at 5 kHz
    // still 12.
    constexpr double SettleRate = 10000;
    // How long it takes a pipe's waves to come to the gas it holds, when they stray (s).
    constexpr double LevelTime = 0.03;
    // The speed of sound and the mean flow the delays follow are smoothed over these times (s): the sound
    // would otherwise be bent by every pulse of hot gas that passes.
    constexpr double SpeedSmoothing = 0.005;
    // The lowest speed of sound a line has room for (m/s), against the mean flow.
    constexpr double SlowestWave = 200.0;
    constexpr double MinTemperature = 200.0, MaxTemperature = 1500.0;
    // As for GasPipe's walls: Colburn's factor, Pr^(-2/3) for air's Prandtl number of 0.7.
    constexpr double Colburn = 1.2685;

    float lowPassCoefficient(double cutoff, double sampleRate) {
        return static_cast<float>(1.0 - std::exp(-2.0 * constants::pi * cutoff / sampleRate));
    }

    double speedOfSound(double T) {
        return std::sqrt(GasSystem::heatCapacityRatioAt(T) * R * T / GasPipe::molarMass());
    }

    // The waves are Riemann's invariants, in pascals: x = w+ + w- is 2 rho0 a0 (a - a0) / (gamma - 1) about the
    // outside air's pressure pa, which is the pressure p - pa where they are small. Gas can't go below nothing,
    // and waves of either sign carry it by y = a / a0 = 1 + x / (7 pa) (2 gamma / (gamma - 1) = 7, for air's
    // gamma of 1.4): p = pa y^7, its density against that at pa y^5. The least y is that of MinPressure.
    constexpr double WaveExponent = 7.0;
    // The least y: that of a hundredth of the outside air's pressure.
    constexpr double LeastRatio = 0.5172;
    // The most that a settling moves a section's waves for the gas missing in them, in shares of the outside air's
    // pressure. Near a vacuum it takes ever more of it to bring a little gas, and without a limit it ran away.
    constexpr double LeadLimit = 0.01;
    // How closely the flows at a junction must agree (kg/s). A tolerance of a thousandth of the flow hissed: whether
    // they were corrected once more changed from step to step.
    constexpr double FlowTolerance = 1e-8;
    double ratioOf(double x, double pa) {
        return std::max(1 + x / (WaveExponent * pa), LeastRatio);
    }
    double pressureOf(double x, double pa) {
        const double y = ratioOf(x, pa), y2 = y * y;
        return pa * y2 * y2 * y2 * y;
    }
    double densityRatio(double x, double pa) {
        const double y = ratioOf(x, pa), y2 = y * y;
        return y2 * y2 * y;
    }
    double invariantOf(double p, double pa) {
        return WaveExponent * pa * (std::pow(std::max(p, 1000.0) / pa, 1 / WaveExponent) - 1);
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

        // psi^2.
        double psi2(double r, double g) const {
            // A ratio that is no number (a pipe gone wrong) passes nothing, rather than reading outside the table.
            // One below zero, as the search for an end's pressure may try, is choked.
            if (std::isnan(r)) return 0;
            const double x = std::clamp(r, 0.0, 1.0) * RatioSteps;
            const double y = (std::clamp(g, GammaMin, GammaMax) - GammaMin) * (GammaSteps / (GammaMax - GammaMin));
            const int i = std::min(static_cast<int>(x), RatioSteps - 1), j = std::min(static_cast<int>(y), GammaSteps - 1);
            const double s = x - i, t = y - j;
            const double low = square[j][i] + (square[j][i + 1] - square[j][i]) * s;
            const double high = square[j + 1][i] + (square[j + 1][i + 1] - square[j + 1][i]) * s;
            return std::max(low + (high - low) * t, 0.0);
        }
    };

    const NozzleTable &nozzleTable() {
        static const NozzleTable table;
        return table;
    }

    // Where the next pipe's floats start after these, never on the same cache line: another thread may write them.
    int apart(int floats) {
        constexpr int Line = 16;
        return (floats + 2 * Line - 1) / Line * Line;
    }

    int ringSize(double samples) {
        int n = 16;
        while (n < samples) n *= 2;
        return n;
    }
}

// None, as tools/waveguide_fit.cpp measures against GasPipe: a plain pipe's waves match GasPipe's within 0.3 dB
// to 4 kHz, and a catalyst's within 0.2 dB to 800 Hz by its channels' friction at the junctions alone (above
// 1 kHz it passes 3 to 5 dB more). A fitted loss on top of that friction took the same twice.
WaveguidePipe::Loss WaveguidePipe::lossOf(const Section &) {
    return {};
}

// Fitted against GasPipe, whose cells of 1 cm smear a sudden change of width over one and lose the highs of
// what crosses or bounces off it (tools/waveguide_fit.cpp transmission wide): from a 2 in pipe into one of 4,
// 6 and 8 in and out again, 1.0, 1.4 and 1.8 dB more at 2 kHz than the waveguide in air at 298 K, 2.7, 3.4 and
// 4.1 dB at 3.2 kHz, and about half of that at 700 K. A pole at 21.3 c / sqrt(ln ratio) Hz at each change
// gives those within about 1 dB to 3.2 kHz. Without it, the tube between a shut throttle and the airbox rang on
// for a second at 1-5 kHz, where GasPipe's died away in a tenth to a fifth of that.
// Most of it is the cells' loss, not the pipe's: see Parameters::jumpLoss.
WaveguidePipe::Loss WaveguidePipe::jumpLoss(double area, double nextArea, double c) {
    constexpr double PerSpeed = 21.3;
    const double ratio = std::max(area, nextArea) / std::max(std::min(area, nextArea), 1e-9);
    if (ratio < 1.1) return {};
    Loss loss;
    loss.cutoff = PerSpeed * c / std::sqrt(std::log(ratio));
    loss.order = 1;
    loss.pass = 0;
    return loss;
}

WaveguidePipe::WaveguidePipe() {
    /* void */
}

WaveguidePipe::~WaveguidePipe() {
    /* void */
}

void WaveguidePipe::initialize(const Parameters &params) {
    m_followsHotGas = params.followsHotGas;
    m_ambientPressure = params.ambientPressure;
    m_initialPressure = params.pressure;
    m_ambientTemperature = params.ambientTemperature;
    m_jumpLoss = params.jumpLoss;
    m_ambientDensity = params.ambientPressure * molarMass() / (R * params.ambientTemperature);
    m_heatTransfer = params.heatTransfer;
    m_outsideHeat = params.outsideHeat;
    m_sections.clear();
    m_firstPiece.clear();
    m_liners.clear();
    m_linersSettled = false;
    // Each piece's packing, per metre, by the section it was cut from.
    std::vector<int> cutFrom;
    for (size_t index = 0; index < params.sections.size(); ++index) {
        const Section &s = params.sections[index];
        SectionState state;
        state.loss = (index < params.losses.size()) ? params.losses[index] : lossOf(s);
        state.loss.order = std::clamp(state.loss.order, 0.0, static_cast<double>(MaxLossOrder));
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
        state.fibre = params.wallTemperature;
        state.c = speedOfSound(params.temperature);
        state.pressure = params.pressure;
        state.meanInvariant = invariantOf(params.pressure, params.ambientPressure);
        state.ratio = ratioOf(state.meanInvariant, params.ambientPressure);
        state.density = densityRatio(state.meanInvariant, params.ambientPressure);
        state.admittance = state.area * state.ratio / state.c;
        state.stepTemperature.set(state.temperature);
        state.restTemperature = state.temperature;
        state.stepRest.set(state.restTemperature);
        state.stepSpeed.set(state.c);
        state.stepCool.set(1);
        state.stepPerAir.set(1);
        // A silencer in short pieces, its packing at the junctions between them: short enough that the
        // sound it takes most of (to 2 kHz) sees it as spread along the pipe. Other sections in pieces no
        // longer than a strong wave can steepen along, at no more than MaxShiftRate a step.
        const bool packed = params.packing && s.kind == Kind::Packed && s.packingArea > 0;
        const double longest = packed ? LinerSpacing : (params.drawsAir && index + 1 == params.sections.size()) ? AirPiece
            : MaxPieceLength;
        const bool hot = params.followsHotGas && index + 1 == params.sections.size();
        const double atValve = std::min(HotValveShare * state.length, HotPieceLength);
        const int pieces = !hot ? std::clamp(static_cast<int>(std::ceil(state.length / longest)), packed ? 2 : 1, MaxPieces)
            : state.length <= HotWholeLength ? 1
            : 1 + std::clamp(static_cast<int>(std::ceil((state.length - atValve) / HotPieceLength)), 1, MaxPieces - 1);
        state.length /= pieces;
        if (index >= params.losses.size()) {
            Section piece = s;
            piece.length = state.length;
            state.loss = lossOf(piece);
        }
        else {
            // Each piece takes its share: the poles divided among them, and what gets past multiplied up again.
            state.loss.order /= pieces;
            state.loss.pass = std::pow(state.loss.pass, 1.0 / pieces);
        }
        state.admittance = state.area * state.ratio / state.c;
        state.stepAdmittance.set(state.admittance);
        state.airAdmittance = state.admittance;
        m_firstPiece.push_back(pieceCount());
        // A silencer's pieces are of unequal lengths, up to a third longer or shorter than the mean: packing
        // at equal steps would ring where half a wavelength fits between them (about 5.5 kHz in hot gas).
        double weights[MaxPieces], sum = 0;
        for (int k = 0; k < pieces; ++k) sum += (weights[k] = packed ? 1 + PieceSpread * std::sin(2.39996 * (k + 1)) : 1);
        for (int k = 0; k < pieces; ++k) {
            SectionState piece = state;
            piece.length = state.length * pieces * weights[k] / sum;
            if (hot && pieces > 1) piece.length = (k + 1 == pieces) ? atValve : (state.length * pieces - atValve) / (pieces - 1);
            m_sections.push_back(piece);
            cutFrom.push_back(packed ? static_cast<int>(index) : -1);
        }
    }

    // Each piece's packing goes half to the junction before it and half to the one after; at an end of the
    // pipe, all to the one junction it has.
    const int n = pieceCount();
    std::vector<double> linerLength(std::max(n - 1, 0), 0.0);
    std::vector<int> linerFrom(std::max(n - 1, 0), -1);
    for (int i = 0; i < n && n > 1; ++i) {
        if (cutFrom[i] < 0) continue;
        const int before = (i > 0) ? i - 1 : i, after = (i < n - 1) ? i : i - 1;
        for (const int junction : { before, after }) {
            linerLength[junction] += 0.5 * m_sections[i].length;
            if (linerFrom[junction] < 0) linerFrom[junction] = cutFrom[i];
        }
    }
    for (int j = 0; j + 1 < n; ++j) {
        if (linerFrom[j] < 0) continue;
        LinerState liner;
        liner.length = linerLength[j];
        GasPipe::packingLayers(params.sections[linerFrom[j]], liner.resistance, liner.inertance, liner.volume);
        // Packing gathered at junctions a distance d apart takes more of a wave than the same spread along the
        // pipe, 5 dB more in half a metre at 1 kHz. Expanding what a piece of the spread one does, the holes'
        // inertance less d^2 / (12 A) makes up for it; not all of it is there to take where d is long.
        const double pipeArea = params.sections[linerFrom[j]].area;
        liner.inertance[0] -= std::min(liner.length * liner.length / (12 * pipeArea), 0.6 * liner.inertance[0]);
        // With gas flowing past it, it still took 1 dB more at 1 kHz and 2 dB at 2 kHz, from Mach 0.1 to 0.4. The flow
        // counted this much more makes up for most of that. In a resonator hardly wider than its pipe there is nothing to
        // make up for, and it would whistle. One with little packing still did, the more the narrower it is: what the
        // flow gives back was more than the few fibres take, and a racing silencer whistled 60 dB louder than GasPipe's
        // at 4 kHz. A wide one with a tenth of the packing needs this, though: without, it takes 10 dB too much at 2 kHz.
        const double packingArea = params.sections[linerFrom[j]].packingArea;
        const double packing = params.sections[linerFrom[j]].packing, fibre = packing * packingArea / pipeArea;
        const double packed = std::clamp((packing - 0.05) / 0.05, 0.0, 1.0) * std::clamp((fibre - 0.12) / 0.05, 0.0, 1.0);
        liner.carried = packed * (1 + Gathered * packingArea / (pipeArea + packingArea));
        // The packing at the pressure of the gas, and at its temperature.
        for (int k = 0; k < GasPipe::PackingLayers; ++k) {
            liner.layers[k] = params.pressure * molarMass() / (R * params.temperature) * liner.volume[k];
        }
        m_sections[j].liner = static_cast<int>(m_liners.size());
        m_liners.push_back(liner);
    }
    m_airPieces = 0;
    m_airRoom = 0;
    for (int i = n - 1; params.drawsAir && i > 0; --i) {
        const SectionState &s = m_sections[i];
        if (s.kind == Kind::Honeycomb || std::abs(s.area - m_sections.back().area) > 1e-3 * s.area || m_airRoom + s.length > AirReach) break;
        m_airRoom += s.length;
        ++m_airPieces;
    }
    m_airDrawn = m_airBefore = -AirMixed;
    m_airTemperature = params.ambientTemperature;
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
    prepare(dt, start, end);
    runAlone();
    finish();
}

void WaveguidePipe::runAlone() {
    if (m_ownBank == nullptr) {
        m_ownBank = std::make_unique<WaveguideBank>();
        m_ownBank->add(this);
    }
    m_ownBank->run();
}

double WaveguidePipe::volumePressure(const EndState &e) const {
    if (e.group < 0 || m_bank == nullptr) return e.end.pressure;
    // What the ends before this one took in this step, and what those after it took in the last one: counting the
    // first alone, the first pipe on a plenum always found it a little fuller than the last. The 2JZ's cylinders
    // got up to 1.3 % more or less air than each other, and its intake sounded at half its firing rate.
    const double others = m_bank->m_taken[e.group] + m_bank->m_expected[e.group] - e.taken;
    return std::max(e.end.pressure - e.stiffness * others, MinPressure);
}

void WaveguidePipe::take(EndState &e, double mass) {
    if (e.group < 0 || m_bank == nullptr) return;
    m_bank->m_taken[e.group] += mass;
    m_bank->m_expected[e.group] -= e.taken;
    e.taken = mass;
}

void WaveguidePipe::prepare(double dt, const End &start, const End &end) {
    m_dt = dt;
    m_ends[0].end = start;
    m_ends[1].end = end;
    for (EndState &e : m_ends) {
        End &x = e.end;
        e.stiffness = 0;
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
        // gamma p / m, but from the temperature and the size, which an empty volume has too: from its pressure
        // and mass, a volume all but emptied had no end of it, and a little gas pushed in made it explode.
        const double size = x.volume->volume();
        e.stiffness = (size > 0) ? x.gamma * R * std::max(x.temperature, MinTemperature) / (molarMass() * size) : 0.0;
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

void WaveguidePipe::SectionState::Slug::add(double mass, double T, double room) {
    // Gas of about the same temperature makes one layer, and so does anything thinner than a fiftieth of the room.
    const bool joins = count > 0 && (layers[count - 1].mass < 0.02 * room
        || std::abs(layers[count - 1].heat - T * layers[count - 1].mass) < 0.05 * layers[count - 1].heat);
    if (!joins) {
        if (count == MostLayers) {
            // The two innermost become one.
            layers[1].mass += layers[0].mass;
            layers[1].heat += layers[0].heat;
            for (int i = 1; i < count; ++i) layers[i - 1] = layers[i];
            --count;
        }
        layers[count++] = {};
    }
    layers[count - 1].mass += mass;
    layers[count - 1].heat += mass * T;
    // What has come further in than there is room for is the rest's.
    double over = this->mass() - room;
    while (over > 0 && count > 0) {
        if (layers[0].mass > over) {
            layers[0].heat *= 1 - over / layers[0].mass;
            layers[0].mass -= over;
            break;
        }
        over -= layers[0].mass;
        for (int i = 1; i < count; ++i) layers[i - 1] = layers[i];
        --count;
    }
}

double WaveguidePipe::SectionState::Slug::take(double mass, double restT) {
    double heat = 0;
    while (count > 0) {
        Layer &layer = layers[count - 1];
        if (layer.mass > mass) {
            const double part = layer.heat * (mass / layer.mass);
            layer.heat -= part;
            layer.mass -= mass;
            return heat + part;
        }
        heat += layer.heat;
        mass -= layer.mass;
        --count;
    }
    return heat + mass * restT;
}

double WaveguidePipe::SectionState::Slug::temperature(double mass, double restT) const {
    double heat = 0, left = mass;
    for (int i = count - 1; i >= 0; --i) {
        if (layers[i].mass >= left) return (heat + layers[i].heat * (left / layers[i].mass)) / mass;
        heat += layers[i].heat;
        left -= layers[i].mass;
    }
    return (heat + left * restT) / mass;
}

void WaveguidePipe::SectionState::Slug::warm(double to, double share) {
    for (int i = 0; i < count; ++i) layers[i].heat += (to * layers[i].mass - layers[i].heat) * share;
}

void WaveguidePipe::enter(SectionState &s, int side, double mass, double T) {
    s.massIn += mass;
    s.heatIn += mass * T;
    s.slugs[side].add(mass, T, s.slugRoom);
}

// Mixed with all of a section's gas at once, what a swinging plenum pushed a few centimetres into its tube
// and drew back out left its heat behind all along it: with the airbox at its resonance the tube was 40 K
// too warm and the next section 35 K, which moved the resonance and cost the engine air.
double WaveguidePipe::leave(SectionState &s, int side, double mass) {
    const double T = (mass > 0) ? s.slugs[side].take(mass, s.restTemperature) / mass : s.restTemperature;
    // Its own temperature stands for all of its gas: it moves by how far this gas was from it.
    s.heatIn -= mass * (T - s.temperature);
    return T;
}

// The face where the pipe meets a volume through a restriction of flow constant k, as x (see invariantOf):
// the wave arriving, w, and the one it sends back, x - w, make the mass flow into the pipe Y r (x - 2 w), r
// the density at the face against the reference's, and the nozzle passes m'(p(x)) between the volume and the
// face. The volume's pressure is the one it has at the end of the step, after m' dt has left it, and what the
// ends worked out before this one took (in the order of the bank's pipes): worked out from the start of the
// step, a small volume behind a wide pipe overshot the face within the step and back in the next, and
// whistled (the Audi i5's 50 cc exhaust runners at 25 us, at 2.3 kHz), or emptied below nothing (the LFA's).
// The flow falls as x rises, so there is one root, between x with the restriction shut (2 w) and the
// volume's own: bracketed there, and found by regula falsi (the Illinois kind) from both ends and the last
// step's face. Out of the pipe, the gas leaves at the face's pressure and the pipe's temperature; into it,
// from the volume at rest.
double WaveguidePipe::orifice(EndState &e, const SectionState &s, double k, float arriving, double *hotness) const {
    const NozzleTable &table = nozzleTable();
    const double M = molarMass();
    const double pv = volumePressure(e), Tv = e.end.temperature, gv = e.end.gamma;
    const double Tp = s.stepTemperature, gp = GasSystem::heatCapacityRatioAt(Tp);
    const double fromVolume = M * k / std::sqrt(R * Tv), perPipe = M * k / std::sqrt(R * Tp);
    const double shut = 2.0 * arriving;
    const double Y = s.airAdmittance, pa = m_ambientPressure;
    const double soften = e.stiffness * m_dt;
    const auto flowOf = [&](double x) { return Y * densityRatio(x, pa) * (x - shut); };
    // How much hotter than the section's gas what leaves the pipe is, and what enters it: it takes as much more room,
    // which is what the waves see. Counted as dense as the runner's, burnt gas blown back into it moved the charge
    // far too little, and engine bays were up to 15 dB too quiet above 500 Hz.
    const double edge = HotEdge * s.slugRoom;
    const double hotOut = (m_followsHotGas && edge > 0)
        ? std::clamp(0.5 * (s.slugs[&e - m_ends].temperature(edge, s.restTemperature) / s.stepRest + e.passed), 0.1, 10.0) : 1.0;
    const double hotIn = m_followsHotGas ? std::clamp(Tv / s.stepRest * e.cooling, 0.1, 10.0) : 1.0;
    const double intoWaves = fromVolume * hotIn, outOfWaves = perPipe * std::sqrt(hotOut);
    // Out of the pipe, the gas comes to the restriction with its speed: from p + rho u^2 / 2 at the face. From
    // p alone, an intake runner's charge lost its speed at the valve, and the engines breathed less than with
    // the Euler pipes, more so the faster they ran (the F20C at 8100 rpm 15% less torque, 9% with it).
    const double perDensity = M / (R * Tp);
    // What the waves bring less what the restriction lets through, both squared and with their signs: the flow
    // through it goes with the root of the drop, infinitely steep where the flow turns round, its square doesn't.
    const auto g = [&](double x) {
        const double flow = flowOf(x), squared = flow * std::abs(flow);
        const double p = pressureOf(x, pa);
        const double after = std::max(pv - soften * flow / ((flow > 0) ? hotIn : hotOut), 0.0);
        if (after >= p) return squared - intoWaves * intoWaves * after * after * table.psi2(p / after, gv);
        const double density = p * perDensity / hotOut;
        const double u = flow / (p * perDensity * s.area);
        const double total = p + 0.5 * density * u * u;
        return squared + outOfWaves * outOfWaves * total * total * table.psi2(std::min(after / total, 1.0), gp);
    };

    // With no flow the face stands at `shut`, with no drop across the restriction at `volume`; g rises with x
    // and changes its sign between the two.
    const double volume = invariantOf(pv, pa);
    *hotness = (volume > shut) ? hotIn : hotOut;
    if (shut == volume) return shut;
    double low = std::min(shut, volume), high = std::max(shut, volume);
    constexpr double Tolerance = 1e-2;
    // The face stands at about the same share of the way between them as in the last step, and g rises about as
    // fast as it did there: by the secant from those it takes three tries. Where that goes slowly, the bracket
    // halves.
    double x = shut + e.share * (volume - shut);
    double fx = g(x), slope = e.slope, last = high - low;
    for (int i = 0; i < 60; ++i) {
        if (!(fx != 0)) break;
        ((fx < 0) ? low : high) = x;
        if (high - low < Tolerance) break;
        double next = x - fx / slope;
        if (!(next > low && next < high) || (i > 2 && std::abs(next - x) > 0.5 * last)) next = 0.5 * (low + high);
        const double moved = next - x;
        if (std::abs(moved) < Tolerance) {
            x = next;
            break;
        }
        last = std::abs(moved);
        const double fn = g(next);
        const double steepness = (fn - fx) / moved;
        if (steepness > 0) slope = steepness;
        x = next;
        fx = fn;
    }
    e.share = std::clamp((x - shut) / (volume - shut), 0.0, 1.0);
    e.slope = slope;
    return x;
}

float WaveguidePipe::mostLate() const {
    return m_followsHotGas ? MaxLate : MaxShift;
}

// The wave that comes back at least where one of x flows out of a pipe, for the gas to go no faster than its own sound:
// with u / a0 = 5 (x - b) / (7 pa) and c / a0 = y, u = c gives b = (4 x - 7 pa) / 6. Without it, strong pulses through
// a narrow pipe left at up to Mach 3, sucked it down to 1 kPa and blew it up.
double WaveguidePipe::slowestBack(double x, double pa) {
    return (4.0 * x - WaveExponent * pa) / 6;
}

// The same for a wave going in: the strongest that may meet one of x coming back, for a tenth more than the speed of
// sound. With just that, it was the wave that an open end had sent back for the last one at its own limit, each allowed
// no more than the other already had: a pipe's flow stuck where it had first reached the speed of sound, at a sixth of
// GasPipe's with 14 bar behind it. (1.05 to 1.4 give the same.)
double WaveguidePipe::fastestOn(double x, double pa) {
    constexpr double Mach = 1.1;
    return ((5 + Mach) * x + Mach * WaveExponent * pa) / (5 - Mach);
}

// The mass flow out of a section, through a face where a wave of a arrives and one of x leaves.
double WaveguidePipe::flowOf(double admittance, double a, double x, double pa) {
    return admittance * densityRatio(a + x, pa) * (a - x);
}

// The wave that leaves where one of a arrives and q flows out, close to x: by Newton's method, mostly in one step.
double WaveguidePipe::leavingWave(double admittance, double a, double q, double x, double pa) {
    const double least = slowestBack(a, pa), most = fastestOn(a, pa), scale = 1 / (WaveExponent * pa);
    x = std::clamp(x, least, most);
    for (int pass = 0; pass < 6; ++pass) {
        // The flow (see flowOf), and how much less it is for each pascal more of x: nothing where the gas reaches the
        // speed of sound, so no less than three tenths of what it is for gas at rest.
        const double y = std::max(1 + scale * (a + x), LeastRatio), y2 = y * y, y4 = y2 * y2;
        const double missing = admittance * y4 * y * (a - x) - q;
        if (std::abs(missing) <= FlowTolerance) break;
        const double change = missing / (admittance * std::max(y4 * (y - 5 * scale * (a - x)), 0.3));
        x = std::clamp(x + change, least, most);
        // What a step leaves wrong goes with its square: about 10 / (7 pa) of it, and up to 3 times that where the gas
        // is dense.
        if (30 * scale * admittance * change * change <= FlowTolerance) break;
    }
    return x;
}

float WaveguidePipe::endWave(EndState &e, const SectionState &s, float arriving, double *flowIn, double *face) const {
    const End &end = e.end;
    const double pa = m_ambientPressure;
    e.hotness = 1;
    if (end.type == End::Type::Closed || (end.type == End::Type::Orifice && end.flowK <= 0)) {
        *flowIn = 0;
        *face = pressureOf(2.0 * arriving, pa) - pa;
        e.share = 0;
        return arriving;
    }

    if (end.type == End::Type::Open) {
        // As at GasPipe's open end, for the low frequencies: gas flowing out leaves at the outside air's
        // pressure, so they come back inverted; air drawn in from rest loses 1/2 rho u^2 of it on the way. With
        // x the wave leaving less the one coming back (the flow out times rho c), the face's pressure is
        // 2 w - x, and drawn in, 2 w - x = -rho0 x^2 / (2 (rho c)^2): the root of that which is 2 w for small w.
        e.lowPass += (arriving - e.lowPass) * e.lowPassCoefficient;
        const double w = e.lowPass;
        double x = 2 * w;
        if (w < 0) {
            const double impedance = pa * molarMass() / (R * s.stepTemperature) * s.stepSpeed;
            const double scale = impedance * impedance / m_ambientDensity;
            // Drawn in from rest, the air reaches the speed of sound at the mouth at most: the root of
            // 2 cp T0 (gamma - 1) / (gamma + 1), as at GasPipe's end, with air's gamma of 1.4.
            const double choked = impedance * std::sqrt(Gamma * 2 / (Gamma + 1) * pa / m_ambientDensity);
            x = std::max(scale * (1 - std::sqrt(1 - 4 * w / scale)), -choked);
        }
        // Flowing out, it reaches the speed of sound at the mouth at most, and what presses harder than that leaves it
        // above the outside air's pressure.
        const float reflected = static_cast<float>(std::max(w - x, slowestBack(arriving, pa)));
        const double at = static_cast<double>(arriving) + reflected;
        *flowIn = -s.airAdmittance * densityRatio(at, pa) * (arriving - reflected);
        *face = pressureOf(at, pa) - pa;
        return reflected;
    }

    // The mouth of an intake runner radiates short waves into the plenum, as an open end does. Reflected in full, with
    // nothing else in a pipe that short to take them, what the valve does to the gas went on ringing in it at 4 to 8 kHz,
    // and could be heard through the throttle.
    const float all = arriving;
    if (end.type == End::Type::Volume && m_followsHotGas) {
        e.lowPass += (arriving - e.lowPass) * e.lowPassCoefficient;
        arriving = e.lowPass;
    }
    const auto radiate = [&](float back) {
        if (all != arriving) {
            const double x = static_cast<double>(all) + back;
            *flowIn = -s.airAdmittance * densityRatio(x, pa) * (all - back) / e.hotness;
            *face = pressureOf(x, pa) - pa;
        }
        return back;
    };

    // Straight into a volume, the gas leaving the pipe meets the volume's pressure and loses its speed
    // there (as at GasPipe's end), as fast as the sound in it at most.
    if (end.type == End::Type::Volume) {
        const double pv = volumePressure(e);
        const double volume = invariantOf(pv, pa);
        if (2.0 * arriving > volume) {
            // The volume's pressure as at the end of the step, having taken in what flows (see orifice): it
            // rises by the stiffness times the mass, and its x by that over dp/dx = y^6.
            const double r = densityRatio(volume, pa);
            const double y = ratioOf(volume, pa);
            const double soften = e.stiffness * m_dt * s.airAdmittance * r / (y * y * y * y * y * y);
            double outflow = s.airAdmittance * r * (2.0 * arriving - volume) / (1 + soften);
            double x = volume + soften * outflow / (s.airAdmittance * r);
            // What presses harder than the speed of sound leaves it above the volume's pressure, and as much denser.
            // Counted as dense as in the volume, the pulses from the valves lost a quarter of their height on their way
            // into the collector.
            const double least = arriving + slowestBack(arriving, pa);
            if (x < least) {
                x = least;
                outflow = s.airAdmittance * densityRatio(x, pa) * (2.0 * arriving - x);
            }
            *flowIn = -outflow;
            *face = pressureOf(x, pa) - pa;
            return radiate(static_cast<float>(x - arriving));
        }
    }

    // Through a restriction into a volume: a valve or the throttle; or drawn from a volume as wide as the
    // pipe, from rest.
    const double wide = s.area / std::sqrt(molarMass());
    const double k = (end.type == End::Type::Volume) ? wide : std::min(end.flowK, wide);
    const double x = orifice(e, s, k, arriving, &e.hotness);
    // As dense as the gas at the face, where it meets the restriction: with the section's mean, the runners
    // filled the cylinders as small waves do, and the VTEC lost 85% of its torque at 7560 rpm (14% with it).
    *flowIn = s.airAdmittance * densityRatio(x, pa) * (x - 2.0 * arriving) / e.hotness;
    *face = pressureOf(x, pa) - pa;
    return radiate(static_cast<float>(x - arriving));
}

void WaveguidePipe::glideOn(const float *arriving, const float *leaving) {
    const double dt = m_dt;
    if (!m_linersSettled) settleLiners(dt);
    if (!m_gasCounted) {
        for (SectionState &s : m_sections) s.gas = heldGas(s);
        m_gasCounted = true;
    }
    for (SectionState &s : m_sections) {
        s.stepTemperature.step();
        s.stepRest.step();
        s.stepAdmittance.step();
        s.airAdmittance = s.stepAdmittance;
        s.stepSpeed.step();
        for (Ramp *x : { &s.lossForward, &s.lossBackward, &s.speedForward, &s.speedBackward, &s.resistance }) x->step();
    }
    for (int i = pieceCount() - m_airPieces; i < pieceCount(); ++i) {
        SectionState &s = m_sections[i];
        s.stepCool.step();
        s.stepPerAir.step();
        const double cooled = std::sqrt(s.stepCool), pace = cooled * s.stepPerAir;
        s.airAdmittance = s.stepAdmittance / cooled;
        if (pace == s.pace) continue;
        // Its waves keep the pressure and the gas's speed, 5 a0 (x+ - x-) / (7 pa), as a0 changes with what is in it: in
        // every step by what it changes, as gliding beside it they made a line at the rate of the settling.
        const float apart = 0.5f * (arriving[s.forward] + leaving[s.forward] - arriving[s.backward] - leaving[s.backward]);
        const float share = static_cast<float>(0.5 * (s.pace / pace - 1)), turn = apart * share;
        s.pace = pace;
        // Their means by what those are apart. Turned as the waves are, always as the air came in, they drifted to half
        // an atmosphere, and the waves passed the cold air in a third of their time.
        const float turnMean = (m_bank->m_mean[s.forward] - m_bank->m_mean[s.backward]) * share;
        m_bank->raiseNow(s.forward, turn, turnMean);
        m_bank->raiseNow(s.backward, -turn, -turnMean);
        // And so does what the ends hold of them.
        if (i == 0) m_ends[0].lowPass -= turn;
        if (i == pieceCount() - 1) m_ends[1].lowPass += turn;
    }
    m_endsMet = 0;
}

bool WaveguidePipe::meetEnds(const float *arriving, float *leaving) {
    const double dt = m_dt;
    const SectionState &first = m_sections.front(), &last = m_sections.back();
    for (int &i = m_endsMet; i < 2; ++i) {
        EndState &e = m_ends[i];
        std::atomic<int> *done = (e.group >= 0) ? &m_bank->m_turns[e.group].done : nullptr;
        if (done != nullptr && done->load(std::memory_order_acquire) != e.turn) return false;
        if (i == 0) leaving[first.forward] = endWave(e, first, arriving[first.backward], &m_flowIn[0], &m_face[0]);
        else leaving[last.backward] = endWave(e, last, arriving[last.forward], &m_flowIn[1], &m_face[1]);
        take(e, m_flowIn[i] * dt);
        // The waves are led by the room the gas takes, and its mass is counted: what the first is ahead goes back slowly.
        if (m_followsHotGas && (e.end.type == End::Type::Orifice || e.end.type == End::Type::Volume)) {
            const SectionState &s = (i == 0) ? first : last;
            float &wave = leaving[(i == 0) ? first.forward : last.backward];
            const double back = e.owed / OwedTime;
            const double density = densityRatio(invariantOf(m_ambientPressure + m_face[i], m_ambientPressure), m_ambientPressure);
            wave -= static_cast<float>(back / (s.airAdmittance * density));
            // What flows in cools by its speed, and the section's own gas is hotter there where it is pressed together: as in
            // the last step. Without it, runners at a sixth of the outside air's pressure got a half too much room.
            const double p = std::max(m_ambientPressure + m_face[i], MinPressure);
            const double perKelvin = std::max(m_flowIn[i], 0.0) * R / (p * molarMass() * s.area);
            const double speed = s.kappa * molarMass() / (2 * R) * perKelvin * perKelvin;
            e.cooling = 2 / (1 + std::sqrt(1 + 4 * speed * e.end.temperature)) / adiabatic(p / s.pressure, s.kappa);
            // No more than what the pipe has room for: with the throttle shut, the waves had to give back several times the
            // little that a runner held, and it blew up.
            const double most = MostOwed * s.pressure * molarMass() / (R * s.temperature) * s.area * s.length;
            e.owed = std::clamp(e.owed + ((e.hotness - 1) * m_flowIn[i] - back) * dt, -most, most);
        }
        if (done != nullptr) done->store(e.turn + 1, std::memory_order_release);
    }
    return true;
}

// Clang works out four junctions at a time, if it is told that it is worth it and that no array overlaps another.
#if defined(__clang__)
#define FOUR_AT_ONCE _Pragma("clang loop vectorize(assume_safety) vectorize_width(4) interleave(disable)")
#define EIGHT_AT_ONCE _Pragma("clang loop vectorize(assume_safety) vectorize_width(8) interleave(disable)")
#else
#define FOUR_AT_ONCE
#define EIGHT_AT_ONCE
#endif

namespace {
    // As std::max, min and clamp, but of values: those give references, which keep Clang from it.
    inline double greater(double a, double b) { return (a < b) ? b : a; }
    inline double lesser(double a, double b) { return (b < a) ? b : a; }
    inline double within(double x, double least, double most) { return (x < least) ? least : (most < x) ? most : x; }
    inline float greater(float a, float b) { return (a < b) ? b : a; }
    inline float lesser(float a, float b) { return (b < a) ? b : a; }
    inline float within(float x, float least, float most) { return (x < least) ? least : (most < x) ? most : x; }
}

// Junctions of one kind in one step, as arrays, so that several are worked out at once: most of a pipe's time goes into
// their divisions and square roots, and four of those take hardly longer than one. Up to a multiple of four they are
// filled with copies of the first. What each comes to is the same to the bit as one after another.
struct WaveguidePipe::Junctions {
    static constexpr int Most = 32;
    int count = 0;
    int at[Most];
    // The waves arriving from the left and from the right (Pa), the admittances there, and how dense the sections are.
    alignas(32) double a[Most], b[Most], Yl[Most], Yr[Most], ratioL[Most], ratioR[Most];
    // The pressure without a loss, its y and the density there.
    alignas(32) double p0[Most], y[Most], y5[Most];
    alignas(32) double lossForward[Most], lossBackward[Most];
    // Without a packing.
    alignas(32) double speedForward[Most], speedBackward[Most], resistance[Most];
    // With one: what flows into it, and how much more the flow past it counts.
    alignas(32) double into[Most], carried[Most];
    // The waves leaving to the left and to the right, and the flows there.
    alignas(32) double back[Most], on[Most], flowL[Most], flowR[Most];

    void add(int i, double arrivingL, double arrivingR, double admittanceL, double admittanceR, const SectionState &l, const SectionState &r) {
        const int j = count++;
        at[j] = i;
        a[j] = arrivingL, b[j] = arrivingR, Yl[j] = admittanceL, Yr[j] = admittanceR;
        ratioL[j] = l.ratio, ratioR[j] = r.ratio;
        lossForward[j] = l.lossForward, lossBackward[j] = l.lossBackward;
        if (l.liner < 0) speedForward[j] = l.speedForward, speedBackward[j] = l.speedBackward, resistance[j] = l.resistance;
    }
    // How many there are with the copies.
    int filled() const { return (count + 3) & ~3; }
    void fill(double *values) const {
        for (int j = count; j < filled(); ++j) values[j] = values[0];
    }

    // Where the width changes, the pressure is the same on both sides and the mass flow passes on:
    // p = 2 (Y1 a + Y2 b) / (Y1 + Y2), with the admittances Y = A / c. (A / (rho c) would keep the volume
    // flow, which isn't kept where the gas is hotter on one side than on the other.)
    void meet(double pa) {
        for (double *values : { a, b, Yl, Yr, ratioL, ratioR, lossForward, lossBackward }) fill(values);
        const int n = filled();
        FOUR_AT_ONCE
        for (int j = 0; j < n; ++j) {
            p0[j] = 2 * (Yl[j] * a[j] + Yr[j] * b[j]) / (Yl[j] + Yr[j]);
            // The mass flow is Y r (x - 2 w), r the density at the junction's own pressure, which both sides share:
            // so what leaves the one section enters the other, whatever their means, and as the valves count it.
            y[j] = ratioOf(p0[j], pa), y5[j] = densityRatio(p0[j], pa);
        }
    }

    // Through neither side faster than its sound.
    void limit(double *q, double pa) const {
        const int n = filled();
        // Far below it, there is nothing to work out: with waves of no less than -pa / 2, the least of the limits is
        // 0.186 Y pa, from y = 5 / 6 + 10 a / (42 pa) and a - x = (2 a + 7 pa) / 6 at slowestBack.
        const double low = -0.5 * pa;
        long long near = 0;
        FOUR_AT_ONCE
        for (int j = 0; j < n; ++j) {
            const double most = 0.18 * pa * lesser(Yl[j], Yr[j]);
            near |= static_cast<long long>(!(std::abs(q[j]) <= most)) | static_cast<long long>(!(a[j] >= low))
                | static_cast<long long>(!(b[j] >= low));
        }
        if (near == 0) return;
        FOUR_AT_ONCE
        for (int j = 0; j < n; ++j) {
            const double least = greater(flowOf(Yl[j], a[j], fastestOn(a[j], pa), pa), -flowOf(Yr[j], b[j], slowestBack(b[j], pa), pa));
            const double most = lesser(flowOf(Yl[j], a[j], slowestBack(a[j], pa), pa), -flowOf(Yr[j], b[j], fastestOn(b[j], pa), pa));
            q[j] = within(q[j], least, most);
        }
    }

    // As leavingWave(), for each junction: from x, which becomes the wave.
    void leavingWaves(const double *admittance, const double *arriving, const double *q, double *x, double pa) const {
        const int n = filled();
        const double scale = 1 / (WaveExponent * pa);
        alignas(32) double least[Most], most[Most];
        alignas(32) double goesOn[Most];
        FOUR_AT_ONCE
        for (int j = 0; j < n; ++j) {
            least[j] = slowestBack(arriving[j], pa), most[j] = fastestOn(arriving[j], pa);
            x[j] = within(x[j], least[j], most[j]);
            goesOn[j] = 1;
        }
        for (int pass = 0; pass < 6; ++pass) {
            long long any = 0;
            FOUR_AT_ONCE
            for (int j = 0; j < n; ++j) {
                const double a = arriving[j], Y = admittance[j];
                const double y = greater(1 + scale * (a + x[j]), LeastRatio), y2 = y * y, y4 = y2 * y2;
                const double missing = Y * y4 * y * (a - x[j]) - q[j];
                const double full = missing / (Y * greater(y4 * (y - 5 * scale * (a - x[j])), 0.3));
                const double change = (goesOn[j] == 0 || std::abs(missing) <= FlowTolerance) ? 0.0 : full;
                x[j] = within(x[j] + change, least[j], most[j]);
                const bool ends = 30 * scale * Y * change * change <= FlowTolerance;
                goesOn[j] = ends ? 0.0 : 1.0;
                any |= static_cast<long long>(!ends);
            }
            if (any == 0) break;
        }
    }

    // The mass flow q through it makes the faces' pressures 2 a - q / Yl and 2 b + q / Yr, which differ
    // by the loss k q |q| + r q: q is the root of k q^2 + (1 / Yl + 1 / Yr + r) q - 2 (a - b) = 0 of its
    // sign.
    // Without a loss that is p = 2 (Yl a + Yr b) / (Yl + Yr) on both sides.
    // The loss is a pressure, over dp/dx = y^6 in x.
    static double flowThrough(double Gl, double Gr, double resistance, double k, double d) {
        const double sum = 1 / Gl + 1 / Gr + resistance;
        return 2 * d / (sum + std::sqrt(greater(sum * sum + 4 * k * std::abs(d), 0.0)));
    }

    void solvePlain(double pa) {
        if (count == 0) return;
        meet(pa);
        for (double *values : { speedForward, speedBackward, resistance }) fill(values);
        const int n = filled();
        alignas(32) double q[Most], against[Most];
        FOUR_AT_ONCE
        for (int j = 0; j < n; ++j) {
            // A honeycomb's goes with the gas's speed, so with q over the density it has now. Over the mean density, a pulse
            // was held back too much, and an M42's exhaust was 1 to 5 dB too dull from 500 Hz on.
            const double thin = 0.5 * (ratioL[j] + ratioR[j]) / y[j], thin2 = thin * thin;
            const double y6 = y5[j] * y[j], r = resistance[j] * within(thin2 * thin2 * thin, 0.25, 4.0) / y6;
            const double d = 2.0 * (a[j] - b[j]);
            double k = ((d >= 0) ? lossForward[j] : lossBackward[j]) / y6;
            double Gl = y5[j] * Yl[j], Gr = y5[j] * Yr[j];
            const double first = flowThrough(Gl, Gr, r, k, d);
            // Each side counts it as dense as at its own face, before the loss or after it, as its section does
            // at the other end. At the density of p0 on both sides, a steady flow left each section at another
            // density than it came in with: its waves lost gas at every junction, the lead made up for it without
            // end, and at Mach 0.4 a section counted four times the gas its waves held.
            const double perPascal = 5 / (WaveExponent * pa * y[j]);
            const double denseL = greater(1 + perPascal * (2.0 * a[j] - first / Gl - p0[j]), 0.1);
            const double denseR = greater(1 + perPascal * (2.0 * b[j] + first / Gr - p0[j]), 0.1);
            Gl *= denseL, Gr *= denseR;
            // Thinner behind the step, the gas has to go faster still.
            k += ((d >= 0) ? speedForward[j] * (denseL / denseR - 1) : speedBackward[j] * (denseR / denseL - 1)) / y6;
            q[j] = flowThrough(Gl, Gr, r, k, d);
            flowL[j] = Gl, flowR[j] = Gr;
        }
        // The rest is thrown back at the side it comes from. And the
        // waves that leave carry just that flow, as dense as each side's face then is: what was wrong with it, the
        // one section gained and the other lost.
        limit(q, pa);
        FOUR_AT_ONCE
        for (int j = 0; j < n; ++j) {
            back[j] = a[j] - q[j] / flowL[j], on[j] = b[j] + q[j] / flowR[j];
            against[j] = -q[j];
        }
        leavingWaves(Yl, a, q, back, pa);
        leavingWaves(Yr, b, against, on, pa);
        for (int j = 0; j < n; ++j) flowL[j] = flowR[j] = q[j];
    }

    // What flows into the packing in this step lowers the junction's pressure, as much as the
    // waves can't bring it: solved together with the layers. `into` is that flow at p0.
    void solvePacked(double pa) {
        for (double *values : { into, carried }) fill(values);
        const int n = filled();
        alignas(32) double free[Most], against[Most], freeBackward[Most], freeForward[Most], shareL[Most], shareR[Most];
        FOUR_AT_ONCE
        for (int j = 0; j < n; ++j) {
            // Each wave gives to it for as long as it is beside it: the one that rides the flow passes sooner,
            // and the one against it later. Taking the same from both, silencers took far more of the strong
            // pulses, which bring their flow with them, than GasPipe's (9 dB more at 500 Hz). And gas goes in with
            // its speed along the pipe, but comes back with none: what has to be set moving again pushes the wave
            // that rides the flow less, by 1 - M, and the one against it more. From the balance of mass and
            // momentum across the junction.
            // No faster than Mach 0.4: at 0.5 silencers blew up under pulses of 10 bar, and at 0.3 they took up to 7 dB
            // too much of what is above 1 kHz where the gas flows fast. And less where the pressure is high, from
            // 1.4 bar on and none at 1.8: with such pulses their waves lost gas, half of what was counted, and the lead
            // that made up for it pumped them up without end.
            const double fastest = within(0.4 - 12 * (greater(greater(ratioL[j], ratioR[j]), y[j]) - 1.05), 0.0, 0.4);
            const double mach = within(carried[j] * 5 * (a[j] - b[j]) / (WaveExponent * pa * y[j]), -fastest, fastest);
            // And the walls' friction and the change of speed, as in solvePlain(), from the flow there is without them.
            const double y6 = y5[j] * y[j], sum = (1 / Yl[j] + 1 / Yr[j]) / y5[j], d = 2.0 * (a[j] - b[j]);
            const double k = ((d >= 0) ? lossForward[j] : lossBackward[j]) / y6;
            const double q = 2 * d / (sum + std::sqrt(greater(sum * sum + 4 * k * std::abs(d), 0.0)));
            const double lost = k * q * std::abs(q) / (Yl[j] + Yr[j]);
            // Those alone first, as exactly as at a junction without a packing: left to the pressure drop below, they
            // made it jump whenever the flow into the packing turned, and an exhaust hissed at full throttle.
            freeBackward[j] = p0[j] - a[j] + lost * Yr[j], freeForward[j] = p0[j] - b[j] - lost * Yl[j];
            const double freeL = flowOf(Yl[j], a[j], freeBackward[j], pa), freeR = -flowOf(Yr[j], b[j], freeForward[j], pa);
            free[j] = 0.5 * (freeL + freeR);
            const double comesBack = (into[j] < 0) ? mach : 0.0;
            shareL[j] = (1 + comesBack) / (1 - mach), shareR[j] = (1 - comesBack) / (1 + mach);
        }
        limit(free, pa);
        for (int j = 0; j < n; ++j) against[j] = -free[j];
        leavingWaves(Yl, a, free, freeBackward, pa);
        leavingWaves(Yr, b, against, freeForward, pa);
        // How far the pressure drops is what makes the flows on the two sides, each as dense as at its own face,
        // differ by what the packing takes: by Newton's method, from none. What was wrong with it, the pieces
        // gained or lost, and strong pulses in a silencer blew it up.
        const double scale = 1 / (WaveExponent * pa);
        alignas(32) double drop[Most] = {};
        for (int pass = 0; pass < 6; ++pass) {
            long long any = 0;
            FOUR_AT_ONCE
            for (int j = 0; j < n; ++j) {
                // No faster than its sound, as in limit().
                const double leastF = slowestBack(b[j], pa), mostF = fastestOn(b[j], pa);
                const double leastB = slowestBack(a[j], pa), mostB = fastestOn(a[j], pa);
                const double forward = within(freeForward[j] - drop[j] * shareR[j], leastF, mostF);
                const double backward = within(freeBackward[j] - drop[j] * shareL[j], leastB, mostB);
                const double yL = greater(1 + scale * (a[j] + backward), LeastRatio), yL2 = yL * yL, yL4 = yL2 * yL2;
                const double yR = greater(1 + scale * (b[j] + forward), LeastRatio), yR2 = yR * yR, yR4 = yR2 * yR2;
                flowL[j] = Yl[j] * yL4 * yL * (a[j] - backward);
                flowR[j] = Yr[j] * yR4 * yR * (forward - b[j]);
                on[j] = forward, back[j] = backward;
                const double missing = into[j] - (flowL[j] - flowR[j]);
                // As in leavingWave.
                // A side that has reached the speed of sound gives no more: the other has to.
                const bool more = missing > 0;
                const bool doneL = (more & (backward <= leastB)) | (!more & (backward >= mostB));
                const bool doneR = (more & (forward <= leastF)) | (!more & (forward >= mostF));
                const double slopeL = doneL ? 0 : Yl[j] * greater(yL4 * (yL - 5 * scale * (a[j] - backward)), 0.3) * shareL[j];
                const double slopeR = doneR ? 0 : Yr[j] * greater(yR4 * (yR - 5 * scale * (b[j] - forward)), 0.3) * shareR[j];
                // One that is there stays as it is while the others go on.
                const bool there = (std::abs(missing) <= FlowTolerance) | (doneL & doneR);
                const double change = missing / (slopeL + slopeR);
                drop[j] += there ? 0.0 : change;
                any |= static_cast<long long>(!there);
            }
            if (any == 0) break;
        }
    }
};

void WaveguidePipe::scatter(const float *arriving, float *leaving) {
    const int n = pieceCount();
    for (int from = 0; from + 1 < n; from += Junctions::Most) scatter(arriving, leaving, from, std::min(from + Junctions::Most, n - 1));
}

void WaveguidePipe::scatter(const float *arriving, float *leaving, int from, int to) {
    const int n = pieceCount();
    const double dt = m_dt, pa = m_ambientPressure;
    Junctions plain, packed;
    for (int i = from; i < to; ++i) {
        const SectionState &l = m_sections[i], &r = m_sections[i + 1];
        double Yl = l.airAdmittance, Yr = r.airAdmittance;
        // Where air is drawn in, the two sides differ in what is in them: the gas has one speed there, not one flow of
        // mass. Counted as if both were as dense as their mean.
        if (i + 1 >= n - m_airPieces && (l.hasAir() || r.hasAir())) {
            const double coolMean = 2 / (1 / l.stepCool + 1 / r.stepCool);
            Yl *= l.stepCool / coolMean, Yr *= r.stepCool / coolMean;
        }
        ((l.liner >= 0) ? packed : plain).add(i, arriving[l.forward], arriving[r.backward], Yl, Yr, l, r);
    }

    // Through the end of the one and the start of the other, towards the pipe's end: the same but for
    // what went into the packing.
    double outs[Junctions::Most], ins[Junctions::Most];
    plain.solvePlain(pa);
    for (int j = 0; j < plain.count; ++j) outs[plain.at[j] - from] = ins[plain.at[j] - from] = plain.flowL[j];
    if (packed.count > 0) {
        packed.meet(pa);
        for (int j = 0; j < packed.count; ++j) {
            LinerState &liner = m_liners[m_sections[packed.at[j]].liner];
            packed.into[j] = liner.length * linerFlow(liner, pressureOf(packed.p0[j], pa), dt);
            packed.carried[j] = liner.carried;
        }
        packed.solvePacked(pa);
        for (int j = 0; j < packed.count; ++j) {
            LinerState &liner = m_liners[m_sections[packed.at[j]].liner];
            const double flowL = packed.flowL[j], flowR = packed.flowR[j];
            // The packing gets what the waves gave it, and no more: the flow into it as linerFlow left it, and the half
            // of it that is in its first layer already. Counted in full where the waves had reached the speed of sound,
            // it filled with gas that never came, until the pieces around it held less than none and blew up.
            const double tooMuch = (packed.into[j] - (flowL - flowR)) / liner.length;
            liner.flows[0] -= tooMuch;
            liner.layers[0] -= 0.5 * dt * tooMuch;
            const double into = flowL - flowR, through = 0.5 * (flowL + flowR);
            outs[packed.at[j] - from] = through + 0.5 * into;
            ins[packed.at[j] - from] = through - 0.5 * into;
        }
    }
    for (const Junctions *some : { &plain, &packed }) {
        for (int j = 0; j < some->count; ++j) {
            leaving[m_sections[some->at[j]].backward] = static_cast<float>(some->back[j]);
            leaving[m_sections[some->at[j] + 1].forward] = static_cast<float>(some->on[j]);
        }
    }

    for (int i = from; i < to; ++i) {
        SectionState &l = m_sections[i], &r = m_sections[i + 1];
        const double out = outs[i - from], in = ins[i - from];
        if (i + 1 >= n - m_airPieces && (l.hasAir() || r.hasAir())) {
            // As much of its own gas on either side.
            const double coolMean = 2 / (1 / l.stepCool + 1 / r.stepCool);
            const double fromLeft = out * coolMean / l.stepCool, intoRight = in * coolMean / r.stepCool;
            l.gas -= fromLeft * dt;
            r.gas += intoRight * dt;
            l.flowOut += fromLeft;
            r.flowIn += intoRight;
            continue;
        }
        l.gas -= out * dt;
        r.gas += in * dt;
        l.flowOut += out;
        r.flowIn += in;
        // The gas that crosses, brought from the mean pressure of the one section to that of the other. Gas
        // back from the packing comes at about the temperature of the pieces around it.
        const double fromL = (out > 0) ? leave(l, 1, out * dt) : l.temperature;
        const double fromR = (in < 0) ? leave(r, 0, -in * dt) : r.temperature;
        // What the friction and the jet took from its pressure warms it where it goes: v dp / cp = kappa T dp / p.
        // Without that, an exhaust's gas cooled on its way out as if it had pushed a piston with it.
        const double lostTo = (in > 0) ? l.heatForward * in + l.resistance : l.resistance - l.heatBackward * in;
        if (in > 0) r.heatIn += l.kappa * fromL * lostTo * in * in * dt / r.pressure;
        else l.heatIn += r.kappa * fromR * lostTo * in * in * dt / l.pressure;
        if (in > 0) enter(r, 0, in * dt, fromL * adiabatic(r.pressure / l.pressure, l.kappa));
        if (out < 0) enter(l, 1, -out * dt, fromR * adiabatic(l.pressure / r.pressure, r.kappa));
    }
}

void WaveguidePipe::countEnds(const float *arriving, const float *leaving) {
    const int n = pieceCount();
    const double dt = m_dt;
    const double M = molarMass();
    const double *flowIn = m_flowIn, *face = m_face;
    SectionState &first = m_sections[0], &last = m_sections[n - 1];
    if (!std::isfinite(flowIn[0] + flowIn[1]) && !m_reportedFailure) {
        // Once, so that what went wrong can be found: the ends and what the waves brought to them.
        m_reportedFailure = true;
        std::fprintf(stderr,
            "WaveguidePipe: no number at its ends: flow %g / %g kg/s, waves %g / %g Pa, volumes %g Pa %g K / %g Pa %g K, "
            "gas %g K / %g K\n",
            flowIn[0], flowIn[1], arriving[first.backward], arriving[last.forward], m_ends[0].end.pressure,
            m_ends[0].end.temperature, m_ends[1].end.pressure, m_ends[1].end.temperature, first.temperature,
            last.temperature);
    }
    first.gas += flowIn[0] * dt;
    last.gas += flowIn[1] * dt;
    first.flowIn += flowIn[0];
    last.flowOut -= flowIn[1];

    // What crossed the ends, and with what energy. Through a restriction the gas keeps its enthalpy, so it
    // reaches the end at the temperature of the volume it left, or of the pipe at the end's pressure.
    for (int i = 0; i < 2; ++i) {
        const double in = flowIn[i] * dt;
        SectionState &s = (i == 0) ? first : last;
        const double p = std::max(m_ambientPressure + face[i], MinPressure);
        // u = m' R T / (p M A), and u^2 / (2 cp) = speed T^2.
        const double perKelvin = flowIn[i] * R / (p * M * s.area);
        const double speed = s.kappa * M / (2 * R) * perKelvin * perKelvin;
        const auto passes = [&](double T) {
            if (!m_followsHotGas || s.slugRoom <= 0) return;
            m_ends[i].passed += (T / s.stepRest - m_ends[i].passed) * (1 - std::exp(-std::abs(in) / (0.5 * HotEdge * s.slugRoom)));
        };
        if (i == 1 && m_airPieces > 0 && (in > 0 || last.hasAir())) {
            const double T = (in > 0) ? m_ambientTemperature : m_airTemperature;
            m_leftEnergy[i] -= in * (GasSystem::internalEnergyPerMol(T) + R * T) / M;
        }
        else if (in > 0) {
            // What it takes to get to its speed there cools it: its enthalpy and 1/2 u^2 make up what it had at rest.
            // Counted as warm as at rest, the air drawn into a runner at 65 kPa was 12 % too hot when the
            // pressure came back, and an F20C at 7500 rpm got 9 % less of it.
            const double rest = (m_ends[i].end.type == End::Type::Open) ? m_ambientTemperature : m_ends[i].end.temperature;
            const double T = 2 * rest / (1 + std::sqrt(1 + 4 * speed * rest));
            const double entering = T * adiabatic(s.pressure / p, s.kappa);
            enter(s, i, in, entering);
            passes(entering);
            m_leftEnergy[i] -= in * m_ends[i].end.enthalpyPerMol / M;
        }
        else {
            double left = leave(s, i, -in);
            passes(left);
            if (m_followsHotGas && m_ends[i].end.type == End::Type::Orifice && m_ends[i].end.volume != nullptr) {
                // As mixed as the waves have it (see orifice), and what heat that leaves out or adds stays the section's.
                // Layer by layer, the cylinder's pressure had a kink where the last of its burnt gas came back into it, and
                // the engine bays of a 4AGE and an F136 were 6 to 18 dB too loud at 1 to 2 kHz at 3000 rpm.
                const double mixed = m_ends[i].hotness * s.stepRest;
                s.heatIn += in * (mixed - left);
                left = mixed;
            }
            const double moving = left * adiabatic(p / s.pressure, s.kappa);
            const double T = moving * (1 + speed * moving);
            m_leftEnergy[i] -= in * (GasSystem::internalEnergyPerMol(T) + R * T) / M;
        }
        m_leftMass[i] -= in;
    }
    m_startMass -= flowIn[0] * dt;
    m_endMass -= flowIn[1] * dt;
    m_startMassFlow = -flowIn[0];
    m_endMassFlow = -flowIn[1];
    // The outside air pushed away: the gas's volume flow, taken as the outside air's.
    const double density = m_ambientPressure * M / (R * last.stepTemperature);
    m_endDisplaced = -flowIn[1] * dt * m_ambientDensity / density;
    if (m_airPieces > 0) drawAir(arriving, leaving);
}

void WaveguidePipe::drawAir(const float *arriving, const float *leaving) {
    const double pa = m_ambientPressure;
    // The gas's speed at the end and where the air's front is: 5 a0 (x+ - x-) / (7 pa).
    const auto speed = [&](const SectionState &s, double apart) { return 5 * s.stepPerAir * s.area / s.airAdmittance * apart / (WaveExponent * pa); };
    const SectionState &last = m_sections.back();
    const double apart = static_cast<double>(arriving[last.forward]) - leaving[last.backward];
    // The outside air it pushes away, by its speed: by the mass flow, the density that glides beside it would sound.
    m_endDisplaced = m_ambientDensity * last.area * m_dt * densityRatio(arriving[last.forward] + leaving[last.backward], pa) * speed(last, apart);
    double from = 0;
    for (int i = pieceCount() - 1; ; --i) {
        const SectionState &s = m_sections[i];
        if (m_airDrawn < from + s.length || i == pieceCount() - m_airPieces) {
            const double t = std::clamp((m_airDrawn - from) / s.length, 0.0, 1.0);
            const double atEnd = static_cast<double>(arriving[s.forward]) - leaving[s.backward];
            const double atStart = static_cast<double>(leaving[s.forward]) - arriving[s.backward];
            m_airDrawn = std::clamp(m_airDrawn - speed(s, atEnd + (atStart - atEnd) * t) * m_dt, -AirMixed, m_airRoom);
            break;
        }
        from += s.length;
    }
}

// Every few steps (SettleRate): the gas that flowed into each section brings its temperature, the walls take heat
// from it and settle as GasPipe's do, and the speed of sound and the mean flow set the delays to glide to.
void WaveguidePipe::settle(double dt, int steps) {
    WaveguideBank &bank = *m_bank;
    const double interval = dt * steps;
    const double fs = 1 / dt;
    const double M = molarMass();
    const int n = pieceCount();
    const double speedAlpha = bank.m_speedRate;
    const double follow = std::min(interval / bank.m_wallFollowTime, 1.0);
    // A catalyst's walls take so much of the gas's heat that they warm far more slowly: sped up, twice, as GasPipe's
    // are. Left behind, a Hayabusa's exhaust was 100 K too cool from there on.
    const double followChannels = std::min(
        interval / (bank.m_wallFollowTime * std::min(bank.m_wallFollowTime / GasPipe::WallFollowTime, 1.0)), 1.0);
    double airFrom = m_airRoom, airWarmed = 0;
    const double grown = m_airDrawn - m_airBefore;
    if (m_airPieces > 0) {
        if (m_airDrawn <= -AirMixed) m_airTemperature = m_ambientTemperature;
        else if (grown > 0) m_airTemperature += (m_ambientTemperature - m_airTemperature) * std::min(grown / (m_airDrawn + AirMixed), 1.0);
        m_airBefore = m_airDrawn;
    }
    // How much of the air is further in than x: its front is mixed with the gas over a length on either side.
    const double mixed = std::max(
        std::min(AirMixed + AirMixing * std::max(m_airDrawn, 0.0), AirMixedMost), 2 * (std::abs(grown) - AirAtOnce));
    const auto airPast = [&](double x) {
        const double u = std::clamp((m_airDrawn + mixed - x) / (2 * mixed), 0.0, 1.0);
        return mixed * u * u + std::max(m_airDrawn - mixed - x, 0.0);
    };

    for (int i = 0; i < n; ++i) {
        SectionState &s = m_sections[i];
        // The gas the waves compressed or let expand since the last settling (not the rise, which is its heat, nor the
        // lead, whose share it has had already: they glided the level) warmed or cooled with it: its speed of sound
        // goes with y. Its mass is Gamma pa A L y^5 / a0^2, for the speed of sound a0 it would have at pa; kept at the
        // temperature it had, a0 fell as y rose, the count of its gas jumped at every settling, and the lead pulled the
        // waves after it without end.
        const double mean = bank.m_mean[s.forward] + bank.m_mean[s.backward];
        const double before = s.meanInvariant + bank.m_glided[s.forward] + bank.m_glided[s.backward];
        const double ratio = ratioOf(mean, m_ambientPressure) / ratioOf(before, m_ambientPressure);
        s.temperature = std::clamp(s.temperature * ratio * ratio, MinTemperature, MaxTemperature);
        s.c *= ratio;
        for (SectionState::Slug &slug : s.slugs) slug.scale(ratio * ratio);
        bank.m_glided[s.forward] = bank.m_glided[s.backward] = 0;
        const double in = s.flowIn / steps, out = s.flowOut / steps;
        s.flowIn = s.flowOut = 0;

        // The gas in it, at the mean pressure of its waves, mixed with what flowed in. Its temperature is that
        // at the mean pressure: the waves warm and cool it about that as they compress it and let it go, and
        // the gas that flowed in has been brought to it the same way.
        const double density = std::max(s.pressure, 1000.0) * M / (R * s.temperature);
        const double mass = density * s.area * s.length;
        s.temperature += (s.heatIn - s.massIn * s.temperature) / std::max(mass, s.massIn);
        s.massIn = s.heatIn = 0;

        // The walls: turbulent friction's heat (Colburn), with a floor for still gas.
        if (m_heatTransfer > 0) {
            const double T = s.temperature;
            // Sutherland's law for the viscosity of air.
            const double x = std::max(T, 200.0) / 273.15;
            const double mu = 1.716e-5 * x * std::sqrt(x) * (273.15 + 110.4) / (std::max(T, 200.0) + 110.4);
            const double cp = (GasSystem::molarHeatCapacity(T) + R) / M;
            const double speed = 0.5 * std::abs(in + out) / (density * s.area);
            const double re = std::max(density * speed * s.diameter / mu, 1.0);
            const double fanning = (re > 2300) ? 0.0791 / std::sqrt(std::sqrt(re)) : 16 / re;
            const double heat = std::max(0.5 * fanning * density * cp * speed * Colburn, 10.0);
            const double inside = m_heatTransfer * heat * s.perimeter;   // W/(m K)
            const double outside = m_outsideHeat * constants::pi
                * ((s.kind == Kind::Packed) ? std::sqrt(4 * (s.area + s.packingArea) / constants::pi) : s.diameter);
            // A step of the gas towards the wall, never past it.
            const double share = inside * s.length * interval / (mass * cp);
            s.temperature += (s.wall - T) * share / (1 + share);
            if (s.cool < 1) {
                const double air = airPast(airFrom - s.length) - airPast(airFrom);
                airWarmed += air * (s.wall - m_airTemperature) * std::min(share * s.cool, 1.0);
            }
            for (SectionState::Slug &slug : s.slugs) {
                slug.warm(s.wall, share / (1 + share));
            }
            // The walls and the packing's fibres take the heat of what flows fast for more than of what stands still.
            // By the mean flow, a silencer's fibres were 50 to 80 K cooler than GasPipe's where the gas pulses, and an
            // open end's 300 K hotter, past which the outside air is drawn in.
            if (s.insideHeat == 0) {
                s.insideHeat = 3 * outside;
                s.insideHeatTemperature = s.wall * 4 * outside - outside * m_ambientTemperature;
            }
            const double followed = (s.kind == Kind::Honeycomb) ? followChannels : follow;
            s.insideHeat += followed * (inside - s.insideHeat);
            s.insideHeatTemperature += followed * (inside * T * s.cool - s.insideHeatTemperature);
            s.wall = (s.insideHeatTemperature + outside * m_ambientTemperature) / (s.insideHeat + outside);
            s.fibre = s.insideHeatTemperature / s.insideHeat;
        }
        else s.fibre += follow * (s.temperature - s.fibre);
        s.temperature = std::clamp(s.temperature, MinTemperature, MaxTemperature);
        s.slugRoom = (m_followsHotGas ? HotSlugShare : SlugShare) * mass;
        double slugMass = 0, slugHeat = 0;
        for (const SectionState::Slug &slug : s.slugs) slugMass += slug.mass(), slugHeat += slug.heat();
        s.restTemperature = (slugMass < 0.9 * mass)
            ? std::clamp((s.temperature * mass - slugHeat) / (mass - slugMass), MinTemperature, MaxTemperature)
            : s.temperature;

        // Gas that warms in its section presses harder, and keeps its mass: the waves rise with c^2 (which
        // makes it the pressure the enthalpy that flowed in brings, (Gamma - 1) h dm / V).
        const double cooled = std::sqrt(s.cool), hot = s.c / cooled;
        const double c = hot + speedAlpha * (speedOfSound(s.temperature) - hot);
        s.meanInvariant = bank.m_mean[s.forward] + bank.m_mean[s.backward];
        s.ratio = ratioOf(s.meanInvariant, m_ambientPressure);
        s.density = densityRatio(s.meanInvariant, m_ambientPressure);
        const double y6 = s.ratio * s.ratio * s.ratio * s.ratio * s.ratio * s.ratio;
        // The rise in pressure, in x: over dp/dx = y^6. Its gas is Gamma p A L / c^2, which keeps with p
        // rising as c^2 (Gamma pa + p - pa, as the pressure waves had it, made a fifth more gas than came in,
        // and pumped an LS's hot primaries to 3 bar).
        const float rise = static_cast<float>(
            0.5 * pressureOf(s.meanInvariant, m_ambientPressure)
            * ((c * c) / (hot * hot) - 1) / y6);
        if (rise != 0) bank.raise(s.forward, rise), bank.raise(s.backward, rise);
        s.c = c * cooled;
        if (i >= n - m_airPieces) {
            const double air = (airPast(airFrom - s.length) - airPast(airFrom)) / s.length;
            airFrom -= s.length;
            const double cool = (air > 0) ? 1 / (air * s.temperature / m_airTemperature + 1 - air) : 1.0;
            s.stepPerAir.aim(Gamma / GasSystem::heatCapacityRatioAt(s.temperature * cool), steps);
            s.cool = cool;
            s.c = c * std::sqrt(cool);
            if (cool < 1 || s.stepCool.last != 0 || s.stepCool.target < 1) s.stepCool.aim(cool, steps);
            else s.stepCool.set(1);
        }
        s.admittance = s.area * s.ratio / s.c;
        s.stepTemperature.aim(s.temperature * s.cool, steps);
        s.stepRest.aim(s.restTemperature, steps);
        // Its hot gas's: what the outside air among it makes of it follows in every step.
        s.stepAdmittance.aim(s.admittance * std::sqrt(s.cool), steps);
        s.stepSpeed.aim(s.c, steps);
        // The waves ride on the mean flow: downstream faster, upstream slower. It is that of the means which their own
        // pressures count from: another, slower one left them up to a tenth too fast.
        const double apart = bank.m_mean[s.forward] - bank.m_mean[s.backward];
        const double u = std::clamp(5 * s.c * apart / (s.ratio * WaveExponent * m_ambientPressure), -0.5 * s.c, 0.5 * s.c);
        const double gamma = GasSystem::heatCapacityRatioAt(s.temperature);
        s.pressure = std::max(pressureOf(s.meanInvariant, m_ambientPressure), 1000.0);
        s.kappa = (gamma - 1) / gamma;
        // A wave of x travels (gamma + 1) / (2 gamma) x / pa faster than the gas's sound at pa, a0 = c / y: sooner by
        // L / v^2 of that, for v = c + u or c - u.
        // Hot gas blown back into a runner lies at its valve, where what rings behind the shut valve hardly moves: its
        // waves are as fast as in the gas at the plenum. At the mean temperature they were 3 % too fast.
        const double sound = m_followsHotGas
            ? s.c * std::sqrt(std::min(m_sections.front().restTemperature / s.temperature, 1.0)) : s.c;
        const double perPascal = s.length * (gamma + 1) / (2 * gamma) * fs / (sound * s.ratio * m_ambientPressure);
        for (const int line : { s.forward, s.backward }) {
            const double speed = (line == s.forward) ? sound + u : sound - u;
            const double room = bank.m_mask[line] + 1 - mostLate() - 4;
            // The mouth's low-pass (see endWave) holds a wave back by the mouth's radius over c, which GasPipe's doesn't:
            // with it, a wide, short runner rang 4 % too low, and an S65 or an F136 was out of tune.
            const bool toMouth = m_followsHotGas && line == m_sections.front().backward && m_ends[0].end.type == End::Type::Volume;
            const double held = toMouth ? MouthDelay * 0.5 * s.diameter / sound : 0.0;
            bank.m_targetDelay[line] = static_cast<float>(std::clamp((s.length / speed - held) * fs, 3.0, room));
            bank.m_targetSamplesPerPascal[line] = static_cast<float>(perPascal * (sound / speed) * (sound / speed));
        }
    }
    settleLiners(dt);
    if (m_airDrawn > -AirMixed) m_airTemperature += airWarmed / (m_airDrawn + AirMixed);

    // The junctions' losses, for the gas as dense as it is upstream.
    for (int i = 0; i + 1 < n; ++i) {
        SectionState &l = m_sections[i];
        const SectionState &r = m_sections[i + 1];
        const double densityL = std::max(l.pressure, 1000.0) * M / (R * l.temperature * l.cool);
        const double densityR = std::max(r.pressure, 1000.0) * M / (R * r.temperature * r.cool);
        // Half of each piece's friction, 4 f (L / 2) / D of 1/2 rho u^2, turbulent (a Fanning factor of 0.005,
        // as Blasius gives it at a Reynolds number of about 60000); the honeycomb has its own.
        const auto friction = [](const SectionState &s, double density) {
            if (s.kind == Kind::Honeycomb || s.diameter <= 0) return 0.0;
            return 4 * PipeFanning * 0.5 * s.length / s.diameter / (2 * density * s.area * s.area);
        };
        // Bernoulli, as GasPipe has it: the gas speeds up into a narrower side, which takes pressure, and slows down
        // into a wider one, which gives back what the jet doesn't lose, (1 - narrow / wide)^2 of its 1/2 rho u^2.
        const auto jump = [](double from, double to, double density) {
            const double ratio = from / to, jet = (ratio < 1) ? (1 - ratio) * (1 - ratio) : 0.0;
            return (ratio * ratio - 1 + jet) / (2 * density * from * from);
        };
        // A honeycomb's channels: 28.5 mu u / d^2 per metre, as GasPipe has them.
        const auto channels = [](const SectionState &s, double density) {
            if (s.kind != Kind::Honeycomb || s.perimeter <= 0) return 0.0;
            const double channel = 4 * s.area / s.perimeter;
            const double mu = 1.8e-5 * std::pow(std::max(s.temperature, 200.0) / 300.0, 0.7);
            return ChannelFriction * mu * 0.5 * s.length / (channel * channel * density * s.area);
        };
        l.resistance.aim((l.liner >= 0) ? 0 : channels(l, densityL) + channels(r, densityR), steps);
        const double walls = friction(l, densityL) + friction(r, densityR);
        l.lossForward.aim(walls + jump(l.area, r.area, densityL), steps);
        l.lossBackward.aim(walls + jump(r.area, l.area, densityR), steps);
        const auto jet = [](double from, double to, double density) {
            const double ratio = from / to;
            return (ratio < 1) ? (1 - ratio) * (1 - ratio) / (2 * density * from * from) : 0.0;
        };
        l.heatForward = walls + jet(l.area, r.area, densityL);
        l.heatBackward = walls + jet(r.area, l.area, densityR);
        // The part of that which is the speed behind a narrowing, 1/2 rho u^2 there. Where it widens the gas grows
        // denser, and counting that gave back more pressure than there was from Mach 0.4 on.
        l.speedForward.aim((r.area < l.area) ? 1 / (2 * densityL * r.area * r.area) : 0, steps);
        l.speedBackward.aim((l.area < r.area) ? 1 / (2 * densityR * l.area * l.area) : 0, steps);
    }

    // What each section's waves hold, led to the gas that flowed in and out of it, slowly, so that no wave's own
    // swing is pushed. Reading between samples, the waves riding on the mean flow and passing through each other
    // as if they were small each lose or make a little gas; this gives it back, where it went missing.
    // Faster in an intake runner: at a sixth of the outside air's pressure, with the throttle shut, it holds so little that
    // the waves strayed to less than half of it.
    const double rate = (m_followsHotGas ? 3.0 : 1.0) * bank.m_levelRate;
    for (SectionState &s : m_sections) {
        if (s.hasAir()) {
            // What is in it isn't all its own gas.
            s.gas = heldGas(s);
            continue;
        }
        const double y = std::max(s.ratio, 0.9), y2 = y * y;
        // How much more gas a pascal more of x holds: Gamma pa A L / a0^2 times d(y^5)/dx.
        const double delay = 0.5 * (bank.m_delay[s.forward] + bank.m_delay[s.backward]) * dt;
        const double perPascal = s.area * delay * y2 * y2 * y2 / s.c;
        const double limit = LeadLimit * m_ambientPressure;
        const float lead = static_cast<float>(
            std::clamp(0.5 * rate * (s.gas - heldGas(s)) / perPascal, -limit, limit));
        bank.raise(s.forward, lead), bank.raise(s.backward, lead);
        // The gas's temperature went with what the waves had made or lost, and goes back with it. Left as it was, each
        // swing warmed a runner's gas a little: from 1 m of pipe without any heat it came into the cylinder up to 17 K
        // warmer than from GasPipe, and a 2JZ got 5 % less of it.
        const double back = ratioOf(s.meanInvariant + 2.0 * lead, m_ambientPressure) / s.ratio;
        s.temperature = std::clamp(s.temperature * back * back, MinTemperature, MaxTemperature);
        s.restTemperature *= back * back;
        s.c *= back;
        for (SectionState::Slug &slug : s.slugs) slug.scale(back * back);
    }
}

void WaveguidePipe::settleLiners(double dt) {
    const double M = molarMass();
    for (int i = 0; i + 1 < pieceCount(); ++i) {
        const SectionState &l = m_sections[i], &r = m_sections[i + 1];
        if (l.liner < 0) continue;
        LinerState &liner = m_liners[l.liner];
        // The fibres hold the packing's gas at their own temperature, which follows the gas's slowly.
        const double T = 0.5 * (l.fibre + r.fibre);
        const double pressure = 0.5 * (l.pressure + r.pressure);
        const double scale = GasPipe::packingScale(T, pressure * M / (R * T));
        // In x, 2 sum(Y a) / sum(Y) - q / (y^5 sum(Y)), with q the mass flow into the packing, f its length; as a
        // pressure, y^6 times that.
        liner.impedance = liner.length * 0.5 * (l.ratio + r.ratio) / (l.admittance + r.admittance);
        if (liner.pressure == 0) liner.pressure = pressure;

        // Node 0 is the junction, node k + 1 layer k; link k joins nodes k and k + 1. A link's new flow is
        // keep f + gain (its drop before and after the step), and a layer's mass changes by half a step of
        // what flows in and out, before and after: rows of the new flows, from the drops at the step's end.
        constexpr int N = LinerState::Layers;
        const double half = 0.5 * dt;
        double lower[N], diagonal[N];
        for (int k = 0; k < N; ++k) {
            liner.slope[k] = R * T / M / liner.volume[k];
            if (liner.stepSlope[k] == 0) liner.stepSlope[k] = liner.slope[k];
            liner.slopeGlide[k] = (liner.slope[k] - liner.stepSlope[k]) * (1.0 / m_bank->m_settleSteps);
            const double damping = 0.5 * dt * liner.resistance[k] * scale / liner.inertance[k];
            liner.keep[k] = (1 - damping) / (1 + damping);
            liner.gain[k] = 0.5 * dt / (liner.inertance[k] * (1 + damping));
        }
        for (int k = 0; k < N; ++k) {
            const double A = liner.gain[k];
            const double into = liner.slope[k] * half;   // this link's own layer, past it
            const double before = (k > 0) ? liner.slope[k - 1] * half : 0.0;
            lower[k] = (k > 0) ? -A * before : 0.0;
            diagonal[k] = 1 + A * into + ((k > 0) ? A * before : A * liner.impedance);
            liner.upper[k] = (k < N - 1) ? -A * into : 0.0;
        }
        for (int k = 0; k < N; ++k) {
            liner.eliminate[k] = (k > 0) ? lower[k] * liner.inverse[k - 1] : 0.0;
            const double d = diagonal[k] - ((k > 0) ? liner.eliminate[k] * liner.upper[k - 1] : 0.0);
            liner.inverse[k] = 1 / d;
        }
    }
    m_linersSettled = true;
}

double WaveguidePipe::linerFlow(LinerState &liner, double P, double dt) {
    constexpr int N = LinerState::Layers;
    const double half = 0.5 * dt;
    // The pressures now, and where each layer's would be at the step's end with no new flow (Q).
    double p[N + 1], Q[N + 1], rhs[N];
    p[0] = liner.pressure;
    for (int k = 0; k < N; ++k) {
        p[k + 1] = liner.stepSlope[k] * liner.layers[k];
        liner.stepSlope[k] += liner.slopeGlide[k];
        const double out = (k < N - 1) ? liner.flows[k + 1] : 0.0;
        Q[k + 1] = liner.stepSlope[k] * (liner.layers[k] + half * (liner.flows[k] - out));
    }
    for (int k = 0; k < N; ++k) {
        const double A = liner.gain[k];
        const double start = (k == 0) ? P : Q[k];
        rhs[k] = liner.keep[k] * liner.flows[k] + A * (p[k] - p[k + 1]) + A * (start - Q[k + 1]);
        if (k > 0) rhs[k] -= liner.eliminate[k] * rhs[k - 1];
    }
    double next[N];
    for (int k = N - 1; k >= 0; --k) {
        next[k] = (rhs[k] - ((k < N - 1) ? liner.upper[k] * next[k + 1] : 0.0)) * liner.inverse[k];
    }
    for (int k = 0; k < N; ++k) {
        const double out = (k < N - 1) ? liner.flows[k + 1] + next[k + 1] : 0.0;
        liner.layers[k] += half * (liner.flows[k] + next[k] - out);
    }
    for (int k = 0; k < N; ++k) liner.flows[k] = next[k];
    liner.pressure = P - liner.impedance * next[0];
    return next[0];
}

double WaveguidePipe::pressureAt(int section) const {
    if (!isLaidOut()) return m_initialPressure;
    const SectionState &s = m_sections[m_firstPiece[section]];
    const WaveguideBank &bank = *m_bank;
    const auto newest = [&](int line) { return bank.m_buffer[bank.m_start[line] + bank.m_write[line]] + bank.m_level[line]; };
    return pressureOf(bank.m_arriving[s.backward] + newest(s.forward), m_ambientPressure);
}

double WaveguidePipe::endPressure() const {
    if (!isLaidOut()) return m_initialPressure;
    const SectionState &s = m_sections.back();
    const WaveguideBank &bank = *m_bank;
    return pressureOf(bank.m_arriving[s.forward] + bank.m_buffer[bank.m_start[s.backward] + bank.m_write[s.backward]]
        + bank.m_level[s.backward], m_ambientPressure);
}

double WaveguidePipe::flowAt(int section) const {
    if (!isLaidOut()) return 0;
    const SectionState &s = m_sections[m_firstPiece[section]];
    const WaveguideBank &bank = *m_bank;
    const auto newest = [&](int line) { return bank.m_buffer[bank.m_start[line] + bank.m_write[line]] + bank.m_level[line]; };
    return s.admittance * s.density * (newest(s.forward) - bank.m_arriving[s.backward]);
}

double WaveguidePipe::totalMass() const {
    double mass = 0;
    for (const SectionState &s : m_sections) mass += m_gasCounted ? s.gas : heldGas(s);
    for (const LinerState &liner : m_liners) {
        // The waves give a step's flow into the packing at once; its first layer takes it half a step later.
        mass += liner.length * 0.5 * m_dt * liner.flows[0];
        for (int k = 0; k < LinerState::Layers; ++k) mass += liner.layers[k] * liner.length;
    }
    return mass;
}

double WaveguidePipe::heldGas(const SectionState &s) const {
    // Gamma pa A / a0^2 of gas per metre at the outside air's pressure, a0 = c / y, times y^5 at each place.
    const double a0 = s.c / s.ratio, pa = m_ambientPressure;
    const double rest = Gamma * pa * s.area * s.length / (a0 * a0);
    if (!isLaidOut()) return rest * densityRatio(invariantOf(m_initialPressure, pa), pa);
    // The two waves side by side, the forward one's newest sample at the start and the backward one's at the
    // end, each line's samples as far apart as its travel time spreads them over the section.
    const WaveguideBank &bank = *m_bank;
    const int f = s.forward, b = s.backward;
    const float ageF = bank.m_readAge[f] + 1, ageB = bank.m_readAge[b] + 1;
    const int points = std::max(static_cast<int>(ageF + 0.5f), 1);
    const float *forward = bank.m_buffer.data() + bank.m_start[f], *backward = bank.m_buffer.data() + bank.m_start[b];
    // What the lines rise by until the next settling and after it, on top of their levels now.
    const auto rising = [&](int l) { return bank.m_level[l] + bank.m_raise[l] + 0.5f * bank.m_lastRaise[l]; };
    const float level = rising(f) + rising(b), scale = static_cast<float>(1 / (WaveExponent * pa));
    const float stepF = ageF / points, stepB = ageB / points;
    float sum = 0;
    for (int k = 0; k < points; ++k) {
        const int i = static_cast<int>((k + 0.5f) * stepF), j = static_cast<int>((points - k - 0.5f) * stepB);
        const float x = forward[(bank.m_write[f] - i) & bank.m_mask[f]] + backward[(bank.m_write[b] - j) & bank.m_mask[b]];
        const float y = std::max(1 + scale * (x + level), 0.5172f), y2 = y * y;
        sum += y2 * y2 * y;
    }
    // What the lines take in and give out about the gas at rest is what their delays hold, which are longer than
    // the section where it is shorter than a line can be, or while a delay glides, and what their filters lag.
    // It has to be counted so: led to the gas of a stiffer section than the lines are, the waves are raised a
    // little after the gas flows in, which feeds every slow swing instead of damping it, and the engines blew up.
    double steps = 0.5 * (bank.m_delay[f] + bank.m_delay[b]);
    for (const int l : { f, b }) {
        if (bank.m_lossOrder[l] == 0) continue;
        const double a = bank.m_lossCoefficient[l];
        steps += 0.5 * (1 - bank.m_lossShelf[l]) * (1 - a) / a * (bank.m_lossOrder[l] - 1 + bank.m_lossBlend[l]);
    }
    const double capacity = steps * m_dt * s.c / s.length;
    return rest * (1 + capacity * (static_cast<double>(sum) / points - 1));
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
    // The volumes that the pipes meet: they are known from the step before the first.
    m_volumes.clear();
    std::vector<int> ends;
    for (WaveguidePipe *pipe : m_pipes) {
        for (WaveguidePipe::EndState &e : pipe->m_ends) {
            e.group = -1;
            if (e.end.volume == nullptr || e.end.type == WaveguidePipe::End::Type::Open) continue;
            const auto found = std::find(m_volumes.begin(), m_volumes.end(), e.end.volume);
            e.group = static_cast<int>(found - m_volumes.begin());
            if (found == m_volumes.end()) m_volumes.push_back(e.end.volume), ends.push_back(0);
            e.turn = ends[e.group]++;
        }
    }
    m_turns = std::make_unique<Turn[]>(m_volumes.size());
    m_taken.assign(m_volumes.size(), 0.0);
    m_expected.assign(m_volumes.size(), 0.0);
    for (WaveguidePipe *pipe : m_pipes) pipe->m_ends[0].taken = pipe->m_ends[1].taken = 0;
    int lines = 0;
    for (WaveguidePipe *pipe : m_pipes) {
        pipe->m_firstLine = lines;
        pipe->m_lastLine = lines + 2 * pipe->pieceCount();
        lines = apart(pipe->m_lastLine);
    }
    for (auto *v : { &m_start, &m_mask, &m_write, &m_lossOrder }) v->assign(lines, 0);
    m_low.assign(static_cast<size_t>(lines) * WaveguidePipe::MaxLossOrder, 0.0f);
    for (auto *v : { &m_delay, &m_targetDelay, &m_delayGlide, &m_samplesPerPascal, &m_targetSamplesPerPascal, &m_steepGlide, &m_mean,
                     &m_delayGlideStep, &m_aimedDelay, &m_lastDelayChange,
                     &m_lossCoefficient, &m_lossShelf, &m_lossBlend, &m_arriving, &m_leaving,
                     &m_readAge, &m_lastTravel, &m_level, &m_raise, &m_lastRaise, &m_glide, &m_glideStep,
                     &m_written, &m_owed, &m_glided }) {
        v->assign(lines, 0.0f);
    }

    int total = 0;
    for (WaveguidePipe *pipe : m_pipes) {
        int line = pipe->m_firstLine;
        total = apart(total);
        const int pieces = pipe->pieceCount();
        for (int i = 0; i < pieces; ++i) {
            WaveguidePipe::SectionState &s = pipe->m_sections[i];
            s.forward = line;
            s.backward = line + 1;
            s.flowIn = s.flowOut = 0;
            const double delay = std::max(s.length * fs / s.c, 3.0);
            const int size = ringSize(s.length * fs / SlowestWave + pipe->mostLate() + 8);
            // The section's own loss, or else where its waves arrive at a change of width: forwards at the
            // next piece, backwards at the one before.
            const WaveguidePipe::Loss losses[2] = {
                (s.loss.cutoff > 0 || i + 1 >= pieces) ? s.loss
                    : WaveguidePipe::jumpLoss(s.area, pipe->m_sections[i + 1].area, s.c / pipe->m_jumpLoss),
                (s.loss.cutoff > 0 || i == 0) ? s.loss
                    : WaveguidePipe::jumpLoss(s.area, pipe->m_sections[i - 1].area, s.c / pipe->m_jumpLoss) };
            const double gamma = GasSystem::heatCapacityRatioAt(s.temperature);
            // Gas at rest: half its pressure in each wave.
            const float rest = static_cast<float>(0.5 * invariantOf(pipe->m_initialPressure, pipe->m_ambientPressure));
            for (int k = 0; k < 2; ++k, ++line) {
                const WaveguidePipe::Loss &loss = losses[k];
                m_mean[line] = m_arriving[line] = rest;
                for (int j = 0; j < WaveguidePipe::MaxLossOrder; ++j) m_low[line * WaveguidePipe::MaxLossOrder + j] = rest;
                m_leaving[line] = rest;
                m_start[line] = total;
                m_mask[line] = size - 1;
                total += size;
                m_delay[line] = m_targetDelay[line] = static_cast<float>(std::min(delay, size - pipe->mostLate() - 4.0));
                m_aimedDelay[line] = m_delay[line];
                m_readAge[line] = m_delay[line] - 1;
                m_lastTravel[line] = m_delay[line];
                m_samplesPerPascal[line] = m_targetSamplesPerPascal[line] = static_cast<float>(
                    s.length * (gamma + 1) / (2 * gamma) * fs / (s.c * s.ratio * pipe->m_ambientPressure));
                // The poles up to the order rounded up; the last counts for the fraction.
                m_lossOrder[line] = (loss.cutoff > 0) ? static_cast<int>(std::ceil(loss.order)) : 0;
                m_lossBlend[line] = static_cast<float>(1 - (std::ceil(loss.order) - loss.order));
                m_lossCoefficient[line] = (loss.cutoff > 0) ? lowPassCoefficient(std::min(loss.cutoff, 0.45 * fs), fs) : 1.0f;
                m_lossShelf[line] = static_cast<float>(loss.pass);
            }
        }
        for (int i = 0; i < 2; ++i) {
            // An open end reflects wavelengths much longer than its radius and radiates shorter ones.
            const WaveguidePipe::SectionState &s = (i == 0) ? pipe->m_sections.front() : pipe->m_sections.back();
            const double radius = std::sqrt(s.area / constants::pi);
            pipe->m_ends[i].lowPassCoefficient = lowPassCoefficient(s.c / (2 * constants::pi * radius), fs);
            pipe->m_ends[i].lowPass = 0;
        }
    }
    m_buffer.assign(total, 0.0f);
    m_travel.assign(total, 0.0f);
    m_changes.assign(total, LeastChange);
    m_front.assign(m_start.size(), Front());
    for (WaveguidePipe *pipe : m_pipes) {
        for (int l = pipe->m_firstLine; l < pipe->m_lastLine; ++l) {
            std::fill(m_buffer.begin() + m_start[l], m_buffer.begin() + m_start[l] + m_mask[l] + 1, m_leaving[l]);
            std::fill(m_travel.begin() + m_start[l], m_travel.begin() + m_start[l] + m_mask[l] + 1, m_delay[l]);
        }
    }
    m_meanCoefficient = lowPassCoefficient(MeanCutoffHz, fs);
    m_settleSteps = std::max(4, static_cast<int>(std::lround(fs / SettleRate)));
    m_levelRate = 1 - std::exp(-dt * m_settleSteps / LevelTime);
    m_speedRate = 1 - std::exp(-dt * m_settleSteps / SpeedSmoothing);
    m_settleCount = 0;
    m_shares.clear();
}

void WaveguideBank::setThreads(int threads) {
    if (threads == m_threadsAllowed) return;
    m_threadsAllowed = threads;
    m_shares.clear();
}

void WaveguideBank::share() {
    // What a step of a pipe costs, in some nanoseconds, as timed on pipes of 1 to 44 pieces: what every pipe does,
    // with the solves at its two ends, each piece with its lines, its junction and its settling, and what a packing
    // takes more than that.
    std::vector<int> costs;
    int longest = 0, total = 0;
    for (const WaveguidePipe *pipe : m_pipes) {
        const int pieces = pipe->pieceCount(), liners = static_cast<int>(pipe->m_liners.size());
        costs.push_back(220 + 135 * pieces + 38 * liners);
        longest = std::max(longest, costs.back());
        total += costs.back();
    }
    // A step is never shorter than its longest pipe, so there is no use in more threads than that leaves work for.
    const int useful = static_cast<int>(std::ceil(static_cast<double>(total) / longest - 0.1));
    const int threads = std::clamp(useful, 1, std::max(m_threadsAllowed, 1));

    // The long pipes each go where there is least to do. The short ones then fill the threads up in the bank's order,
    // so that neighbours at a volume are mostly on one thread and their turns seldom pass between two.
    std::vector<int> thread(m_pipes.size(), -1), load(threads, 0);
    int left = total;
    std::vector<int> order(m_pipes.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return costs[a] > costs[b]; });
    for (const int i : order) {
        if (2 * costs[i] < longest) break;
        thread[i] = static_cast<int>(std::min_element(load.begin(), load.end()) - load.begin());
        load[thread[i]] += costs[i];
        left -= costs[i];
    }
    // How full: as water would stand over the loads.
    std::vector<int> sorted = load;
    std::sort(sorted.begin(), sorted.end());
    double level = 0;
    for (int t = 0, sum = left; t < threads; ++t) {
        sum += sorted[t];
        level = static_cast<double>(sum) / (t + 1);
        if (t + 1 == threads || level <= sorted[t + 1]) break;
    }
    int t = 0;
    for (size_t i = 0; i < m_pipes.size(); ++i) {
        if (thread[i] >= 0) continue;
        while (t + 1 < threads && load[t] + 0.5 * costs[i] > level) ++t;
        thread[i] = t;
        load[t] += costs[i];
    }

    m_shares.assign(threads, {});
    for (size_t i = 0; i < m_pipes.size(); ++i) m_shares[thread[i]].push_back(m_pipes[i]);
    if (threads == 1) m_workers.reset();
    else if (m_workers == nullptr || m_workers->threads() != threads) {
        m_workers.reset();
        m_workers = std::make_unique<SpinThreads>(threads, [this](int thread) { work(thread); });
    }
}

void WaveguideBank::raise(int line, float by) {
    m_raise[line] += by;
}

void WaveguideBank::raiseNow(int line, float by, float byMean) {
    m_level[line] += by;
    m_mean[line] += byMean;
    m_arriving[line] += by;
    for (int j = 0; j < m_lossOrder[line]; ++j) m_low[line * WaveguidePipe::MaxLossOrder + j] += by;
}

void WaveguideBank::run() {
    if (m_pipes.empty()) return;
    const double dt = m_pipes[0]->m_dt;
    if (dt != m_dt) build(dt);
    if (m_shares.empty()) share();

    m_expected.swap(m_taken);
    std::fill(m_taken.begin(), m_taken.end(), 0.0);
    for (size_t i = 0; i < m_volumes.size(); ++i) m_turns[i].done.store(0, std::memory_order_relaxed);
    m_settles = ++m_settleCount == m_settleSteps;
    if (m_settles) m_settleCount = 0;

    if (m_workers != nullptr) m_workers->run();
    else work(0);
}

void WaveguideBank::work(int thread) {
    const std::vector<WaveguidePipe *> &pipes = m_shares[thread];
    const float *arriving = m_arriving.data();
    float *leaving = m_leaving.data();
    for (WaveguidePipe *pipe : pipes) {
        read(*pipe);
        pipe->glideOn(arriving, leaving);
    }
    // The ends first, as other threads may wait for their turn after them. While one waits for its own, the junctions,
    // which have nothing to do with the ends: from the back, as the longest pipes come first.
    int junctions = static_cast<int>(pipes.size());
    for (WaveguidePipe *pipe : pipes) {
        while (!pipe->meetEnds(arriving, leaving)) {
            if (junctions > 0) pipes[--junctions]->scatter(arriving, leaving);
            else SpinThreads::pause();
        }
    }
    while (junctions > 0) pipes[--junctions]->scatter(arriving, leaving);
    for (WaveguidePipe *pipe : pipes) {
        pipe->countEnds(arriving, leaving);
        write(*pipe);
        if (!m_settles) continue;
        pipe->settle(m_dt, m_settleSteps);
        glide(*pipe);
    }
}

void WaveguideBank::read(const WaveguidePipe &pipe) {
    // The wave arriving at the far end of every line: the samples whose travel time their age reaches now,
    // read between them (four points of Lagrange's interpolation), less what the section takes.
    // First where each is, one line after another, and then the arithmetic on several at once.
    for (int l = pipe.m_firstLine; l < pipe.m_lastLine; l += LinesAtOnce) read(l, std::min(l + LinesAtOnce, pipe.m_lastLine));
}

void WaveguideBank::read(int from, int to) {
    const float *__restrict buffer = m_buffer.data();
    const float *__restrict travel = m_travel.data();
    alignas(32) float y0s[LinesAtOnce], y1s[LinesAtOnce], y2s[LinesAtOnce], y3s[LinesAtOnce], ts[LinesAtOnce], xs[LinesAtOnce];
    for (int l = from; l < to; ++l) {
        const int base = m_start[l], mask = m_mask[l], write = m_write[l];
        // How long ago the sample of that age arrived, in steps: rising with age by half a step to one and a
        // half, so the one arriving now is found from where the last step read, a step older. (The newest
        // sample is one step old: age 0.)
        const float *__restrict times = travel + base;
        int k = static_cast<int>(m_readAge[l]) + 1;
        float late0 = k + 1 - times[(write - k) & mask];
        while (late0 > 0 && k > 0) {
            --k;
            late0 = k + 1 - times[(write - k) & mask];
        }
        float late1 = k + 2 - times[(write - k - 1) & mask];
        while (late1 <= 0) {
            late0 = late1;
            ++k;
            late1 = k + 2 - times[(write - k - 1) & mask];
        }
        const float age = k + late0 / (late0 - late1);
        m_readAge[l] = age;

        const float position = age + 1;
        const int whole = static_cast<int>(position);
        // The newest sample is one step old.
        const int n = l - from;
        ts[n] = position - whole;
        y0s[n] = buffer[base + ((write - whole + 2) & mask)];
        y1s[n] = buffer[base + ((write - whole + 1) & mask)];
        y2s[n] = buffer[base + ((write - whole) & mask)];
        y3s[n] = buffer[base + ((write - whole - 1) & mask)];
    }

    // Every sample in flight rises with the line's level, and what its filters hold with it.
    for (int l = from; l < to; ++l) {
        for (int j = 0; j < m_lossOrder[l]; ++j) m_low[l * WaveguidePipe::MaxLossOrder + j] += m_glide[l];
    }
    float *__restrict glides = m_glide.data() + from, *__restrict levels = m_level.data() + from;
    float *__restrict means = m_mean.data() + from, *__restrict glided = m_glided.data() + from;
    float *__restrict delays = m_delay.data() + from, *__restrict delayGlides = m_delayGlide.data() + from;
    float *__restrict arriving = m_arriving.data() + from;
    const float *__restrict glideSteps = m_glideStep.data() + from, *__restrict delayGlideSteps = m_delayGlideStep.data() + from;
    const float meanCoefficient = m_meanCoefficient;
    const int count = to - from;
    EIGHT_AT_ONCE
    for (int n = 0; n < count; ++n) {
        const float t = ts[n], y0 = y0s[n], y1 = y1s[n], y2 = y2s[n], y3 = y3s[n];
        const float c0 = -t * (t - 1) * (t - 2) * (1.0f / 6), c1 = (t + 1) * (t - 1) * (t - 2) * 0.5f;
        const float c2 = -(t + 1) * t * (t - 2) * 0.5f, c3 = (t + 1) * t * (t - 1) * (1.0f / 6);
        const float glide = glides[n];
        glides[n] += glideSteps[n];
        const float level = (levels[n] += glide);
        glided[n] += glide;
        // Across a steep front the cubic swings past the samples on either side, which would sound before the
        // front does: no further than Overshoot, which leaves weak sound as it is.
        const float lowest = lesser(lesser(y0, y1), lesser(y2, y3)) - Overshoot;
        const float highest = greater(greater(y0, y1), greater(y2, y3)) + Overshoot;
        const float raw = within(c0 * y0 + c1 * y1 + c2 * y2 + c3 * y3, lowest, highest);
        const float x = raw + level, mean = means[n] + glide;
        means[n] = mean + (x - mean) * meanCoefficient;
        delays[n] += delayGlides[n];
        delayGlides[n] += delayGlideSteps[n];
        xs[n] = arriving[n] = x;
    }

    // What the sections take: most take nothing.
    for (int l = from; l < to; ++l) {
        if (m_lossOrder[l] == 0) continue;
        const float x = xs[l - from];
        float low = x, before = x;
        float *__restrict poles = m_low.data() + l * WaveguidePipe::MaxLossOrder;
        for (int j = 0; j < m_lossOrder[l]; ++j) {
            before = low;
            poles[j] += (low - poles[j]) * m_lossCoefficient[l];
            low = poles[j];
        }
        low = before + (low - before) * m_lossBlend[l];
        m_arriving[l] = low + m_lossShelf[l] * (x - low);
    }
}

void WaveguideBank::write(const WaveguidePipe &pipe) {
    for (int l = pipe.m_firstLine; l < pipe.m_lastLine; l += LinesAtOnce) write(l, std::min(l + LinesAtOnce, pipe.m_lastLine), pipe.mostLate());
}

void WaveguideBank::write(int from, int to, float late) {
    float *__restrict buffer = m_buffer.data();
    float *__restrict travel = m_travel.data();
    float *__restrict changes = m_changes.data();
    // As in read(), first the arithmetic on several lines at once.
    // Each leaving sample, with its travel time: sooner the more it presses above the line's mean, and later the
    // more the wave it meets on its way does (a forward wave travels at u + a = a0 (1 + (6 x+ - 4 x-) / (7 pa))):
    // half of what it will meet is in the other line of its section now, between the sample arriving here and
    // the one that left the far end last. Passing through each other as if they were alone, waves of half an
    // atmosphere made or lost tenths of the gas they carried, and the lead that made up for it pumped the pipes.
    alignas(32) float mets[LinesAtOnce], aims[LinesAtOnce], jumps[LinesAtOnce];
    const int count = to - from;
    const float *__restrict leaves = m_leaving.data() + from, *__restrict arrives = m_arriving.data() + from;
    const float *__restrict means = m_mean.data() + from, *__restrict delays = m_delay.data() + from;
    const float *__restrict steepGlides = m_steepGlide.data() + from, *__restrict levels = m_level.data() + from;
    float *__restrict perPascal = m_samplesPerPascal.data() + from;
    float *__restrict lasts = m_written.data() + from, *__restrict owed = m_owed.data() + from;
    for (int n = 0; n < count; n += 2) {
        mets[n] = 0.5f * (arrives[n + 1] + leaves[n + 1]) - means[n + 1];
        mets[n + 1] = 0.5f * (arrives[n] + leaves[n]) - means[n];
    }
    alignas(32) float moving[LinesAtOnce];
    EIGHT_AT_ONCE
    for (int n = 0; n < count; ++n) {
        const float leaving = leaves[n];
        // Never so much sooner that it would arrive before the interpolation has its points.
        const float most = greater(lesser(MaxShift, delays[n] - 3.0f), 0.0f);
        // Faster by a share f it takes 1 / (1 + f) of the time: f / (1 + f) of it sooner.
        const float sooner = perPascal[n] * (leaving - means[n] - Crossing * mets[n]);
        const float shift = within(sooner / greater(1 + sooner / delays[n], 0.3f), -late, most);
        aims[n] = delays[n] - shift;
        perPascal[n] += steepGlides[n];
        // A front much steeper than a few steps spreads over them, as GasPipe's shocks spread over two cells:
        // sharper, it would radiate a hiss at every frequency. Weaker changes pass as they are.
        // What it holds back comes after it, or a steep front followed by a gentle fall would lose its gas.
        const float last = lasts[n], jump = leaving + OwedRate * owed[n] - last;
        const float ratio = jump * (1.0f / FrontJump);
        const float written = last + jump / std::sqrt(1 + ratio * ratio);
        owed[n] += leaving - written;
        jumps[n] = 0.5f * std::abs(written - last);
        lasts[n] = written;
        moving[n] = written - levels[n];
    }

    for (int l = from; l < to; ++l) {
        const float change = jumps[l - from];
        const int base = m_start[l], mask = m_mask[l], at = m_write[l] = (m_write[l] + 1) & mask;
        buffer[base + at] = moving[l - from];

        // Where the part of a wave catches up with those before it, a shock forms, and it goes as fast as the mean of
        // what it is between: those before it that are still on their way arrive sooner too, so that by each one's
        // change of the wave, they are as much too soon as the later ones are too late. Held to the arrival of the
        // first, a shock was as slow as the trough before it, after a strong suction 0.9 ms late at the end of
        // 1.7 m, and brought more or less gas than it had taken.
        const float last = m_lastTravel[l];
        const float wanted = std::min(std::clamp(aims[l - from], 3.0f, static_cast<float>(mask - 4)), last + MaxShiftRate);
        Front &front = m_front[l];
        front.weight += change;
        front.sum += change * front.wanted - MaxShiftRate * front.weight;
        front.wanted = wanted;
        float time = wanted;
        changes[base + ((at - 1) & mask)] += change;
        changes[base + at] = change + LeastChange;
        if (time >= last - MaxShiftRate) {
            front.weight = change + LeastChange;
            front.sum = front.weight * time;
            front.length = 0;
        }
        else {
            // In travel times, those before it one step later for each step: the first to arrive has the longest.
            front.weight += change + LeastChange;
            front.sum += (change + LeastChange) * time;
            // Those that arrive in the next steps stay, and the others make up for them.
            for (++front.length; front.length > 0; --front.length) {
                const int age = front.length, from = base + ((at - age) & mask);
                if (travel[from] >= age + 3) break;
                front.weight -= changes[from];
                front.sum -= changes[from] * (travel[from] - MaxShiftRate * age);
            }
            time = front.sum / front.weight;
            float before;
            while (true) {
                const int age = front.length + 1;
                before = travel[base + ((at - age) & mask)] - MaxShiftRate * age;
                if (time >= before || age >= mask - 8 || before + MaxShiftRate * age < age + 3) break;
                const float w = changes[base + ((at - age) & mask)];
                front.weight += w;
                front.sum += w * before;
                time = front.sum / front.weight;
                front.length = age;
            }
            time = std::max(std::max(time, before), MaxShiftRate * front.length + 3);
            for (int age = front.length; age > 0; --age) travel[base + ((at - age) & mask)] = time + MaxShiftRate * age;
        }
        m_lastTravel[l] = time;
        travel[base + at] = time;
    }
}

void WaveguideBank::glide(const WaveguidePipe &pipe) {
    // What each line rises by, as triangles over two periods of n steps: in the j-th step after now, the
    // last period's rise r0 gives (n - 0.5 - j) / n^2 of itself and this one's r1 (j + 0.5) / n^2.
    const int steps = m_settleSteps;
    const float Weight = 1.0f / (steps * steps);
    for (int l = pipe.m_firstLine; l < pipe.m_lastLine; ++l) {
        const float r1 = m_raise[l], r0 = m_lastRaise[l];
        m_glide[l] = (0.5f * r1 + (steps - 0.5f) * r0) * Weight;
        m_glideStep[l] = (r1 - r0) * Weight;
        m_lastRaise[l] = r1;
        m_raise[l] = 0;
        m_steepGlide[l] = (m_targetSamplesPerPascal[l] - m_samplesPerPascal[l]) * (1.0f / steps);
        if (l >= pipe.m_lastLine - 2 * pipe.m_airPieces) {
            // Where outside air comes and goes they glide a hundred times faster: in straight lines, their kinks
            // made a line at the rate of the settling. So on the same curve as the levels.
            const float r1 = std::clamp(m_targetDelay[l] - m_aimedDelay[l], -AirGlide * steps, AirGlide * steps), r0 = m_lastDelayChange[l];
            m_delay[l] = m_aimedDelay[l] - 0.5f * r0;
            m_delayGlide[l] = (0.5f * r1 + (steps - 0.5f) * r0) * Weight;
            m_delayGlideStep[l] = (r1 - r0) * Weight;
            m_aimedDelay[l] += r1;
            m_lastDelayChange[l] = r1;
        }
        else m_delayGlide[l] = std::clamp((m_targetDelay[l] - m_delay[l]) * (1.0f / steps), -DelayGlide, DelayGlide);
    }
}
