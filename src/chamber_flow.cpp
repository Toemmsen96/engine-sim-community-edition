#include "../include/chamber_flow.h"

#include "../include/combustion_chamber.h"
#include "../include/exhaust_system.h"
#include "../include/intake.h"

#include <algorithm>
#include <cmath>
#include <vector>

// On x86, built both for any processor and for those with AVX2, picked when the program starts. FMA is left
// out on purpose: it rounds differently, and an engine should sound the same on every machine.
#if defined(__x86_64__) && defined(__GLIBC__)
#define ATG_VECTOR_CLONES __attribute__((target_clones("avx2", "default")))
#else
#define ATG_VECTOR_CLONES
#endif
#define ATG_INLINE inline __attribute__((always_inline))
#define ATG_INLINE_LAMBDA __attribute__((always_inline))

// Vectors are only passed between functions that are inlined, so how they are passed doesn't matter.
#ifdef __GNUC__
#pragma GCC diagnostic ignored "-Wpsabi"
#endif

namespace {

constexpr int Lanes = 4;
typedef double Vec __attribute__((vector_size(Lanes * sizeof(double))));
typedef long long Mask __attribute__((vector_size(Lanes * sizeof(long long))));

constexpr double R = constants::R;
constexpr double M = units::AirMolecularMass;
constexpr double CvA = GasSystem::CvA;
constexpr double CvB = GasSystem::CvB;
// The critical pressure ratio, a quadratic in 1 / gamma; see passage.
constexpr double CriticalA = 0.183515, CriticalB = 0.635754, CriticalC = -0.214334;

ATG_INLINE Vec all(double x) { return Vec{ x, x, x, x }; }
ATG_INLINE Vec max(Vec a, Vec b) { return a > b ? a : b; }
ATG_INLINE Vec min(Vec a, Vec b) { return a < b ? a : b; }
ATG_INLINE bool any(Mask m) { return (m[0] | m[1] | m[2] | m[3]) != 0; }
ATG_INLINE Vec sqrt(Vec x) {
    Vec y;
    for (int i = 0; i < Lanes; ++i) y[i] = __builtin_sqrt(x[i]);
    return y;
}

// GasSystem's state for four volumes at once, and what follows from it (see derive).
struct Gas {
    Vec n, E, px, py;
    Vec fuel, inert, o2;
    Vec volume, inverseVolume;

    Vec inverseN, T, cv;
    Vec hcr;            // gamma
    Vec inverseHcr;
    Vec inverseHcrT;    // 1 / (gamma T)
    Vec pressure;
};

// As GasSystem::derived. inverseN must be up to date.
ATG_INLINE void derive(Gas &g) {
    const Vec e = max(g.E * g.inverseN, all(0)) * (1 / R);
    g.cv = sqrt(CvA * CvA + 2 * CvB * e);
    g.T = (g.cv - CvA) * (1 / CvB);
    const Vec cp = g.cv + 1;
    const Vec q = 1 / (g.cv * cp * g.T);
    g.hcr = cp * cp * g.T * q;
    g.inverseHcrT = g.cv * g.cv * q;
    g.inverseHcr = g.inverseHcrT * g.T;
    g.pressure = g.n * R * g.T * g.inverseVolume;
}

// As GasSystem::dynamicPressureAt, for the square of the speed.
ATG_INLINE Vec dynamicPressure(const Gas &g, Vec v2) {
    const Vec m2 = min(v2 * (M / R) * g.inverseHcrT, all(1));
    const Vec a1 = g.hcr * 0.5;
    const Vec a2 = a1 * 0.25;
    const Vec a3 = a2 * (2 - g.hcr) * (1.0 / 6);
    const Vec a4 = a3 * (3 - 2 * g.hcr) * 0.125;
    return g.pressure * m2 * (a1 + m2 * (a2 + m2 * (a3 + m2 * a4)));
}

// What crosses a passage from volume 0 to volume 1 (negative the other way) in one fluid step.
struct Transfer {
    Vec moles;
    Vec energy;             // with the gas's bulk kinetic energy
    Vec momentumX, momentumY;
    Vec push0, push1;       // momentum each volume gains by the speed of the gas through its opening
    Vec fuel, inert, o2;    // the mix of the gas moving
};

// As GasSystem::flow between two volumes. cap0 and cap1 are the largest shares of each that may leave at once.
ATG_INLINE Transfer passage(
    const Gas &g0, const Gas &g1, Vec k, Vec inverseArea0, Vec inverseArea1, double dt, double cap0, double cap1)
{
    const Vec v0 = max(g0.px, all(0)) * g0.inverseN * (1 / M);
    const Vec v1 = min(g1.px, all(0)) * g1.inverseN * (1 / M);
    const Vec P0 = g0.pressure + dynamicPressure(g0, v0 * v0);
    const Vec P1 = g1.pressure + dynamicPressure(g1, v1 * v1);
    const Mask forward = P0 > P1;
    const auto source = [&](Vec Gas::*x) ATG_INLINE_LAMBDA { return forward ? g0.*x : g1.*x; };

    const Vec T = source(&Gas::T), cv = source(&Gas::cv), a = source(&Gas::inverseHcr);
    const Vec n = source(&Gas::n), inverseN = source(&Gas::inverseN);
    const Vec px = source(&Gas::px), py = source(&Gas::py);
    const Vec P = forward ? P0 : P1;

    // Below the critical ratio the flow is choked: it stays what it is at that ratio. The flow has its peak
    // there, so this fit of (2 / (gamma + 1))^(gamma / (gamma - 1)), good to 0.0002, is as good as exact.
    const Vec critical = CriticalA + a * (CriticalB + a * CriticalC);
    const Vec ratio = max((forward ? P1 : P0) / P, critical);

    // ratio^(1 / gamma), as GasSystem::pressureRatioPower.
    const Vec z = (1 - ratio) / (1 + ratio);
    const Vec z2 = z * z, z4 = z2 * z2;
    const Vec x = -2 * a * z
        * ((1 + z2 * (1.0 / 3)) + z4 * ((1.0 / 5 + z2 * (1.0 / 7)) + z4 * (1.0 / 9 + z2 * (1.0 / 11))));
    const Vec x2 = x * x;
    const Vec s = (1 + x)
        + x2 * ((1.0 / 2 + x * (1.0 / 6))
            + x2 * ((1.0 / 24 + x * (1.0 / 120)) + x2 * (1.0 / 720 + x * (1.0 / 5040))));

    const Vec flow = min(
        k * dt * P * sqrt(2 * (cv + 1) * max(s * (s - ratio), all(0)) / (R * T)),
        (forward ? all(cap0) : all(cap1)) * a * n);
    const Vec fraction = flow * inverseN;
    const Vec direction = forward ? all(1) : all(-1);

    // Speed through the openings, no faster than sound.
    const Vec volumeRate = fraction * source(&Gas::volume) * (1 / dt);
    const auto speedThrough = [&](const Gas &g, Vec inverseArea) ATG_INLINE_LAMBDA {
        const Vec v = volumeRate * inverseArea;
        const Vec c2 = g.hcr * g.T * (R / M);
        return any(v * v > c2) ? min(v, sqrt(c2)) : v;
    };

    Transfer t;
    t.moles = flow * direction;
    t.energy = t.moles * (source(&Gas::E) * inverseN + R * T
        + (px * px + py * py) * inverseN * inverseN * (0.5 / M));
    t.momentumX = fraction * px * direction;
    t.momentumY = fraction * py * direction;
    t.push0 = t.moles * M * speedThrough(g0, inverseArea0);
    t.push1 = t.moles * M * speedThrough(g1, inverseArea1);
    t.fuel = source(&Gas::fuel);
    t.inert = source(&Gas::inert);
    t.o2 = source(&Gas::o2);
    return t;
}

// Adds what a transfer brings (sign 1) or takes (sign -1).
ATG_INLINE void apply(Gas &g, const Transfer &t, double sign, Vec push) {
    const Vec moles = t.moles * sign;
    const Vec total = g.E + (g.px * g.px + g.py * g.py) * g.inverseN * (0.5 / M) + t.energy * sign;

    g.n += moles;
    g.px += t.momentumX * sign + push;
    g.py += t.momentumY * sign;
    g.inverseN = 1 / g.n;
    g.E = max(total - (g.px * g.px + g.py * g.py) * g.inverseN * (0.5 / M), all(0));

    const Vec share = max(moles, all(0)) * g.inverseN;
    g.fuel += (t.fuel - g.fuel) * share;
    g.inert += (t.inert - g.inert) * share;
    g.o2 += (t.o2 - g.o2) * share;
}

// As GasSystem::dissipateExcessVelocity.
ATG_INLINE void dissipateExcessVelocity(Gas &g) {
    const Vec v2 = (g.px * g.px + g.py * g.py) * g.inverseN * g.inverseN * (1 / (M * M));
    const Vec c2 = g.hcr * g.T * (R / M);
    const Mask excess = v2 > c2;
    if (!any(excess)) return;

    const Vec k = excess ? sqrt(c2 / max(v2, all(1e-9))) : all(1);
    g.px *= k;
    g.py *= k;
    g.E += excess ? 0.5 * M * g.n * (v2 - c2) : all(0);
    derive(g);
}

// As GasSystem::updateVelocity, for volumes lying along x. Leaves g to be derived again.
ATG_INLINE void updateVelocity(Gas &g, Vec inverseWidth, Vec inverseHeight, Vec dt) {
    const Vec toSpeed = g.inverseN * (1 / M);
    const Vec vx = g.px * toSpeed, vy = g.py * toSpeed;
    const Vec px0 = g.px, py0 = g.py;
    const Vec along = dynamicPressure(g, vx * vx) * g.volume * inverseWidth * dt;
    const Vec across = dynamicPressure(g, vy * vy) * g.volume * inverseHeight * dt;
    g.px -= vx > 0 ? along : -along;
    g.py -= vy > 0 ? across : -across;
    g.E = max(
        g.E - 0.5 * toSpeed * ((g.px * g.px - px0 * px0) + (g.py * g.py - py0 * py0)), all(0));
}

}

// Loads, stores and scalar work on single lanes. A friend of GasSystem and CombustionChamber.
struct ChamberFlowAccess {
    // Volumes that several cylinders share, and which one each lane uses.
    struct Shared {
        GasSystem *volumes[Lanes];
        int count = 0;
        int index[Lanes];

        void add(int lane, GasSystem *gas) {
            int i = 0;
            while (i < count && volumes[i] != gas) ++i;
            if (i == count) volumes[count++] = gas;
            index[lane] = i;
        }
    };

    struct Group {
        CombustionChamber *chambers[Lanes];
        int count = 0;  // the rest of the lanes hold a copy of the first, with all its passages shut

        Gas intake, cylinder, exhaust;
        Vec intakeWidth, intakeHeight, cylinderWidth, cylinderHeight, exhaustWidth, exhaustHeight;  // inverse
        Vec kPlenum, kIntake, kExhaust, kCollector;
        Vec plenumArea, intakeArea, cylinderArea, exhaustArea, collectorArea;                       // inverse
        Vec intakeDecay, cylinderDecay, exhaustDecay;
        Shared plenums, collectors;

        Vec intakeFlow, exhaustFlow, collectorFlow, exhaustHeatFlow, lastExhaustFlow;
    };

    static void begin(CombustionChamber &chamber) { chamber.beginFlow(); }

    static ATG_INLINE void loadLane(Gas &g, int i, const GasSystem &gas) {
        const GasSystem::State &s = gas.m_state;
        g.n[i] = s.n_mol;
        g.E[i] = s.E_k;
        g.px[i] = s.momentum[0];
        g.py[i] = s.momentum[1];
        g.fuel[i] = s.mix.p_fuel;
        g.inert[i] = s.mix.p_inert;
        g.o2[i] = s.mix.p_o2;
        g.volume[i] = s.V;
        g.inverseVolume[i] = gas.m_inverseVolume;
    }

    static ATG_INLINE void storeLane(const Gas &g, int i, GasSystem &gas) {
        GasSystem::State &s = gas.m_state;
        s.n_mol = g.n[i];
        s.E_k = g.E[i];
        s.momentum[0] = g.px[i];
        s.momentum[1] = g.py[i];
        s.mix.p_fuel = g.fuel[i];
        s.mix.p_inert = g.inert[i];
        s.mix.p_o2 = g.o2[i];
    }

    static ATG_INLINE void loadShared(Gas &g, const Shared &shared) {
        for (int i = 0; i < Lanes; ++i) loadLane(g, i, *shared.volumes[shared.index[i]]);
        g.inverseN = 1 / g.n;
        derive(g);
    }

    // As apply, with all lanes' transfers to or from the same volume taken together.
    static ATG_INLINE void applyShared(const Shared &shared, const Transfer &t, double sign, Vec push) {
        const Vec moles = t.moles * sign, energy = t.energy * sign;
        const Vec px = t.momentumX * sign + push, py = t.momentumY * sign;
        for (int j = 0; j < shared.count; ++j) {
            GasSystem::State &s = shared.volumes[j]->m_state;
            const double toEnergy = 0.5 / (M * s.n_mol);
            double E = s.E_k
                + (s.momentum[0] * s.momentum[0] + s.momentum[1] * s.momentum[1]) * toEnergy;
            double gained = 0, fuel = 0, inert = 0, o2 = 0;
            for (int i = 0; i < Lanes; ++i) {
                if (shared.index[i] != j) continue;
                s.n_mol += moles[i];
                E += energy[i];
                s.momentum[0] += px[i];
                s.momentum[1] += py[i];
                if (moles[i] > 0) {
                    gained += moles[i];
                    fuel += moles[i] * t.fuel[i];
                    inert += moles[i] * t.inert[i];
                    o2 += moles[i] * t.o2[i];
                }
            }

            const double inverseN = 1 / s.n_mol;
            s.E_k = std::fmax(
                E - (s.momentum[0] * s.momentum[0] + s.momentum[1] * s.momentum[1]) * inverseN * (0.5 / M),
                0.0);
            s.mix.p_fuel += (fuel - s.mix.p_fuel * gained) * inverseN;
            s.mix.p_inert += (inert - s.mix.p_inert * gained) * inverseN;
            s.mix.p_o2 += (o2 - s.mix.p_o2 * gained) * inverseN;
        }
    }

    static ATG_INLINE void load(Group &g, double dt) {
        for (int i = 0; i < Lanes; ++i) {
            const bool used = i < g.count;
            CombustionChamber *c = g.chambers[used ? i : 0];
            const CylinderHead *head = c->m_head;
            const int cylinder = c->m_piston->getCylinderIndex();
            Intake *intake = head->getIntake(cylinder);
            ExhaustSystem *exhaust = head->getExhaustSystem(cylinder);

            loadLane(g.intake, i, c->m_intakeRunnerAndManifold);
            loadLane(g.cylinder, i, c->m_system);
            loadLane(g.exhaust, i, c->m_exhaustRunnerAndPrimary);
            g.intakeWidth[i] = c->m_intakeRunnerAndManifold.m_inverseWidth;
            g.intakeHeight[i] = c->m_intakeRunnerAndManifold.m_inverseHeight;
            g.cylinderWidth[i] = c->m_system.m_inverseWidth;
            g.cylinderHeight[i] = c->m_system.m_inverseHeight;
            g.exhaustWidth[i] = c->m_exhaustRunnerAndPrimary.m_inverseWidth;
            g.exhaustHeight[i] = c->m_exhaustRunnerAndPrimary.m_inverseHeight;

            g.kPlenum[i] = used ? c->m_manifoldToRunnerFlowRate : 0;
            g.kIntake[i] = used ? c->m_intakeFlowRate : 0;
            g.kExhaust[i] = used ? c->m_exhaustFlowRate : 0;
            g.kCollector[i] = used ? c->m_primaryToCollectorFlowRate : 0;
            // An area of 0 stands for none: no push there.
            const auto inverse = [](double area) { return area != 0 ? 1 / area : 0.0; };
            g.plenumArea[i] = inverse(intake->getPlenumCrossSectionArea());
            g.intakeArea[i] = inverse(head->getIntakeRunnerCrossSectionArea());
            g.cylinderArea[i] = inverse(c->m_cylinderCrossSectionSurfaceArea);
            g.exhaustArea[i] = inverse(head->getExhaustRunnerCrossSectionArea());
            g.collectorArea[i] = inverse(exhaust->getCollectorCrossSectionArea());

            g.intakeDecay[i] = dt * intake->getVelocityDecay();
            // With both valves shut CombustionChamber::beginFlow has done it, for the whole step.
            g.cylinderDecay[i] = c->valvesShut() ? 0 : dt * 0.5;
            g.exhaustDecay[i] = dt * exhaust->getVelocityDecay();
            g.plenums.add(i, &intake->m_system);
            g.collectors.add(i, exhaust->getSystem());
        }

        g.intakeFlow = g.exhaustFlow = g.collectorFlow = g.exhaustHeatFlow = g.lastExhaustFlow = all(0);
        for (Gas *gas : { &g.intake, &g.cylinder, &g.exhaust }) {
            gas->inverseN = 1 / gas->n;
            derive(*gas);
        }
    }

    static ATG_INLINE void step(Group &g, double dt, bool first) {
        // One lane alone may take 0.9 / gamma of a volume; four may share one.
        constexpr double Cap = 0.9, SharedCap = Cap / Lanes;

        Gas shared;
        loadShared(shared, g.plenums);
        Transfer t = passage(shared, g.intake, g.kPlenum, g.plenumArea, g.intakeArea, dt, SharedCap, Cap);
        applyShared(g.plenums, t, -1, t.push0);
        apply(g.intake, t, 1, t.push1);
        derive(g.intake);
        dissipateExcessVelocity(g.intake);

        Vec intakeFlow = all(0), exhaustFlow = all(0);
        if (any(g.kIntake != 0)) {
            t = passage(g.intake, g.cylinder, g.kIntake, g.intakeArea, g.cylinderArea, dt, Cap, Cap);
            apply(g.intake, t, -1, t.push0);
            apply(g.cylinder, t, 1, t.push1);
            derive(g.intake);
            derive(g.cylinder);
            dissipateExcessVelocity(g.intake);
            dissipateExcessVelocity(g.cylinder);
            intakeFlow = t.moles;
        }

        if (any(g.kExhaust != 0)) {
            t = passage(g.cylinder, g.exhaust, g.kExhaust, g.cylinderArea, g.exhaustArea, dt, Cap, Cap);
            apply(g.cylinder, t, -1, t.push0);
            apply(g.exhaust, t, 1, t.push1);
            derive(g.cylinder);
            derive(g.exhaust);
            dissipateExcessVelocity(g.cylinder);
            exhaustFlow = t.moles;
        }
        dissipateExcessVelocity(g.exhaust);

        loadShared(shared, g.collectors);
        t = passage(g.exhaust, shared, g.kCollector, g.exhaustArea, g.collectorArea, dt, Cap, SharedCap);
        apply(g.exhaust, t, -1, t.push0);
        applyShared(g.collectors, t, 1, t.push1);
        derive(g.exhaust);

        updateVelocity(g.intake, g.intakeWidth, g.intakeHeight, g.intakeDecay);
        updateVelocity(g.cylinder, g.cylinderWidth, g.cylinderHeight, g.cylinderDecay);
        updateVelocity(g.exhaust, g.exhaustWidth, g.exhaustHeight, g.exhaustDecay);

        const auto magnitude = [](Vec x) ATG_INLINE_LAMBDA { return max(x, -x); };
        g.intakeFlow += intakeFlow;
        g.exhaustFlow += exhaustFlow;
        g.collectorFlow += t.moles;
        g.exhaustHeatFlow += 0.5 * (magnitude(exhaustFlow) + magnitude(t.moles));
        g.lastExhaustFlow = exhaustFlow;

        for (int i = 0; i < g.count; ++i) {
            CombustionChamber *c = g.chambers[i];
            if (!c->m_lit) continue;
            if (std::abs(intakeFlow[i]) > 1E-9) {
                c->m_lit = false;
                continue;
            }

            storeLane(g.cylinder, i, c->m_system);
            c->burn(dt, first);
            loadLane(g.cylinder, i, c->m_system);
            g.cylinder.inverseN[i] = 1 / g.cylinder.n[i];
        }

        derive(g.intake);
        derive(g.cylinder);
        derive(g.exhaust);
    }

    static ATG_INLINE void store(const Group &g, double dt, int steps) {
        for (int i = 0; i < g.count; ++i) {
            CombustionChamber *c = g.chambers[i];
            storeLane(g.intake, i, c->m_intakeRunnerAndManifold);
            storeLane(g.cylinder, i, c->m_system);
            storeLane(g.exhaust, i, c->m_exhaustRunnerAndPrimary);
            c->m_lastTimestepTotalIntakeFlow += g.intakeFlow[i];
            c->m_lastTimestepTotalExhaustFlow += g.exhaustFlow[i];
            c->m_lastTimestepCollectorFlow += g.collectorFlow[i];
            c->m_exhaustFlow = g.lastExhaustFlow[i];
            c->endFlow(g.exhaustHeatFlow[i], dt, steps);
        }
    }
};

ATG_VECTOR_CLONES
static void simulateGroups(const chamber_flow::Parameters &p, ChamberFlowAccess::Group *groups, int groupCount) {
    const double dt = p.timestep / p.fluidSteps;
    for (int j = 0; j < groupCount; ++j) ChamberFlowAccess::load(groups[j], dt);

    for (int i = 0; i < p.fluidSteps; ++i) {
        for (int j = 0; j < p.exhaustSystemCount; ++j) {
            p.exhaustSystems[j]->process(dt);
        }

        for (int j = 0; j < p.intakeCount; ++j) {
            p.intakes[j]->process(dt);
            p.intakes[j]->m_flowRate += p.intakes[j]->m_flow;
            p.intakeStepFlow[j] += p.intakes[j]->m_flow;
        }

        for (int j = 0; j < groupCount; ++j) ChamberFlowAccess::step(groups[j], dt, i == 0);
    }

    for (int j = 0; j < groupCount; ++j) ChamberFlowAccess::store(groups[j], dt, p.fluidSteps);
}

void chamber_flow::simulate(const Parameters &params) {
    constexpr int MaxGroups = 8;
    for (int i = 0; i < params.chamberCount; ++i) ChamberFlowAccess::begin(*params.chambers[i]);

    ChamberFlowAccess::Group local[MaxGroups];
    std::vector<ChamberFlowAccess::Group> more;
    const int groupCount = (params.chamberCount + Lanes - 1) / Lanes;
    ChamberFlowAccess::Group *groups = local;
    if (groupCount > MaxGroups) {
        more.resize(groupCount);
        groups = more.data();
    }

    for (int i = 0; i < params.chamberCount; ++i) {
        ChamberFlowAccess::Group &group = groups[i / Lanes];
        group.chambers[group.count++] = params.chambers[i];
    }

    simulateGroups(params, groups, groupCount);
}
