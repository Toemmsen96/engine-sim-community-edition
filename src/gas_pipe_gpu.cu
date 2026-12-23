#include "../include/gas_pipe_gpu.h"

#include "../include/gas_pipe.h"

#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

// The same scheme as gas_pipe.cpp (TENO6, HLLC, classic Runge-Kutta, the ends, junctions and walls), in
// single precision. Where gas_pipe.cpp subtracts two large numbers, this works with what is left directly:
// the pressure as its difference from the outside air's, the energy above that of still air at the
// outside's pressure, and the HLLC flux's corrections as multiples of how far its middle wave moves from
// the gas's own speed.

namespace {
    // A block of threads, one for each cell, steps a few pipes side by side: as many as fit in its cells.
    // A whole exhaust is one pipe of up to about 4.5 m. 384 threads ran about a fifth faster, two blocks to a
    // multiprocessor instead of one, but held only 3.84 m.
    constexpr int Threads = 512;
    constexpr int Warps = Threads / 32;
    constexpr int MaxSegments = 16;
    constexpr float R = 8.31446261815324f;
    constexpr float Molar = 28.97e-3f;
    constexpr float CvA = 2.2f, CvB = 0.00085f;
    constexpr float Courant = 1.5f;
    constexpr int MaxSteps = 64;
    constexpr float MinTemperature = 50.0f;
    constexpr float Prandtl = 0.7f;
    constexpr float ChannelFriction = 28.5f;
    constexpr float ChannelNusselt = 3.0f;
    // Viscosity of cold air, at which the packing's resistance holds.
    constexpr float ColdViscosity = 1.8e-5f;
    constexpr float WallInterval = 25e-6f;
    // A little of the fifth difference across each face, as gas_pipe.cpp takes it (Damping).
    constexpr float Damping = 0.1f / 60;
    constexpr float SteepFace = 0.03f;
    // TENO6's linear weights.
    constexpr float Teno0 = 0.45f, Teno1 = 0.30f, Teno2 = 0.05f, Teno3 = 0.20f;

    // A pipe's shape: per cell its area, the inverse of that, the area over the cell's length, perimeter,
    // hydraulic diameter, the heat the outside takes per metre and kelvin, a honeycomb's channel width, and
    // for each layer of a packing the resistance and inertance of the link into it and its volume; per face
    // its area and which stencils it may use.
    constexpr int Layers = GasPipe::PackingLayers;
    enum CellArray { Area, InverseArea, Width, Perimeter, Diameter, Outside, Channel, PackingResistance,
                     PackingInertance = PackingResistance + Layers, PackingVolume = PackingInertance + Layers,
                     CellArrays = PackingVolume + Layers };
    // Per face, bits 0-3 for the four stencils seen from the cell before it, 4-7 from the cell after,
    // and 8 where the width changes: 9 and 10 where the gas before and after it is taken on to the face.
    constexpr int Junction = 1 << 8, BeforeToFace = 1 << 9, AfterToFace = 1 << 10;

    struct Shape {
        int n;
        int cells;   // where its cell arrays start in the pool of floats, CellArrays of n each
        int faces;   // where its face areas start (n + 1)
        int masks;   // where its face masks start (n + 1)
        float dx, heatTransfer, ambientPressure, ambientTemperature;
        float colburn;
    };

    // The gas of one pipe, per cell: mass, momentum and energy per metre each as two floats whose sum is the
    // value, the walls' two means, and for each layer of a packing its mass, as two floats too, and the flow
    // into it.
    enum StateArray { MassHi, MassLo, MomentumHi, MomentumLo, EnergyHi, EnergyLo, InsideHeat, InsideHeatT,
                      PackingMassHi, PackingMassLo = PackingMassHi + Layers, PackingFlow = PackingMassLo + Layers,
                      StateArrays = PackingFlow + Layers };

    struct Instance {
        int shape;
        int state;   // where its state arrays start, StateArrays of n each
    };

    // What a pipe keeps between steps besides its cells.
    struct Scalars {
        float maxSpeed, wallTime, guess0, guess1;
        // The slope of each end's last solve (GasPipeBatch's own: the processor's solver has none).
        float slope0, slope1;
        // GasPipe::m_openSpeed.
        float open0, open1;
    };

    struct EndIn {
        int type;   // GasPipe::End::Type
        float flowK, dp, temperature, gamma, enthalpyPerMol;
    };

    struct In {
        float dt, follow, followChannels;
        EndIn end[2];
    };

    struct Out {
        float leftMass[2], leftEnergy[2];
        float startMassFlow, endMassFlow;
        // The outside air pushed away by what left through the end (GasPipe::endDisplaced).
        float endDisplaced;
    };

    struct Prim {
        float rho, u, d, gamma;
    };

    struct Flux {
        float m, p, e;
    };

    __device__ __forceinline__ float temperatureOf(float p, float rho) {
        return p * (Molar / R) / rho;
    }

    // Energy plus pressure per volume (J/m^3), of gas at this density, speed and absolute pressure.
    __device__ __forceinline__ float energyPlusPressure(float rho, float u, float p) {
        const float T = temperatureOf(p, rho);
        return p * (CvA + 1 + 0.5f * CvB * T) + 0.5f * rho * u * u;
    }

    // The gas of a cell from its mass, momentum and energy per metre. eps is the energy above CvA times the
    // outside's pressure, per volume once divided by the area; the internal energy per volume is
    // p (CvA + CvB T / 2) with T = p M / (rho R), a quadratic in the pressure, solved for its difference d
    // from the outside's without subtracting anything large.
    __device__ __forceinline__ Prim primitive(float mass, float mom, float eps, float inv, float PA) {
        const float rho = mass * inv;
        const float u = mom / mass;
        const float ev = eps * inv - 0.5f * rho * u * u;
        const float k = CvB * Molar / (2 * R * rho);
        const float b = CvA + 2 * k * PA;
        const float c0 = k * PA * PA - ev;
        const float disc = fmaxf(b * b - 4 * k * c0, 0.0f);
        float d = -2 * c0 / (b + sqrtf(disc));
        float T = temperatureOf(PA + d, rho);
        if (!(T >= MinTemperature)) {
            T = MinTemperature;
            d = rho * (R / Molar) * T - PA;
        }
        return { rho, u, d, 1 + 1 / (CvA + CvB * T) };
    }

    __device__ __forceinline__ float soundSpeed(const Prim &w, float PA) {
        return sqrtf(w.gamma * (PA + w.d) / w.rho);
    }

    // Toro's HLLC flux with Davis's wave speeds, its corrections written as multiples of (s - u) / (sl - s).
    __device__ Flux hllc(float ar, float au, float ad, float cl, float br, float bu, float bd, float cr, float PA) {
        const float sl = fminf(au - cl, bu - cr);
        const float sr = fmaxf(au + cl, bu + cr);
        const float ha = energyPlusPressure(ar, au, PA + ad);
        const float hb = energyPlusPressure(br, bu, PA + bd);
        const Flux fa = { ar * au, ar * au * au + ad, au * ha };
        const Flux fb = { br * bu, br * bu * bu + bd, bu * hb };
        if (sl >= 0) return fa;
        if (sr <= 0) return fb;
        const float ma = ar * (sl - au), mb = br * (sr - bu);
        const float s = (bd - ad + au * ma - bu * mb) / (ma - mb);
        if (s >= 0) {
            const float q = (s - au) / (sl - s);
            return { fa.m + sl * ar * q, fa.p + sl * ar * sl * q, fa.e + sl * q * (ha + ar * (sl - au) * s) };
        }
        const float q = (s - bu) / (sr - s);
        return { fb.m + sr * br * q, fb.p + sr * br * sr * q, fb.e + sr * q * (hb + br * (sr - bu) * s) };
    }

    // The weights of TENO6's four stencils (times 6, and 12 for the fourth) and of the cell's own value.
    __device__ __forceinline__ void teno(float b0, float b1, float b2, float b3, int valid, float w[5]) {
        const float tau = fabsf(b3 - (b0 + b2 + 4 * b1) * (1.0f / 6));
        // GasPipe's SmoothChange and FrontChange.
        const float eps = 1e-5f / (1 + 10 * fmaxf(fmaxf(b0, b1), fmaxf(b2, b3)));
        const float g0 = 1 + tau / (b0 + eps), g1 = 1 + tau / (b1 + eps);
        const float g2 = 1 + tau / (b2 + eps), g3 = 1 + tau / (b3 + eps);
        // Against the best of those that count (see GasPipe). 0.068 is (1e-7)^(1/6).
        const float cut = 0.0681292069f * fmaxf(fmaxf(valid & 1 ? g0 : 0.0f, valid & 2 ? g1 : 0.0f),
                                                fmaxf(valid & 4 ? g2 : 0.0f, valid & 8 ? g3 : 0.0f));
        const float k0 = (valid & 1) && g0 >= cut ? Teno0 : 0.0f;
        const float k1 = (valid & 2) && g1 >= cut ? Teno1 : 0.0f;
        const float k2 = (valid & 4) && g2 >= cut ? Teno2 : 0.0f;
        const float k3 = (valid & 8) && g3 >= cut ? Teno3 : 0.0f;
        const float sum = k0 + k1 + k2 + k3;
        const float scale = 1 / (6 * (sum > 0 ? sum : 1.0f));
        w[0] = k0 * scale;
        w[1] = k1 * scale;
        w[2] = k2 * scale;
        w[3] = 0.5f * k3 * scale;
        w[4] = sum > 0 ? 0.0f : 1.0f;
    }

    __device__ __forceinline__ float fromLeft(const float w[5], float a, float b, float c, float d, float e, float f) {
        return w[0] * (-b + 5 * c + 2 * d) + w[1] * (2 * c + 5 * d - e) + w[2] * (2 * a - 7 * b + 11 * c)
            + w[3] * (3 * c + 13 * d - 5 * e + f) + w[4] * c;
    }

    __device__ __forceinline__ float fromRight(const float w[5], float a, float b, float c, float d, float e, float f) {
        return w[0] * (-e + 5 * d + 2 * c) + w[1] * (2 * d + 5 * c - b) + w[2] * (2 * f - 7 * e + 11 * d)
            + w[3] * (3 * d + 13 * c - 5 * b + a) + w[4] * d;
    }

    // The nozzle's mass flow (kg/s) through a restriction of constant k from a reservoir at p0 = PA + d0,
    // T0, to PA + dT, with heat capacity ratio g (GasSystem::flowRate), from the relative drop.
    // What a nozzle's flow needs of the gas upstream that stays the same while a solve tries one flow after
    // another: worked out once, not at every try.
    struct Upstream {
        float g, RT, limit, choked, expansion;
    };

    __device__ Upstream upstream(float g, float T0) {
        return { g, R * T0, powf(2 / (g + 1), g / (g - 1)),
                 sqrtf(g) * powf(2 / (g + 1), (g + 1) / (2 * (g - 1))) * rsqrtf(R * T0), 2 * g / (g - 1) };
    }

    __device__ float nozzle(float k, float d0, const Upstream &up, float dT, float PA) {
        if (dT >= d0) return 0.0f;
        const float p0 = PA + d0;
        const float drop = (d0 - dT) / p0;
        float rate;
        if (1 - drop <= up.limit) {
            rate = up.choked;
        }
        else {
            const float l = log1pf(-drop) / up.g;
            const float s = expf(l);
            rate = sqrtf(fmaxf(up.expansion * s * (expm1f(l) + drop), 0.0f) / up.RT);
        }
        return Molar * k * p0 * rate;
    }

    // The root of f in [0, high], where f rises from f(0) <= 0: secant steps from the last step's answer,
    // then if needed bisection and secant steps within the interval.
    // The speed in [0, high] at which f, which rises with it, is 0: secant steps from the last solve's speed and
    // slope, kept inside the bracket that the tries so far make, and halving it when a step would leave it.
    // At 0 or high when f doesn't cross 0 in between.
    template <typename F>
    __device__ float solve(F f, float high, float &guess, float &slope) {
        const float tol = 1e-6f * high;
        float lo = 0, hi = high;
        bool loTried = false, hiTried = false;
        const auto bound = [&](float x, float fx) {
            if (fx < 0) {
                lo = x;
                loTried = true;
            }
            else {
                hi = x;
                hiTried = true;
            }
        };
        float x0 = fminf(fmaxf(guess, 0.0f), high), f0 = f(x0);
        if (f0 == 0) return guess = x0;
        bound(x0, f0);
        float x1 = slope > 0 ? x0 - f0 / slope : x0 + 1e-3f * high <= high ? x0 + 1e-3f * high : x0 - 1e-3f * high;
        for (int i = 0; i < 48; ++i) {
            if (!(x1 > lo && x1 < hi)) {
                // Beyond the bracket: at an end that wasn't tried, see whether the speed stops there.
                if (!(x1 > lo) && !loTried) {
                    const float fl = f(lo);
                    if (fl >= 0) return guess = lo;
                    bound(lo, fl);
                }
                else if (!(x1 < hi) && !hiTried) {
                    const float fh = f(hi);
                    if (fh <= 0) return guess = hi;
                    bound(hi, fh);
                }
                x1 = 0.5f * (lo + hi);
            }
            const float f1 = f(x1);
            if (f1 == 0) return guess = x1;
            bound(x1, f1);
            if (f1 != f0 && x1 != x0) slope = (f1 - f0) / (x1 - x0);
            const float x2 = f1 != f0 ? x1 - f1 * (x1 - x0) / (f1 - f0) : 0.5f * (lo + hi);
            if (fabsf(x2 - x1) <= tol || hi - lo <= tol) return guess = fminf(fmaxf(x2, lo), hi);
            x0 = x1;
            f0 = f1;
            x1 = x2;
        }
        return guess = 0.5f * (lo + hi);
    }

    // The flux through an end into a volume or the air through a restriction (GasPipe::orifice).
    __device__ Flux orifice(const EndIn &end, const Prim &w, float sign, float c, float faceArea, float PA, float &guess, float &slope) {
        const float k = fminf(end.flowK, faceArea * rsqrtf(Molar));
        const float z = w.rho * c;
        const float arriving = w.d + z * sign * w.u;
        const float dv = end.dp, Tv = end.temperature;
        if (arriving >= dv) {
            const float gamma = w.gamma;
            const float Tw = temperatureOf(PA + w.d, w.rho);
            const auto state = [&](float u, float &rho, float &d) {
                d = fmaxf(arriving - z * u, 1 - PA);
                rho = w.rho * expf(log1pf((d - w.d) / (PA + w.d)) / gamma);
            };
            const Upstream up = upstream(gamma, Tw);
            const auto f = [&](float u) {
                float rho, d;
                state(u, rho, d);
                return rho * u * faceArea - nozzle(k, d + 0.5f * rho * u * u, up, dv, PA);
            };
            const float u = solve(f, c, guess, slope);
            float rho, d;
            state(u, rho, d);
            return { sign * rho * u, rho * u * u + d, sign * u * energyPlusPressure(rho, u, PA + d) };
        }
        const float gamma = end.gamma;
        const float cp = (R * (CvA + CvB * Tv) + R) / Molar;
        const auto state = [&](float u, float &rho, float &d) {
            d = fminf(arriving + z * u, dv);
            const float T = fmaxf(Tv - 0.5f * u * u / cp, MinTemperature);
            rho = (PA + d) * (Molar / R) / T;
        };
        const Upstream up = upstream(gamma, Tv);
        const auto f = [&](float u) {
            float rho, d;
            state(u, rho, d);
            return rho * u * faceArea - nozzle(k, dv, up, d, PA);
        };
        const float u = solve(f, c, guess, slope);
        float rho, d;
        state(u, rho, d);
        // More than the pipe takes at the speed of sound (see GasPipe::orifice).
        if (u >= c) {
            const float flow = nozzle(k, dv, up, d, PA) / faceArea;
            if (flow > rho * u) {
                d = (PA + d) * (flow / (rho * u)) - PA;
                rho = flow / u;
            }
        }
        const float enthalpy = end.enthalpyPerMol / Molar;
        return { -sign * rho * u, rho * u * u + d, -sign * rho * u * enthalpy };
    }

    // The flux through an end of the pipe, in the pipe's direction (GasPipe::boundary).
    // GasPipe::radiate: what the outside air's pressure is raised by at an open end over a step.
    __device__ __forceinline__ float radiated(const Prim &w, bool atStart, float faceArea, float PA, float h, float &open) {
        const float c = soundSpeed(w, PA), radius = sqrtf(faceArea / static_cast<float>(constants::pi));
        const float out = atStart ? -w.u : w.u;
        open -= (out - open) * expm1f(-2 * h * c / radius);
        return fmaxf(w.rho * c * (out - open), -0.5f * PA);
    }

    __device__ Flux boundary(const EndIn &end, const Prim &w, bool atStart, float faceArea, float PA, float TA, float raised,
                             float &guess, float &slope) {
        const float sign = atStart ? -1.0f : 1.0f;
        const float out = sign * w.u;
        const float c = soundSpeed(w, PA);
        if (end.type == 0 || (end.type == 3 && end.flowK == 0)) {
            return atStart ? hllc(w.rho, -w.u, w.d, c, w.rho, w.u, w.d, c, PA)
                           : hllc(w.rho, w.u, w.d, c, w.rho, -w.u, w.d, c, PA);
        }
        if (end.type == 3) return orifice(end, w, sign, c, faceArea, PA, guess, slope);

        const float d0 = end.type == 1 ? raised : end.dp;
        const float T0 = end.type == 1 ? TA : end.temperature;
        if (out >= c) return { w.rho * w.u, w.rho * w.u * w.u + w.d, w.u * energyPlusPressure(w.rho, w.u, PA + w.d) };
        const float impedance = w.rho * c;
        const float outFace = out + (w.d - d0) / impedance;
        if (outFace >= 0) {
            const float rho = w.rho * expf(log1pf((d0 - w.d) / (PA + w.d)) / w.gamma);
            const float u = sign * fminf(outFace, c);
            return { rho * u, rho * u * u + d0, u * energyPlusPressure(rho, u, PA + d0) };
        }
        const float cp = (R * (CvA + CvB * T0) + R) / Molar;
        const float gamma = 1 + 1 / (CvA + CvB * T0);
        const float choked = sqrtf(2 * cp * T0 * (gamma - 1) / (gamma + 1));
        float inFace = 0, d = d0, T = T0;
        for (int k = 0; k < 4; ++k) {
            inFace = fminf(fmaxf(-out + (d - w.d) / impedance, 0.0f), choked);
            T = T0 - 0.5f * inFace * inFace / cp;
            d = d0 + (PA + d0) * expm1f(gamma / (gamma - 1) * log1pf((T - T0) / T0));
        }
        const float rho = (PA + d) * (Molar / R) / T;
        const float u = -sign * inFace;
        return { rho * u, rho * u * u + d, u * energyPlusPressure(rho, u, PA + d) };
    }

    __device__ __forceinline__ void addTo(float &hi, float &lo, float x) {
        const float t = hi + x;
        const float bp = t - hi;
        lo += (hi - (t - bp)) + (x - bp);
        hi = t;
    }

    // GasPipe::packingFlow for cell i. The layers' pressures differ from each other by far less than a float
    // of the whole pressure resolves, so each is taken as its excess over the outside air's, as the core's is
    // (`d`): from the layer's mass in two floats, its high part times the pressure per kilogram less the
    // outside's pressure in one rounding (fmaf). The rest works with changes and flows, which floats hold
    // well. It was in double, which this GPU does at a sixty-fourth of the speed: half the time of a step.
    __device__ __noinline__ float packingFlow(
        float *st, const float *cellG, int n, int i, float d, float PA, float perCoreMass, float perMass,
        float scale, float dt)
    {
        constexpr int N = Layers + 1;
        float mHi[Layers], mLo[Layers], q[Layers], p[N], slope[N], keep[N], gain[N], sum[N];
        float lower[N], diagonal[N], upper[N], rhs[N];
        p[0] = d;
        slope[0] = perCoreMass;
        for (int k = 0; k < Layers; ++k) {
            mHi[k] = st[(PackingMassHi + k) * n + i];
            mLo[k] = st[(PackingMassLo + k) * n + i];
            q[k] = st[(PackingFlow + k) * n + i];
            slope[k + 1] = perMass / cellG[(PackingVolume + k) * n + i];
            p[k + 1] = fmaf(mHi[k], slope[k + 1], -PA) + mLo[k] * slope[k + 1];
        }
        for (int k = 0; k < Layers; ++k) {
            const float inertance = cellG[(PackingInertance + k) * n + i];
            const float c = 0.5f * dt * cellG[(PackingResistance + k) * n + i] * scale / inertance;
            keep[k] = (1 - c) / (1 + c);
            gain[k] = 0.5f * dt / (inertance * (1 + c));
            sum[k] = (1 + keep[k]) * q[k] + 2 * gain[k] * (p[k] - p[k + 1]);
        }
        keep[Layers] = gain[Layers] = sum[Layers] = 0;
        const float h = 0.5f * dt;
        for (int k = 0; k < N; ++k) {
            const float in = k > 0 ? gain[k - 1] : 0.0f, out = gain[k];
            lower[k] = k > 0 ? -h * in * slope[k - 1] : 0.0f;
            upper[k] = k < N - 1 ? -h * out * slope[k + 1] : 0.0f;
            diagonal[k] = 1 + h * (in + out) * slope[k];
            rhs[k] = h * ((k > 0 ? sum[k - 1] : 0.0f) - sum[k]);
        }
        for (int k = 1; k < N; ++k) {
            const float w = lower[k] / diagonal[k - 1];
            diagonal[k] -= w * upper[k - 1];
            rhs[k] -= w * rhs[k - 1];
        }
        float change[N];
        change[N - 1] = rhs[N - 1] / diagonal[N - 1];
        for (int k = N - 2; k >= 0; --k) change[k] = (rhs[k] - upper[k] * change[k + 1]) / diagonal[k];
        for (int k = 0; k < Layers; ++k) {
            q[k] = keep[k] * q[k] + gain[k] * (2 * (p[k] - p[k + 1]) + slope[k] * change[k] - slope[k + 1] * change[k + 1]);
            addTo(mHi[k], mLo[k], change[k + 1]);
            const float t = mHi[k] + mLo[k];
            st[(PackingMassHi + k) * n + i] = t;
            st[(PackingMassLo + k) * n + i] = mLo[k] - (t - mHi[k]);
            st[(PackingFlow + k) * n + i] = q[k];
        }
        return -change[0];
    }


    // The pipes a block steps: `count` of them from `first` in the list of segments.
    struct Block {
        int first, count;
    };

    // A pipe within a block, from its cell `offset` on.
    struct Segment {
        int pipe, offset;
    };

    __device__ __forceinline__ void maxInto(int *target, float v) {
        // The bits of floats that aren't negative order as the floats do.
        atomicMax(target, __float_as_int(fmaxf(v, 0.0f)));
    }

    __global__ void __launch_bounds__(Threads) stepPipes(
        const Shape *shapes, const float *geometry, const int *masks, const Instance *instances,
        float *state, Scalars *scalars, const In *inputs, Out *outputs, const Block *blocks, const Segment *segments)
    {
        __shared__ float sRho[Threads], sU[Threads], sD[Threads], sC[Threads];
        __shared__ float sCen[Threads], sLw[Threads], sRw[Threads], sFw[Threads], sBw[Threads];
        __shared__ float rCen[Threads], rLw[Threads], rRw[Threads], rFw[Threads], rBw[Threads];
        // The flux through the face before each cell, as the cell before it and the cell itself take it
        // (the two differ only where the width changes).
        __shared__ float sFm[Threads], sFp[Threads], sFe[Threads], sAm[Threads], sAp[Threads], sAe[Threads];
        __shared__ int segPipe[MaxSegments], segOffset[MaxSegments], segN[MaxSegments], segSteps[MaxSegments];
        __shared__ int segMax[MaxSegments], mostSteps, anyActive;
        // The fluxes through the two ends of each segment.
        __shared__ float segBound[MaxSegments][6];

        const Block blk = blocks[blockIdx.x];
        const int tid = threadIdx.x;
        if (tid == 0) {
            mostSteps = 0;
            anyActive = 0;
        }
        if (tid < blk.count) {
            const Segment seg = segments[blk.first + tid];
            segPipe[tid] = seg.pipe;
            segOffset[tid] = seg.offset;
            segN[tid] = shapes[instances[seg.pipe].shape].n;
            segMax[tid] = 0;
            if (inputs[seg.pipe].dt != 0) atomicOr(&anyActive, 1);
        }
        __syncthreads();
        // Every pipe of the block sits this step out.
        if (anyActive == 0) return;

        // This thread's cell: cell i of segment s.
        int s = -1;
        for (int k = 0; k < blk.count; ++k) {
            if (tid >= segOffset[k]) s = k;
        }
        const int n = s >= 0 ? segN[s] : 0;
        const int off = s >= 0 ? segOffset[s] : 0;
        const int i = tid - off;
        const int pipe = s >= 0 ? segPipe[s] : 0;
        const In &in = inputs[pipe];
        const float dt = in.dt;
        const bool own = s >= 0 && i < n && dt != 0;

        const Shape shape = shapes[instances[pipe].shape];
        const float PA = shape.ambientPressure, TA = shape.ambientTemperature;
        const float *cellG = geometry + shape.cells;
        const float *faceArea = geometry + shape.faces;
        float *st = state + instances[pipe].state;
        const int c = own ? i : 0;
        const float inv = cellG[InverseArea * n + c], width = cellG[Width * n + c];
        const int mask = own ? masks[shape.masks + i] : 0;

        float mHi = 1, mLo = 0, pHi = 0, pLo = 0, eHi = 0, eLo = 0;
        Scalars sc = scalars[pipe];
        if (own) {
            mHi = st[MassHi * n + i];
            mLo = st[MassLo * n + i];
            pHi = st[MomentumHi * n + i];
            pLo = st[MomentumLo * n + i];
            eHi = st[EnergyHi * n + i];
            eLo = st[EnergyLo * n + i];
            if (sc.maxSpeed == 0) {
                const Prim w = primitive(mHi + mLo, pHi + pLo, eHi + eLo, inv, PA);
                maxInto(&segMax[s], fabsf(w.u) + soundSpeed(w, PA));
            }
        }
        __syncthreads();
        if (own && sc.maxSpeed == 0) sc.maxSpeed = __int_as_float(segMax[s]);
        const int steps = own ? min(MaxSteps, max(1, (int)ceilf(sc.maxSpeed * dt / (Courant * shape.dx)))) : 0;
        const float h = own ? dt / steps : 0.0f;
        if (own && i == 0) {
            segSteps[s] = steps;
            atomicMax(&mostSteps, steps);
        }
        __syncthreads();

        // The end this thread works out, if any: the two ends of each segment go to threads of different
        // warps, so that the warps work them out side by side.
        const int job = (tid % 32) * Warps + tid / 32;
        const bool ends = job < 2 * blk.count && inputs[segPipe[job / 2]].dt != 0;
        const int endSeg = ends ? job / 2 : 0;
        const bool atStart = job % 2 == 0;
        const int endPipe = segPipe[endSeg];
        const int endN = segN[endSeg], endOff = segOffset[endSeg];
        const Shape endShape = shapes[instances[endPipe].shape];
        const EndIn endIn = inputs[endPipe].end[atStart ? 0 : 1];
        const float endArea = geometry[endShape.faces + (atStart ? 0 : endN)];
        const int endSteps = ends ? segSteps[endSeg] : 0;
        const float endH = ends ? inputs[endPipe].dt / endSteps : 0.0f;
        float guess = atStart ? scalars[endPipe].guess0 : scalars[endPipe].guess1;
        float slope = atStart ? scalars[endPipe].slope0 : scalars[endPipe].slope1;
        float open = atStart ? scalars[endPipe].open0 : scalars[endPipe].open1, raised = 0;
        float leftMass = 0, leftEnergy = 0, endFlow = 0, displaced = 0;
        const float airDensity = endShape.ambientPressure * (Molar / R) / endShape.ambientTemperature;

        constexpr float ahead[4] = { 0.5f, 0.5f, 1.0f, 0.0f };
        constexpr float weight[4] = { 1.0f / 6, 1.0f / 3, 1.0f / 3, 1.0f / 6 };
        const auto at = [n, off](const float *v, int j) { return v[off + min(max(j, 0), n - 1)]; };

        for (int step = 0; step < mostSteps; ++step) {
            const bool on = own && step < steps;
            const bool endOn = ends && step < endSteps;
            float km = 0, kp = 0, ke = 0, sm = 0, sp = 0, se = 0;
            float fm = 0, fe = 0, fv = 0;
            for (int stage = 0; stage < 4; ++stage) {
                const float a = stage == 0 ? 0.0f : ahead[stage - 1] * h;
                if (on) {
                    const Prim w = primitive(mHi + (mLo + a * km), pHi + (pLo + a * kp), eHi + (eLo + a * ke), inv, PA);
                    sRho[tid] = w.rho;
                    sU[tid] = w.u;
                    sD[tid] = w.d;
                    sC[tid] = soundSpeed(w, PA);
                }
                __syncthreads();

                if (endOn) {
                    const int cell = endOff + (atStart ? 0 : endN - 1);
                    const float T = temperatureOf(endShape.ambientPressure + sD[cell], sRho[cell]);
                    const Prim w = { sRho[cell], sU[cell], sD[cell], 1 + 1 / (CvA + CvB * T) };
                    if (stage == 0 && endIn.type == 1) raised = radiated(w, atStart, endArea, endShape.ambientPressure, endH, open);
                    const Flux f = boundary(endIn, w, atStart, endArea, endShape.ambientPressure,
                                            endShape.ambientTemperature, raised, guess, slope);
                    float *b = segBound[endSeg] + (atStart ? 0 : 3);
                    b[0] = f.m;
                    b[1] = f.p;
                    b[2] = f.e;
                    fm += weight[stage] * f.m;
                    fe += weight[stage] * f.e;
                    const bool leaves = atStart ? f.m < 0 : f.m > 0;
                    fv += weight[stage] * f.m * airDensity / (leaves ? sRho[cell] : airDensity);
                }
                if (on) {
                    // Smoothness of the pressure (for the stencils of velocity and pressure) and of the density
                    // (for its own), each relative to the outside air's (GasPipe::rates). At a cell beyond the
                    // ends every value is the end cell's, so its smoothness is 0.
                    const float sp_ = 1 / (PA * PA);
                    const float rhoA = PA * (Molar / R) / TA;
                    const float sr_ = 1 / (rhoA * rhoA);
                    const auto four = [](float c, float d, float e, float f) {
                        const float a = -11 * c + 18 * d - 9 * e + 2 * f, b = 2 * c - 5 * d + 4 * e - f;
                        const float g = -c + 3 * d - 3 * e + f;
                        return (1.0f / 36) * a * a + 13.0f / 12 * b * b + 781.0f / 720 * g * g;
                    };
                    const float kp_ = at(sD, i - 1) - 2 * sD[tid] + at(sD, i + 1), hp = at(sD, i - 1) - at(sD, i + 1);
                    sCen[tid] = sp_ * (13.0f / 12 * kp_ * kp_ + 0.25f * hp * hp);
                    sLw[tid] = sp_ * (13.0f / 12 * kp_ * kp_ + 0.25f * (2 * kp_ + hp) * (2 * kp_ + hp));
                    sRw[tid] = sp_ * (13.0f / 12 * kp_ * kp_ + 0.25f * (2 * kp_ - hp) * (2 * kp_ - hp));
                    sFw[tid] = sp_ * four(sD[tid], at(sD, i + 1), at(sD, i + 2), at(sD, i + 3));
                    sBw[tid] = sp_ * four(sD[tid], at(sD, i - 1), at(sD, i - 2), at(sD, i - 3));
                    const float kr = at(sRho, i - 1) - 2 * sRho[tid] + at(sRho, i + 1), hr = at(sRho, i - 1) - at(sRho, i + 1);
                    rCen[tid] = sr_ * (13.0f / 12 * kr * kr + 0.25f * hr * hr);
                    rLw[tid] = sr_ * (13.0f / 12 * kr * kr + 0.25f * (2 * kr + hr) * (2 * kr + hr));
                    rRw[tid] = sr_ * (13.0f / 12 * kr * kr + 0.25f * (2 * kr - hr) * (2 * kr - hr));
                    rFw[tid] = sr_ * four(sRho[tid], at(sRho, i + 1), at(sRho, i + 2), at(sRho, i + 3));
                    rBw[tid] = sr_ * four(sRho[tid], at(sRho, i - 1), at(sRho, i - 2), at(sRho, i - 3));
                }
                __syncthreads();

                // The face before this cell.
                if (on && i > 0) {
                    const int j = i;
                    const int il = tid - 1, ir = tid;
                    if (mask & Junction) {
                        // A sudden change of width (GasPipe::junction).
                        const float zl = sRho[il] * sC[il], zr = sRho[ir] * sC[ir];
                        const float ratio = cellG[Area * n + j - 1] / cellG[Area * n + j];
                        float pl = sD[il] + zl * sU[il], pr = sD[ir] - zr * sU[ir];
                        // As they are at the face, not in the middle of the cells.
                        const auto toFace = [PA](float d, float inner, float u, float uInner, float c) {
                            const float dp = (d - inner) / (PA + d), du = (u - uInner) / c;
                            return 0.5f / (1 + (dp * dp + du * du) / (SteepFace * SteepFace));
                        };
                        if (mask & BeforeToFace) {
                            const float d = at(sD, j - 2), v = at(sU, j - 2);
                            pl += toFace(sD[il], d, sU[il], v, sC[il]) * (sD[il] - d + zl * (sU[il] - v));
                        }
                        if (mask & AfterToFace) {
                            const float d = at(sD, j + 1), v = at(sU, j + 1);
                            pr += toFace(sD[ir], d, sU[ir], v, sC[ir]) * (sD[ir] - d - zr * (sU[ir] - v));
                        }
                        const float b = zl + zr * ratio;
                        const float linear = (pl - pr) / b;
                        const bool forward = linear >= 0;
                        const int up = forward ? il : ir;
                        const float rho = sRho[up];
                        const bool widens = forward ? ratio < 1 : ratio > 1;
                        const float loss = widens ? (1 - ratio) * (1 - ratio) : 0.0f;
                        const float aq = 0.5f * rho * (1 - ratio * ratio - (forward ? loss : -loss));
                        const float disc = b * b - 4 * aq * (pl - pr);
                        float u = 2 * (pl - pr) / (b + sqrtf(fmaxf(disc, 0.0f)));
                        if ((u >= 0) != forward) u = linear;
                        const float u2 = ratio * u;
                        const float d1 = pl - zl * u, d2 = pr + zr * u2;
                        const float enthalpy = energyPlusPressure(sRho[up], sU[up], PA + sD[up]) / sRho[up];
                        sFm[tid] = rho * u;
                        sFp[tid] = rho * u * u + d1;
                        sFe[tid] = rho * u * enthalpy;
                        sAm[tid] = rho * u2;
                        sAp[tid] = rho * u2 * u2 + d2;
                        sAe[tid] = rho * u2 * enthalpy;
                    }
                    else {
                        // The velocity and pressure with the pressure's stencils (wl, wr), the density with its
                        // own (vl, vr).
                        float wl[5], wr[5], vl[5], vr[5];
                        const float lwAhead = j + 1 < n ? sLw[tid + 1] : 0.0f;
                        const float rwBehind = j >= 2 ? sRw[tid - 2] : 0.0f;
                        const float lwAheadR = j + 1 < n ? rLw[tid + 1] : 0.0f;
                        const float rwBehindR = j >= 2 ? rRw[tid - 2] : 0.0f;
                        teno(sCen[il], sLw[ir], rwBehind, sFw[il], mask & 15, wl);
                        teno(rCen[il], rLw[ir], rwBehindR, rFw[il], mask & 15, vl);
                        teno(sCen[ir], sRw[il], lwAhead, sBw[ir], (mask >> 4) & 15, wr);
                        teno(rCen[ir], rRw[il], lwAheadR, rBw[ir], (mask >> 4) & 15, vr);
                        const float r0 = at(sRho, j - 3), r1 = at(sRho, j - 2), r2 = sRho[il], r3 = sRho[ir], r4 = at(sRho, j + 1), r5 = at(sRho, j + 2);
                        const float u0 = at(sU, j - 3), u1 = at(sU, j - 2), u2 = sU[il], u3 = sU[ir], u4 = at(sU, j + 1), u5 = at(sU, j + 2);
                        const float d0 = at(sD, j - 3), d1 = at(sD, j - 2), d2 = sD[il], d3 = sD[ir], d4 = at(sD, j + 1), d5 = at(sD, j + 2);
                        const float damped = (mask & 12) == 12 ? Damping : 0.0f;
                        const float zr = damped * (r0 - 5 * r1 + 10 * r2 - 10 * r3 + 5 * r4 - r5);
                        const float zu = damped * (u0 - 5 * u1 + 10 * u2 - 10 * u3 + 5 * u4 - u5);
                        const float zd = damped * (d0 - 5 * d1 + 10 * d2 - 10 * d3 + 5 * d4 - d5);
                        float ar = fromLeft(vl, r0, r1, r2, r3, r4, r5) + zr, au = fromLeft(wl, u0, u1, u2, u3, u4, u5) + zu;
                        float ad = fromLeft(wl, d0, d1, d2, d3, d4, d5) + zd;
                        float br = fromRight(vr, r0, r1, r2, r3, r4, r5) - zr, bu = fromRight(wr, u0, u1, u2, u3, u4, u5) - zu;
                        float bd = fromRight(wr, d0, d1, d2, d3, d4, d5) - zd;
                        if (ar <= 0 || br <= 0 || PA + ad <= 0 || PA + bd <= 0) {
                            ar = r2; au = u2; ad = d2;
                            br = r3; bu = u3; bd = d3;
                        }
                        const Flux f = hllc(ar, au, ad, sC[il], br, bu, bd, sC[ir], PA);
                        sFm[tid] = sAm[tid] = f.m;
                        sFp[tid] = sAp[tid] = f.p;
                        sFe[tid] = sAe[tid] = f.e;
                    }
                }
                __syncthreads();

                if (on) {
                    const float *start = segBound[s], *end = segBound[s] + 3;
                    const float inM = i == 0 ? start[0] : sAm[tid], inP = i == 0 ? start[1] : sAp[tid];
                    const float inE = i == 0 ? start[2] : sAe[tid];
                    const float outM = i == n - 1 ? end[0] : sFm[tid + 1], outP = i == n - 1 ? end[1] : sFp[tid + 1];
                    const float outE = i == n - 1 ? end[2] : sFe[tid + 1];
                    km = width * (inM - outM);
                    kp = width * (inP - outP);
                    ke = width * (inE - outE);
                    sm += weight[stage] * km;
                    sp += weight[stage] * kp;
                    se += weight[stage] * ke;
                }
            }

            if (on) {
                addTo(mHi, mLo, h * sm);
                addTo(pHi, pLo, h * sp);
                addTo(eHi, eLo, h * se);
                sc.wallTime += h;
            }
            if (on && cellG[PackingInertance * n + i] > 0) {
                // The packing breathes with every step (GasPipe::packing).
                const float mass = mHi + mLo;
                const Prim w = primitive(mass, pHi + pLo, eHi + eLo, inv, PA);
                const float T = temperatureOf(PA + w.d, w.rho);
                const float mu = 1.8e-5f * powf(fmaxf(T, 200.0f) / 300.0f, 0.7f);
                // At the fibres' temperature (GasPipe::packingTemperature).
                const float iH = st[InsideHeat * n + i];
                const float fibre = iH > 0 ? fmaxf(st[InsideHeatT * n + i] / iH, MinTemperature) : T;
                const float flow = packingFlow(st, cellG, n, i, w.d, PA, w.gamma * (R / Molar) * T * inv,
                                               (R / Molar) * fibre, mu / (ColdViscosity * w.rho), h);
                if (flow > 0) {
                    addTo(pHi, pLo, -flow * w.u);
                    addTo(eHi, eLo, -flow * (R * T * (CvA + 0.5f * CvB * T + 1) / Molar + 0.5f * w.u * w.u));
                }
                else {
                    addTo(eHi, eLo, -flow * R * fibre * (CvA + 0.5f * CvB * fibre + 1) / Molar);
                }
                addTo(mHi, mLo, -flow);
            }
            if (endOn) {
                // Out of the pipe at its start is against its direction.
                const float sign = atStart ? -1.0f : 1.0f;
                leftMass += sign * fm * endArea * endH;
                leftEnergy += sign * fe * endArea * endH;
                endFlow = sign * fm * endArea;
                displaced += sign * fv * endArea * endH;
            }

            // The walls and the honeycomb (GasPipe::walls), each cell on its own.
            const bool walls = on && sc.wallTime >= WallInterval * (1 - 1e-6f);
            if (on && i == 0) segMax[s] = 0;
            __syncthreads();
            if (walls) {
                const float wdt = sc.wallTime;
                sc.wallTime = 0;
                const float mass = mHi + mLo, mom = pHi + pLo;
                const Prim w = primitive(mass, mom, eHi + eLo, inv, PA);
                const float p = PA + w.d;
                const float T = temperatureOf(p, w.rho);
                const float speed = fabsf(w.u);
                maxInto(&segMax[s], speed + soundSpeed(w, PA));
                const float mu = 1.8e-5f * powf(fmaxf(T, 200.0f) / 300.0f, 0.7f);
                const float cv = R * (CvA + CvB * T);
                const float cp = (cv + R) / Molar;
                const float channel = cellG[Channel * n + i];
                const float perimeter = cellG[Perimeter * n + i];
                const float follow = fminf(wdt / (channel > 0 ? in.followChannels : in.follow), 1.0f);
                float dMom, heat;
                if (channel > 0) {
                    const float x = ChannelFriction * mu * wdt / (w.rho * channel * channel);
                    dMom = -mom * x / (1 + x);
                    heat = ChannelNusselt * (mu * cp / Prandtl) / channel;
                }
                else {
                    const float re = fmaxf(w.rho * speed * cellG[Diameter * n + i] / mu, 1.0f);
                    const float fanning = re > 2300 ? 0.0791f * rsqrtf(sqrtf(re)) : 16 / re;
                    dMom = -0.5f * fanning * w.rho * w.u * speed * perimeter * wdt;
                    heat = fmaxf(0.5f * fanning * w.rho * cp * speed * shape.colburn, 10.0f);
                }
                addTo(pHi, pLo, dMom);
                if (shape.heatTransfer > 0) {
                    float &iH = st[InsideHeat * n + i], &iHT = st[InsideHeatT * n + i];
                    const float outside = cellG[Outside * n + i];
                    const float inside = shape.heatTransfer * heat * perimeter;
                    const float capacity = mass * cv / Molar;
                    const float wall = (iHT + outside * TA) / (iH + outside);
                    addTo(eHi, eLo, capacity * (wall - T) * -expm1f(-inside / capacity * wdt));
                    iH += follow * (inside - iH);
                    iHT += follow * (inside * T - iHT);
                }
            }
            __syncthreads();
            if (walls) sc.maxSpeed = 1.1f * __int_as_float(segMax[s]);
        }

        if (own) {
            // Gathered into the high part, so that the low one stays small.
            float t = mHi + mLo; mLo -= t - mHi; mHi = t;
            t = pHi + pLo; pLo -= t - pHi; pHi = t;
            t = eHi + eLo; eLo -= t - eHi; eHi = t;
            st[MassHi * n + i] = mHi;
            st[MassLo * n + i] = mLo;
            st[MomentumHi * n + i] = pHi;
            st[MomentumLo * n + i] = pLo;
            st[EnergyHi * n + i] = eHi;
            st[EnergyLo * n + i] = eLo;
            if (i == 0) {
                scalars[pipe].maxSpeed = sc.maxSpeed;
                scalars[pipe].wallTime = sc.wallTime;
            }
        }
        if (ends) {
            Out &out = outputs[endPipe];
            const int e = atStart ? 0 : 1;
            out.leftMass[e] = leftMass;
            out.leftEnergy[e] = leftEnergy;
            if (atStart) {
                out.startMassFlow = endFlow;
                scalars[endPipe].guess0 = guess;
                scalars[endPipe].slope0 = slope;
                scalars[endPipe].open0 = open;
            }
            else {
                out.endMassFlow = endFlow;
                out.endDisplaced = displaced;
                scalars[endPipe].guess1 = guess;
                scalars[endPipe].slope1 = slope;
                scalars[endPipe].open1 = open;
            }
        }
    }

    void check(cudaError_t e, const char *what) {
        if (e != cudaSuccess) {
            throw std::runtime_error(std::string("CUDA, ") + what + ": " + cudaGetErrorString(e));
        }
    }

    template <typename T>
    struct DeviceArray {
        T *data = nullptr;
        size_t size = 0;
        void assign(const std::vector<T> &v) {
            if (v.size() > size) {
                if (data != nullptr) cudaFree(data);
                check(cudaMalloc(&data, v.size() * sizeof(T)), "allocate");
                size = v.size();
            }
            if (!v.empty()) check(cudaMemcpy(data, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice), "upload");
        }
        void free() {
            if (data != nullptr) cudaFree(data);
            data = nullptr;
            size = 0;
        }
    };

    template <typename T>
    struct HostArray {
        T *data = nullptr;
        size_t size = 0;
        void resize(size_t n) {
            if (n <= size) return;
            if (data != nullptr) cudaFreeHost(data);
            check(cudaMallocHost(&data, n * sizeof(T)), "allocate pinned");
            size = n;
        }
        void free() {
            if (data != nullptr) cudaFreeHost(data);
            data = nullptr;
            size = 0;
        }
    };

}

struct GasPipeBatch::Device {
    std::vector<Shape> shapes;
    std::vector<float> geometry;
    std::vector<int> masks;
    std::vector<Instance> instances;
    std::vector<float> state;
    std::vector<Scalars> scalars;
    // The shapes already made, by their numbers, so that identical pipes share one.
    std::map<std::vector<float>, int> known;

    DeviceArray<Shape> dShapes;
    DeviceArray<float> dGeometry;
    DeviceArray<int> dMasks;
    DeviceArray<Instance> dInstances;
    DeviceArray<float> dState;
    DeviceArray<Scalars> dScalars;
    DeviceArray<In> dIn;
    DeviceArray<Out> dOut;
    DeviceArray<Block> dBlocks;
    DeviceArray<Segment> dSegments;
    HostArray<In> hIn;
    HostArray<Out> hOut;
    cudaStream_t stream = nullptr;
    int blockCount = 0;
    // Whether pipes were added since they were last packed into blocks.
    bool packed = false;

    // Packs the pipes into blocks, longest first, each into the first block with room for it.
    void pack() {
        std::vector<int> order(instances.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int>(i);
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            return shapes[instances[a].shape].n > shapes[instances[b].shape].n;
        });
        std::vector<std::vector<Segment>> bins;
        std::vector<int> used;
        for (int pipe : order) {
            const int n = shapes[instances[pipe].shape].n;
            size_t b = 0;
            while (b < bins.size() && (used[b] + n > Threads || bins[b].size() == MaxSegments)) ++b;
            if (b == bins.size()) {
                bins.emplace_back();
                used.push_back(0);
            }
            bins[b].push_back({ pipe, used[b] });
            used[b] += n;
        }
        std::vector<Block> blocks;
        std::vector<Segment> segments;
        for (const std::vector<Segment> &bin : bins) {
            blocks.push_back({ static_cast<int>(segments.size()), static_cast<int>(bin.size()) });
            segments.insert(segments.end(), bin.begin(), bin.end());
        }
        dBlocks.assign(blocks);
        dSegments.assign(segments);
        blockCount = static_cast<int>(blocks.size());
        packed = true;
    }

    ~Device() {
        dShapes.free(); dGeometry.free(); dMasks.free(); dInstances.free(); dState.free(); dScalars.free();
        dIn.free(); dOut.free(); dBlocks.free(); dSegments.free(); hIn.free(); hOut.free();
        if (stream != nullptr) cudaStreamDestroy(stream);
    }
};

GasPipeBatch::GasPipeBatch() {}

GasPipeBatch::~GasPipeBatch() {
    delete m_device;
}

bool GasPipeBatch::available() {
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess && count > 0;
}

int GasPipeBatch::add(const std::vector<GasPipe *> &pipes) {
    const int first = static_cast<int>(m_pipes.size());
    if (m_device == nullptr) {
        m_device = new Device;
        check(cudaStreamCreate(&m_device->stream), "stream");
    }
    Device &dv = *m_device;
    for (GasPipe *pipe : pipes) {
        const int n = pipe->cellCount();
        if (n > Threads) {
            throw std::runtime_error("CUDA: a pipe of more than " + std::to_string(Threads) + " cells");
        }
        // Its shape, as one list of numbers.
        std::vector<float> key;
        key.push_back(static_cast<float>(n));
        key.push_back(static_cast<float>(pipe->m_dx));
        key.push_back(static_cast<float>(pipe->m_heatTransfer));
        key.push_back(static_cast<float>(pipe->m_ambientPressure));
        key.push_back(static_cast<float>(pipe->m_ambientTemperature));
        std::vector<float> cells(CellArrays * n);
        for (int i = 0; i < n; ++i) {
            cells[Area * n + i] = static_cast<float>(pipe->m_area[i]);
            cells[InverseArea * n + i] = static_cast<float>(pipe->m_inverseArea[i]);
            cells[Width * n + i] = static_cast<float>(pipe->m_areaPerLength[i]);
            cells[Perimeter * n + i] = static_cast<float>(pipe->m_perimeter[i]);
            cells[Diameter * n + i] = static_cast<float>(pipe->m_diameter[i]);
            cells[Outside * n + i] = static_cast<float>(pipe->m_outsideHeat[i]);
            cells[Channel * n + i] = static_cast<float>(pipe->m_honeycomb[i]);
            for (int k = 0; k < Layers; ++k) {
                const int at = i * Layers + k;
                cells[(PackingResistance + k) * n + i] = static_cast<float>(pipe->m_packingResistance[at]);
                cells[(PackingInertance + k) * n + i] = static_cast<float>(pipe->m_packingInertance[at]);
                cells[(PackingVolume + k) * n + i] = static_cast<float>(pipe->m_packingVolume[at]);
            }
        }
        std::vector<float> faces(n + 1);
        std::vector<int> mask(n + 1, 0);
        for (int j = 0; j <= n; ++j) {
            faces[j] = static_cast<float>(pipe->m_faceArea[j]);
            if (j == 0 || j == n) continue;
            if (pipe->m_area[j - 1] != pipe->m_area[j]) {
                mask[j] |= Junction;
                const auto plain = [&](int i, int inner) {
                    return inner >= 0 && inner < n && pipe->m_area[inner] == pipe->m_area[i] && pipe->m_kind[i] == GasPipe::Kind::Plain;
                };
                if (plain(j - 1, j - 2)) mask[j] |= BeforeToFace;
                if (plain(j, j + 1)) mask[j] |= AfterToFace;
            }
            for (int k = 0; k < 4; ++k) {
                if (pipe->m_fromLeft[k][j] != 0) mask[j] |= 1 << k;
                if (pipe->m_fromRight[k][j] != 0) mask[j] |= 1 << (k + 4);
            }
        }
        key.insert(key.end(), cells.begin(), cells.end());
        key.insert(key.end(), faces.begin(), faces.end());
        for (int m : mask) key.push_back(static_cast<float>(m));

        int shapeIndex;
        const auto found = dv.known.find(key);
        if (found != dv.known.end()) {
            shapeIndex = found->second;
        }
        else {
            Shape s;
            s.n = n;
            s.cells = static_cast<int>(dv.geometry.size());
            dv.geometry.insert(dv.geometry.end(), cells.begin(), cells.end());
            s.faces = static_cast<int>(dv.geometry.size());
            dv.geometry.insert(dv.geometry.end(), faces.begin(), faces.end());
            s.masks = static_cast<int>(dv.masks.size());
            dv.masks.insert(dv.masks.end(), mask.begin(), mask.end());
            s.dx = static_cast<float>(pipe->m_dx);
            s.heatTransfer = static_cast<float>(pipe->m_heatTransfer);
            s.ambientPressure = static_cast<float>(pipe->m_ambientPressure);
            s.ambientTemperature = static_cast<float>(pipe->m_ambientTemperature);
            s.colburn = std::pow(Prandtl, -2.0f / 3);
            shapeIndex = static_cast<int>(dv.shapes.size());
            dv.shapes.push_back(s);
            dv.known.emplace(std::move(key), shapeIndex);
        }

        Instance inst;
        inst.shape = shapeIndex;
        inst.state = static_cast<int>(dv.state.size());
        dv.state.resize(dv.state.size() + StateArrays * n);
        dv.instances.push_back(inst);
        dv.scalars.push_back({ 0, static_cast<float>(pipe->m_wallTime), static_cast<float>(pipe->m_orificeGuess[0]),
                               static_cast<float>(pipe->m_orificeGuess[1]), 0, 0,
                               static_cast<float>(pipe->m_openSpeed[0]), static_cast<float>(pipe->m_openSpeed[1]) });
        m_pipes.push_back(pipe);

        float *st = dv.state.data() + inst.state;
        const double eRef = GasSystem::CvA * pipe->m_ambientPressure;
        const auto split = [](double v, float &hi, float &lo) {
            hi = static_cast<float>(v);
            lo = static_cast<float>(v - hi);
        };
        for (int i = 0; i < n; ++i) {
            split(pipe->m_mass[i], st[MassHi * n + i], st[MassLo * n + i]);
            split(pipe->m_momentum[i], st[MomentumHi * n + i], st[MomentumLo * n + i]);
            split(pipe->m_energy[i] - eRef * pipe->m_area[i], st[EnergyHi * n + i], st[EnergyLo * n + i]);
            st[InsideHeat * n + i] = static_cast<float>(pipe->m_insideHeat[i]);
            st[InsideHeatT * n + i] = static_cast<float>(pipe->m_insideHeatTemperature[i]);
            for (int k = 0; k < Layers; ++k) {
                const int at = i * Layers + k;
                split(pipe->m_packingMass[at], st[(PackingMassHi + k) * n + i], st[(PackingMassLo + k) * n + i]);
                st[(PackingFlow + k) * n + i] = static_cast<float>(pipe->m_packingFlow[at]);
            }
        }
    }

    dv.dShapes.assign(dv.shapes);
    dv.dGeometry.assign(dv.geometry);
    dv.dMasks.assign(dv.masks);
    dv.dInstances.assign(dv.instances);
    dv.dState.assign(dv.state);
    dv.dScalars.assign(dv.scalars);
    const size_t count = m_pipes.size();
    dv.dIn.assign(std::vector<In>(count));
    dv.dOut.assign(std::vector<Out>(count));
    dv.hIn.resize(count);
    dv.hOut.resize(count);
    dv.packed = false;
    return first;
}

void GasPipeBatch::launch(const std::vector<char> *active) {
    bool any = false;
    for (int i = 0; i < pipeCount(); ++i) {
        const bool on = active == nullptr || (*active)[i];
        setInputs(i, 1, on);
        any |= on;
    }
    if (any) start();
}

void GasPipeBatch::wait() {
    sync();
    takeOutputs(0, pipeCount());
}

void GasPipeBatch::setInputs(int first, int count, bool active) {
    Device &dv = *m_device;
    for (int i = first; i < first + count; ++i) {
        const GasPipe *pipe = m_pipes[i];
        In &in = dv.hIn.data[i];
        in.dt = active ? static_cast<float>(pipe->m_dt) : 0.0f;
        if (!active) continue;
        in.follow = static_cast<float>(pipe->m_wallFollowTime);
        in.followChannels = static_cast<float>(
            pipe->m_wallFollowTime * std::min(pipe->m_wallFollowTime / GasPipe::WallFollowTime, 1.0));
        const GasPipe::End *ends[2] = { &pipe->m_start, &pipe->m_end };
        for (int e = 0; e < 2; ++e) {
            const GasPipe::End &end = *ends[e];
            EndIn &x = in.end[e];
            x.type = static_cast<int>(end.type);
            x.flowK = static_cast<float>(end.flowK);
            x.dp = static_cast<float>(end.pressure - pipe->m_ambientPressure);
            x.temperature = static_cast<float>(end.temperature);
            x.gamma = static_cast<float>(end.gamma);
            x.enthalpyPerMol = static_cast<float>(end.enthalpyPerMol);
        }
    }
}

void GasPipeBatch::start() {
    if (m_pipes.empty()) return;
    Device &dv = *m_device;
    const int count = pipeCount();
    if (!dv.packed) dv.pack();
    check(cudaMemcpyAsync(dv.dIn.data, dv.hIn.data, count * sizeof(In), cudaMemcpyHostToDevice, dv.stream), "inputs");
    stepPipes<<<dv.blockCount, Threads, 0, dv.stream>>>(
        dv.dShapes.data, dv.dGeometry.data, dv.dMasks.data, dv.dInstances.data, dv.dState.data, dv.dScalars.data,
        dv.dIn.data, dv.dOut.data, dv.dBlocks.data, dv.dSegments.data);
    check(cudaGetLastError(), "launch");
    check(cudaMemcpyAsync(dv.hOut.data, dv.dOut.data, count * sizeof(Out), cudaMemcpyDeviceToHost, dv.stream), "outputs");
    m_launched = true;
}

void GasPipeBatch::sync() {
    if (!m_launched) return;
    m_launched = false;
    check(cudaStreamSynchronize(m_device->stream), "step");
}

void GasPipeBatch::takeOutputs(int first, int count) {
    if (m_pipes.empty()) return;
    Device &dv = *m_device;
    for (int i = first; i < first + count; ++i) {
        if (dv.hIn.data[i].dt == 0) continue;
        GasPipe *pipe = m_pipes[i];
        const Out &o = dv.hOut.data[i];
        pipe->m_leftMass[0] = o.leftMass[0];
        pipe->m_leftMass[1] = o.leftMass[1];
        pipe->m_leftEnergy[0] = o.leftEnergy[0];
        pipe->m_leftEnergy[1] = o.leftEnergy[1];
        pipe->m_startMass = o.leftMass[0];
        pipe->m_endMass = o.leftMass[1];
        pipe->m_endDisplaced = o.endDisplaced;
        pipe->m_startMassFlow = o.startMassFlow;
        pipe->m_endMassFlow = o.endMassFlow;
    }
}

void GasPipeBatch::download() {
    if (m_pipes.empty()) return;
    Device &dv = *m_device;
    check(cudaMemcpy(dv.state.data(), dv.dState.data, dv.state.size() * sizeof(float), cudaMemcpyDeviceToHost), "download");
    check(cudaMemcpy(dv.scalars.data(), dv.dScalars.data, dv.scalars.size() * sizeof(Scalars), cudaMemcpyDeviceToHost), "download");
    for (size_t p = 0; p < m_pipes.size(); ++p) {
        GasPipe *pipe = m_pipes[p];
        const int n = pipe->cellCount();
        const float *st = dv.state.data() + dv.instances[p].state;
        const double eRef = GasSystem::CvA * pipe->m_ambientPressure;
        for (int i = 0; i < n; ++i) {
            pipe->m_mass[i] = static_cast<double>(st[MassHi * n + i]) + st[MassLo * n + i];
            pipe->m_momentum[i] = static_cast<double>(st[MomentumHi * n + i]) + st[MomentumLo * n + i];
            pipe->m_energy[i] = static_cast<double>(st[EnergyHi * n + i]) + st[EnergyLo * n + i] + eRef * pipe->m_area[i];
            pipe->m_insideHeat[i] = st[InsideHeat * n + i];
            pipe->m_insideHeatTemperature[i] = st[InsideHeatT * n + i];
            for (int k = 0; k < Layers; ++k) {
                const int at = i * Layers + k;
                pipe->m_packingMass[at] = static_cast<double>(st[(PackingMassHi + k) * n + i]) + st[(PackingMassLo + k) * n + i];
                pipe->m_packingFlow[at] = st[(PackingFlow + k) * n + i];
            }
        }
        pipe->m_maxSpeed = dv.scalars[p].maxSpeed;
        pipe->m_wallTime = dv.scalars[p].wallTime;
        pipe->m_orificeGuess[0] = dv.scalars[p].guess0;
        pipe->m_orificeGuess[1] = dv.scalars[p].guess1;
        pipe->m_openSpeed[0] = dv.scalars[p].open0;
        pipe->m_openSpeed[1] = dv.scalars[p].open1;
    }
}
