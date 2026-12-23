#include "../include/gas_pipe.h"

#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>

namespace {
    // The fraction of a cell a wave may cross in one step. TENO6 with classic Runge-Kutta stays stable up
    // to about 1.7.
    constexpr double Courant = 1.5;
    constexpr double MinTemperature = 50.0;
    // The most steps in one call.
    // Prandtl number of air and of exhaust gas.
    constexpr double Prandtl = 0.7;
    // A packed core's perforations: how much of its wall is open, and how long the gas in a hole is that
    // moves with the flow (a wall of 1 mm, holes of 3 mm, and the gas they carry along at either side).
    constexpr double Perforation = 0.2;
    constexpr double HoleLength = 0.001 + 0.75 * 0.003;
    // Packing of glass fibre 10 um thick: its density at absorption 1, as densely as silencers are packed
    // (kg/m^3), the fibre's own density, and its flow resistivity (Pa s/m^2) as the density to the power
    // 1.53 times this (Bies and Hansen).
    constexpr double PackingDensity = 150.0;
    constexpr double FibreDensity = 2500.0;
    constexpr double ResistivityPerDensity = 31.8;
    constexpr double ResistivityPower = 1.53;
    // How much longer the way through the packing is than straight, at absorption 1 (tortuosity).
    constexpr double PackingTortuosity = 1.1;
    // Each layer of the packing this much thicker than the one inside it: the sound of high frequencies
    // only gets a little way in, and needs thin layers there to be followed.
    constexpr double PackingGrowth = 1.6;
    // Viscosity of cold air (Pa s), at which the resistivity holds: through the fibre, the resistance grows
    // with the gas's viscosity.
    constexpr double ColdViscosity = 1.8e-5;
    // A square channel's laminar friction: the pressure drop per metre is this times mu u / d^2.
    constexpr double ChannelFriction = 28.5;
    // Nusselt number of laminar flow in a square channel.
    constexpr double ChannelNusselt = 3.0;
    // A catalyst's honeycomb lets this share of its face through.
    constexpr double ChannelOpenShare = 0.75;
    // The walls, the packing and the honeycomb change the gas over milliseconds: they act about this often
    // (s), for all the steps since at once.
    constexpr double WallInterval = 25e-6;
    // Prandtl number to the power -2/3, for Colburn's analogy.
    const double ColburnFactor = std::pow(Prandtl, -2.0 / 3);

    // Dynamic viscosity of air or exhaust gas (Pa s), Sutherland-like power law.
    double viscosity(double T) {
        return 1.8e-5 * std::pow(std::max(T, 200.0) / 300.0, 0.7);
    }

    // TENO6 (Fu, Hu and Adams 2016) gives the gas at each face from the six cells around it, seen from the
    // cell on either side, as the weighted sum of four candidate stencils: three of three cells and one of
    // four. A stencil that crosses a steep front is left out entirely; the others count with their linear
    // weights, which, when all four count, add up to the sixth-order central interpolation. Then the face has
    // the same value seen from both sides and the flux adds no damping of its own: a wave of 6 kHz in hot gas
    // keeps all but about 1 dB over a 3.6 m tailpipe of 1.5 cm cells, where WENO-Z with 1 cm cells lost 9 dB.
    constexpr double TenoWeight[4] = { 0.45, 0.30, 0.05, 0.20 };
    // How small a share of the largest of the four stencils' (1 + tau / beta)^6 leaves one out (Fu's 1e-7 is
    // of their sum, which is between one and four times the largest). Compared on the sixth roots, so that no
    // power is needed.
    const double TenoCutoffRoot = std::pow(1e-7, 1.0 / 6);

    // The central interpolation carries a zigzag from cell to cell as it is, forever: what the packing's edges and
    // steep fronts leave of it built up into a hiss, half of all there is above 3 kHz in a tailpipe. So each side
    // of a face takes this share of the fifth difference that a fifth-order upwind scheme would, which stills a
    // zigzag in some 10 cells' travel and takes a wave of 6 kHz another 0.3 dB over that tailpipe.
    constexpr double Damping = 0.1;

    // The weights of the four stencils at a face, from their smoothness b and their linear weights d (0 where
    // a stencil leaves the pipe or crosses a change of width). Into w go the weights of the stencils' values
    // times 6 (the first three) and 12 (the fourth); into own, 1 if no stencil is left and the face takes
    // the cell's own value.
    inline void teno(double b0, double b1, double b2, double b3, double d0, double d1, double d2, double d3,
                     double &w0, double &w1, double &w2, double &w3, double &own) {
        const double tau = std::abs(b3 - (b0 + b2 + 4 * b1) * (1.0 / 6));
        constexpr double eps = 1e-40;
        const double t0 = b0 + eps, t1 = b1 + eps, t2 = b2 + eps, t3 = b3 + eps;
        // Each 1 + tau / t, all times the product of the four t: no division.
        const double p01 = t0 * t1, p23 = t2 * t3;
        const double g0 = (t0 + tau) * t1 * p23, g1 = (t1 + tau) * t0 * p23;
        const double g2 = (t2 + tau) * t3 * p01, g3 = (t3 + tau) * t2 * p01;
        const double cut = TenoCutoffRoot * std::max(std::max(g0, g1), std::max(g2, g3));
        const double k0 = g0 >= cut ? d0 : 0.0, k1 = g1 >= cut ? d1 : 0.0;
        const double k2 = g2 >= cut ? d2 : 0.0, k3 = g3 >= cut ? d3 : 0.0;
        const double sum = k0 + k1 + k2 + k3;
        const double scale = 1 / (6 * (sum > 0 ? sum : 1.0));
        w0 = k0 * scale;
        w1 = k1 * scale;
        w2 = k2 * scale;
        w3 = 0.5 * k3 * scale;
        own = sum > 0 ? 0.0 : 1.0;
    }

    double square(double x) { return x * x; }
}

double GasPipe::molarMass() {
    return units::AirMolecularMass;
}

void GasPipe::initialize(const Parameters &params) {
    m_dx = params.cellLength;
    m_heatTransfer = params.heatTransfer;
    m_ambientPressure = params.ambientPressure;
    m_ambientTemperature = params.ambientTemperature;

    m_area.clear();
    m_perimeter.clear();
    m_outsideHeat.clear();
    m_kind.clear();
    m_packingResistance.clear();
    m_packingInertance.clear();
    m_packingVolume.clear();
    m_honeycomb.clear();
    for (const Section &s : params.sections) {
        const int n = std::max(1, static_cast<int>(std::lround(s.length / m_dx)));
        // A honeycomb's channels take only part of its face.
        const double area = (s.kind == Kind::Honeycomb) ? s.area * ChannelOpenShare : s.area;
        const double diameter = std::sqrt(4 * s.area / constants::pi);
        for (int i = 0; i < n; ++i) {
            m_area.push_back(area);
            m_kind.push_back(s.kind);
            double perimeter = constants::pi * diameter;
            double resistance[PackingLayers] = {}, inertance[PackingLayers] = {}, volume[PackingLayers] = {};
            double honeycomb = 0;
            if (s.kind == Kind::Packed && s.packingArea > 0) packingLayers(s, resistance, inertance, volume);
            else if (s.kind == Kind::Honeycomb && s.channelDiameter > 0) {
                honeycomb = s.channelDiameter;
                perimeter = 4 * area / s.channelDiameter;
            }
            m_perimeter.push_back(perimeter);
            // The outside of the wall: around the packing, or the catalyst's can.
            double outside = diameter;
            if (s.kind == Kind::Packed) outside = std::sqrt(4 * (s.area + s.packingArea) / constants::pi);
            m_outsideHeat.push_back(params.outsideHeat * constants::pi * outside);
            m_packingResistance.insert(m_packingResistance.end(), resistance, resistance + PackingLayers);
            m_packingInertance.insert(m_packingInertance.end(), inertance, inertance + PackingLayers);
            m_packingVolume.insert(m_packingVolume.end(), volume, volume + PackingLayers);
            m_honeycomb.push_back(honeycomb);
        }
    }

    const int n = cellCount();
    // Which of the four stencils of each face can be used, seen from each side: those whose cells are all
    // in the pipe and as wide as the cell they are seen from.
    const auto weight = [&](int target, std::initializer_list<int> cells, int k) {
        for (const int c : cells) {
            if (c < 0 || c >= n || m_area[c] != m_area[target]) return 0.0;
        }
        return TenoWeight[k];
    };
    for (auto &w : m_fromLeft) w.assign(n + 1, 0.0);
    for (auto &w : m_fromRight) w.assign(n + 1, 0.0);
    const double ambientDensity = m_ambientPressure * molarMass() / (constants::R * m_ambientTemperature);
    m_pressureScale = 1 / square(m_ambientPressure);
    m_densityScale = 1 / square(ambientDensity);
    for (int j = 1; j < n; ++j) {
        if (m_area[j - 1] != m_area[j]) continue;  // a step in width, which junction() takes
        m_fromLeft[0][j] = weight(j - 1, { j - 2, j - 1, j }, 0);
        m_fromLeft[1][j] = weight(j - 1, { j - 1, j, j + 1 }, 1);
        m_fromLeft[2][j] = weight(j - 1, { j - 3, j - 2, j - 1 }, 2);
        m_fromLeft[3][j] = weight(j - 1, { j - 1, j, j + 1, j + 2 }, 3);
        m_fromRight[0][j] = weight(j, { j + 1, j, j - 1 }, 0);
        m_fromRight[1][j] = weight(j, { j, j - 1, j - 2 }, 1);
        m_fromRight[2][j] = weight(j, { j + 2, j + 1, j }, 2);
        m_fromRight[3][j] = weight(j, { j, j - 1, j - 2, j - 3 }, 3);
    }
    m_faceArea.assign(n + 1, 0.0);
    m_faceArea[0] = m_area[0];
    m_faceArea[n] = m_area[n - 1];
    for (int i = 1; i < n; ++i) m_faceArea[i] = std::min(m_area[i - 1], m_area[i]);

    const double rho = params.pressure * molarMass() / (constants::R * params.temperature);
    const double energy = energyPerVolume(rho, 0.0, params.pressure, 0.0);
    m_mass.assign(n, 0.0);
    m_momentum.assign(n, 0.0);
    m_energy.assign(n, 0.0);
    m_packingMass.assign(n * PackingLayers, 0.0);
    m_packingFlow.assign(n * PackingLayers, 0.0);
    m_insideHeat.assign(n, 0.0);
    m_insideHeatTemperature.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        // As if the gas inside gave three times what the air outside takes, at the walls' first temperature.
        m_insideHeat[i] = 3 * m_outsideHeat[i];
        m_insideHeatTemperature[i] =
            params.wallTemperature * (m_insideHeat[i] + m_outsideHeat[i]) - m_outsideHeat[i] * params.ambientTemperature;
        m_mass[i] = rho * m_area[i];
        m_energy[i] = energy * m_area[i];
        // The packing at the pressure of the gas, and at its fibres' temperature.
        const double fibre = packingTemperature(i, params.temperature);
        for (int k = 0; k < PackingLayers; ++k) {
            m_packingMass[i * PackingLayers + k] =
                params.pressure * molarMass() / (constants::R * fibre) * m_packingVolume[i * PackingLayers + k];
        }
    }

    for (auto *v : { &m_sumMass, &m_sumMomentum, &m_sumEnergy, &m_stageMass[0], &m_stageMass[1], &m_stageMomentum[0],
                      &m_stageMomentum[1], &m_stageEnergy[0], &m_stageEnergy[1], &m_waveSpeed, &m_inverseArea,
                      &m_areaPerLength, &m_diameter }) {
        v->assign(n, 0.0);
    }
    m_junctions.clear();
    m_packed.clear();
    for (int i = 0; i < n; ++i) {
        m_inverseArea[i] = 1 / m_area[i];
        m_areaPerLength[i] = m_area[i] / m_dx;
        if (m_packingInertance[i * PackingLayers] > 0) m_packed.push_back(i);
        m_diameter[i] = 4 * m_area[i] / m_perimeter[i];
        if (i > 0 && m_area[i - 1] != m_area[i]) m_junctions.push_back(i);
    }
    m_maxSpeed = 0;
}

double GasPipe::energyPerVolume(double rho, double u, double p, double) {
    const double T = p * molarMass() / (rho * constants::R);
    return rho * (GasSystem::internalEnergyPerMol(T) / molarMass() + 0.5 * u * u);
}

GasPipe::Primitive GasPipe::fromConserved(double rho, double momentum, double energy) {
    const double u = momentum / rho;
    const double e = energy / rho - 0.5 * u * u;
    // A floor far below anything real, so that a cell emptied by a violent wave cannot turn into NaN.
    const double T = std::max(GasSystem::temperatureFromEnergyPerMol(e * molarMass()), MinTemperature);
    const double p = rho * constants::R * T / molarMass();
    return { rho, u, p, GasSystem::heatCapacityRatioAt(T) };
}

GasPipe::Primitive GasPipe::primitive(int i) const {
    const double a = m_area[i];
    return fromConserved(m_mass[i] / a, m_momentum[i] / a, m_energy[i] / a);
}

void GasPipe::setState(int cell, double pressure, double temperature, double velocity) {
    const double rho = pressure * molarMass() / (constants::R * temperature);
    m_mass[cell] = rho * m_area[cell];
    m_momentum[cell] = rho * velocity * m_area[cell];
    m_energy[cell] = energyPerVolume(rho, velocity, pressure, 0.0) * m_area[cell];
}

double GasPipe::pressure(int cell) const { return primitive(cell).p; }
double GasPipe::velocity(int cell) const { return primitive(cell).u; }

double GasPipe::temperature(int cell) const {
    const Primitive w = primitive(cell);
    return w.p * molarMass() / (w.rho * constants::R);
}

double GasPipe::wallTemperature(int cell) const {
    return (m_insideHeatTemperature[cell] + m_outsideHeat[cell] * m_ambientTemperature)
        / (m_insideHeat[cell] + m_outsideHeat[cell]);
}

double GasPipe::totalMass() const {
    double m = 0;
    for (int i = 0; i < cellCount(); ++i) {
        m += m_mass[i] * m_dx;
        for (int k = 0; k < PackingLayers; ++k) m += m_packingMass[i * PackingLayers + k] * m_dx;
    }
    return m;
}

double GasPipe::totalEnergy() const {
    double e = 0;
    for (int i = 0; i < cellCount(); ++i) {
        e += m_energy[i] * m_dx;
        double packing = 0;
        for (int k = 0; k < PackingLayers; ++k) packing += m_packingMass[i * PackingLayers + k];
        if (packing > 0) {
            e += packing * m_dx * GasSystem::internalEnergyPerMol(packingTemperature(i, temperature(i))) / molarMass();
        }
    }
    return e;
}

// Toro's HLLC flux, with the wave speeds of Davis. The star states follow from the jump conditions alone,
// so they hold for a heat capacity that changes with temperature.
GasPipe::Flux GasPipe::hllc(const Primitive &l, const Primitive &r, double cl, double cr) {
    const double sl = std::min(l.u - cl, r.u - cr);
    const double sr = std::max(l.u + cl, r.u + cr);

    const double el = energyPerVolume(l.rho, l.u, l.p, l.gamma);
    const double er = energyPerVolume(r.rho, r.u, r.p, r.gamma);

    if (sl >= 0) return { l.rho * l.u, l.rho * l.u * l.u + l.p, l.u * (el + l.p) };
    if (sr <= 0) return { r.rho * r.u, r.rho * r.u * r.u + r.p, r.u * (er + r.p) };

    const double ml = l.rho * (sl - l.u);
    const double mr = r.rho * (sr - r.u);
    const double s = (r.p - l.p + l.u * ml - r.u * mr) / (ml - mr);

    if (s >= 0) {
        const double k = ml / (sl - s);
        const double estar = k * (el / l.rho + (s - l.u) * (s + l.p / ml));
        const Flux f = { l.rho * l.u, l.rho * l.u * l.u + l.p, l.u * (el + l.p) };
        return { f.mass + sl * (k - l.rho), f.momentum + sl * (k * s - l.rho * l.u), f.energy + sl * (estar - el) };
    }
    else {
        const double k = mr / (sr - s);
        const double estar = k * (er / r.rho + (s - r.u) * (s + r.p / mr));
        const Flux f = { r.rho * r.u, r.rho * r.u * r.u + r.p, r.u * (er + r.p) };
        return { f.mass + sr * (k - r.rho), f.momentum + sr * (k * s - r.rho * r.u), f.energy + sr * (estar - er) };
    }
}

// The flux through an end of the pipe, in the direction of the pipe (+x).
// An end through a restriction into a volume: a valve or a throttle. GasSystem::flowRate's k is the
// restriction's effective area over the square root of the molar mass, and the flow through it is that of a
// nozzle. The wave arriving from the pipe and the nozzle's flow are solved together at the face, so that the
// end is a wall when the restriction is shut, the open end into the volume when it is as wide as the pipe,
// and in between loses what the jet leaves behind, as at a sudden widening. Set apart, the face as a wall and
// the nozzle's flow from the cell's pressure, the two made the throttle whistle when wide open: the flow rises
// as the root of a small difference in pressure, which overshoots, step after step.
GasPipe::Flux GasPipe::orifice(const End &end, const Primitive &w, double sign, double c) const {
    const double M = molarMass(), R = constants::R;
    const double faceArea = m_faceArea[sign < 0 ? 0 : cellCount()];
    // Never wider than the pipe: a restriction can only narrow the way.
    const double k = std::min(end.flowK, faceArea / std::sqrt(M));
    const double z = w.rho * c;
    // The wave arriving at the face from the pipe: p + z u, u out of the pipe.
    const double arriving = w.p + z * sign * w.u;
    const double pv = end.pressure, Tv = end.temperature;

    // The nozzle's mass flow (kg/s) from a reservoir at p0, T0 to the pressure p, with heat capacity ratio g.
    const auto nozzle = [&](double p0, double T0, double p, double g) {
        if (p >= p0) return 0.0;
        return M * GasSystem::flowRate(k, p0, p, T0, T0, g, GasSystem::chokedFlowLimitFor(g),
                                       GasSystem::chokedFlowRateFor(g));
    };
    // The root of f in [0, high], where f rises from f(0) <= 0: secant steps from the last step's answer,
    // which is close, and if they leave the interval or are slow, bisection and secant steps within it.
    double &guess = m_orificeGuess[sign < 0 ? 0 : 1];
    const auto bracketed = [](auto f, double high) {
        double a = 0, fa = f(0.0), b = high, fb = f(high);
        if (fa >= 0) return 0.0;
        if (fb <= 0) return high;
        for (int i = 0; i < 40 && b - a > 1e-9 * high; ++i) {
            double m = b - fb * (b - a) / (fb - fa);
            if (!(m > a && m < b) || i % 3 == 2) m = 0.5 * (a + b);
            const double fm = f(m);
            if (fm == 0) return m;
            if (fm < 0) { a = m; fa = fm; } else { b = m; fb = fm; }
        }
        return 0.5 * (a + b);
    };
    const auto solve = [&](auto f, double high) {
        double x0 = std::clamp(guess, 0.0, high), f0 = f(x0);
        double x1 = x0 + 1e-4 * high <= high ? x0 + 1e-4 * high : x0 - 1e-4 * high, f1 = f(x1);
        for (int i = 0; i < 8 && f1 != f0; ++i) {
            const double x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
            if (!(x2 > 0)) {
                if (f(0.0) >= 0) return guess = 0.0;
                break;
            }
            if (!(x2 < high)) {
                if (f(high) <= 0) return guess = high;
                break;
            }
            if (std::abs(x2 - x1) <= 1e-10 * high) return guess = x2;
            x0 = x1;
            f0 = f1;
            x1 = x2;
            f1 = f(x1);
        }
        return guess = bracketed(f, high);
    };

    if (arriving >= pv) {
        // Out of the pipe: the face expands isentropically from the cell; its stagnation pressure drives the
        // nozzle into the volume.
        const double gamma = w.gamma;
        const auto state = [&](double u, double &rho, double &p) {
            p = std::max(arriving - z * u, 1.0);
            rho = w.rho * std::pow(p / w.p, 1 / gamma);
        };
        const auto f = [&](double u) {
            double rho, p;
            state(u, rho, p);
            return rho * u * faceArea - nozzle(p + 0.5 * rho * u * u, w.p * M / (w.rho * R), pv, gamma);
        };
        const double u = solve(f, c);
        double rho, p;
        state(u, rho, p);
        const double e = energyPerVolume(rho, u, p, gamma);
        return { sign * rho * u, rho * u * u + p, sign * u * (e + p) };
    }

    // Into the pipe from the volume at rest: the nozzle from the volume to the face's pressure, the gas
    // keeping the volume's total enthalpy.
    const double gamma = end.gamma;
    const double cp = (GasSystem::molarHeatCapacity(Tv) + R) / M;
    const auto state = [&](double u, double &rho, double &p) {
        p = std::min(arriving + z * u, pv);
        const double T = std::max(Tv - 0.5 * u * u / cp, MinTemperature);
        rho = p * M / (R * T);
    };
    const auto f = [&](double u) {
        double rho, p;
        state(u, rho, p);
        return rho * u * faceArea - nozzle(pv, Tv, p, gamma);
    };
    const double u = solve(f, c);
    double rho, p;
    state(u, rho, p);
    const double enthalpy = end.enthalpyPerMol / M;
    return { -sign * rho * u, rho * u * u + p, -sign * rho * u * enthalpy };
}

GasPipe::Flux GasPipe::boundary(const End &end, const Primitive &w, bool atStart) const {
    const double sign = atStart ? -1.0 : 1.0;  // turns velocities out of the pipe into +
    const double out = sign * w.u;
    const double c = std::sqrt(w.gamma * w.p / w.rho);

    if (end.type == End::Type::Closed || (end.type == End::Type::Orifice && end.flowK == 0)) {
        // A wall: the gas mirrored behind it.
        return hllc(atStart ? Primitive{ w.rho, -w.u, w.p, w.gamma } : w,
                    atStart ? w : Primitive{ w.rho, -w.u, w.p, w.gamma }, c, c);
    }

    if (end.type == End::Type::Orifice) return orifice(end, w, sign, c);

    // Open to a volume or to the air: a reservoir at rest at p0, T0.
    double p0, T0;
    if (end.type == End::Type::Open) {
        p0 = m_ambientPressure;
        T0 = m_ambientTemperature;
    }
    else {
        p0 = end.pressure;
        T0 = end.temperature;
    }

    // Outflow: the face takes the reservoir's pressure; the wave leaving the pipe keeps its
    // characteristic, and the gas expands to the face isentropically.
    if (out >= c) return { w.rho * w.u, w.rho * w.u * w.u + w.p, w.u * (energyPerVolume(w.rho, w.u, w.p, w.gamma) + w.p) };
    const double impedance = w.rho * c;
    const double outFace = out + (w.p - p0) / impedance;
    if (outFace >= 0) {
        const double rho = w.rho * std::pow(p0 / w.p, 1 / w.gamma);
        const double u = sign * std::min(outFace, c);
        return { rho * u, rho * u * u + p0, u * (energyPerVolume(rho, u, p0, w.gamma) + p0) };
    }

    // Inflow from the reservoir: isentropic from rest at p0, T0, meeting the wave leaving the pipe.
    const double cp = GasSystem::molarHeatCapacity(T0) / molarMass() + constants::R / molarMass();
    const double gamma = GasSystem::heatCapacityRatioAt(T0);
    // Drawn in from rest, the gas reaches at most the speed of sound at the mouth: then the flow is choked.
    const double choked = std::sqrt(2 * cp * T0 * (gamma - 1) / (gamma + 1));
    double inFace = 0, p = p0, T = T0;
    for (int k = 0; k < 4; ++k) {
        inFace = std::clamp(-out + (p - w.p) / impedance, 0.0, choked);
        T = T0 - 0.5 * inFace * inFace / cp;
        p = p0 * std::pow(T / T0, gamma / (gamma - 1));
    }
    const double rho = p * molarMass() / (constants::R * T);
    const double u = -sign * inFace;
    return { rho * u, rho * u * u + p, u * (energyPerVolume(rho, u, p, gamma) + p) };
}

void GasPipe::exchange(const End &end, double mass, double energy) {
    if (end.volume == nullptr || (end.type != End::Type::Volume && end.type != End::Type::Orifice)) return;
    const double moles = mass / molarMass();
    if (moles > 0) {
        end.volume->gainN(moles, energy / moles, end.mix);
    }
    else if (moles < 0) {
        end.volume->loseN(-moles, energy / moles);
    }
}

void GasPipe::step(double dt, End start, End end) {
    prepare(dt, start, end);
    run();
    finish();
}

void GasPipe::prepare(double dt, const End &start, const End &end) {
    m_dt = dt;
    m_start = start;
    m_end = end;
    for (End *e : { &m_start, &m_end }) {
        if (e->volume == nullptr) continue;
        e->pressure = e->volume->pressure();
        e->temperature = e->volume->temperature();
        e->gamma = e->volume->heatCapacityRatio();
        e->enthalpyPerMol = e->volume->enthalpyPerMol();
    }
}

void GasPipe::finish() {
    exchange(m_start, m_leftMass[0], m_leftEnergy[0]);
    exchange(m_end, m_leftMass[1], m_leftEnergy[1]);
}

void GasPipe::run() {
    beginRun();
    const int n = cellCount();
    double fastest = -1;
    for (int s = 0; s < m_steps; ++s) {
        for (int k = 0; k < 4; ++k) stage(k, 0, n);
        const double v = endSubstep(s, 0, n);
        if (v >= 0) fastest = v;
    }
    endRun(fastest);
}

void GasPipe::beginRun() {
    const double dt = m_dt;
    m_startMass = 0;
    m_endMass = 0;
    m_endDisplaced = 0;
    m_leftMass[0] = m_leftMass[1] = m_leftEnergy[0] = m_leftEnergy[1] = 0;
    if (m_maxSpeed == 0) {
        for (int i = 0; i < cellCount(); ++i) {
            const Primitive w = primitive(i);
            m_maxSpeed = std::max(m_maxSpeed, std::abs(w.u) + std::sqrt(w.gamma * w.p / w.rho));
        }
    }
    int steps = std::max(1, static_cast<int>(std::ceil(m_maxSpeed * dt / (Courant * m_dx))));
    m_steps = std::min(steps, MaxSubsteps);
    m_h = dt / m_steps;
    // The walls, the packing and the honeycomb act every WallInterval, for all the steps since at once.
    for (int s = 0; s < m_steps; ++s) {
        m_wallTime += m_h;
        if (m_wallTime < WallInterval * (1 - 1e-9)) {
            m_wallStep[s] = 0;
            continue;
        }
        m_wallStep[s] = m_wallTime;
        m_wallTime = 0;
    }
}

void GasPipe::endRun(double fastest) {
    // With room for it to grow before it is measured again.
    if (fastest >= 0) m_maxSpeed = 1.1 * fastest;
}

void GasPipe::stage(int k, int from, int to) {
    for (int a = from; a < to; a += Block) blockStage(k, a, std::min(a + Block, to));
}

// The classic fourth-order Runge-Kutta. For a sound wave it loses (w dt)^6 / 144 of its energy a step, where
// the third-order strong-stability-preserving one lost (w dt)^4 / 24: at 6 kHz and 12.5 us, a third of a
// decibel over a tailpipe instead of ten, in four stages instead of the six two steps of that one took. TENO6
// keeps the steep fronts from ringing.
//
// One stage of cells [a, b), all of it at once while the block's numbers are in the processor's nearest cache:
// the gas in the block and Pad cells either side, the faces' values and fluxes, and the cells' new gas. The
// stage reads the gas of the stage before and writes the next stage's into a buffer of its own, so that
// blocks of one pipe on different threads only wait for their neighbours to finish the stage before.
void GasPipe::blockStage(int k, int a, int b) {
    const int n = cellCount();
    constexpr double R = constants::R;
    const double M = molarMass();
    constexpr double A = GasSystem::CvA, B = GasSystem::CvB;
    constexpr double ahead[4] = { 0.5, 0.5, 1.0, 0.0 };  // where the next stage is taken, in steps
    constexpr double weight[4] = { 1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6 };
    // The first stage starts from the state, then the two buffers take turns; the last writes the state.
    const int from = k == 0 ? -1 : k == 2 ? 1 : 0;
    const double *__restrict mass = from < 0 ? m_mass.data() : m_stageMass[from].data();
    const double *__restrict mom = from < 0 ? m_momentum.data() : m_stageMomentum[from].data();
    const double *__restrict en = from < 0 ? m_energy.data() : m_stageEnergy[from].data();
    const double *__restrict inv = m_inverseArea.data();

    // Per cell from a - Pad to b + Pad - 1, indexed by cell.
    constexpr int Cells = Block + 2 * Pad;
    alignas(64) double rhoAt[Cells], uAt[Cells], pAt[Cells], csAt[Cells];
    double *__restrict rho = rhoAt + Pad - a, *__restrict u = uAt + Pad - a, *__restrict p = pAt + Pad - a;
    double *__restrict cs = csAt + Pad - a;

    // The gas in each cell. The temperature from the internal energy per mole, cv = R (A + B T).
    const int lo = std::max(a - Pad, 0), hi = std::min(b + Pad, n);
    for (int i = lo; i < hi; ++i) {
        const double perMass = 1 / mass[i];
        const double r = mass[i] * inv[i];
        const double v = mom[i] * perMass;
        const double e = std::max((en[i] * perMass - 0.5 * v * v) * M / R, 0.0);
        // The root of e = T (A + B T / 2). Of the two ways to write it, this one needs no division: what it
        // loses to the difference is a digit of sixteen.
        const double T = std::max((std::sqrt(A * A + 2 * B * e) - A) * (1 / B), MinTemperature);
        const double gamma = 1 + 1 / (A + B * T);
        rho[i] = r;
        u[i] = v;
        p[i] = r * R * T / M;
        cs[i] = std::sqrt(gamma * R * T / M);
    }
    // Beyond the ends, copies of the end cells: the stencils that reach there count for nothing, but what
    // they read must be a number.
    for (int i = a - Pad; i < lo; ++i) rho[i] = rho[0], u[i] = u[0], p[i] = p[0];
    for (int i = hi; i < b + Pad; ++i) rho[i] = rho[n - 1], u[i] = u[n - 1], p[i] = p[n - 1];

    // The smoothness of the stencils of one quantity around every cell, times `scale` (the inverse square of
    // the outside air's value), so that it is compared with the tiny constant of teno on the same footing for
    // either quantity. The faces around a cell share these.
    alignas(64) double centralAt[Cells], leftwardAt[Cells], rightwardAt[Cells], forwardAt[Cells], backwardAt[Cells];
    double *__restrict central = centralAt + Pad - a, *__restrict leftward = leftwardAt + Pad - a;
    double *__restrict rightward = rightwardAt + Pad - a;
    double *__restrict forward = forwardAt + Pad - a, *__restrict backward = backwardAt + Pad - a;
    const auto smoothness = [&](const double *__restrict v, double scale) {
        // Of the three cells around m: their smoothness seen from m, from the cell before it and from the
        // cell after it (Jiang and Shu), from the curvature k and the difference h across them.
        for (int m = a - 2; m <= b + 1; ++m) {
            const double k = v[m - 1] - 2 * v[m] + v[m + 1], h = v[m - 1] - v[m + 1];
            const double curved = 13.0 / 12 * scale * k * k;
            central[m] = curved + 0.25 * scale * h * h;
            leftward[m] = curved + 0.25 * scale * square(2 * k + h);
            rightward[m] = curved + 0.25 * scale * square(2 * k - h);
        }
        // Of the four cells from m on, seen from m, and of the four up to m, seen from m.
        const auto four = [](double c, double d, double e, double f) {
            const double a = -11 * c + 18 * d - 9 * e + 2 * f, b = 2 * c - 5 * d + 4 * e - f, g = -c + 3 * d - 3 * e + f;
            return (1.0 / 36) * a * a + 13.0 / 12 * b * b + 781.0 / 720 * g * g;
        };
        for (int m = a - 1; m < b; ++m) forward[m] = scale * four(v[m], v[m + 1], v[m + 2], v[m + 3]);
        for (int m = a; m <= b; ++m) backward[m] = scale * four(v[m], v[m - 1], v[m - 2], v[m - 3]);
    };

    // The inner faces of the block: face j lies between cells j - 1 and j.
    const int ja = std::max(a, 1), jb = std::min(b, n - 1);
    // Per face from a to b, indexed by face: the weights of the stencils chosen from either side.
    constexpr int Faces = Block + 1;
    alignas(64) double leftWeightAt[5][Faces], rightWeightAt[5][Faces];
    double *__restrict a0 = leftWeightAt[0] - a, *__restrict a1 = leftWeightAt[1] - a, *__restrict a2 = leftWeightAt[2] - a;
    double *__restrict a3 = leftWeightAt[3] - a, *__restrict a4 = leftWeightAt[4] - a;
    double *__restrict c0 = rightWeightAt[0] - a, *__restrict c1 = rightWeightAt[1] - a, *__restrict c2 = rightWeightAt[2] - a;
    double *__restrict c3 = rightWeightAt[3] - a, *__restrict c4 = rightWeightAt[4] - a;
    // Chooses the stencils of every inner face, from both sides, from the smoothness gathered. Each side in a
    // loop of its own: in one loop the compiler would carry the smoothness from one face to the next, which
    // keeps it from doing several faces at once.
    const auto chooseStencils = [&]() {
        const double *__restrict l0 = m_fromLeft[0].data(), *__restrict l1 = m_fromLeft[1].data();
        const double *__restrict l2 = m_fromLeft[2].data(), *__restrict l3 = m_fromLeft[3].data();
        const double *__restrict r0 = m_fromRight[0].data(), *__restrict r1 = m_fromRight[1].data();
        const double *__restrict r2 = m_fromRight[2].data(), *__restrict r3 = m_fromRight[3].data();
        for (int j = ja; j <= jb; ++j) {
            teno(central[j - 1], leftward[j], rightward[j - 2], forward[j - 1], l0[j], l1[j], l2[j], l3[j],
                 a0[j], a1[j], a2[j], a3[j], a4[j]);
        }
        for (int j = ja; j <= jb; ++j) {
            teno(central[j], rightward[j - 1], leftward[j + 1], backward[j], r0[j], r1[j], r2[j], r3[j],
                 c0[j], c1[j], c2[j], c3[j], c4[j]);
        }
    };
    // How much of the fifth difference across the face each side takes (Damping): only where all six cells count.
    alignas(64) double dampedAt[Faces];
    double *__restrict damped = dampedAt - a;
    for (int j = ja; j <= jb; ++j) damped[j] = m_fromLeft[2][j] > 0 && m_fromLeft[3][j] > 0 ? Damping / 60 : 0.0;
    // One quantity at both sides of every inner face, with the stencils chosen: `toLeft[j]` is its value at
    // face j seen from the cell before it, `toRight[j]` seen from the cell after it.
    const auto reconstruct = [&](const double *__restrict v, double *__restrict toLeft, double *__restrict toRight) {
        for (int j = ja; j <= jb; ++j) {
            const double a = v[j - 3], b = v[j - 2], c = v[j - 1], d = v[j], e = v[j + 1], f = v[j + 2];
            toLeft[j] = a0[j] * (-b + 5 * c + 2 * d) + a1[j] * (2 * c + 5 * d - e) + a2[j] * (2 * a - 7 * b + 11 * c)
                + a3[j] * (3 * c + 13 * d - 5 * e + f) + a4[j] * c;
            toRight[j] = c0[j] * (-e + 5 * d + 2 * c) + c1[j] * (2 * d + 5 * c - b) + c2[j] * (2 * f - 7 * e + 11 * d)
                + c3[j] * (3 * d + 13 * c - 5 * b + a) + c4[j] * d;
            const double zigzag = damped[j] * (a - 5 * b + 10 * c - 10 * d + 5 * e - f);
            toLeft[j] += zigzag;
            toRight[j] -= zigzag;
        }
    };

    // The gas on both sides of each face.
    alignas(64) double leftRhoAt[Faces], leftUAt[Faces], leftPAt[Faces], rightRhoAt[Faces], rightUAt[Faces], rightPAt[Faces];
    double *__restrict rr = leftRhoAt - a, *__restrict ru = leftUAt - a, *__restrict rp = leftPAt - a;
    double *__restrict lr = rightRhoAt - a, *__restrict lu = rightUAt - a, *__restrict lp = rightPAt - a;
    // The density with stencils of its own, and the velocity and pressure with those of the pressure. A shock
    // is steep in all three, so the pressure finds it; the edge of a slug of hot gas only in the density, so
    // only the density's stencils keep off it. Were the pressure and velocity, smooth across it, to lose
    // stencils there as well, the sound crossing it would meet stencils that lean against its way on one side,
    // and grow there out of nothing: an edge between hot gas and the cold air drawn into a tailpipe hissed.
    smoothness(rho, m_densityScale);
    chooseStencils();
    reconstruct(rho, rr, lr);
    smoothness(p, m_pressureScale);
    chooseStencils();
    reconstruct(u, ru, lu);
    reconstruct(p, rp, lp);
    for (int j = ja; j <= jb; ++j) {
        // Never a negative density or pressure: then the cells' own values.
        const bool bad = (rr[j] <= 0) | (lr[j] <= 0) | (rp[j] <= 0) | (lp[j] <= 0);
        rr[j] = bad ? rho[j - 1] : rr[j];
        ru[j] = bad ? u[j - 1] : ru[j];
        rp[j] = bad ? p[j - 1] : rp[j];
        lr[j] = bad ? rho[j] : lr[j];
        lu[j] = bad ? u[j] : lu[j];
        lp[j] = bad ? p[j] : lp[j];
    }

    // The flux through each face (mass, momentum, energy) as the cell before it sees it (f), and as the cell
    // after it does (g): they differ only where the pipe changes its width.
    alignas(64) double fmAt[Faces], fpAt[Faces], feAt[Faces], gmAt[Faces], gpAt[Faces], geAt[Faces];
    double *__restrict fm = fmAt - a, *__restrict fp = fpAt - a, *__restrict fe = feAt - a;
    double *__restrict gm = gmAt - a, *__restrict gp = gpAt - a, *__restrict ge = geAt - a;
    // HLLC at every inner face (Toro), with the waves' speeds bounded by those of the cells beside it. Every
    // branch is worked out and the right one picked, which costs less than branching.
    for (int j = ja; j <= jb; ++j) {
        const double ar = rr[j], au = ru[j], ap = rp[j];
        const double br = lr[j], bu = lu[j], bp = lp[j];
        // The temperatures, and the two divisions further down, from one division each.
        const double perDensities = M / (R * ar * br);
        const double ta = ap * br * perDensities, tb = bp * ar * perDensities;
        // Total energy per kilogram on each side.
        const double ea = R * ta * (A + 0.5 * B * ta) / M + 0.5 * au * au;
        const double eb = R * tb * (A + 0.5 * B * tb) / M + 0.5 * bu * bu;
        const double sl = std::min(au - cs[j - 1], bu - cs[j]);
        const double sr = std::max(au + cs[j - 1], bu + cs[j]);
        const double ma = ar * (sl - au), mb = br * (sr - bu);
        const double s = (bp - ap + au * ma - bu * mb) / (ma - mb);

        const double fam = ar * au, fap = ar * au * au + ap, fae = au * (ar * ea + ap);
        const double fbm = br * bu, fbp = br * bu * bu + bp, fbe = bu * (br * eb + bp);
        const double both = 1 / ((sl - s) * (sr - s));
        const double ia = (sr - s) * both, ib = (sl - s) * both;
        const double ka = ma * ia, kb = mb * ib;
        const double sam = fam + sl * (ka - ar);
        const double sap = fap + sl * (ka * s - ar * au);
        const double sae = fae + sl * (ka * ea + ka * (s - au) * s + (s - au) * ap * ia - ar * ea);
        const double sbm = fbm + sr * (kb - br);
        const double sbp = fbp + sr * (kb * s - br * bu);
        const double sbe = fbe + sr * (kb * eb + kb * (s - bu) * s + (s - bu) * bp * ib - br * eb);

        const bool left = sl >= 0, right = sr <= 0, starLeft = s >= 0;
        fm[j] = left ? fam : right ? fbm : starLeft ? sam : sbm;
        fp[j] = left ? fap : right ? fbp : starLeft ? sap : sbp;
        fe[j] = left ? fae : right ? fbe : starLeft ? sae : sbe;
    }
    for (int j = ja; j <= jb; ++j) {
        gm[j] = fm[j];
        gp[j] = fp[j];
        ge[j] = fe[j];
    }
    for (auto it = std::lower_bound(m_junctions.begin(), m_junctions.end(), ja); it != m_junctions.end() && *it <= jb; ++it) {
        const int j = *it;
        // A sudden change of width at a face: the gas on both sides meets the waves arriving from them, the
        // same mass passes both, and the pressure follows Bernoulli, less Borda and Carnot's loss where the
        // flow widens. The wall of the step takes the difference in momentum. For sound this gives the
        // reflection of a change of area. The density at the step is the one upstream; the flows are slow
        // beside the speed of sound.
        const int il = j - 1, ir = j;
        const double zl = rho[il] * cs[il], zr = rho[ir] * cs[ir];
        const double ratio = m_area[il] / m_area[ir];
        const double pl = p[il] + zl * u[il], pr = p[ir] - zr * u[ir];
        const double z = zl + zr * ratio;
        const double linear = (pl - pr) / z;
        const bool forwards = linear >= 0;
        const int up = forwards ? il : ir;
        const double density = rho[up];
        // Widening in the direction of the flow loses 1/2 rho (u1 - u2)^2.
        const bool widens = forwards ? ratio < 1 : ratio > 1;
        const double loss = widens ? (1 - ratio) * (1 - ratio) : 0.0;
        const double quadratic = 0.5 * density * (1 - ratio * ratio - (forwards ? loss : -loss));
        const double disc = z * z - 4 * quadratic * (pl - pr);
        double speed = 2 * (pl - pr) / (z + std::sqrt(std::max(disc, 0.0)));
        if ((speed >= 0) != forwards) speed = linear;
        const double speed2 = ratio * speed;
        const double p1 = pl - zl * speed, p2 = pr + zr * speed2;
        // The energy each kilogram carries is the upstream cell's total enthalpy, on both sides.
        const double enthalpy = (energyPerVolume(rho[up], u[up], p[up], 0.0) + p[up]) / rho[up];
        fm[j] = density * speed;
        fp[j] = density * speed * speed + p1;
        fe[j] = density * speed * enthalpy;
        gm[j] = density * speed2;
        gp[j] = density * speed2 * speed2 + p2;
        ge[j] = density * speed2 * enthalpy;
    }

    if (a == 0) {
        const Primitive first = { rho[0], u[0], p[0], 1 + 1 / (A + B * p[0] * M / (rho[0] * R)) };
        m_startFlux = boundary(m_start, first, true);
        gm[0] = m_startFlux.mass;
        gp[0] = m_startFlux.momentum;
        ge[0] = m_startFlux.energy;
    }
    if (b == n) {
        const Primitive last = { rho[n - 1], u[n - 1], p[n - 1], 1 + 1 / (A + B * p[n - 1] * M / (rho[n - 1] * R)) };
        m_endFlux = boundary(m_end, last, false);
        fm[n] = m_endFlux.mass;
        fp[n] = m_endFlux.momentum;
        fe[n] = m_endFlux.energy;
    }

    // The rates of change of each cell (each cell has one width, so its faces are as wide as it is), added to
    // the stages' weighted sum, and the next stage's gas.
    const double dt = m_h;
    const double w = weight[k], keep = k == 0 ? 0.0 : 1.0;
    const double *__restrict width = m_areaPerLength.data();
    double *__restrict sm = m_sumMass.data(), *__restrict sp = m_sumMomentum.data(), *__restrict se = m_sumEnergy.data();
    double *__restrict mass0 = m_mass.data(), *__restrict mom0 = m_momentum.data(), *__restrict en0 = m_energy.data();
    if (k < 3) {
        const double h = ahead[k] * dt;
        double *__restrict nm = m_stageMass[k == 1].data(), *__restrict np = m_stageMomentum[k == 1].data();
        double *__restrict ne = m_stageEnergy[k == 1].data();
        for (int i = a; i < b; ++i) {
            const double dm = width[i] * (gm[i] - fm[i + 1]);
            const double dp = width[i] * (gp[i] - fp[i + 1]);
            const double de = width[i] * (ge[i] - fe[i + 1]);
            sm[i] = keep * sm[i] + w * dm;
            sp[i] = keep * sp[i] + w * dp;
            se[i] = keep * se[i] + w * de;
            nm[i] = mass0[i] + h * dm;
            np[i] = mom0[i] + h * dp;
            ne[i] = en0[i] + h * de;
        }
    }
    else {
        for (int i = a; i < b; ++i) {
            const double dm = width[i] * (gm[i] - fm[i + 1]);
            const double dp = width[i] * (gp[i] - fp[i + 1]);
            const double de = width[i] * (ge[i] - fe[i + 1]);
            sm[i] = keep * sm[i] + w * dm;
            sp[i] = keep * sp[i] + w * dp;
            se[i] = keep * se[i] + w * de;
            mass0[i] = mass0[i] + dt * sm[i];
            mom0[i] = mom0[i] + dt * sp[i];
            en0[i] = en0[i] + dt * se[i];
        }
    }

    // What crosses the ends, over the stages.
    if (a == 0) {
        const Flux before = k == 0 ? Flux{ 0, 0, 0 } : m_first;
        m_first = { before.mass + w * m_startFlux.mass, before.momentum + w * m_startFlux.momentum,
                    before.energy + w * m_startFlux.energy };
    }
    if (b == n) {
        const Flux before = k == 0 ? Flux{ 0, 0, 0 } : m_last;
        m_last = { before.mass + w * m_endFlux.mass, before.momentum + w * m_endFlux.momentum,
                   before.energy + w * m_endFlux.energy };
        // The volume leaving through the end, as the outside air it pushes away: the gas inside as it flows
        // out, the outside air itself as it is drawn in.
        const double ambientDensity = m_ambientPressure * molarMass() / (constants::R * m_ambientTemperature);
        m_displaced = (k == 0 ? 0.0 : m_displaced)
            + w * m_endFlux.mass * ambientDensity / (m_endFlux.mass > 0 ? rho[n - 1] : ambientDensity);
    }
}

double GasPipe::endSubstep(int s, int from, int to) {
    const int n = cellCount();
    const double dt = m_h;
    // Out of the pipe is positive.
    if (from == 0) {
        m_leftMass[0] -= m_first.mass * m_faceArea[0] * dt;
        m_leftEnergy[0] -= m_first.energy * m_faceArea[0] * dt;
        m_startMassFlow = -m_first.mass * m_faceArea[0];
        m_startMass += m_startMassFlow * dt;
    }
    if (to == n) {
        m_leftMass[1] += m_last.mass * m_faceArea[n] * dt;
        m_leftEnergy[1] += m_last.energy * m_faceArea[n] * dt;
        m_endMassFlow = m_last.mass * m_faceArea[n];
        m_endMass += m_endMassFlow * dt;
        m_endDisplaced += m_displaced * m_faceArea[n] * dt;
    }

    // The packing breathes with every step: its gas follows sound up to the highest frequencies.
    packing(dt, from, to);
    return m_wallStep[s] > 0 ? walls(m_wallStep[s], from, to) : -1.0;
}

// The walls and the honeycomb, in every cell at once: both are worked out and the right one taken. Friction
// turns the flow's energy into heat, so it takes momentum but leaves the total energy. Gives the speed of the
// fastest wave, for the next steps' length.
double GasPipe::walls(double dt, int from, int to) {
    constexpr double R = constants::R;
    const double M = molarMass();
    constexpr double A = GasSystem::CvA, B = GasSystem::CvB;
    const double follow = std::min(dt / m_wallFollowTime, 1.0);
    // A catalyst's channels take several hundred times the heat a pipe's wall does, and the gas brings it from cell
    // to cell: at 20 ms (engine_loader::warmUp) a small engine's was still cold after a second, and its gas lost
    // 400 K there. Sped up, they are sped up twice.
    const double followChannels =
        std::min(dt / (m_wallFollowTime * std::min(m_wallFollowTime / WallFollowTime, 1.0)), 1.0);
    const bool heats = m_heatTransfer > 0;
    double *__restrict mass = m_mass.data(), *__restrict mom = m_momentum.data(), *__restrict en = m_energy.data();
    double *__restrict insideHeat = m_insideHeat.data(), *__restrict insideHeatT = m_insideHeatTemperature.data();
    const double *__restrict inv = m_inverseArea.data(), *__restrict perimeter = m_perimeter.data();
    const double *__restrict outside = m_outsideHeat.data(), *__restrict channel = m_honeycomb.data();
    const double *__restrict diameter = m_diameter.data();
    double *__restrict speedOf = m_waveSpeed.data();

    // Four cells at a time, with libmvec's pow and exp, and the cells left over one by one, with libm's, which
    // differ from them in the last bit. Always four, so that a range from a multiple of four (PipeThreads cuts
    // the pipe there) gives the same as the whole pipe.
#pragma clang loop vectorize_width(4) interleave_count(1)
    for (int i = from; i < to; ++i) {
        const double perMass = 1 / mass[i];
        const double rho = mass[i] * inv[i];
        const double u = mom[i] * perMass;
        const double e = std::max((en[i] * perMass - 0.5 * u * u) * M / R, 0.0);
        const double T = std::max(2 * e / (A + std::sqrt(A * A + 2 * B * e)), MinTemperature);
        const double p = rho * R * T / M;
        const double gamma = 1 + 1 / (A + B * T);
        const double speed = std::abs(u);
        speedOf[i] = speed + std::sqrt(gamma * p / rho);

        const double mu = 1.8e-5 * std::pow(std::max(T, 200.0) / 300.0, 0.7);
        const double cv = R * (A + B * T);
        const double cp = (cv + R) / M;

        const bool honeycomb = channel[i] > 0;
        const double d = honeycomb ? channel[i] : 1.0;
        const double honeycombMomentum = mom[i] / (1 + ChannelFriction * mu * dt / (rho * d * d));
        const double honeycombHeat = ChannelNusselt * (mu * cp / Prandtl) / d;

        const double re = std::max(rho * speed * diameter[i] / mu, 1.0);
        const double fanning = (re > 2300) ? 0.0791 / std::sqrt(std::sqrt(re)) : 16 / re;
        const double pipeMomentum = mom[i] - 0.5 * fanning * rho * u * speed * perimeter[i] * dt;
        // Colburn's analogy between friction and heat, with a floor for still gas.
        const double pipeHeat = std::max(0.5 * fanning * rho * cp * speed * ColburnFactor, 10.0);

        mom[i] = honeycomb ? honeycombMomentum : pipeMomentum;
        const double heat = honeycomb ? honeycombHeat : pipeHeat;  // W/(m^2 K)

        const double inside = m_heatTransfer * heat * perimeter[i];  // W/(m K)
        const double capacity = mass[i] * cv / M;
        const double wall = (insideHeatT[i] + outside[i] * m_ambientTemperature) / (insideHeat[i] + outside[i]);
        en[i] += heats ? capacity * (wall - T) * (1 - std::exp(-inside / capacity * dt)) : 0.0;
        const double share = honeycomb ? followChannels : follow;
        insideHeat[i] += heats ? share * (inside - insideHeat[i]) : 0.0;
        insideHeatT[i] += heats ? share * (inside * T - insideHeatT[i]) : 0.0;
    }

    double maxSpeed = 0;
    for (int i = from; i < to; ++i) maxSpeed = std::max(maxSpeed, speedOf[i]);
    return maxSpeed;
}

void GasPipe::packingLayers(const Section &s, double *resistance, double *inertance, double *volume) {
    // Gas flows through the core's holes into the first layer, and on through the fibre from the middle of
    // each layer to the middle of the next. Radially, through a cylinder, the way from radius a to b counts
    // as ln(b / a) / (2 pi) per metre of pipe.
    const double diameter = std::sqrt(4 * s.area / constants::pi);
    const double outer = std::sqrt(4 * (s.area + s.packingArea) / constants::pi);
    const double inner = 0.5 * diameter;
    const double depth = std::max(0.5 * (outer - diameter), 0.004);
    const double density = PackingDensity * std::clamp(s.packing, 0.0, 1.0);
    const double sigma = ResistivityPerDensity * std::pow(density, ResistivityPower);
    const double porosity = 1 - density / FibreDensity;
    const double tortuosity = 1 + (PackingTortuosity - 1) * density / PackingDensity;
    double first = depth * (PackingGrowth - 1) / (std::pow(PackingGrowth, PackingLayers) - 1);
    double from = inner, edge = inner;
    for (int k = 0; k < PackingLayers; ++k, first *= PackingGrowth) {
        const double middle = edge + 0.5 * first;
        const double way = std::log(middle / from) / (2 * constants::pi);
        resistance[k] = sigma * way;
        inertance[k] = tortuosity / porosity * way;
        if (k == 0) inertance[k] += HoleLength / (Perforation * 2 * constants::pi * inner);
        volume[k] = porosity * constants::pi * ((edge + first) * (edge + first) - edge * edge);
        from = middle;
        edge += first;
    }
}

double GasPipe::packingScale(double temperature, double density) {
    const double mu = 1.8e-5 * std::pow(std::max(temperature, 200.0) / 300.0, 0.7);
    return mu / (ColdViscosity * density);
}

void GasPipe::packing(double dt, int from, int to) {
    const double R = constants::R, M = molarMass();
    for (auto it = std::lower_bound(m_packed.begin(), m_packed.end(), from); it != m_packed.end() && *it < to; ++it) {
        const int i = *it;
        const Primitive w = primitive(i);
        const double T = w.p * M / (w.rho * R);
        // The fibres hold the packing's gas at their own temperature, the gas's mean as the walls see it.
        // Were it to follow the core's temperature as a sound wave swings it, the packing's pressure would
        // swing with it without being worked on, and drive the flow past it to whistle.
        const double fibre = packingTemperature(i, T);
        const int at = i * PackingLayers;
        const double flow = packingFlow(&m_packingMass[at], &m_packingFlow[at], &m_packingResistance[at],
                                        &m_packingInertance[at], &m_packingVolume[at], w.p, R * T / M / m_area[i],
                                        R * fibre / M, packingScale(T, w.rho), dt);
        if (flow > 0) {
            m_momentum[i] -= flow * w.u;
            m_energy[i] -= flow * ((GasSystem::internalEnergyPerMol(T) + R * T) / M + 0.5 * w.u * w.u);
        }
        else {
            // Back from the packing at the fibres' temperature, and with no speed along the pipe.
            m_energy[i] -= flow * (GasSystem::internalEnergyPerMol(fibre) + R * fibre) / M;
        }
        m_mass[i] -= flow;
    }
}

double GasPipe::packingTemperature(int cell, double core) const {
    return m_insideHeat[cell] > 0 ? std::max(m_insideHeatTemperature[cell] / m_insideHeat[cell], MinTemperature) : core;
}

// The gas flowing from the core into the packing and through its layers over dt, by the trapezoidal rule,
// which is stable however thin the layers are and doesn't damp anything by itself. Node 0 is the core,
// node k + 1 layer k, and link k joins nodes k and k + 1, carrying flows[k] kg/s per metre outwards. Along
// a link, the drop in pressure is resistance[k] * scale (Darcy's law) times the flow, plus inertance[k]
// times how fast the flow changes (the mass of the gas that moves). `layers` are the layers' masses per
// metre; `perCoreMass` is how the core's pressure rises per kg/m, and `perMass` over a layer's volume how a
// layer's does. Returns the mass per metre that left the core.
double GasPipe::packingFlow(
    double *layers, double *flows, const double *resistance, const double *inertance, const double *volume,
    double pressure, double perCoreMass, double perMass, double scale, double dt)
{
    constexpr int N = PackingLayers + 1;
    double p[N], slope[N], keep[N], gain[N], sum[N], lower[N], diagonal[N], upper[N], rhs[N];
    p[0] = pressure;
    slope[0] = perCoreMass;
    for (int k = 0; k < PackingLayers; ++k) {
        slope[k + 1] = perMass / volume[k];
        p[k + 1] = layers[k] * slope[k + 1];
    }
    // A link's new flow is keep times its old one plus gain times the sum of its drops before and after;
    // sum is its old flow plus the new one, as far as it is known before the masses change.
    for (int k = 0; k < PackingLayers; ++k) {
        const double c = 0.5 * dt * resistance[k] * scale / inertance[k];
        keep[k] = (1 - c) / (1 + c);
        gain[k] = 0.5 * dt / (inertance[k] * (1 + c));
        sum[k] = (1 + keep[k]) * flows[k] + 2 * gain[k] * (p[k] - p[k + 1]);
    }
    keep[PackingLayers] = gain[PackingLayers] = sum[PackingLayers] = 0;
    // The change of each node's mass is half a step of what flows in through link k - 1, less what flows
    // out through link k, before and after.
    const double h = 0.5 * dt;
    for (int k = 0; k < N; ++k) {
        const double in = k > 0 ? gain[k - 1] : 0.0, out = gain[k];
        lower[k] = k > 0 ? -h * in * slope[k - 1] : 0.0;
        upper[k] = k < N - 1 ? -h * out * slope[k + 1] : 0.0;
        diagonal[k] = 1 + h * (in + out) * slope[k];
        rhs[k] = h * ((k > 0 ? sum[k - 1] : 0.0) - sum[k]);
    }
    // Thomas's algorithm.
    for (int k = 1; k < N; ++k) {
        const double w = lower[k] / diagonal[k - 1];
        diagonal[k] -= w * upper[k - 1];
        rhs[k] -= w * rhs[k - 1];
    }
    double change[N];
    change[N - 1] = rhs[N - 1] / diagonal[N - 1];
    for (int k = N - 2; k >= 0; --k) change[k] = (rhs[k] - upper[k] * change[k + 1]) / diagonal[k];
    for (int k = 0; k < PackingLayers; ++k) {
        flows[k] = keep[k] * flows[k]
            + gain[k] * (2 * (p[k] - p[k + 1]) + slope[k] * change[k] - slope[k + 1] * change[k + 1]);
        layers[k] += change[k + 1];
    }
    return -change[0];
}
