#ifndef ATG_ENGINE_SIM_GAS_SYSTEM_H
#define ATG_ENGINE_SIM_GAS_SYSTEM_H

#include "constants.h"
#include "units.h"

#include <algorithm>
#include <cfloat>
#include <cmath>

class GasSystem {
    public:
        struct Mix {
            double p_fuel = 0.0;
            double p_inert = 1.0;
            double p_o2 = 0.0;
        };

        struct State {
            double n_mol = 0.0;
            double E_k = 0.0;
            double V = 0.0;
            double momentum[2] = { 0.0, 0.0 };

            Mix mix;
        };

        struct FlowParameters {
            double k_flow;
            double dt;
            double direction_x, direction_y;
            double crossSectionArea_0, crossSectionArea_1;
            GasSystem *system_0, *system_1;
        };

    public:
        GasSystem() { /* void */ }
        ~GasSystem() { /* void */ }

        void setGeometry(double width, double height, double dx, double dy);
        void initialize(double P, double V, double T, const Mix &mix = Mix{0.0, 1.0, 0.0}, int degreesOfFreedom = 5);
        void reset(double P, double T, const Mix &mix = Mix{0.0, 1.0, 0.0});

        void setVolume(double V);
        void setN(double n);

        void changeVolume(double dV);
        void changePressure(double pressure);
        void changeTemperature(double dT);
        void changeTemperature(double dT, double n);
        void changeEnergy(double dE);
        void changeMix(const Mix &mix);
        void injectFuel(double n);

        double react(double n, const Mix &mix);
        static double flowConstant(double flowRate, double P, double pressureDrop, double T, double hcr);
        static double k_28inH2O(double flowRateScfm);
        static double k_carb(double flowRateScfm);
        static double flowRate(
            double k_flow,
            double P0,
            double P1,
            double T0,
            double T1,
            double hcr,
            double chokedFlowLimit,
            double chokedFlowRateCached);
        double loseN(double dn, double E_k_per_mol);
        double gainN(double dn, double E_k_per_mol, const Mix &mix = Mix{0.0, 1.0, 0.0});
        void dissipateExcessVelocity();

        void updateVelocity(double dt, double beta = 1.0);
        void dissipateVelocity(double dt, double timeConstant);

        static double flow(const FlowParameters &params);
        double flow(double k_flow, double dt, double P_env, double T_env, const Mix &mix = Mix{0.0, 1.0, 0.0});

        double pressureEquilibriumMaxFlow(const GasSystem *b) const;
        double pressureEquilibriumMaxFlow(double P_env, double T_env) const;

        inline static constexpr double kineticEnergyPerMol(double T, int degreesOfFreedom);
        inline static constexpr double heatCapacityRatio(int degreesOfFreedom);

        // Real gases store more energy per degree as they heat up (vibration, and in burnt gas
        // CO2 and water), so the heat capacity rises with temperature: cv = R (CvA + CvB T).
        // This gives gamma 1.40 for air at 300 K, 1.33 for exhaust at 1000 K and 1.23 for
        // burning gas at 2500 K.
        inline static constexpr double CvA = 2.2;
        inline static constexpr double CvB = 0.00085;
        inline static constexpr double internalEnergyPerMol(double T);
        inline static double temperatureFromEnergyPerMol(double u);
        inline static constexpr double heatCapacityRatioAt(double T);
        inline static double chokedFlowLimitFor(double hcr);
        inline static double chokedFlowRateFor(double hcr);
        // Energy needed to warm one mole by one kelvin at constant volume, at temperature T.
        inline static constexpr double molarHeatCapacity(double T) { return constants::R * (CvA + CvB * T); }
        inline static double chokedFlowLimit(int degreesOfFreedom);
        inline static double chokedFlowRate(int degreesOfFreedom);

        inline double approximateDensity() const;
        inline int degreesOfFreedom() const { return m_degreesOfFreedom; }
        inline double n() const;
        inline double n(double V) const;
        inline double kineticEnergy() const;
        inline double kineticEnergy(double n) const;
        inline double kineticEnergyPerMol() const { return kineticEnergy(1.0); }
        // Energy a mole carries when it flows out: its internal energy plus the work done
        // pushing it along (cp T rather than cv T).
        inline double enthalpyPerMol() const { return kineticEnergyPerMol() + constants::R * temperature(); }
        inline double totalEnergy() const;
        inline double bulkKineticEnergy() const;
        inline double c() const;
        inline double dynamicPressure(double dx, double dy) const;
        inline double mass() const;
        inline double pressure() const;
        inline double temperature() const;
        inline double velocity_x() const;
        inline double velocity_y() const;
        inline double volume() const;
        inline double volume(double n) const;
        inline double n_fuel() const;
        inline double n_inert() const;
        inline double n_o2() const;
        inline double heatCapacityRatio() const;
        inline Mix mix() const { return m_state.mix; }

    protected:
        State m_state;

        int m_degreesOfFreedom = 5;

        // temperature() for the energy and amount it was worked out from, as it is asked for
        // many times between changes.
        mutable double m_cachedE_k = -1.0;
        mutable double m_cachedN = -1.0;
        mutable double m_cachedT = 0.0;

        double m_chokedFlowLimit = 0;
        double m_chokedFlowFactorCached = 0;

        double m_width = 0.0;
        double m_height = 0.0;
        double m_dx = 0.0;
        double m_dy = 0.0;
};

inline constexpr double GasSystem::kineticEnergyPerMol(double T, int degreesOfFreedom) {
    return 0.5 * T * constants::R * degreesOfFreedom;
}

inline constexpr double GasSystem::heatCapacityRatio(int degreesOfFreedom) {
    return 1.0 + (2.0 / degreesOfFreedom);
}

inline constexpr double GasSystem::internalEnergyPerMol(double T) {
    return constants::R * T * (CvA + 0.5 * CvB * T);
}

inline double GasSystem::temperatureFromEnergyPerMol(double u) {
    const double e = std::fmax(u, 0.0) / constants::R;
    return 2 * e / (CvA + std::sqrt(CvA * CvA + 2 * CvB * e));
}

inline constexpr double GasSystem::heatCapacityRatioAt(double T) {
    return 1.0 + 1.0 / (CvA + CvB * T);
}

namespace gas_system_tables {
    // The choked flow constants for gamma from GammaMin to GammaMax, filled once.
    inline constexpr double GammaMin = 1.1;
    inline constexpr double GammaMax = 1.7;
    inline constexpr int Steps = 600;

    struct ChokedFlow {
        double limit[Steps + 1];
        double rate[Steps + 1];

        ChokedFlow() {
            for (int i = 0; i <= Steps; ++i) {
                const double hcr = GammaMin + (GammaMax - GammaMin) * i / Steps;
                limit[i] = std::pow((2.0 / (hcr + 1)), hcr / (hcr - 1));
                rate[i] = std::sqrt(hcr) * std::pow(2 / (hcr + 1), (hcr + 1) / (2 * (hcr - 1)));
            }
        }

        inline double lookup(const double *table, double hcr) const {
            const double x = (std::fmin(std::fmax(hcr, GammaMin), GammaMax) - GammaMin)
                * (Steps / (GammaMax - GammaMin));
            const int i = std::min(static_cast<int>(x), Steps - 1);
            const double s = x - i;
            return table[i] * (1 - s) + table[i + 1] * s;
        }
    };

    inline const ChokedFlow &chokedFlow() {
        static const ChokedFlow table;
        return table;
    }
}

inline double GasSystem::chokedFlowLimitFor(double hcr) {
    const auto &t = gas_system_tables::chokedFlow();
    return t.lookup(t.limit, hcr);
}

inline double GasSystem::chokedFlowRateFor(double hcr) {
    const auto &t = gas_system_tables::chokedFlow();
    return t.lookup(t.rate, hcr);
}

inline double GasSystem::chokedFlowLimit(int degreesOfFreedom) {
    const double hcr = heatCapacityRatio(degreesOfFreedom);
    return std::pow((2.0 / (hcr + 1)), hcr / (hcr - 1));
}

inline double GasSystem::chokedFlowRate(int degreesOfFreedom) {
    const double hcr = heatCapacityRatio(degreesOfFreedom);
    double flowRate =
        std::sqrt(hcr) * std::pow(2 / (hcr + 1), (hcr + 1) / (2 * (hcr - 1)));

    return flowRate;
}

inline double GasSystem::approximateDensity() const {
    return (units::AirMolecularMass * n()) / volume();
}

inline double GasSystem::n() const {
    return m_state.n_mol;
}

inline double GasSystem::n(double V) const {
    return (V / volume()) * n();
}

inline double GasSystem::kineticEnergy() const {
    return m_state.E_k;
}

inline double GasSystem::kineticEnergy(double n) const {
    return (kineticEnergy() / this->n()) * n;
}

inline double GasSystem::c() const {
    if (n() == 0 || kineticEnergy() == 0) return 0;

    const double hcr = heatCapacityRatio();
    const double staticPressure = pressure();
    const double density = approximateDensity();
    const double c = std::sqrt(staticPressure * hcr / density);

    return c;
}

inline double GasSystem::totalEnergy() const {
    if (n() == 0) return 0;

    const double invMass = 1 / mass();
    const double v_x = m_state.momentum[0] * invMass;
    const double v_y = m_state.momentum[1] * invMass;
    const double v_squared = v_x * v_x + v_y * v_y;

    return kineticEnergy() + 0.5 * mass() * v_squared;
}

inline double GasSystem::bulkKineticEnergy() const {
    const double m = mass();
    if (m == 0) return 0;

    const double v_x = m_state.momentum[0] / m;
    const double v_y = m_state.momentum[1] / m;
    const double v_squared = v_x * v_x + v_y * v_y;
    return 0.5 * m * v_squared;
}

inline double GasSystem::dynamicPressure(double dx, double dy) const {
    if (n() == 0 || kineticEnergy() == 0) return 0;

    const double inverseMass = 1 / this->mass();
    const double v = inverseMass * (dx * m_state.momentum[0] + dy * m_state.momentum[1]);

    if (v <= 0) {
        return 0;
    }

    const double hcr = heatCapacityRatio();
    const double staticPressure = pressure();
    const double density = approximateDensity();
    const double c_squared = staticPressure * hcr / density;
    const double machNumber_squared = v * v / c_squared;

    // Below is equivalent to:
    // staticPressure * pow(1 + ((hcr - 1) / 2) * machNumber * machNumber, hcr / (hcr - 1)) - 1)

    // Isentropic stagnation pressure, (1 + (hcr - 1) / 2 M^2)^(hcr / (hcr - 1)) - 1, as its
    // series in M^2: within 0.1% up to Mach 1, which the gas never passes, and much cheaper.
    const double m2 = std::fmin(machNumber_squared, 1.0);
    const double a1 = hcr / 2;
    const double a2 = a1 / 4;
    const double a3 = a2 * (2 - hcr) / 6;
    const double a4 = a3 * (3 - 2 * hcr) / 8;
    return staticPressure * m2 * (a1 + m2 * (a2 + m2 * (a3 + m2 * a4)));
}

inline double GasSystem::mass() const {
    return units::AirMolecularMass * n();
}

inline double GasSystem::pressure() const {
    const double volume = this->volume();
    return (volume != 0)
        ? n() * constants::R * temperature() / volume
        : 0;
}

inline double GasSystem::temperature() const {
    if (n() == 0) return 0;
    if (m_state.E_k != m_cachedE_k || m_state.n_mol != m_cachedN) {
        m_cachedE_k = m_state.E_k;
        m_cachedN = m_state.n_mol;
        m_cachedT = temperatureFromEnergyPerMol(m_state.E_k / m_state.n_mol);
    }
    return m_cachedT;
}

inline double GasSystem::velocity_x() const {
    if (n() == 0) return 0;
    else return m_state.momentum[0] / mass();
}

inline double GasSystem::velocity_y() const {
    if (n() == 0) return 0;
    else return m_state.momentum[1] / mass();
}

inline double GasSystem::volume() const {
    return m_state.V;
}

inline double GasSystem::volume(double n) const {
    return n * this->n() / volume();
}

inline double GasSystem::n_fuel() const {
    return m_state.mix.p_fuel * n();
}

inline double GasSystem::n_inert() const {
    return m_state.mix.p_inert * n();
}

inline double GasSystem::n_o2() const {
    return m_state.mix.p_o2 * n();
}

inline double GasSystem::heatCapacityRatio() const {
    return heatCapacityRatioAt(temperature());
}

#endif /* ATG_ENGINE_SIM_GAS_SYSTEM_H */
