#ifndef ATG_ENGINE_SIM_WALL_HEAT_H
#define ATG_ENGINE_SIM_WALL_HEAT_H

#include "gas_system.h"
#include "constants.h"

#include <algorithm>
#include <cmath>

// Heat exchanged between a gas volume and the walls around it.
namespace wall_heat {
    // Mean molar mass and specific heat of air and exhaust gas, close enough for both.
    inline constexpr double MolarMass = 0.0287;
    inline constexpr double SpecificHeat = 1150.0;
    inline constexpr double Prandtl = 0.7;
    // Pipe walls exchange heat far more slowly than the gas sloshes, so the pipes do it on
    // one fluid step in this many, for all of them at once.
    inline constexpr int PipeStepInterval = 8;

    // Sutherland's law for air, in Pa s.
    inline double viscosity(double T) {
        const double x = T / 273.15;
        return 1.716e-5 * x * std::sqrt(x) * (273.15 + 110.4) / (T + 110.4);
    }

    // Moves h A (T_wall - T) dt of heat into the gas, limited so one step cannot carry
    // the gas past the wall temperature.
    inline void exchange(GasSystem *gas, double h, double area, double T_wall, double dt) {
        const double n = gas->n();
        if (n <= 0 || h <= 0 || area <= 0) return;

        const double T = gas->temperature();
        const double dE = h * area * (T_wall - T) * dt;
        const double heatCapacity = n * GasSystem::molarHeatCapacity(T);
        const double limit = 0.5 * heatCapacity * std::abs(T_wall - T);
        gas->changeEnergy(std::clamp(dE, -limit, limit));
    }

    // Woschni's correlation for the gas inside a cylinder, in W/m^2K: bore in m,
    // pressure in Pa, temperature in K, mean piston speed in m/s.
    inline double woschni(double bore, double p, double T, double meanPistonSpeed) {
        const double w = 2.28 * meanPistonSpeed;
        if (w <= 0 || T <= 0 || p <= 0 || bore <= 0) return 0;
        // 3.26 B^-0.2 p^0.8 T^-0.55 w^0.8, with p in kPa, in one exp: this runs every step.
        return 3.26 * std::exp(
            0.8 * std::log((p / 1000.0) * w) - 0.2 * std::log(bore) - 0.55 * std::log(T));
    }

    // Dittus-Boelter for turbulent flow through a pipe, in W/m^2K, with the laminar
    // value as a floor. molarRate is the flow through the pipe in mol/s.
    inline double pipe(const GasSystem *gas, double molarRate, double crossSection, double diameter) {
        const double T = gas->temperature();
        const double p = gas->pressure();
        if (T <= 0 || p <= 0 || diameter <= 0 || crossSection <= 0) return 0;

        const double rho = p * MolarMass / (constants::R * T);
        const double v = std::abs(molarRate) * MolarMass / (rho * crossSection);
        const double mu = viscosity(T);
        const double k = mu * SpecificHeat / Prandtl;
        const double Re = rho * v * diameter / mu;
        // 0.023 Re^0.8 Pr^0.4; Pr^0.4 is 0.8670 for Pr = 0.7.
        const double turbulent = (Re > 1.0) ? 0.023 * 0.8670 * std::exp(0.8 * std::log(Re)) : 0.0;
        const double Nu = std::max(3.66, turbulent);
        return Nu * k / diameter;
    }
}

#endif /* ATG_ENGINE_SIM_WALL_HEAT_H */
