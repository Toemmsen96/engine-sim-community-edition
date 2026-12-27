#ifndef ATG_ENGINE_SIM_TURBOCHARGER_H
#define ATG_ENGINE_SIM_TURBOCHARGER_H

#include "gas_system.h"

#include <vector>

// A turbocharger: a turbine in the exhaust drives a compressor in the intake through a shaft that takes its time to
// change speed. Each is worked out in every step from the gas on both sides of it:
//
// - The turbine lets the exhaust through as a nozzle does, and takes work out of it, the most where its blades move at some
//   0.65 of the speed that the gas would reach on its own.
// - The compressor gives the air a head that depends on its speed and on how much flows, by the usual shape of its
//   curve (Moore and Greitzer, 1986). The air in it has inertia. Below the flow of the curve's top it is unstable, so
//   a throttle that snaps shut makes the flow swing back and forth, which is the flutter of a turbo without a blow-off
//   valve: nothing is told to flutter.
// - No two blades are quite alike, so the flow swells once and a few times in each turn of the shaft, at one to some
//   three thousand turns a second. That is the whistle, and it leaves through the intake, the tailpipe and the walls of
//   the hose from the compressor, which the pressure in it shakes.
//
// The boost that a script asks for is held by a wastegate, a valve that lets exhaust past the turbine.
class Turbocharger {
    public:
        struct Parameters {
            // Of the compressor wheel at its outlet, and of the turbine wheel (m; 0 for what suits the compressor).
            double compressorDiameter = 0.06;
            double turbineDiameter = 0;
            // The narrowest way through the turbine, and past it with the wastegate open (m^2; 0 for what suits it).
            double turbineArea = 0;
            double wastegateArea = 0;
            // Of the shaft with both wheels (kg m^2; 0 for what is usual at its size).
            double inertia = 0;
            // Above the outside pressure (Pa).
            double boost = 7.0e4;
            // Of the wheels that reach all the way in.
            int compressorBlades = 6, turbineBlades = 11;
            // How much the blades differ from each other, as a share of the flow between them.
            double bladeSpread = 0.005;
        };

        // The gas around it. The compressor's outlet fills what lies before the throttle, through an intercooler that
        // takes away this share of the heat.
        struct Gas {
            GasSystem *inlet = nullptr, *charge = nullptr;
            GasSystem *manifold = nullptr, *outlet = nullptr;
            GasSystem::Mix mix;
            double intercooler = 0.7;
        };

        void initialize(const Parameters &params);
        void step(const Gas &gas, double dt);

        const Parameters &parameters() const { return m_params; }
        // The shaft's (rad/s).
        double speed() const { return m_speed; }
        // Through the compressor (kg/s), below zero while it surges.
        double airFlow() const { return m_airFlow; }
        double wastegate() const { return m_wastegate; }
        // What the hose from the compressor radiates, on average since the last call (Pa at 1 m).
        double takeSound();

        // The isentropic head over the square of the blades' speed (m/s), by the flow coefficient: the flow over what the
        // blades would sweep of the wheel's face in outside air. The top of the curve, below which the flow is unstable,
        // moves to more flow the faster the blades are, as the air is squeezed on the way through.
        static double headOf(double flow, double bladeSpeed);
        static double topFlowOf(double bladeSpeed);
        static double chokedFlowOf(double bladeSpeed);

        // The shaft changes speed this many times as fast, to settle sooner than a real one.
        void setHaste(double haste) { m_haste = haste; }

    private:
        double wheelRipple(const std::vector<double> &harmonics, double dt) const;
        void hoseStep(double pressure, double dt);
        double turbineStep(const Gas &gas, double dt);
        double compressorStep(const Gas &gas, double dt);

        Parameters m_params;
        std::vector<double> m_compressorHarmonics, m_turbineHarmonics;
        double m_speed = 0, m_angle = 0;
        double m_airFlow = 0;
        double m_wastegate = 0;
        double m_haste = 1;

        // The hose's wall: how far it stands out (m) and how fast it moves, and the pressure in it on average (Pa).
        double m_hoseOut = 0, m_hoseSpeed = 0, m_hoseMean = 0;
        double m_sound = 0;
        int m_soundSteps = 0;
};

#endif /* ATG_ENGINE_SIM_TURBOCHARGER_H */
