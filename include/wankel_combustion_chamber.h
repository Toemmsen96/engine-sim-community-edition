#ifndef ATG_ENGINE_SIM_WANKEL_COMBUSTION_CHAMBER_H
#define ATG_ENGINE_SIM_WANKEL_COMBUSTION_CHAMBER_H

#include "scs.h"

#include "gas_system.h"
#include "fuel.h"
#include "intake.h"
#include "exhaust_system.h"

#include <random>

class WankelEngine;
class WankelRotor;
class WankelRotorHousing;

// The three working chambers of one rotor, between its flanks and the housing, and the rotor's
// intake and exhaust runners. The chambers breathe through peripheral ports in the housing wall,
// open while the chamber's arc passes over them.
//
// Based on the rotary support of BeamEngineSim (github.com/spidermodders/BeamEngineSim, MIT licence),
// a port of engine-sim 0.1.14a's, with this fork's combustion, heat loss and exhaust heat.
class WankelCombustionChamber : public atg_scs::ForceGenerator {
    public:
        struct Parameters {
            Intake *intake;
            WankelRotor *rotor;
            WankelRotorHousing *housing;
            ExhaustSystem *exhaust;
            Fuel *fuel;
            WankelEngine *engine;
            int index;
            double startingPressure;
            double startingTemperature;
            double intakeRunnerCrossSectionArea;
            double exhaustCrossSectionArea;
            double primaryLength;
            double soundAttenuation;
            double sparkPlugAngle;
        };

        struct FlameEvent {
            double total_n = 0;
            double efficiency = 1.0;
            GasSystem::Mix globalMix;
            // The unburned mixture at the spark, which the flame speed is worked out from as it
            // is compressed.
            double turbulence = 0;
            double afr = 0;
            double ignitionTemperature = 0;
            double ignitionPressure = 0;
            // Heat the mixture gives per mole when it burns completely, in J/mol.
            double heatPerMol = 0;
            // How far the flame has spread along the chamber, across the rotor's width and from
            // the housing to the flank, each as a share of the way.
            double along = 0;
            double across = 0;
            double deep = 0;
            // Share of the mixture burnt so far, by mass.
            double massBurned = 0;
        };

        static constexpr int StateSamples = 256;

    public:
        WankelCombustionChamber();
        virtual ~WankelCombustionChamber();

        void initialize(const Parameters &params);
        void destroy();
        virtual void apply(atg_scs::SystemState *system);

        void ignite();
        void update(double dt);
        void flow(double dt);

        bool isLit(int chamber) const { return m_lit[chamber]; }

        void resetLastTimestepExhaustFlow();
        void resetLastTimestepIntakeFlow();
        double getLastTimestepTotalExhaustFlow() const;
        double getLastTimestepIntakeFlow(int chamber) const { return m_lastTimestepIntakeFlow[chamber]; }
        // Moles that went from the exhaust runner into the collector over the last time step.
        double getLastTimestepCollectorFlow() const { return m_lastTimestepCollectorFlow; }

        inline WankelRotor *getRotor() const { return m_rotor; }
        inline ExhaustSystem *getExhaustSystem() const { return m_exhaust; }
        inline Intake *getIntake() const { return m_intake; }
        inline double getPrimaryLength() const { return m_primaryLength; }
        inline double getSoundAttenuation() const { return m_soundAttenuation; }
        inline double getExhaustCrossSectionArea() const { return m_exhaustCrossSectionArea; }
        double getTotalFuelBurned() const { return m_nBurntFuel; }

        GasSystem m_chambers[3];
        GasSystem m_exhaustRunner;
        GasSystem m_intakeRunner;
        FlameEvent m_flameEvents[3];

    protected:
        void getApexAngles(double *angles) const;
        void burn(int chamber, double dt);

        WankelEngine *m_engine;
        Intake *m_intake;
        ExhaustSystem *m_exhaust;
        Fuel *m_fuel;
        WankelRotor *m_rotor;
        WankelRotorHousing *m_housing;

        double m_lastTimestepExhaustFlow[3];
        double m_lastTimestepIntakeFlow[3];
        double m_lastTimestepCollectorFlow;

        double m_intakeRunnerCrossSectionArea;
        double m_exhaustCrossSectionArea;
        double m_exhaustRunnerLength;
        double m_exhaustRunnerDiameter;
        int m_exhaustHeatStep;
        double m_exhaustHeatFlow;
        double m_primaryLength;
        double m_soundAttenuation;
        double m_sparkPlugAngle;
        double m_nBurntFuel;

        bool m_lit[3];

        // The rotor's speed through the last cycle, whose mean sets the turbulence.
        double *m_flankSpeed;
        double m_flankSpeedSum;

        // Draws the cycle-to-cycle variation in turbulence; seeded per rotor.
        std::mt19937 m_random;
        std::normal_distribution<double> m_normal{0.0, 1.0};
        std::uniform_real_distribution<double> m_uniform{0.0, 1.0};
};

#endif /* ATG_ENGINE_SIM_WANKEL_COMBUSTION_CHAMBER_H */
