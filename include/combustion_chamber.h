#ifndef ATG_ENGINE_SIM_COMBUSTION_CHAMBER_H
#define ATG_ENGINE_SIM_COMBUSTION_CHAMBER_H

#include "scs.h"

#include "piston.h"
#include "gas_system.h"
#include "gas_pipe.h"
#include "waveguide_pipe.h"
#include "cylinder_head.h"
#include "units.h"
#include "fuel.h"

#include <random>

class Engine;
class CombustionChamber : public atg_scs::ForceGenerator {
    public:
        struct Parameters {
            ::Piston *Piston;
            CylinderHead *Head;
            ::Fuel *Fuel;
            Function *MeanPistonSpeedToTurbulence;

            double StartingPressure;
            double StartingTemperature;
            double CrankcasePressure;
        };

        struct FlameEvent {
            double lit_n = 0;
            double total_n = 0;
            double percentageLit = 0;
            double efficiency = 1.0;
            double flameSpeed = 0.0;

            double lastVolume = 0.0;
            double travel_x = 0.0;
            double travel_y = 0.0;
            GasSystem::Mix globalMix;

            // The unburned mixture at the spark, which the flame speed is worked out from
            // as it is compressed.
            double turbulence = 0.0;
            double afr = 0.0;
            double ignitionTemperature = 0.0;
            double ignitionPressure = 0.0;
            // Heat the mixture gives per mole when it burns completely, in J/mol.
            double heatPerMol = 0.0;
            // Share of the mixture burnt so far, by mass.
            double massBurned = 0.0;
        };

        struct FrictionModelParams {
            double frictionCoeff = 0.06;
            double breakawayFriction = units::force(50, units::N);
            double breakawayFrictionVelocity = units::distance(0.1, units::m);
            double viscousFrictionCoefficient = units::force(20, units::N);
        };

    public:
        CombustionChamber();
        virtual ~CombustionChamber();

        void initialize(const Parameters &params);
        // Sets up the runner and the primary again for the pipe model of the intake and the exhaust
        // (Engine::setPipeModel).
        void initializePipes();
        void destroy();
        void setEngine(Engine *engine) { m_engine = engine; }
        virtual void apply(atg_scs::SystemState *system);

        CylinderHead *getCylinderHead() const { return m_head; }
        Piston *getPiston() const { return m_piston; }

        double getFrictionForce() const;
        double getVolume() const;
        double pistonSpeed() const;
        double calculateMeanPistonSpeed() const;
        double calculateFiringPressure() const;

        bool isLit() const { return m_lit; }
        bool popLitLastFrame();

        void ignite();
        void update(double dt);
        void flow(double dt);
        // flow() in two parts, around the steps of the runner and the primary (GasPipe::run) when they are
        // piped.
        void beginFlow(double dt);
        void endFlow(double dt);
        // The pipes beginFlow prepares, into `pipes`, or for the waveguide model into `bank`.
        void addPipes(std::vector<GasPipe *> &pipes);
        void addWaveguides(WaveguideBank &bank);
        void finishFlow(double dt, double intakeFlow, double exhaustFlow, double volume);

        double lastEventAfr() const;

        double getLastIterationExhaustFlow() const { return m_exhaustFlow; }

        void resetLastTimestepExhaustFlow() { m_lastTimestepTotalExhaustFlow = 0; m_lastTimestepCollectorFlow = 0; }
        // Moles that went from the exhaust runner into the collector over the last time step.
        double getLastTimestepCollectorFlow() const { return m_lastTimestepCollectorFlow; }
        double getLastTimestepExhaustFlow() const { return m_lastTimestepTotalExhaustFlow; }

        void resetLastTimestepIntakeFlow() { m_lastTimestepTotalIntakeFlow = 0; }
        double getLastTimestepIntakeFlow() const { return m_lastTimestepTotalIntakeFlow; }

        Function *m_meanPistonSpeedToTurbulence;
        GasSystem m_system;
        GasSystem m_intakeRunnerAndManifold;
        GasSystem m_exhaustRunnerAndPrimary;
        // With a simulated exhaust (ExhaustSystem::isPiped), the port and primary are a simulated pipe too,
        // from the valve to the collector, and m_exhaustRunnerAndPrimary stays unused.
        GasPipe m_primary;
        bool m_pipedPrimary = false;
        // Likewise the intake runner and port, from the plenum to the valve (Intake::isPiped).
        GasPipe m_intakeRunner;
        bool m_pipedRunner = false;
        // What the cylinder has pushed back into a piped runner and not drawn in again (moles), and its mix.
        struct BlownBack {
            double moles = 0.0;
            GasSystem::Mix mix = { 0.0, 1.0, 0.0 };
            // Counts what went through the valve into the cylinder (moles, less than 0 out of it), the cylinder's mix and
            // how much the runner holds.
            void count(double flow, const GasSystem::Mix &cylinder, double room);
        } m_blownBack;
        // In the waveguide model the runner and the primary are these, and m_pipedRunner and m_pipedPrimary
        // say that they are pipes at all.
        WaveguidePipe m_runnerWave, m_primaryWave;
        bool m_wavedRunner = false, m_wavedPrimary = false;
        // Between beginFlow and endFlow: the cylinder's volume, and the flows through the valves when they
        // are not piped.
        double m_pendingVolume = 0.0, m_pendingIntakeFlow = 0.0, m_pendingExhaustFlow = 0.0;
        double m_exhaustRunnerLength = 0.0;
        double m_intakeRunnerLength = 0.0;
        double m_exhaustRunnerDiameter = 0.0;
        int m_exhaustHeatStep = 0;
        double m_exhaustHeatFlow = 0.0;
        FlameEvent m_flameEvent;
        bool m_lit;

        FrictionModelParams m_frictionModel;

        double m_peakTemperature;
        double m_nBurntFuel;

    protected:
        double calculateFrictionForce(double v) const;
        void updateCycleStates();

        double m_intakeFlowRate;
        double m_exhaustFlowRate;

        double m_manifoldToRunnerFlowRate;
        double m_primaryToCollectorFlowRate;
        double m_cylinderCrossSectionSurfaceArea;
        double m_cylinderWidthApproximation;

        double m_lastTimestepTotalExhaustFlow;
        double m_lastTimestepTotalIntakeFlow;
        double m_exhaustFlow;
        double m_lastTimestepCollectorFlow;

        double m_crankcasePressure;

        double *m_pressure;
        double *m_pistonSpeed;
        // Sum of m_pistonSpeed, kept up to date so the mean costs nothing.
        double m_pistonSpeedSum = 0.0;

        // Draws the cycle-to-cycle variation in turbulence; seeded per chamber.
        std::mt19937 m_random;
        std::normal_distribution<double> m_normal{0.0, 1.0};
        std::uniform_real_distribution<double> m_uniform{0.0, 1.0};
        static constexpr int StateSamples = 256;

        bool m_litLastFrame;

        Piston *m_piston;
        CylinderHead *m_head;
        Engine *m_engine;
        Fuel *m_fuel;
};

#endif /* ATG_ENGINE_SIM_COMBUSTION_CHAMBER_H */
