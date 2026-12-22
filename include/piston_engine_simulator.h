#ifndef ATG_ENGINE_SIM_PISTON_ENGINE_SIMULATOR_H
#define ATG_ENGINE_SIM_PISTON_ENGINE_SIMULATOR_H

#include "simulator.h"

#include "engine.h"
#include "transmission.h"
#include "combustion_chamber.h"
#include "vehicle.h"
#include "synthesizer.h"
#include "dynamometer.h"
#include "starter_motor.h"
#include "derivative_filter.h"
#include "vehicle_drag_constraint.h"

#include <vector>
#include "delay_filter.h"

#include "scs.h"

#include <chrono>

class PistonEngineSimulator : public Simulator {
    public:
        PistonEngineSimulator();
        virtual ~PistonEngineSimulator() override;

        void loadSimulation(Engine *engine, Vehicle *vehicle, Transmission *transmission);

        virtual double getTotalExhaustFlow() const;
        void endFrame();
        virtual void destroy() override;

        void setFluidSimulationSteps(int steps) { m_fluidSimulationSteps = steps; }
        int getFluidSimulationSteps() const { return m_fluidSimulationSteps; }
        int getFluidSimulationFrequency() const { return m_fluidSimulationSteps * getSimulationFrequency(); }

        virtual double getAverageOutputSignal() const override;

        DerivativeFilter m_derivativeFilter;

    protected:
        virtual void simulateStep_() override;

    protected:
        void placeAndInitialize();
        void placeCylinder(int i);
        
    protected:
        virtual void writeToSynthesizer() override;

    protected:
        DelayFilter *m_delayFilters;

        atg_scs::FixedPositionConstraint *m_crankConstraints;
        atg_scs::ClutchConstraint *m_crankshaftLinks;
        atg_scs::RotationFrictionConstraint *m_crankshaftFrictionConstraints;
        atg_scs::LineConstraint *m_cylinderWallConstraints;
        atg_scs::LinkConstraint *m_linkConstraints;
        atg_scs::RigidBody m_vehicleMass;
        VehicleDragConstraint m_vehicleDrag;

        std::chrono::steady_clock::time_point m_simulationStart;
        std::chrono::steady_clock::time_point m_simulationEnd;

        Engine *m_engine;
        Transmission *m_transmission;
        Vehicle *m_vehicle;

        double *m_exhaustFlowStagingBuffer;

        // The engine's own, as lists for chamber_flow.
        std::vector<CombustionChamber *> m_chambers;
        std::vector<ExhaustSystem *> m_exhaustSystems;
        std::vector<Intake *> m_intakes;

        // Moles drawn into each intake over the last time step, the intake sound's source.
        std::vector<double> m_intakeStepFlow;
        // Two one-pole low-pass stages per cylinder that shape its turbulence noise.
        std::vector<double> m_turbulenceFilter;
        // Two low-pass stages and a high-pass per cylinder that shape the jet through its exhaust valve.
        std::vector<double> m_valveJetFilter;
        // Two-pole low-pass state for the flow waves into each exhaust (per cylinder) and intake.
        std::vector<double> m_waveFilter;
        std::vector<double> m_intakeWaveFilter;
        // Two one-pole low-pass stages and a one-pole high-pass per cylinder that shape the rush of air
        // past its intake valves.
        std::vector<double> m_portNoiseFilter;
        std::vector<double> m_mechanicalFilter;
        // Mach number of the gas leaving each exhaust's tailpipe, smoothed over a few cycles' worth.
        std::vector<double> m_outletMach;

        // Per cylinder, for the mechanical noise: valve lifts, chamber pressure and its rate of change,
        // and chamber volume, as they were the step before.
        struct MechanicalState {
            double intakeLift = 0;
            double exhaustLift = 0;
            double pressure = 0;
            double pressureRate = 0;
            double volume = 0;
            double volumeRate = 0;
            // How hard this cylinder's intake and exhaust valves seat compared with the others: their
            // lash and springs are never quite the same, which a real engine's ticking shows as an
            // uneven beat.
            double intakeLash = 1;
            double exhaustLash = 1;
            // The same for how hard its combustion and piston knock the block: bores, pistons and
            // their clearances differ a little too.
            double knock = 1;
        };
        std::vector<MechanicalState> m_mechanical;

        // The simulation frequency the exhaust delays were set up for.
        int m_delayFilterFrequency;
        void initializeDelayFilters();
        void writeMechanicalNoise(int channel, double attenuation);
        double smoothWave(double *state, double wave) const;
        static double contact(double *state, double force, double alpha);

        // Coefficients of the one-pole low-passes whose cutoffs are fixed, for the time step they were
        // worked out for.
        struct LowPasses {
            double timestep = 0;
            double wave = 0;
            double block = 0;
            double valvetrain = 0;
            double rustle = 0;
            double outletMach = 0;
        };
        LowPasses m_lowPasses;
        void updateLowPasses();

        // Hz; see smoothWave.
        static constexpr double WaveCutoff = 2500.0;
        // How long metal parts stay in contact when they strike, as the highest frequency the blow
        // carries, in Hz: a cast block struck through the crank and pistons, and valves on their seats.
        static constexpr double BlockContact = 800.0;
        // A valve seats in a few hundredths of a millisecond, steel on hardened steel.
        static constexpr double ValvetrainContact = 4000.0;
        // The cams sliding on their followers and the chain on its sprockets: a rustle that is there as
        // long as the valves are open, and the highest of the engine's sounds.
        static constexpr double ValvetrainRustle = 6000.0;
        static constexpr double RustleLevel = 2.0;
        // How loud the jet through an exhaust valve is, as a share of its dynamic pressure, times flow_noise.
        static constexpr double ValveJetLevel = 3.0;

        int m_fluidSimulationSteps;
};

#endif /* ATG_ENGINE_SIM_PISTON_ENGINE_SIMULATOR_H */
