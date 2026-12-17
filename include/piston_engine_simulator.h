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

        virtual int fluidStepCount() const override { return m_fluidSimulationSteps; }
        virtual void beginFluidStep(int i) override;
        virtual void endFluidStep(int i) override;

    protected:
        virtual void beginStep_() override;
        virtual void collectPipes() override;
        virtual void endStep_() override;

    protected:
        void placeAndInitialize();
        void placeCylinder(int i);
        
    protected:
        virtual void writeToSynthesizer() override;
        // A piston engine's intake sound starts at its valves: up the runners, through the plenum, then
        // the tube, airbox and snorkel. A valve is mostly shut, so the runner's end reflects.
        virtual std::vector<DuctFilter::Section> intakeSoundSections(int intake) const override;
        virtual double intakeSoundSourceReflection() const override { return 0.7; }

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

        // Moles drawn into each intake over the last time step, the intake sound's source.
        std::vector<double> m_intakeStepFlow;
        // Two-pole low-pass state for the flow waves into each exhaust (per cylinder) and intake.
        std::vector<double> m_waveFilter;
        std::vector<double> m_intakeWaveFilter;
        std::vector<double> m_mechanicalFilter;
        // Mach number of the gas leaving each exhaust's tailpipe, smoothed over a few cycles' worth.
        std::vector<double> m_outletMach;
        // The mass flow out of each simulated tailpipe over the last step (kg/s).
        std::vector<double> m_radiatedFlow;
        // The same for each simulated intake's mouth.
        std::vector<double> m_mouthFlow;

        // Per cylinder, for the mechanical noise: valve lifts, chamber pressure and its rate of change,
        // and chamber volume, as they were the step before.
        struct MechanicalState {
            double intakeLift = 0;
            double exhaustLift = 0;
            double pressure = 0;
            double pressureRate = 0;
            double volume = 0;
            double volumeRate = 0;
        };
        std::vector<MechanicalState> m_mechanical;

        // The simulation frequency the exhaust delays were set up for.
        int m_delayFilterFrequency;
        void initializeDelayFilters();
        void writeMechanicalNoise(int channel, double attenuation);
        double smoothWave(double *state, double wave) const;
        double contact(double *state, double force, double frequency) const;

        // Of the simulation frequency; see smoothWave.
        static constexpr double WaveCutoffShare = 0.125;
        // How long metal parts stay in contact when they strike, as the highest frequency the blow
        // carries, in Hz: a cast block struck through the crank and pistons, and valves on their seats.
        static constexpr double BlockContact = 800.0;

        int m_fluidSimulationSteps;
};

#endif /* ATG_ENGINE_SIM_PISTON_ENGINE_SIMULATOR_H */
