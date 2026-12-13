#ifndef ATG_ENGINE_SIM_WANKEL_ENGINE_SIMULATOR_H
#define ATG_ENGINE_SIM_WANKEL_ENGINE_SIMULATOR_H

#include "simulator.h"

#include "wankel_engine.h"
#include "wankel_pinion_constraint.h"
#include "delay_filter.h"

#include "scs.h"

#include <vector>

// Simulates a WankelEngine: each rotor rides a journal of the eccentric shaft and is geared to turn
// at a third of its speed. Its sound is made as PistonEngineSimulator makes a piston engine's, with
// the rotors in place of the cylinders.
class WankelEngineSimulator : public Simulator {
    public:
        WankelEngineSimulator();
        virtual ~WankelEngineSimulator() override;

        void loadSimulation(WankelEngine *engine, Vehicle *vehicle, Transmission *transmission);

        virtual double getTotalExhaustFlow() const override;
        virtual void endFrame() override;
        virtual void destroy() override;

        void setFluidSimulationSteps(int steps) { m_fluidSimulationSteps = steps; }
        int getFluidSimulationSteps() const { return m_fluidSimulationSteps; }

        virtual double getAverageOutputSignal() const override;

    protected:
        virtual void simulateStep_() override;
        virtual void writeToSynthesizer() override;

        void placeAndInitialize();
        void initializeDelayFilters();
        void writeMechanicalNoise(int channel, double attenuation);
        double smoothWave(double *state, double wave) const;
        double contact(double *state, double force, double frequency) const;

    protected:
        DelayFilter *m_delayFilters;

        atg_scs::FixedPositionConstraint *m_crankConstraints;
        atg_scs::ClutchConstraint *m_crankshaftLinks;
        atg_scs::RotationFrictionConstraint *m_crankshaftFrictionConstraints;
        atg_scs::LinkConstraint *m_rotorJournalConstraints;
        WankelPinionConstraint *m_pinionConstraints;
        atg_scs::RigidBody m_vehicleMass;
        VehicleDragConstraint m_vehicleDrag;

        WankelEngine *m_engine;
        Transmission *m_transmission;
        Vehicle *m_vehicle;

        double *m_exhaustFlowStagingBuffer;

        // As in PistonEngineSimulator, with one entry per rotor where it has one per cylinder.
        std::vector<double> m_intakeStepFlow;
        std::vector<double> m_turbulenceFilter;
        std::vector<double> m_waveFilter;
        std::vector<double> m_intakeWaveFilter;
        std::vector<double> m_mechanicalFilter;
        std::vector<double> m_outletMach;
        // Each chamber's pressure and its rate of change the step before, three per rotor.
        std::vector<double> m_lastPressure;
        std::vector<double> m_lastPressureRate;

        int m_delayFilterFrequency;
        int m_fluidSimulationSteps;

        static constexpr double WaveCutoff = 2500.0;
        static constexpr double BlockContact = 800.0;
};

#endif /* ATG_ENGINE_SIM_WANKEL_ENGINE_SIMULATOR_H */
