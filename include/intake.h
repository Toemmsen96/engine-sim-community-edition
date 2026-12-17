#ifndef ATG_ENGINE_SIM_INTAKE_H
#define ATG_ENGINE_SIM_INTAKE_H

#include "part.h"

#include "gas_system.h"
#include "gas_pipe.h"
#include "duct_filter.h"

#include <vector>

class Intake : public Part {
    public:
        struct Parameters {
            // Plenum volume
            double volume;

            // Plenum dimensions
            double CrossSectionArea;

            // Input flow constant
            double InputFlowK;

            // Idle-circuit flow constant
            double IdleFlowK;

            // Flow rate from plenum to runner
            double RunnerFlowRate;

            // Molecular air fuel ratio (defaults to ideal for octane)
            double MolecularAfr = (25.0 / 2.0);

            // Throttle plate position at idle
            double IdleThrottlePlatePosition = 0.975;

            // Runner volume
            double RunnerLength = units::distance(4.0, units::inch);

            // Velocity decay factor
            double VelocityDecay = 0.5;

            // Loudness of the intake's own sound, 0 for none, and the ducts it passes through to the air
            // (m): a tube from the throttle to the airbox, the airbox with its filter, and the snorkel.
            double AudioVolume = 0.0;
            double TubeLength = 0.4;
            double TubeDiameter = 0.07;
            double AirboxLength = 0.3;
            double AirboxDiameter = 0.2;
            double AirboxAbsorption = 0.3;
            double SnorkelLength = 0.2;
            double SnorkelDiameter = 0.06;
        };

    public:
        Intake();
        virtual ~Intake();

        void initialize(Parameters &params);
        virtual void destroy();

        void process(double dt);
        // process() in two parts, around the step of the pipe (GasPipe::run) when it is piped.
        void beginProcess(double dt);
        void endProcess(double dt);

        inline double getRunnerFlowRate() const { return m_runnerFlowRate; }
        inline double getThrottlePlatePosition() const { return m_idleThrottlePlatePosition * m_throttle; }
        inline double getRunnerLength() const { return m_runnerLength; }
        inline double getPlenumCrossSectionArea() const { return m_crossSectionArea; }
        inline double getVelocityDecay() const { return m_velocityDecay; }
        inline double getAudioVolume() const { return m_audioVolume; }
        inline const std::vector<DuctFilter::Section> &getAirboxSections() const { return m_airboxSections; }

        // Whether the air flows through simulated ducts (GasPipe) from the snorkel's mouth to the throttle.
        inline bool isPiped() const { return m_piped; }
        inline const GasPipe &getPipe() const { return m_pipe; }
        inline GasPipe &getPipe() { return m_pipe; }
        // The outside air pushed away through the mouth since the last call (kg, drawn in is negative; see
        // GasPipe::endDisplaced).
        double takeMouthMass();

        GasSystem m_system;
        double m_throttle;

        double m_flow;
        double m_flowRate;
        double m_totalFuelInjected;

    protected:
        // The end of process(), after the gas has moved, with the moles the idle circuit let through.
        void finishProcess(double dt, double idleCircuitFlow);

        double m_crossSectionArea;
        double m_inputFlowK;
        double m_idleFlowK;
        double m_runnerFlowRate;
        double m_molecularAfr;
        double m_idleThrottlePlatePosition;
        double m_runnerLength;
        double m_velocityDecay;
        double m_audioVolume;
        std::vector<DuctFilter::Section> m_airboxSections;

        GasPipe m_pipe;
        bool m_piped = false;
        double m_mouthMass = 0.0;
        // Between beginProcess and endProcess: the throttle's and the idle circuit's flow constants, and the
        // fuel in each of their mixes.
        double m_pendingMain = 0.0, m_pendingIdle = 0.0;
        double m_pendingMainFuel = 0.0, m_pendingIdleFuel = 0.0;

        GasSystem m_atmosphere;
};

#endif /* ATG_ENGINE_SIM_INTAKE_H */
