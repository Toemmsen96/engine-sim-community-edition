#ifndef ATG_ENGINE_SIM_INTAKE_H
#define ATG_ENGINE_SIM_INTAKE_H

#include "part.h"

#include "gas_system.h"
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
            // The hiss of air jetting past a part-open throttle plate, as a share of the jet's
            // momentum. 0 for none.
            double ThrottleNoise = 0.0;
            double PortNoise = 0.0;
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

        inline double getRunnerFlowRate() const { return m_runnerFlowRate; }
        inline double getThrottlePlatePosition() const { return m_idleThrottlePlatePosition * m_throttle; }
        inline double getRunnerLength() const { return m_runnerLength; }
        inline double getPlenumCrossSectionArea() const { return m_crossSectionArea; }
        inline double getVelocityDecay() const { return m_velocityDecay; }
        inline double getAudioVolume() const { return m_audioVolume; }
        inline double getThrottleNoise() const { return m_throttleNoise; }
        inline double getPortNoise() const { return m_portNoise; }
        inline const std::vector<DuctFilter::Section> &getAirboxSections() const { return m_airboxSections; }

        GasSystem m_system;
        double m_throttle;

        double m_flow;
        double m_flowRate;
        double m_totalFuelInjected;

    protected:
        double m_crossSectionArea;
        double m_inputFlowK;
        double m_idleFlowK;
        double m_runnerFlowRate;
        double m_molecularAfr;
        double m_idleThrottlePlatePosition;
        // How far the throttle plate lets the air through, for the plate's position it was worked out for.
        double m_attenuationThrottle = 0.0;
        double m_flowAttenuation = 1.0;
        double m_runnerLength;
        double m_velocityDecay;
        double m_audioVolume;
        double m_throttleNoise;
        double m_portNoise;
        std::vector<DuctFilter::Section> m_airboxSections;

        GasSystem m_atmosphere;
};

#endif /* ATG_ENGINE_SIM_INTAKE_H */
