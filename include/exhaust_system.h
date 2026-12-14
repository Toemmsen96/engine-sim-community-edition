#ifndef ATG_ENGINE_SIM_EXHAUST_SYSTEM_H
#define ATG_ENGINE_SIM_EXHAUST_SYSTEM_H

#include "part.h"

#include "gas_system.h"
#include "impulse_response.h"
#include "duct_filter.h"

#include <vector>

class Engine;

class ExhaustSystem : public Part {
    friend class Engine;

    public:
        struct Parameters {
            double length;
            double collectorCrossSectionArea;
            double outletFlowRate;
            double primaryTubeLength;
            double primaryFlowRate;
            double velocityDecay;
            double audioVolume;
            ImpulseResponse *impulseResponse;

            // The pipes and silencers after the collector, for the sound only (m). With a muffler the sound
            // is simulated travelling through them; without one it is made as before.
            double pipeDiameter = 0.0;
            double frontPipeLength = 1.0;
            double catalystLength = 0.0;
            double catalystDiameter = 0.0;
            double resonatorLength = 0.0;
            double resonatorDiameter = 0.0;
            double midPipeLength = 1.0;
            double mufflerLength = 0.0;
            double mufflerDiameter = 0.0;
            double mufflerAbsorption = 0.5;
            double tailpipeLength = 0.5;
            // The rush of the gas leaving the tailpipe: 1 for a typical amount, 0 for none.
            double jetNoise = 1.0;
            // How much strong pulses steepen on their way: 1 as the theory gives, 0 for none.
            double nonlinearity = 0.25;
            // How loud the silencer's shell rings: 1 for a typical amount, 0 for none.
            double shellVolume = 1.0;
        };

    public:
        ExhaustSystem();
        virtual ~ExhaustSystem();

        void initialize(const Parameters &params);
        virtual void destroy();

        void process(double dt);

        inline int getIndex() const { return m_index; }
        inline double getLength() const { return m_length; }
        inline double getFlow() const { return m_flow; }
        inline double getAudioVolume() const { return m_audioVolume; }
        inline double getPrimaryFlowRate() const { return m_primaryFlowRate; }
        inline double getCollectorCrossSectionArea() const { return m_collectorCrossSectionArea; }
        inline double getPrimaryTubeLength() const { return m_primaryTubeLength; }
        inline double getVelocityDecay() const { return m_velocityDecay; }
        inline ImpulseResponse *getImpulseResponse() const { return m_impulseResponse; }
        // The pipes and silencers the sound passes through, from the collector on; empty for none.
        inline const std::vector<DuctFilter::Section> &getMufflerSections() const { return m_mufflerSections; }
        inline double getPipeArea() const { return m_pipeArea; }
        inline double getJetNoise() const { return m_jetNoise; }
        inline double getNonlinearity() const { return m_nonlinearity; }
        inline double getShellVolume() const { return m_shellVolume; }

        // Sets the speed of sound in the pipes from the temperature of the gas leaving the collector (K): it
        // falls along the pipes as the gas cools. Hot gas at full load raises the pipes' resonances by a
        // fifth or more over a cool idle.
        void setGasTemperature(double temperature);

        inline GasSystem *getSystem() { return &m_system; }

    protected:
        GasSystem m_atmosphere;
        GasSystem m_system;
        double m_jetNoise = 1.0;
        double m_nonlinearity = 0.25;
        double m_shellVolume = 1.0;

        ImpulseResponse *m_impulseResponse;
        std::vector<DuctFilter::Section> m_mufflerSections;
        double m_pipeArea;

        double m_length;
        double m_primaryTubeLength;
        double m_collectorCrossSectionArea;
        double m_primaryFlowRate;
        double m_outletFlowRate;
        double m_audioVolume;
        double m_velocityDecay;
        int m_index;
        Engine *m_engine = nullptr;
        double m_collectorDiameter = 0.0;
        int m_heatStep = 0;
        double m_heatFlow = 0.0;

        double m_flow;
};

#endif /* ATG_ENGINE_SIM_EXHAUST_SYSTEM_H */
