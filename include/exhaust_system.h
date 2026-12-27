#ifndef ATG_ENGINE_SIM_EXHAUST_SYSTEM_H
#define ATG_ENGINE_SIM_EXHAUST_SYSTEM_H

#include "part.h"

#include "gas_system.h"
#include "impulse_response.h"
#include "duct_filter.h"
#include "gas_pipe.h"
#include "waveguide_pipe.h"
#include "pipe_model.h"

#include <vector>

class Engine;

class ExhaustSystem : public Part {
    friend class Engine;

    public:
        // In meters. Longer ones, which only a wrong unit gives, are left without gas in them, and the loader refuses the
        // engine: they would take all the memory there is.
        static constexpr double LongestPipe = 100.0;

        struct Parameters {
            double length;
            double collectorCrossSectionArea;
            double outletFlowRate;
            double primaryTubeLength;
            double primaryFlowRate;
            double velocityDecay;
            double audioVolume;
            ImpulseResponse *impulseResponse;

            // The pipes and silencers after the collector (m). With a muffler the gas is simulated flowing
            // through them (GasPipe), and the sound is what leaves the tailpipe; without one the collector
            // opens straight to the air through outletFlowRate, and the sound is made as before.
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
            // How much strong pulses steepen on their way: 1 as the theory gives, 0 for none.
            double nonlinearity = 0.25;
        };

    public:
        ExhaustSystem();
        virtual ~ExhaustSystem();

        void initialize(const Parameters &params);
        // Sets up the collector and the pipes again for the engine's pipe model (Engine::setPipeModel).
        void initializePipes() { initialize(m_parameters); }
        virtual void destroy();

        void process(double dt);
        // process() in two parts, around the step of the pipe (GasPipe::run) when it is piped.
        void beginProcess(double dt);
        void endProcess(double dt);
        void processCollectorWalls(double dt);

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
        inline double getNonlinearity() const { return m_nonlinearity; }

        // Sets the speed of sound in the pipes from the temperature of the gas leaving the collector (K): it
        // falls along the pipes as the gas cools. Hot gas at full load raises the pipes' resonances by a
        // fifth or more over a cool idle.
        void setGasTemperature(double temperature);

        inline GasSystem *getSystem() { return &m_system; }

        // Puts a turbine between the collector and the pipes, which then start from what lies behind it. The engine's
        // turbochargers move the gas there.
        void setTurbine();
        bool hasTurbine() const { return m_hasTurbine; }
        GasSystem *getTurbineOutlet() { return &m_turbineOutlet; }

        // Whether the script gives pipes after the collector (a muffler and the pipe's diameter).
        inline bool hasPipes() const { return !m_mufflerSections.empty(); }
        // How they carry the gas: the engine's pipe model where there are pipes, else Lumped.
        inline PipeModel getPipeModel() const { return m_pipeModel; }
        // Whether the gas flows on through simulated pipes after the collector (GasPipe, the Euler model).
        inline bool isPiped() const { return m_piped; }
        // Whether it flows on through pipes of either model, whose sound leaves the tailpipe.
        inline bool simulatesPipes() const { return m_pipeModel != PipeModel::Lumped; }
        inline WaveguidePipe &getWaveguide() { return m_wave; }
        inline const GasPipe &getPipe() const { return m_pipe; }
        inline GasPipe &getPipe() { return m_pipe; }
        // The outside air pushed away by the tailpipe since the last call (kg; see GasPipe::endDisplaced).
        double takeRadiatedMass();

    protected:
        GasSystem m_atmosphere;
        GasSystem m_system;
        GasSystem m_turbineOutlet;
        bool m_hasTurbine = false;
        double m_nonlinearity = 0.25;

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

        Parameters m_parameters;
        PipeModel m_pipeModel = PipeModel::Lumped;
        GasPipe m_pipe;
        bool m_piped = false;
        WaveguidePipe m_wave;
        double m_radiatedMass = 0.0;
};

#endif /* ATG_ENGINE_SIM_EXHAUST_SYSTEM_H */
