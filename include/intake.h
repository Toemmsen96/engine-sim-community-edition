#ifndef ATG_ENGINE_SIM_INTAKE_H
#define ATG_ENGINE_SIM_INTAKE_H

#include "part.h"

#include "gas_system.h"
#include "gas_pipe.h"
#include "waveguide_pipe.h"
#include "duct_filter.h"
#include "pipe_model.h"

#include <vector>

class Engine;

class Intake : public Part {
    friend class Engine;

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

        // The way of air that a compressor has pushed: what lies between it and the throttle, with the intercooler.
        struct Charge {
            double volume = 0.008;          // m^3
            double intercooler = 0.7;       // the share of the compressor's heat that it takes away
            // A valve that lets the air out when the throttle shuts on it: its area (m^2, 0 for none), how much more
            // than the plenum's pressure opens it (Pa), and whether the air goes back to before the compressor.
            double blowOffArea = 3.0e-4;
            double blowOffPressure = 4.0e4;
            // How much more than that opens it all the way: a blow-off valve snaps open, a bypass follows the plenum.
            double blowOffSpan = 0;
            bool blowOffToInlet = true;
        };

    public:
        Intake();
        virtual ~Intake();

        void initialize(Parameters &params);
        // Sets up the ducts again for the engine's pipe model (Engine::setPipeModel).
        void initializePipes() { initialize(m_parameters); }
        virtual void destroy();

        // Puts compressors before the throttle: the ducts then end at m_inlet, and the throttle takes its air from
        // m_charge. The engine's turbochargers move it from the one to the other.
        void setCharge(const Charge &charge);
        // The space before the compressor (m^3), small so that sound gets past it into the tube.
        void setInletVolume(double volume) { m_inletVolume = volume; }
        bool isCharged() const { return m_isCharged; }
        const Charge &getCharge() const { return m_chargeParameters; }
        // What the air takes along where it is pushed into m_charge.
        GasSystem::Mix mainMix() const;
        double getBlowOff() const { return m_blowOff; }

        void process(double dt);
        // process() in two parts, around the step of the pipe (GasPipe::run) when it is piped.
        void beginProcess(double dt);
        void endProcess(double dt);

        inline double getRunnerFlowRate() const { return m_runnerFlowRate; }
        double getInputFlowK() const { return m_inputFlowK; }
        double getIdleFlowK() const { return m_idleFlowK; }
        double getIdleThrottlePlatePosition() const { return m_idleThrottlePlatePosition; }
        inline double getThrottlePlatePosition() const { return m_idleThrottlePlatePosition * m_throttle; }
        inline double getRunnerLength() const { return m_runnerLength; }
        inline double getPlenumCrossSectionArea() const { return m_crossSectionArea; }
        inline double getVelocityDecay() const { return m_velocityDecay; }
        inline double getAudioVolume() const { return m_audioVolume; }
        inline const std::vector<DuctFilter::Section> &getAirboxSections() const { return m_airboxSections; }

        // Whether the script gives the ducts from the throttle to the air (an intake tube).
        inline bool hasPipes() const { return m_hasPipes; }
        // How they carry the air: the engine's pipe model where there are ducts, else Lumped.
        inline PipeModel getPipeModel() const { return m_pipeModel; }
        // Whether the air flows through simulated ducts (GasPipe, the Euler model) from the snorkel's mouth to
        // the throttle.
        inline bool isPiped() const { return m_piped; }
        // Whether the air flows through ducts of either model, whose sound leaves the mouth.
        inline bool simulatesPipes() const { return m_pipeModel != PipeModel::Lumped; }
        inline WaveguidePipe &getWaveguide() { return m_wave; }
        inline const GasPipe &getPipe() const { return m_pipe; }
        inline GasPipe &getPipe() { return m_pipe; }
        // The outside air pushed away through the mouth since the last call (kg, drawn in is negative; see
        // GasPipe::endDisplaced).
        double takeMouthMass();

        GasSystem m_system;
        GasSystem m_inlet, m_charge;
        double m_throttle;

        double m_flow;
        double m_flowRate;
        double m_totalFuelInjected;

    protected:
        // The end of process(), after the gas has moved, with the moles the idle circuit let through.
        void finishProcess(double dt, double idleCircuitFlow);

        void resetCharge();
        void processCharge(double dt);

        bool m_isCharged = false;
        Charge m_chargeParameters;
        double m_inletVolume = 1.5e-4;
        double m_blowOff = 0;      // how far the valve is open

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

        Engine *m_engine = nullptr;
        Parameters m_parameters;
        PipeModel m_pipeModel = PipeModel::Lumped;
        bool m_hasPipes = false;
        GasPipe m_pipe;
        bool m_piped = false;
        WaveguidePipe m_wave;
        double m_mouthMass = 0.0;
        // Between beginProcess and endProcess: the throttle's and the idle circuit's flow constants, and the
        // fuel in each of their mixes.
        double m_pendingMain = 0.0, m_pendingIdle = 0.0;
        double m_pendingMainFuel = 0.0, m_pendingIdleFuel = 0.0;

        GasSystem m_atmosphere;
};

#endif /* ATG_ENGINE_SIM_INTAKE_H */
