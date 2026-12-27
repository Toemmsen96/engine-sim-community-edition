#ifndef ATG_ENGINE_SIM_ENGINE_H
#define ATG_ENGINE_SIM_ENGINE_H

#include "part.h"

#include "piston.h"
#include "connecting_rod.h"
#include "crankshaft.h"
#include "cylinder_bank.h"
#include "cylinder_head.h"
#include "exhaust_system.h"
#include "ignition_module.h"
#include "intake.h"
#include "supercharger.h"
#include "turbocharger.h"
#include "combustion_chamber.h"
#include "units.h"
#include "throttle.h"
#include "pipe_model.h"
#include "mechanical_parts.h"

#include <string>
#include <vector>

class Simulator;
class Vehicle;
class Transmission;
class Engine : public Part {
    public:
        struct Parameters {
            int cylinderBanks;
            int cylinderCount;
            int crankshaftCount;
            int exhaustSystemCount;
            int intakeCount;

            std::string name;

            double starterTorque = units::torque(90.0, units::ft_lb);
            double starterSpeed = units::rpm(200);
            double redline = units::rpm(6500);
            double dynoMinSpeed = units::rpm(1000);
            double dynoMaxSpeed = units::rpm(6500);
            double dynoHoldStep = units::rpm(100);

            Throttle *throttle;

            double initialSimulationFrequency;
            double initialHighFrequencyGain;
            double initialNoise;
            double initialJitter;

            // Heat lost to the cylinder walls: a multiplier on Woschni's correlation, or 0 for
            // the original fixed coefficient of 100 W/m^2K.
            double cylinderHeatTransfer = 0.0;
            double cylinderWallTemperature = 363.15;
            // Heat lost to the exhaust runner and pipe walls: a multiplier on turbulent pipe
            // flow (Dittus-Boelter), or 0 for none.
            double exhaustHeatTransfer = 0.0;
            double exhaustWallTemperature = 700.0;
            // How much the turbulence at the spark plug, and so how fast each cycle burns, varies
            // from one cycle to the next: the standard deviation of its logarithm. Real engines
            // vary by roughly 0.1. 0 makes every cycle the same.
            double combustionVariation = 0.0;
            // Loudness of the engine's mechanical noise (combustion knock through the block, piston
            // slap, valves and injectors), heard from the engine bay. 0 for none.
            double mechanicalVolume = 0.0;
            // The parts that make it.
            MechanicalParts mechanics;
            // How the pipes carry the gas and the sound: "euler", "waveguide" or "lumped" (PipeModel).
            std::string pipeModel = "euler";
        };

    public:
        Engine();
        virtual ~Engine();

        void initialize(const Parameters &params);
        virtual void destroy();

        std::string getName() const { return m_name; }

        virtual Crankshaft *getOutputCrankshaft() const;
        virtual void setSpeedControl(double s);
        virtual double getSpeedControl();
        // The control that lets this much air past the throttles into an engine that runs slowly (mol/s).
        double speedControlForAir(double air) const;
        virtual void setThrottle(double throttle);
        virtual double getThrottle() const;
        virtual double getThrottlePlateAngle() const;
        virtual void calculateDisplacement();
        double getDisplacement() const { return m_displacement; }
        virtual double getIntakeFlowRate() const;
        virtual void update(double dt);

        virtual double getManifoldPressure() const;
        virtual double getIntakeAfr() const;
        virtual double getExhaustO2() const;
        virtual double getRpm() const;
        virtual double getSpeed() const;
        virtual bool isSpinningCw() const;

        virtual void resetFuelConsumption();
        virtual double getTotalFuelMassConsumed() const;
        double getTotalVolumeFuelConsumed() const;

        inline double getStarterTorque() const { return m_starterTorque; }
        inline double getStarterSpeed() const { return m_starterSpeed; }
        inline double getRedline() const { return m_redline; }
        inline double getDynoMinSpeed() const { return m_dynoMinSpeed; }
        inline double getDynoMaxSpeed() const { return m_dynoMaxSpeed; }
        inline double getDynoHoldStep() const { return m_dynoHoldStep; }

        int getCylinderBankCount() const { return m_cylinderBankCount; }
        int getCylinderCount() const { return m_cylinderCount; }
        int getCrankshaftCount() const { return m_crankshaftCount; }
        int getExhaustSystemCount() const { return m_exhaustSystemCount; }
        int getIntakeCount() const { return m_intakeCount; }
        int getMaxDepth() const;

        Crankshaft *getCrankshaft(int i) const { return &m_crankshafts[i]; }
        CylinderBank *getCylinderBank(int i) const { return &m_cylinderBanks[i]; }
        CylinderHead *getHead(int i) const { return &m_heads[i]; }
        Piston *getPiston(int i) const { return &m_pistons[i]; }
        ConnectingRod *getConnectingRod(int i) const { return &m_connectingRods[i]; }
        IgnitionModule *getIgnitionModule() { return &m_ignitionModule; }
        ExhaustSystem *getExhaustSystem(int i) const { return &m_exhaustSystems[i]; }
        Intake *getIntake(int i) const { return &m_intakes[i]; }
        CombustionChamber *getChamber(int i) const { return &m_combustionChambers[i]; }
        Fuel *getFuel() { return &m_fuel; }

        double getSimulationFrequency() const { return m_initialSimulationFrequency; }
        double getInitialHighFrequencyGain() const { return m_initialHighFrequencyGain; }
        double getInitialNoise() const { return m_initialNoise; }
        double getInitialJitter() const { return m_initialJitter; }
        double getCylinderHeatTransfer() const { return m_cylinderHeatTransfer; }
        double getCylinderWallTemperature() const { return m_cylinderWallTemperature; }
        double getExhaustHeatTransfer() const { return m_exhaustHeatTransfer; }
        double getExhaustWallTemperature() const { return m_exhaustWallTemperature; }
        double getCombustionVariation() const { return m_combustionVariation; }
        double getMechanicalVolume() const { return m_mechanicalVolume; }
        const MechanicalParts &getMechanics() const { return m_mechanics; }
        PipeModel getPipeModel() const { return m_pipeModel; }
        // The script's name for a pipe model that isn't one, or empty: then the engine takes the default.
        const std::string &getUnknownPipeModel() const { return m_unknownPipeModel; }
        // Sets up the pipes of the exhausts, intakes and cylinders again for this model. Only before
        // createSimulator().
        void setPipeModel(PipeModel model);
        // The part of that for what stands in place of cylinders.
        virtual void initializeRunnerPipes() {}

        // A turbocharger between an exhaust and an intake of the engine. Several may share either.
        void addTurbocharger(
            const Turbocharger::Parameters &params, const Intake::Charge &charge, int intake, int exhaust);
        int getTurbochargerCount() const { return static_cast<int>(m_turbochargers.size()); }
        Turbocharger &getTurbocharger(int i) { return m_turbochargers[i].turbocharger; }
        const Intake &getTurbochargerIntake(int i) const { return m_intakes[m_turbochargers[i].intake]; }
        // A supercharger before the throttle of an intake, driven by the crank.
        void addSupercharger(const Supercharger::Parameters &params, const Intake::Charge &charge, int intake);
        // Moves the gas through all of both kinds.
        void stepCompressors(double dt);
        // What their hoses radiate, and what the superchargers take from the crank (N m), both on average since the
        // last call.
        double takeCompressorSound();
        double takeSuperchargerTorque();

        // In place of the script's simulation_frequency, and the gas's steps within each step (0: the
        // simulator's own). Only before createSimulator(): the pipes step at their product.
        void setSimulationFrequency(double frequency) { m_initialSimulationFrequency = frequency; }
        void setFluidSteps(int steps) { m_fluidSteps = steps; }
        int getFluidSteps() const { return m_fluidSteps; }

        virtual Simulator *createSimulator(Vehicle *vehicle, Transmission *transmission);

    protected:
        std::string m_name;

        Crankshaft *m_crankshafts;
        int m_crankshaftCount;

        CylinderBank *m_cylinderBanks;
        CylinderHead *m_heads;
        int m_cylinderBankCount;

        Piston *m_pistons;
        ConnectingRod *m_connectingRods;
        CombustionChamber *m_combustionChambers;
        int m_cylinderCount;

        double m_starterTorque;
        double m_starterSpeed;
        double m_redline;
        double m_dynoMinSpeed;
        double m_dynoMaxSpeed;
        double m_dynoHoldStep;

        double m_initialSimulationFrequency;
        double m_initialHighFrequencyGain;
        double m_initialNoise;
        double m_initialJitter;
        double m_cylinderHeatTransfer;
        double m_cylinderWallTemperature;
        double m_exhaustHeatTransfer;
        double m_exhaustWallTemperature;
        double m_combustionVariation;
        double m_mechanicalVolume;
        MechanicalParts m_mechanics;
        PipeModel m_pipeModel = PipeModel::Euler;
        int m_fluidSteps = 0;
        std::string m_unknownPipeModel;

        struct FittedTurbocharger {
            Turbocharger turbocharger;
            int intake = 0, exhaust = 0;
        };
        std::vector<FittedTurbocharger> m_turbochargers;
        struct FittedSupercharger {
            Supercharger supercharger;
            int intake = 0;
        };
        std::vector<FittedSupercharger> m_superchargers;
        double m_superchargerTorque = 0;
        int m_superchargerSteps = 0;

        ExhaustSystem *m_exhaustSystems;
        int m_exhaustSystemCount;

        Intake *m_intakes;
        int m_intakeCount;

        IgnitionModule m_ignitionModule;
        Fuel m_fuel;

        Throttle *m_throttle;

        double m_throttleValue;
        double m_displacement;
};

#endif /* ATG_ENGINE_SIM_ENGINE_H */
