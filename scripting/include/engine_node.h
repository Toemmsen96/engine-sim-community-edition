#ifndef ATG_ENGINE_SIM_ENGINE_NODE_H
#define ATG_ENGINE_SIM_ENGINE_NODE_H

#include "object_reference_node.h"

#include "crankshaft_node.h"
#include "cylinder_bank_node.h"
#include "ignition_module_node.h"
#include "engine_context.h"
#include "fuel_node.h"
#include "throttle_nodes.h"

#include "engine_sim.h"

#include <map>
#include <set>

namespace es_script {

    class EngineNode : public ObjectReferenceNode<EngineNode> {
    public:
        EngineNode() { /* void */ }
        virtual ~EngineNode() { /* void */ }

        struct TurbochargerFitting {
            Turbocharger::Parameters turbocharger;
            Intake::Charge charge;
            IntakeNode *intake = nullptr;
            ExhaustSystemNode *exhaust = nullptr;
        };
        struct SuperchargerFitting {
            Supercharger::Parameters supercharger;
            Intake::Charge charge;
            IntakeNode *intake = nullptr;
        };
        void addSupercharger(const SuperchargerFitting &fitting) { m_superchargers.push_back(fitting); }
        void addTurbocharger(const TurbochargerFitting &fitting) { m_turbochargers.push_back(fitting); }

        virtual Engine *buildEngine() {
            Engine *engine = new Engine;

            int cylinderCount = 0;
            for (const CylinderBankNode *bank : m_cylinderBanks) {
                cylinderCount += bank->getCylinderCount();
            }

            std::set<ExhaustSystemNode *> exhaustSystems;
            std::set<IntakeNode *> intakes;
            for (const CylinderBankNode *bank : m_cylinderBanks) {
                const int n = bank->getCylinderCount();
                for (int i = 0; i < n; ++i) {
                    exhaustSystems.insert(bank->getCylinder(i).exhaust);
                    intakes.insert(bank->getCylinder(i).intake);
                }
            }

            EngineContext context;
            context.setEngine(engine);

            Engine::Parameters parameters = m_parameters;
            parameters.crankshaftCount = (int)m_crankshafts.size();
            parameters.cylinderBanks = (int)m_cylinderBanks.size();
            parameters.cylinderCount = cylinderCount;
            parameters.exhaustSystemCount = (int)exhaustSystems.size();
            parameters.intakeCount = (int)intakes.size();
            parameters.throttle = m_throttle->generate();
            engine->initialize(parameters);

            {
                int i = 0;
                for (ExhaustSystemNode *exhaust : exhaustSystems) {
                    context.addExhaust(
                        exhaust, engine->getExhaustSystem(i++));
                }
            }

            {
                int i = 0;
                for (IntakeNode *intake : intakes) {
                    context.addIntake(
                        intake, engine->getIntake(i++));
                }
            }

            {
                int i = 0;
                for (const CylinderBankNode *bank : m_cylinderBanks) {
                    context.addHead(bank->getCylinderHead(), engine->getHead(i++));
                }
            }

            for (const CylinderBankNode *bank : m_cylinderBanks) {
                const int n = bank->getCylinderCount();
                for (int i = 0; i < n; ++i) {
                    exhaustSystems.insert(bank->getCylinder(i).exhaust);
                    intakes.insert(bank->getCylinder(i).intake);
                }
            }

            for (int i = 0; i < parameters.crankshaftCount; ++i) {
                m_crankshafts[i]->generate(engine->getCrankshaft(i), &context);
            }

            for (int i = 0; i < parameters.cylinderBanks; ++i) {
                m_cylinderBanks[i]->indexSlaveJournals(&context);
            }

            int cylinderIndex = 0;
            for (int i = 0; i < parameters.cylinderBanks; ++i) {
                m_cylinderBanks[i]->generate(
                    i,
                    cylinderIndex,
                    engine->getCylinderBank(i),
                    engine->getCrankshaft(0),
                    engine,
                    &context);
                cylinderIndex += m_cylinderBanks[i]->getCylinderCount();
            }

            for (int i = 0; i < parameters.cylinderBanks; ++i) {
                m_cylinderBanks[i]->connectRodAssemblies(&context);
            }

            m_ignitionModule->generate(engine, engine->getCylinderCount(), &context);
            
            Function *meanPistonSpeedToTurbulence = new Function;
            meanPistonSpeedToTurbulence->initialize(30, 1);
            for (int i = 0; i < 30; ++i) {
                const double s = (double)i;
                meanPistonSpeedToTurbulence->addSample(s, s * 0.5);
            }

            Fuel *fuel = engine->getFuel();
            m_fuel->generate(fuel, &context);

            CombustionChamber::Parameters ccParams;
            ccParams.CrankcasePressure = units::pressure(1.0, units::atm);
            ccParams.Fuel = fuel;
            ccParams.StartingPressure = units::pressure(1.0, units::atm);
            ccParams.StartingTemperature = units::celcius(25.0);
            ccParams.MeanPistonSpeedToTurbulence = meanPistonSpeedToTurbulence;

            for (int i = 0; i < engine->getCylinderCount(); ++i) {
                ccParams.Piston = engine->getPiston(i);
                ccParams.Head = engine->getHead(ccParams.Piston->getCylinderBank()->getIndex());
                engine->getChamber(i)->initialize(ccParams);
            }

            fitCompressors(engine, context);
            return engine;
        }

        void addCrankshaft(CrankshaftNode *crankshaft) {
            m_crankshafts.push_back(crankshaft);
        }

        void addCylinderBank(CylinderBankNode *bank) {
            m_cylinderBanks.push_back(bank);
        }

        int getIgnitionModuleCount() const {
            return m_ignitionModule == nullptr
                ? 0
                : 1;
        }

        void addIgnitionModule(IgnitionModuleNode *ignitionModule) {
            m_ignitionModule = ignitionModule;
        }

    protected:
        // One on an intake or exhaust that no cylinder has is left out: there is no gas for it.
        void fitCompressors(Engine *engine, const EngineContext &context) const {
            for (const SuperchargerFitting &fitting : m_superchargers) {
                const Intake *intake = context.getIntake(fitting.intake);
                for (int i = 0; i < engine->getIntakeCount(); ++i) {
                    if (engine->getIntake(i) == intake) engine->addSupercharger(fitting.supercharger, fitting.charge, i);
                }
            }
            for (const TurbochargerFitting &fitting : m_turbochargers) {
                const Intake *intake = context.getIntake(fitting.intake);
                const ExhaustSystem *exhaust = context.getExhaust(fitting.exhaust);
                int intakeIndex = -1, exhaustIndex = -1;
                for (int i = 0; i < engine->getIntakeCount(); ++i) if (engine->getIntake(i) == intake) intakeIndex = i;
                for (int i = 0; i < engine->getExhaustSystemCount(); ++i) {
                    if (engine->getExhaustSystem(i) == exhaust) exhaustIndex = i;
                }
                if (intakeIndex < 0 || exhaustIndex < 0) continue;
                engine->addTurbocharger(fitting.turbocharger, fitting.charge, intakeIndex, exhaustIndex);
            }
        }

        std::vector<SuperchargerFitting> m_superchargers;
        std::vector<TurbochargerFitting> m_turbochargers;
        virtual void registerInputs() {
            addInput("name", &m_parameters.name);
            addInput("starter_torque", &m_parameters.starterTorque);
            addInput("starter_speed", &m_parameters.starterSpeed);
            addInput("dyno_min_speed", &m_parameters.dynoMinSpeed);
            addInput("dyno_max_speed", &m_parameters.dynoMaxSpeed);
            addInput("dyno_hold_step", &m_parameters.dynoHoldStep);
            addInput("redline", &m_parameters.redline);
            addInput("fuel", &m_fuel, InputTarget::Type::Object);
            addInput("throttle", &m_throttle, InputTarget::Type::Object);
            addInput("simulation_frequency", &m_parameters.initialSimulationFrequency);
            addInput("hf_gain", &m_parameters.initialHighFrequencyGain);
            addInput("jitter", &m_parameters.initialJitter);
            addInput("noise", &m_parameters.initialNoise);
            addInput("cylinder_heat_transfer", &m_parameters.cylinderHeatTransfer);
            addInput("cylinder_wall_temperature", &m_parameters.cylinderWallTemperature);
            addInput("exhaust_heat_transfer", &m_parameters.exhaustHeatTransfer);
            addInput("exhaust_wall_temperature", &m_parameters.exhaustWallTemperature);
            addInput("combustion_variation", &m_parameters.combustionVariation);
            addInput("mechanical_volume", &m_parameters.mechanicalVolume);
            addInput("timing_chain_teeth", &m_parameters.mechanics.timingChainTeeth);
            addInput("accessory_volume", &m_parameters.mechanics.accessoryVolume);
            addInput("pipe_model", &m_parameters.pipeModel);
            registerParts();

            ObjectReferenceNode<EngineNode>::registerInputs();
        }

        // What only an engine with cylinders has.
        virtual void registerParts() {
            addInput("timing_chain_rollers", &m_parameters.mechanics.timingChainRollers);
            addInput("timing_gear_teeth", &m_parameters.mechanics.timingGearTeeth);
            addInput("valve_lash", &m_parameters.mechanics.valveLash);
            addInput("valves_per_port", &m_parameters.mechanics.valvesPerPort);
            addInput("valve_mass", &m_parameters.mechanics.valveMass);
            addInput("valvetrain_stiffness", &m_parameters.mechanics.valvetrainStiffness);
            addInput("injector_needle_mass", &m_parameters.mechanics.injectorNeedleMass);
            addInput("piston_clearance", &m_parameters.mechanics.pistonClearance);
        }

        virtual void _evaluate() {
            setOutput(this);

            // Read inputs
            readAllInputs();
        }

        ThrottleNode *m_throttle = nullptr;
        IgnitionModuleNode *m_ignitionModule = nullptr;
        FuelNode *m_fuel = nullptr;

        Engine::Parameters m_parameters;
        std::vector<CrankshaftNode *> m_crankshafts;
        std::vector<CylinderBankNode *> m_cylinderBanks;
    };

} /* namespace es_script */

#endif /* ATG_ENGINE_SIM_ENGINE_NODE_H */
