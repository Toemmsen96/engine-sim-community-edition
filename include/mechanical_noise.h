#ifndef ATG_ENGINE_SIM_MECHANICAL_NOISE_H
#define ATG_ENGINE_SIM_MECHANICAL_NOISE_H

#include "injector_needle.h"
#include "mechanical_parts.h"
#include "modal_filter.h"
#include "tooth_mesh.h"
#include "valve_motion.h"

#include <map>
#include <vector>

class Engine;
class WankelEngine;
class Camshaft;

// The forces that shake an engine from inside and make its mechanical noise, each worked out from the parts that make
// it: the gas knocking the block, the pistons thrown across their bores, the valves ticking on their cams and seats,
// the gears and chains that drive them, and the air that the alternator's fan stirs. Nothing is recorded, and nothing
// random is added: the parts move with the simulated engine, and what differs from one to the next (clearances, the
// cut of the teeth) stays the same in every turn, as in the metal.
//
// The forces (N) shake the parts of the engine that radiate them (blockModes and the like), on channels of the
// synthesizer: see Simulator::initializeSynthesizer.
class MechanicalNoise {
    public:
        // Block, cylinder head, timing cover and the fan's air.
        static constexpr int Channels = 4;

        void initialize(Engine *engine, double frequency);

        // One step of the simulation: writes the mean forces over it, for `Channels` channels.
        void step(double dt, double *channels);

        // The vibrations of the parts that these forces shake.
        static std::vector<ModalFilter::Mode> blockModes();
        static std::vector<ModalFilter::Mode> headModes();
        static std::vector<ModalFilter::Mode> coverModes();

        // What each source counts for, for tests and for measuring one alone.
        struct Mix {
            double gas = 1, pistons = 1, valves = 1, drives = 1, fan = 1, injectors = 1;
        };
        Mix mix;

        // Of a piston engine, for tests and gauges: valve i of a cylinder's intake (side 0) or exhaust (side 1).
        const ValveMotion &valve(int cylinder, int side, int i) const {
            return m_valves[(2 * cylinder + side) * m_valvesPerPort + i].motion;
        }

    private:
        // Small steps of the parts in each step of the simulation: a valve on its seat swings at some 5 kHz.
        static constexpr int SubSteps = 12;

        struct Valve {
            ValveMotion motion;
            int cylinder = 0, side = 0;
        };
        struct Injector {
            InjectorNeedle needle;
            double before = 0;   // the cam's angle past where it opens, the step before
            double open = 0;     // s left
        };
        struct PistonState {
            double at = 0, speed = 0;   // across the bore, from its middle
            double axialSpeed = 0;
            double mass = 0;
        };

        void initializePistonEngine();
        void initializeRotary(WankelEngine *engine);
        double rampHeight() const;
        const CamProfile &profileOf(const Camshaft *cam);
        double pistonStep(int cylinder, double dt);
        double radiated(int channel, double force);
        double injectorStep(int cylinder, double speed, double dt);
        double fanStep(double speed, double acceleration, double dt);

        Engine *m_engine = nullptr;
        WankelEngine *m_rotary = nullptr;
        MechanicalParts m_params;
        int m_valvesPerPort = 0;

        std::vector<Valve> m_valves;
        std::vector<PistonState> m_pistons;
        std::vector<Injector> m_injectors;
        std::map<const Camshaft *, CamProfile> m_profiles;

        std::vector<ToothMesh> m_meshes;
        double m_rotorSealTorque = 0;
        double m_lastSpeed = 0;
        double m_highPassAlpha[Channels][2] = {};
        double m_highPass[Channels][2] = {};
        bool m_started = false;

        // The fan: its blades' places round it (rad), its angle, how far the belt lets it lag and how fast.
        std::vector<double> m_blades;
        double m_fanAngle = 0, m_fanLag = 0, m_fanLagSpeed = 0, m_fanField = 0;
};

#endif /* ATG_ENGINE_SIM_MECHANICAL_NOISE_H */
