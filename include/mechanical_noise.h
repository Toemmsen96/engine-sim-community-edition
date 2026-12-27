#ifndef ATG_ENGINE_SIM_MECHANICAL_NOISE_H
#define ATG_ENGINE_SIM_MECHANICAL_NOISE_H

#include "casting.h"
#include "injector_needle.h"
#include "mechanical_parts.h"
#include "tooth_mesh.h"
#include "valve_motion.h"

#include <map>
#include <vector>

class Engine;
class WankelEngine;
class Camshaft;

// The forces that shake an engine from inside and make its mechanical noise, each worked out from the parts that make
// it: the gas knocking the block, the pistons thrown across their bores, the valves ticking on their cams and seats,
// the gears and chains that drive them, the rough faces of the piston rings and cams that slide, and the air that the
// alternator's fan stirs. Nothing is recorded, and nothing random is added: the parts move with the simulated engine, and
// what differs from one to the next (clearances, the cut of the teeth, each scratch) stays the same in every turn, as in
// the metal. Only the valves turn a little each time they open, as they do on their springs, and so land differently.
//
// The forces shake the walls of the block, the oil pan, each head and the timing cover (Casting), each where it acts, and what is
// heard is the air that those move.
class MechanicalNoise {
    public:
        void initialize(Engine *engine, double frequency);

        // Values of the sound in each step of the simulation. The ticks of valves and the clatter of teeth reach far above
        // what fits into the simulation's own steps.
        static constexpr int Fine = 4;

        // One step of the simulation: the sound pressure 1 m from the engine (Pa), on average, and all of it in `fine`.
        double step(double dt, double fine[Fine]);

        // What each source counts for, for tests and for measuring one alone.
        struct Mix {
            double gas = 1, pistons = 1, valves = 1, drives = 1, fan = 1, injectors = 1, sliding = 1;
        };
        Mix mix;

        // The walls that are heard, for tests: the block's sides, the oil pan's, each head's and the timing cover's.
        const std::vector<Casting> &castings() const { return m_castings; }

        // A machined face, some -1 to 1 high at a place on it (m): waves of the tool and scratches, the longer the higher. It
        // is the same each time that something slides over the same place.
        static double roughness(double at, unsigned int face);

        // Of a piston engine, for tests and gauges: valve i of a cylinder's intake (side 0) or exhaust (side 1).
        const ValveMotion &valve(int cylinder, int side, int i) const {
            return m_valves[(2 * cylinder + side) * m_valvesPerPort + i].motion;
        }

    private:
        // Small steps of the parts in each step of the simulation: a valve on its seat swings at some 5 kHz.
        static constexpr int SubSteps = 12, Each = SubSteps / Fine;

        struct Valve {
            ValveMotion motion;
            int cylinder = 0, side = 0;
            int point = 0, across = 0;   // on its head: one side of the seat and the other
            double turned = 0, turns = 0;   // how far round it is, and by how much each lift moves it (rad)
            bool wasShut = true;
        };
        struct Injector {
            InjectorNeedle needle;
            double before = 0;   // the cam's angle past where it opens, the step before
            double open = 0;     // s left
            int point = 0;
        };
        struct PistonState {
            double at = 0, speed = 0;   // across the bore, from its middle
            double axialSpeed = 0;
            double mass = 0;
            int points[3] = {};   // on the block's two sides and the oil pan
            int head = 0;         // which casting its head is
        };

        void initializePistonEngine();
        void initializeRotary(WankelEngine *engine);
        double rampHeight() const;
        const CamProfile &profileOf(const Camshaft *cam);
        void pistonStep(int cylinder, double dt, double force[Fine]);
        void initializeCastings();
        void addBlock(Casting::Parameters side);
        void addBlockPoints(PistonState &state, double along);
        // A force on a point of a casting, in each part of the step.
        struct Forces {
            int casting, point;
            double at[Fine];
        };
        Forces &pushed(int casting, int point);
        void pushBlock(const PistonState &state, const double force[Fine]);
        void injectorStep(int cylinder, double speed, double dt, double force[Fine]);
        double fanStep(double speed, double acceleration, double dt);

        Engine *m_engine = nullptr;
        WankelEngine *m_rotary = nullptr;
        MechanicalParts m_params;
        int m_valvesPerPort = 0;

        std::vector<Valve> m_valves;
        std::vector<PistonState> m_pistons;
        std::vector<Injector> m_injectors;
        std::map<const Camshaft *, CamProfile> m_profiles;

        std::vector<Casting> m_castings;
        std::vector<Forces> m_forces;
        std::vector<ToothMesh> m_meshes;
        std::vector<int> m_meshPoints;
        double m_dt = 0;
        double m_rotorSealTorque = 0;
        double m_lastSpeed = 0;
        double m_lastFan = 0;
        bool m_started = false;

        // The fan: its blades' places round it (rad), its angle, how far the belt lets it lag and how fast.
        std::vector<double> m_blades;
        double m_fanAngle = 0, m_fanLag = 0, m_fanLagSpeed = 0, m_fanField = 0;
};

#endif /* ATG_ENGINE_SIM_MECHANICAL_NOISE_H */
