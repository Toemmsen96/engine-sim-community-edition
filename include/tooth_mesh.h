#ifndef ATG_ENGINE_SIM_TOOTH_MESH_H
#define ATG_ENGINE_SIM_TOOTH_MESH_H

#include <vector>

// A pair of gears, or a chain or toothed belt on its sprockets, that the crankshaft drives: what makes it whine, rattle
// and rasp. The teeth are a spring between the two sides, whose stiffness and rest length change as one tooth takes
// over from the next, so the force between them swings with every tooth: a whine at the teeth times the shaft's turns,
// as loud as that force is, and louder where it meets the resonance of the driven mass on the teeth. No tooth is cut
// quite like the others, which adds the shaft's own orders around it. What the driven side takes (a cam's torque) and
// the crank's uneven turning load the teeth, and where the load turns round, gears cross their play and strike: they
// rattle, mostly at idle.
//
// All of it along the line on which the teeth push: distances in m there, and masses as they are felt there.
class ToothMesh {
    public:
        struct Parameters {
            double teeth = 0;           // of the driving wheel
            double radius = 0.03;       // m, of the driving wheel where the teeth push
            double mass = 0.5;          // kg, of the driven side
            double stiffness = 1.5e8;   // N/m
            double damping = 0.07;      // of the critical one
            // How much less stiff the teeth are where one pair less shares the load, as a share, and for what share of
            // the way of a tooth more of them do.
            double stiffnessSwing = 0.0;
            double shared = 0.6;
            // How far each tooth pushes the driven side ahead and lets it back (m): bent and crowned teeth of gears, or
            // the corners of the polygon in which a chain lies on its sprocket.
            double error = 5e-6;
            bool chain = false;
            // How much the teeth differ from each other (m).
            double toothError = 2e-6;
            double play = 0;            // m, between gears; none in a chain with its tensioner
            // What strikes the sprocket with every tooth (kg): a roller and its link.
            double linkMass = 0;
        };

        void initialize(const Parameters &params);
        bool isEnabled() const { return m_params.teeth > 0; }
        const Parameters &parameters() const { return m_params; }

        // One step of dt: the shaft's angle past its last whole turn (rad), its speed (rad/s) and acceleration, and the
        // force that the driven side takes (N). Gives the force between the teeth, without what it takes to carry the
        // load evenly.
        double step(double angle, double speed, double acceleration, double load, double dt);

        double force() const { return m_force; }

    private:
        double errorAt(double tooth, double *stiffness) const;

        Parameters m_params;
        std::vector<double> m_toothErrors;
        double m_critical = 0;
        double m_ahead = 0, m_closing = 0, m_lastError = 0, m_force = 0;
        bool m_started = false;
};

#endif /* ATG_ENGINE_SIM_TOOTH_MESH_H */
