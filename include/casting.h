#ifndef ATG_ENGINE_SIM_CASTING_H
#define ATG_ENGINE_SIM_CASTING_H

#include <vector>

// A wall of a cast part, such as an engine's block or the cover over its cams, that forces from inside shake and that is
// heard by the air it moves. It is a rectangular plate held at its edges, whose vibrations and what each of them sends out are known
// (Leissa, Vibration of Plates; Wallace, Radiation Resistance of a Rectangular Panel, 1972). So a long engine is tuned lower
// and has more of them than a short one, and each cylinder shakes it at its own place and sounds a little different.
class Casting {
    public:
        struct Parameters {
            double length = 0.5, width = 0.3;   // m
            // How stiff it is for its weight (m^2/s), the root of its bending stiffness over its mass per area:
            // 1500 times the thickness of a plain plate of iron, steel or aluminium (m), more with ribs.
            double bending = 40.0;
            double massPerArea = 100.0;          // kg/m^2
            // The share of a vibration's energy that is lost in each radian of it, in bolts, gaskets and oil.
            double loss = 0.1;
            // The highest vibration to follow (Hz).
            double highest = 16000.0;
        };

        void initialize(const Parameters &params, double dt);
        // A place where forces act, as shares of the length and width. Gives its number.
        int addPoint(double along, double across);

        // A force (N) on a point, for the next step.
        void push(int point, double force);
        // One step: the sound pressure 1 m away (Pa).
        double step();

        int modeCount() const { return static_cast<int>(m_modes.size()); }
        double frequencyOf(int mode) const { return m_modes[mode].frequency; }

    private:
        struct Mode {
            int m, n;
            double frequency;
        };

        Parameters m_params;
        std::vector<Mode> m_modes;
        std::vector<std::vector<float>> m_points;   // each mode's share of a force there
        // By mode: the force on it, how far it is out now and before, and how the next follows.
        std::vector<float> m_force, m_now, m_before, m_a1, m_a2, m_b, m_heard;
};

#endif /* ATG_ENGINE_SIM_CASTING_H */
