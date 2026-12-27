#ifndef ATG_ENGINE_SIM_HOSE_H
#define ATG_ENGINE_SIM_HOSE_H

// The rubber hose behind a compressor. The pressure in it shakes its wall, which gives way like a ring: stiff below the
// frequency at which it breathes, and only heavy above.
class Hose {
    public:
        // Of a long hose, only so much swings together as this length (m).
        static constexpr double Longest = 0.25;
        void initialize(double diameter, double length = Longest);
        void step(double pressure, double dt);
        // What it radiates, on average since the last call (Pa at 1 m).
        double takeSound();

    private:
        double m_radius = 0.03, m_length = Longest;
        // How far the wall stands out (m) and how fast it moves, and the pressure on average (Pa).
        double m_out = 0, m_speed = 0, m_mean = 0;
        double m_sound = 0;
        int m_steps = 0;
};

#endif /* ATG_ENGINE_SIM_HOSE_H */
