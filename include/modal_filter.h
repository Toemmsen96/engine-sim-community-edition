#ifndef ATG_ENGINE_SIM_MODAL_FILTER_H
#define ATG_ENGINE_SIM_MODAL_FILTER_H

#include <cmath>
#include <vector>

// A struck solid, such as an engine block or a valve cover, as a set of its vibration modes: each a
// resonance at its own frequency that rings and dies away. A force put in rings all of them at once,
// which is what turns the sharp knocks inside an engine into the sound of metal (modal synthesis).
class ModalFilter {
    public:
        struct Mode {
            double frequency;  // Hz
            double decay;      // s for the ringing to fall by 60 dB
            double gain;
        };

        void initialize(const std::vector<Mode> &modes, double sampleRate) {
            m_modes.clear();
            for (const Mode &mode : modes) {
                if (mode.frequency <= 0 || mode.frequency >= 0.45 * sampleRate) continue;

                const double r = std::exp(-6.9078 / (mode.decay * sampleRate));
                const double w = 2 * 3.14159265358979 * mode.frequency / sampleRate;
                State s;
                s.a1 = static_cast<float>(2 * r * std::cos(w));
                s.a2 = static_cast<float>(-r * r);
                // Scaled so a unit impulse rings at about the mode's gain, whatever its frequency.
                s.b0 = static_cast<float>(mode.gain * std::sin(w));
                m_modes.push_back(s);
            }
        }

        inline bool isEnabled() const { return !m_modes.empty(); }

        inline float f(float x) {
            float y = 0;
            for (State &s : m_modes) {
                const float v = s.b0 * x + s.a1 * s.y1 + s.a2 * s.y2;
                s.y2 = s.y1;
                s.y1 = (std::fpclassify(v) == FP_SUBNORMAL) ? 0.0f : v;
                y += s.y1;
            }
            return y;
        }

    protected:
        struct State {
            float a1 = 0, a2 = 0, b0 = 0;
            float y1 = 0, y2 = 0;
        };

        std::vector<State> m_modes;
};

#endif /* ATG_ENGINE_SIM_MODAL_FILTER_H */
