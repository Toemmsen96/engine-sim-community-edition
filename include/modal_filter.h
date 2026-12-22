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
            m_blocks.clear();
            int lane = Lanes;
            for (const Mode &mode : modes) {
                if (mode.frequency <= 0 || mode.frequency >= 0.45 * sampleRate) continue;

                const double r = std::exp(-6.9078 / (mode.decay * sampleRate));
                const double w = 2 * 3.14159265358979 * mode.frequency / sampleRate;
                if (lane == Lanes) {
                    m_blocks.push_back(Block());
                    lane = 0;
                }
                Block &s = m_blocks.back();
                s.a1[lane] = static_cast<float>(2 * r * std::cos(w));
                s.a2[lane] = static_cast<float>(-r * r);
                // Scaled so a unit impulse rings at about the mode's gain, whatever its frequency.
                s.b0[lane] = static_cast<float>(mode.gain * std::sin(w));
                ++lane;
            }
        }

        inline bool isEnabled() const { return !m_blocks.empty(); }

        inline float f(float x) {
            float sum[Lanes] = {};
            for (Block &s : m_blocks) {
                for (int i = 0; i < Lanes; ++i) {
                    float v = s.b0[i] * x + s.a1[i] * s.y1[i] + s.a2[i] * s.y2[i];
                    // Gone quiet: numbers too small to be stored in full are slow to work with.
                    v = (std::abs(v) < 1e-30f) ? 0.0f : v;
                    s.y2[i] = s.y1[i];
                    s.y1[i] = v;
                    sum[i] += v;
                }
            }
            return (sum[0] + sum[1]) + (sum[2] + sum[3]);
        }

    protected:
        // Modes side by side, so that the compiler can work on them together. Unused ones stay silent.
        static constexpr int Lanes = 4;
        struct Block {
            float a1[Lanes] = {}, a2[Lanes] = {}, b0[Lanes] = {};
            float y1[Lanes] = {}, y2[Lanes] = {};
        };

        std::vector<Block> m_blocks;
};

#endif /* ATG_ENGINE_SIM_MODAL_FILTER_H */
