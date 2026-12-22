#ifndef ATG_ENGINE_SIM_DRIVE_WHINE_H
#define ATG_ENGINE_SIM_DRIVE_WHINE_H

#include <algorithm>
#include <cmath>
#include <cstdint>

// The whine of what the crankshaft drives, as heard in the engine bay:
//  - a timing chain, whose rollers strike the crank sprocket's teeth one after another: a tone at the
//    teeth times the crank's turns per second, and fainter at twice that, rising with speed and load as
//    the chain's tension swings harder;
//  - the alternator's fan, turned about 2.7 times as fast as the crank, whose blades whirr at some 30
//    times the crank's turns.
// Neither is a clean tone: the chain flutters and the air through the fan is uneven, so each wavers a
// little in loudness and pitch. Both fade before half the simulation's rate, where they would alias.
class DriveWhine {
    public:
        // Of the engine bay's sound, as set by mechanical_volume.
        static constexpr double Level = 0.5;

        // chainTeeth is the crank sprocket's teeth (0 for a belt or none); accessoryVolume scales the
        // alternator's whirr (0 for none).
        void initialize(double chainTeeth, double accessoryVolume, double simulationFrequency) {
            m_chainTeeth = chainTeeth;
            m_accessoryVolume = accessoryVolume;
            m_nyquist = simulationFrequency / 2;
            m_chainPhase = m_chainPhase2 = m_fanPhase = 0;
            m_flutter = m_flutter2 = m_whirr = m_whirr2 = 0;
        }

        inline bool isEnabled() const { return m_chainTeeth > 0 || m_accessoryVolume > 0; }

        // One step: rpm of the crank, load from 0 (closed throttle) to 1, dt in s.
        double next(double rpm, double load, double dt) {
            if (!isEnabled()) return 0;

            constexpr double pi = 3.14159265358979;
            const double turns = std::abs(rpm) / 60.0;
            const double speed = std::abs(rpm) / 1000.0;

            // Slow wavering, a few Hz for the chain's flutter and a little faster for the fan, each raised
            // to about unit size: two one-pole smoothers leave sqrt(a / 4) of uniform noise's 0.58.
            if (dt != m_dt) {
                m_dt = dt;
                m_a6 = 1 - std::exp(-2 * pi * 6 * dt);
                m_a15 = 1 - std::exp(-2 * pi * 15 * dt);
            }
            const double a6 = m_a6, a15 = m_a15;
            m_flutter += (noise() - m_flutter) * a6;
            m_flutter2 += (m_flutter - m_flutter2) * a6;
            m_whirr += (noise() - m_whirr) * a15;
            m_whirr2 += (m_whirr - m_whirr2) * a15;
            const double flutter = std::clamp(m_flutter2 / (0.577 * std::sqrt(a6 / 4)), -1.0, 1.0);
            const double whirr = std::clamp(m_whirr2 / (0.577 * std::sqrt(a15 / 4)), -1.0, 1.0);

            double sample = 0;
            if (m_chainTeeth > 0) {
                const double f = m_chainTeeth * turns * (1 + 0.004 * flutter);
                m_chainPhase = std::fmod(m_chainPhase + 2 * pi * f * dt, 2 * pi);
                m_chainPhase2 = std::fmod(m_chainPhase2 + 2 * pi * 2 * f * dt, 2 * pi);
                // About 11 dB louder each time the speed doubles, and a little more under load.
                const double level = std::pow(speed, 1.8) * (0.7 + 0.3 * load) * (1 + 0.35 * flutter);
                sample += level * (fade(f) * std::sin(m_chainPhase) + 0.35 * fade(2 * f) * std::sin(m_chainPhase2));
            }
            if (m_accessoryVolume > 0) {
                const double f = 32.4 * turns * (1 + 0.01 * whirr);
                m_fanPhase = std::fmod(m_fanPhase + 2 * pi * f * dt, 2 * pi);
                const double level = 0.5 * m_accessoryVolume * std::pow(speed, 2.0) * (1 + 0.5 * whirr);
                sample += level * fade(f) * std::sin(m_fanPhase);
            }
            return sample;
        }

    private:
        // Full up to 35% of the simulation's rate, nothing from 45% on.
        double fade(double f) const {
            return std::clamp((0.9 * m_nyquist - f) / (0.2 * m_nyquist), 0.0, 1.0);
        }

        double noise() {
            m_random = m_random * 1664525u + 1013904223u;
            return static_cast<double>(m_random >> 8) / 8388608.0 - 1.0;
        }

        double m_chainTeeth = 0;
        double m_accessoryVolume = 0;
        double m_nyquist = 10000;
        double m_dt = 0, m_a6 = 0, m_a15 = 0;
        double m_chainPhase = 0, m_chainPhase2 = 0, m_fanPhase = 0;
        double m_flutter = 0, m_flutter2 = 0, m_whirr = 0, m_whirr2 = 0;
        uint32_t m_random = 0x2545F491u;
};

#endif /* ATG_ENGINE_SIM_DRIVE_WHINE_H */
