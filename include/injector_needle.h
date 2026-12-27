#ifndef ATG_ENGINE_SIM_INJECTOR_NEEDLE_H
#define ATG_ENGINE_SIM_INJECTOR_NEEDLE_H

#include <cmath>

// The needle of a fuel injector: a coil pulls it up against its stop, and a spring throws it back on its seat once the
// current is off. It strikes both ends as hard at idle as at full speed, which is why an engine with fuel injection
// ticks at idle.
class InjectorNeedle {
    public:
        struct Parameters {
            double mass = 0;            // kg, 0 for none
            double travel = 1.2e-4;     // m
            double pull = 45;           // N, of the coil with its current settled
            double rise = 6.0e-4;       // s, for the current
            double fall = 2.0e-4;
            double spring = 18;         // N, with the fuel's pressure
        };

        void initialize(const Parameters &params) {
            m_params = params;
            m_at = m_speed = m_force = 0;
        }
        bool isEnabled() const { return m_params.mass > 0; }

        // One step of dt with the current on or off. Gives the force that moves the needle, which its ends, coil and
        // spring put on the injector.
        double step(bool on, double dt) {
            const double most = on ? m_params.pull : 0.0;
            if (m_at <= 0 && m_speed == 0 && !on && m_force < 0.5 * m_params.spring) {
                m_force = 0;
                return 0;
            }
            m_force += (most - m_force) * dt / (on ? m_params.rise : m_params.fall);

            constexpr double Stiffness = 3.0e7;
            const double damping = 2 * 0.3 * std::sqrt(Stiffness * m_params.mass);
            double force = m_force - m_params.spring - 1.5 * m_speed;
            if (m_at < 0) force += std::fmax(-Stiffness * m_at - damping * m_speed, 0.0);
            if (m_at > m_params.travel) force += std::fmin(Stiffness * (m_params.travel - m_at) - damping * m_speed, 0.0);
            m_speed += force / m_params.mass * dt;
            m_at += m_speed * dt;
            if (!on && m_force < 0.1 && m_at < 1e-7 && std::abs(m_speed) < 1e-3) m_at = m_speed = 0;
            return force;
        }

        double at() const { return m_at; }
        double speed() const { return m_speed; }

    private:
        Parameters m_params;
        double m_at = 0, m_speed = 0, m_force = 0;
};

#endif /* ATG_ENGINE_SIM_INJECTOR_NEEDLE_H */
