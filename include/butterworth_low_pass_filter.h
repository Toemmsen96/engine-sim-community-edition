#ifndef ATG_ENGINE_SIM_BUTTERWORTH_LOW_PASS_FILTER_H
#define ATG_ENGINE_SIM_BUTTERWORTH_LOW_PASS_FILTER_H

#include "filter.h"

#include "constants.h"

#include <cmath>

template <typename T_Real>
class ButterworthLowPassFilter : public Filter {
public:
    ButterworthLowPassFilter() {
        /* void */
    }

    virtual ~ButterworthLowPassFilter() {
        /* void */
    }

    __forceinline T_Real fast_f(T_Real sample) {
        T_Real const n = m_gain * (sample + 4 * m_x[0] + 6 * m_x[1] + 4 * m_x[2] + m_x[3]);
        T_Real const d = -m_a[1] * m_y[0] - m_a[2] * m_y[1] - m_a[3] * m_y[2] - m_a[4] * m_y[3];
        T_Real const y = n + d;

        for (int i = 3; i > 0; --i) {
            m_x[i] = m_x[i - 1];
            m_y[i] = m_y[i - 1];
        }
        m_x[0] = sample;
        m_y[0] = y;

        return y;
    }

    inline void setCutoffFrequency(T_Real f_c, T_Real sampleRate) {
        const T_Real f = std::tan(static_cast<T_Real>(constants::pi) * f_c / sampleRate);
        const T_Real f_2 = f * f;
        const T_Real f_3 = f_2 * f;
        const T_Real f_4 = f_2 * f_2;
        const T_Real m = -2.0 * std::cos(5.0 * constants::pi / 8.0);
        const T_Real n = -2.0 * std::cos(7.0 * constants::pi / 8.0);

        m_a[0] = 1.0 + (m + n) * f + (2.0 + n * m) * f_2 + (m + n) * f_3 + f_4;
        m_a[1] = (-4.0 - 2.0 * (n + m) * f + 2.0 * (m + n) * f_3 + 4.0 * f_4) / m_a[0];
        m_a[2] = (6.0 - 2.0 * (2.0 + m * n) * f_2 + 6.0 * f_4) / m_a[0];
        m_a[3] = (-4.0 + 2.0 * (m + n) * f - 2.0 * (m + n) * f_3 + 4.0 * f_4) / m_a[0];
        m_a[4] = (1.0 - (n + m) * f + (2.0 + m * n) * f_2 - (m + n) * f_3 + f_4) / m_a[0];

        m_gain = f_4 / m_a[0];
    }

protected:
    // The last four samples out and in, latest first.
    T_Real m_y[4] = {};
    T_Real m_x[4] = {};
    T_Real m_a[5] = {};
    T_Real m_gain = 0;
};

#endif /* ATG_ENGINE_SIM_BUTTERWORTH_LOW_PASS_FILTER_H */
