#ifndef ATG_ENGINE_SIM_DUCT_FILTER_H
#define ATG_ENGINE_SIM_DUCT_FILTER_H

#include "modal_filter.h"

#include <atomic>
#include <vector>

// Sound travelling along a row of pipes and chambers, such as an exhaust with its silencers or an intake
// with its airbox. Each section carries a pressure wave each way (a digital waveguide). Where the
// cross-section changes, part of a wave reflects, which gives the resonances of the pipes and the dips of
// the chambers. Sections with absorption, like a packed muffler or an air filter, damp high frequencies.
// The far end is open: it reflects low frequencies back in and lets the sound out. What comes out is the
// pressure 1 m from the opening, which follows how fast the flow out of it changes (a monopole source).
//
// Only plane waves are modelled, which holds below roughly 1.8 c / (pi D) for a section of diameter D;
// above that, in wide chambers, the absorption of real silencers dominates anyway.
class DuctFilter {
    public:
        // The speed of sound at the tailpipe (m/s) for which the radiation and the jet's rush are set.
        static constexpr double ReferenceEndSpeed = 420.0;

        struct Section {
            double length;      // m
            double area;        // m^2
            double absorption;  // 0 for hard walls to 1 for heavy packing
            double speedOfSound = 0;  // m/s in the gas inside; 0 for the duct's default
        };

    public:
        DuctFilter();
        ~DuctFilter();

        // speedOfSound in the gas inside, in m/s, for sections without their own. sourceReflection is how
        // much of the sound coming back reflects off the end where it enters: positive for a closed end,
        // negative for a larger volume. jetNoise scales the rush of the gas leaving the open end (1 for a
        // typical amount, 0 for none); see jetPressure. nonlinearity scales how much louder parts of a wave
        // outrun quieter ones (1 as in hot exhaust gas, 0 for none): strong pulses steepen on their way
        // down the pipe, which gives loud exhausts their rasp. shellVolume is how loud the widest section
        // (the silencer) rings when the pressure inside shakes its thin shell (1 for a typical amount).
        void initialize(
            const std::vector<Section> &sections,
            double speedOfSound,
            double sampleRate,
            double sourceReflection,
            double jetNoise = 0.0,
            double nonlinearity = 0.0,
            double shellVolume = 0.0);
        inline bool isEnabled() const { return !m_sections.empty(); }

        // A pressure wave entering at the source end in Pa, the pressure 1 m from the open end out in Pa.
        float f(float sample);

        // Mach number of the gas flowing out of the open end. Sound reflected back off an outlet that gas
        // leaves through loses about (1 - M) / (1 + M) of its strength, which damps the pipes' ringing
        // under load. Safe to call from another thread.
        inline void setOutletMach(float mach) { m_outletMach.store(mach, std::memory_order_relaxed); }

    protected:
        // A wave's way along one section. With samplesPerPascal 0, every part of the wave takes the same
        // time. Otherwise a part of pressure p arrives about samplesPerPascal * p samples sooner (later
        // where p is negative), as sound in a strong wave travels faster where it compresses the gas: a
        // pulse's front steepens. The delay changes by at most half a sample each sample, so parts never
        // overtake each other: the front grows steep, but never into a true shock, which sampled would
        // alias into hiss.
        struct DelayLine {
            std::vector<float> buffer;
            int write = 0;
            int whole = 1;
            float fraction = 0;

            double delay = 1;
            float samplesPerPascal = 0;
            float maxShift = 0;
            float shift = 0;
            float smoothed = 0;
            float smoothing = 1;

            void initialize(double delay, double samplesPerPascal, double sampleRate);
            float read();
            void push(float sample);

            private:
                float at(double samplesAgo) const;
        };

        struct Wave {
            DelayLine line;
            float lowPass = 0;
            float lowPass2 = 0;
        };

        struct SectionState {
            Wave forward;
            Wave backward;
            float reflection = 0;  // for a forward wave at the junction with the next section
            float lossCoefficient = 1;
            float lossGain = 1;
            // What of the highs the packing lets through all the same, see initialize.
            float lossShelf = 1;
        };
        // Of the highs a pass through packing lets through, at no absorption; see initialize.
        static constexpr double ShelfLevel = 0.2;

        float loss(const SectionState &section, Wave &wave, float sample) const;

        std::vector<SectionState> m_sections;
        std::vector<float> m_forwardOut;
        std::vector<float> m_backwardOut;
        float m_sourceReflection;
        float m_openEndCoefficient;
        float m_openEndLowPass;
        float m_radiation;
        float m_lastOutflow;
        // The steady flow through the pipes isn't sound: it is taken out of what goes in, below 15 Hz.
        float m_dcCoefficient;
        float m_dc;
        // The outlet Mach number arrives in steps, once per block of sound; it glides to each new value
        // over about 20 ms, since a step in the reflection would click.
        float m_machCoefficient;
        float m_mach;

        // The jet leaving the open end.
        // The silencer's shell, rung by the pressure in it.
        ModalFilter m_shell;
        int m_shellSection = -1;
        float m_shellGain = 0;
        float m_lastInside = 0;

        float m_jetNoise = 0;
        float m_endSpeedOfSound = 0;
        float m_endDiameter = 0;
        float m_endDensity = 0;
        float m_jetFilter[3] = { 0, 0, 0 };
        unsigned int m_random = 1;
        float m_sampleRate = 44100;
        float jetPressure(float outflow);
        std::atomic<float> m_outletMach{0.0f};
};

#endif /* ATG_ENGINE_SIM_DUCT_FILTER_H */
