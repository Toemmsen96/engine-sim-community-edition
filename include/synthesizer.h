#ifndef ATG_ENGINE_SIM_ENGINE_SYNTHESIZER_H
#define ATG_ENGINE_SIM_ENGINE_SYNTHESIZER_H

#include "convolution_filter.h"
#include "leveling_filter.h"
#include "derivative_filter.h"
#include "low_pass_filter.h"
#include "jitter_filter.h"
#include "ring_buffer.h"
#include "butterworth_low_pass_filter.h"
#include "duct_filter.h"
#include "modal_filter.h"

#include <cinttypes>
#include <random>
#include <thread>
#include <mutex>
#include <atomic>
#include <condition_variable>

class Synthesizer {
    public:
        struct AudioParameters {
            float volume = 1.0f;
            float convolution = 1.0f;
            float dF_F_mix = 0.01f;
            float inputSampleNoise = 0.5f;
            float inputSampleNoiseFrequencyCutoff = 10000.0f;
            float airNoise = 1.0f;
            float airNoiseFrequencyCutoff = 2000.0f;
            float levelerTarget = 30000.0f;
            float levelerMaxGain = 1.9f;
            float levelerMinGain = 0.00001f;
            // Low-pass applied to each exhaust channel after it is upsampled from the simulation rate.
            // Above about 0.4 of the simulation frequency it lets interpolation artifacts through.
            float inputLowPassCutoff = 1900.0f;
        };

        struct Parameters {
            int inputChannelCount = 1;
            int inputBufferSize = 1024;
            int audioBufferSize = 44100;
            float inputSampleRate = 10000;
            float audioSampleRate = 44100;
            AudioParameters initialAudioParameters;
        };

        struct InputChannel {
            RingBuffer<float> data;
            float *transferBuffer = nullptr;
            double lastInputSample = 0.0f;
        };

        struct ProcessingFilters {
            ConvolutionFilter convolution;
            DerivativeFilter derivative;
            JitterFilter jitterFilter;
            ButterworthLowPassFilter<float> airNoiseLowPass;
            LowPassFilter inputDcFilter;
            ButterworthLowPassFilter<double> antialiasing;
            DuctFilter duct;
            ModalFilter modal;
            // Which output the channel goes to: 0 the rear (exhaust), 1 the front (engine bay).
            int bus = 0;
            // Passed to its bus as it is, without any shaping: for sound made in the simulation.
            bool direct = false;
            float directScale = 1.0f;
        };

        // Output buses: the sound at the tailpipes and the sound from the engine bay.
        static constexpr int RearBus = 0;
        static constexpr int FrontBus = 1;

    public:
        Synthesizer();
        ~Synthesizer();

        void initialize(const Parameters &p);
        void initializeImpulseResponse(
            const int16_t *impulseResponse,
            unsigned int samples,
            float volume,
            int index);
        // Sends a channel through pipes and chambers before its impulse response; see DuctFilter.
        // See DuctFilter::setOutletMach.
        void setDuctOutletMach(int index, float mach) { m_filters[index].duct.setOutletMach(mach); }

        void setChannelBus(int index, int bus) { m_filters[index].bus = bus; }
        // Rings a channel through a solid's vibration modes instead of the shaping below; see
        // ModalFilter. Its input is then a force, in arbitrary units.
        void initializeModal(int index, const std::vector<ModalFilter::Mode> &modes);
        // Passes a channel to its bus as it is.
        // Samples per pascal at 1 m from an opening: the scale of channels that are sound pressure.
        static constexpr float SamplePerPascal = 1000.0f;
        void setChannelDirect(int index, float scale = 1.0f);

        // Ticks recorded from a real engine's valvetrain, each at the audio rate (see cut_ticks.py). Played
        // on the front bus as they are, rather than through the simulation's rate, which would cut their
        // treble.
        void setTicks(const std::vector<std::vector<float>> &ticks);
        bool hasTicks() const { return !m_ticks.empty(); }
        // Plays the next recorded tick, in the order they were recorded, from the sound of the simulation
        // step about to be written (writeInput), at this amplitude.
        void addTick(float amplitude);

        void initializeDuct(
            int index,
            const std::vector<DuctFilter::Section> &sections,
            double speedOfSound,
            double sourceReflection,
            double nonlinearity = 0.0);
        void startAudioRenderingThread();
        void endAudioRenderingThread();
        void destroy();

        // The rear bus into buffer and, if front is given, the front bus into front; without front
        // both buses are mixed into buffer.
        int readAudioOutput(int samples, int16_t *buffer, int16_t *front = nullptr);

        void writeInput(const double *data);
        void endInputBlock();

        void waitProcessed();

        void audioRenderingThread();
        void renderAudio();

        double getLatency() const;

        int inputDelta(int s1, int s0) const;
        double inputDistance(double s1, double s0) const;

        void setInputSampleRate(double sampleRate);
        double getInputSampleRate() const { return m_inputSampleRate; }

        // Renders one sample of each bus; returns the rear one and leaves the front in m_frontSample.
        int16_t renderAudio(int inputOffset);

        double getLevelerGain();
        AudioParameters getAudioParameters();
        void setAudioParameters(const AudioParameters &params);

    //protected:
        ButterworthLowPassFilter<float> m_antialiasing;
        LevelingFilter m_levelingFilter;
        InputChannel *m_inputChannels;
        AudioParameters m_audioParameters;
        int m_inputChannelCount;
        int m_inputBufferSize;
        int m_inputSamplesRead;
        int m_latency;

        // The air's noise, from a generator of each synthesizer's own, so that engines simulated side by
        // side on threads each make the same sound as alone.
        std::minstd_rand m_noise{ 1 };
        std::uniform_real_distribution<float> m_noiseDistribution{ -1.0f, 1.0f };
        double m_inputWriteOffset;
        double m_lastInputSampleOffset;

        RingBuffer<int16_t> m_audioBuffer;
        // The front bus, always the same length as m_audioBuffer.
        RingBuffer<int16_t> m_frontBuffer;
        int16_t m_frontSample = 0;
        ButterworthLowPassFilter<float> m_antialiasingFront;

        // Two second-order high-passes in a row on each output, at 55 Hz. The lowest pipe resonance makes
        // the idle's firing fundamental (40 Hz) boom some 20 dB above its harmonics, far more than in
        // recordings, and most speakers can't play it anyway; it would also set the leveller's gain for
        // everything else. From about 60 Hz up they take little.
        struct HighPass {
            float b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0;
            float x1 = 0, x2 = 0, y1 = 0, y2 = 0;
            void initialize(float cutoff, float sampleRate);
            float f(float x);
        };
        HighPass m_highPassRear[2];
        HighPass m_highPassFront[2];
        int m_audioBufferSize;

        float m_inputSampleRate;
        float m_audioSampleRate;

        std::thread *m_thread;
        std::atomic<bool> m_run;
        bool m_processed;

        std::mutex m_inputLock;
        std::mutex m_lock0;
        std::condition_variable m_cv0;

        ProcessingFilters *m_filters;

        // Samples written into the input channels and rendered from them since the start: a tick added
        // while m_samplesWritten was s starts on the s-th rendered sample.
        long long m_samplesWritten = 0;
        long long m_samplesRendered = 0;
        struct TickVoice {
            int tick;
            float amplitude;
            long long start;
        };
        // Held while ticks are added and while the audio is rendered, which may be on another thread.
        std::mutex m_tickLock;
        std::vector<std::vector<float>> m_ticks;
        std::vector<TickVoice> m_tickVoices;
        int m_nextTick = 0;
};

#endif /* ATG_ENGINE_SIM_ENGINE_SYNTHESIZER_H */
