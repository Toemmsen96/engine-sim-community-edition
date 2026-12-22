#ifndef ATG_ENGINE_SIM_SOUND_RENDERER_H
#define ATG_ENGINE_SIM_SOUND_RENDERER_H

#include "engine_loader.h"

#include <atomic>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

// What is heard: at the car's back, in its engine bay, and both mixed.
struct Recording {
    static constexpr int SampleRate = 44100;

    std::vector<int16_t> exhaust, engineBay;

    std::vector<int16_t> mix(const SoundMix &mix) const;
    double seconds() const { return exhaust.size() / (double)SampleRate; }
};

// Runs an engine through a scene without waiting for the clock, on a thread of its own, and writes its sound
// to files. It is loaded afresh, so that the one being driven isn't disturbed.
class SoundRenderer {
    public:
        enum class Scene { Start, Idle, Revs, Steady, Pull, Count };
        static const char *getSceneName(Scene scene);

        struct Job {
            std::string script, scriptPath, name;
            std::string folder;
            Synthesizer::AudioParameters audio;
            bool useEngineAudio = false;    // the engine's own settings in place of audio
            SoundMix mix;
            Scene scene = Scene::Pull;
            double seconds = 10;
            double rpm = 3000;              // to hold; or where the pull starts
            double endRpm = 6000;
            double throttle = 1.0;
            bool idleControl = true;
            bool liftOff = true;            // the pull ends with the throttle shut, back down to where it began
            bool stems = true;              // the exhaust and the engine bay in files of their own too
            bool report = false;            // the mean torque and the air per cycle into stderr
            int threads = 0;                // for the pipes, or 0 for all cores but one
            bool setsPipes = false;         // the pipe model `pipes` instead of the script's
            PipeModel pipes = PipeModel::Euler;
        };

        ~SoundRenderer();

        void start(const Job &job);
        void cancel() { m_cancel = true; }
        void wait();
        bool isRunning() const { return m_running; }
        float getProgress() const { return m_progress; }

        // Of the last job: what went wrong, or the files written, the mix first.
        std::string getError() const;
        std::vector<std::string> getFiles() const;

        // Writes a recording as <folder>/<name>.wav, and its two parts beside it; a number is added if there
        // is one already. Returns the files, or none if they can't be written.
        static std::vector<std::string> write(
            const Recording &recording, const SoundMix &mix, bool stems, const std::string &folder, const std::string &name);

    private:
        void run(Job job);

        std::thread m_thread;
        std::atomic<bool> m_running = false, m_cancel = false;
        std::atomic<float> m_progress = 0.0f;
        mutable std::mutex m_lock;
        std::string m_error;
        std::vector<std::string> m_files;
};

#endif /* ATG_ENGINE_SIM_SOUND_RENDERER_H */
