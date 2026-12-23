#include "constants.h"
#include <chrono>
#include "../include/sound_renderer.h"

#include "../include/wave_file.h"

#include "units.h"

#include <algorithm>
#include <cmath>
#include <filesystem>

namespace fs = std::filesystem;

std::vector<int16_t> Recording::mix(const SoundMix &mix) const {
    std::vector<int16_t> result(exhaust.size());
    // Peaks above 3/4 of full scale are rounded off, as the synthesizer does.
    constexpr float knee = 24576.0f, headroom = 32767.0f - knee;
    // The automatic level already brings the louder of the two to levelerTarget. Turned up from there, every pulse of
    // the exhaust went 40 % over full scale and was squashed flat, so the louder one stays below the rounding: more
    // of either changes the balance, and only less of both the loudness.
    const float most = std::max({ mix.exhaust, mix.engineBay, 1.0f });
    const float room =
        mix.automaticLevel ? knee / (Synthesizer::AudioParameters().levelerTarget * most) : 1.0f;
    for (size_t i = 0; i < result.size(); ++i) {
        const float sample = room * (mix.exhaust * exhaust[i] + mix.engineBay * engineBay[i]);
        const float a = std::abs(sample);
        const float y = (a <= knee) ? a : knee + headroom * std::tanh((a - knee) / headroom);
        result[i] = (int16_t)std::lround(std::copysign(y, sample));
    }

    return result;
}

const char *SoundRenderer::getSceneName(Scene scene) {
    static const char *names[] = { "start", "idle", "revs", "steady", "pull" };
    return names[(int)scene];
}

SoundRenderer::~SoundRenderer() {
    cancel();
    wait();
    stopEstimate();
}

namespace {
    // Before the recording: the engine brought up to speed, and the idle settling.
    double warmUpSeconds(SoundRenderer::Scene scene) {
        using Scene = SoundRenderer::Scene;
        return (scene == Scene::Steady || scene == Scene::Pull) ? 1.0 : (scene == Scene::Start ? 0.0 : 0.5);
    }

    double settleSeconds(SoundRenderer::Scene scene) {
        return (scene == SoundRenderer::Scene::Idle || scene == SoundRenderer::Scene::Revs) ? 3.0 : 0.0;
    }

    double liftOffSeconds(const SoundRenderer::Job &job) {
        return (job.scene == SoundRenderer::Scene::Pull && job.liftOff) ? 0.4 * job.seconds : 0.0;
    }

    // Long enough for the cost of a step to show, short enough to wait for: the Euler model's pipes take
    // some seconds for it.
    constexpr double TrialSeconds = 0.3;
}

double SoundRenderer::simulatedSeconds(const Job &job) {
    return warmUpSeconds(job.scene) + settleSeconds(job.scene) + job.seconds + liftOffSeconds(job);
}

int SoundRenderer::threadsFor(const Job &job) {
    // One core is left for the window and the engine being driven, which takes a single thread meanwhile.
    return job.threads > 0 ? job.threads : std::max(1, engine_loader::pipeThreads() - 1);
}

double SoundRenderer::getElapsed() const {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - m_started).count();
}

double SoundRenderer::getEstimate(const Job &job) const {
    const double cost = m_cost;
    return cost < 0 ? -1 : m_loadTime + cost * simulatedSeconds(job);
}

void SoundRenderer::stopEstimate() {
    m_estimateCancel = true;
    if (m_estimateThread.joinable()) m_estimateThread.join();
    m_estimating = false;
}

void SoundRenderer::estimate(const Job &job) {
    if (m_running) return;
    stopEstimate();
    m_estimateCancel = false;
    m_estimating = true;
    m_estimateThread = std::thread(&SoundRenderer::measure, this, job);
}

void SoundRenderer::measure(Job job) {
    engine_loader::lowerPriority();
    const auto started = std::chrono::steady_clock::now();
    const std::unique_ptr<LoadedEngine> loaded = engine_loader::load(job.script, job.scriptPath, job.simulation);
    if (!loaded->errors.empty() || m_estimateCancel) {
        m_cost = -1;
        m_estimating = false;
        return;
    }
    const double loading = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();

    Engine *engine = loaded->engine;
    Simulator *simulator = loaded->simulator;
    simulator->setPipeThreads(threadsFor(job));
    engine->getIgnitionModule()->m_enabled = true;
    simulator->m_dyno.m_maxTorque = units::torque(10000.0, units::ft_lb);
    // At a speed of the scene: the pipes cost the same at any, the cylinders a little more at more.
    const bool loads = job.scene == Scene::Steady || job.scene == Scene::Pull;
    const double rpm = (job.scene == Scene::Pull) ? 0.5 * (job.rpm + job.endRpm)
        : (loads ? job.rpm : units::toRpm(0.25 * engine->getRedline()));
    const double throttle = loads ? job.throttle : 0.05;
    engine_loader::warmUp(loaded.get(), rpm, throttle, 0.05, &m_estimateCancel);
    simulator->m_dyno.m_enabled = simulator->m_dyno.m_hold = true;

    std::vector<int16_t> rear(Recording::SampleRate), front(Recording::SampleRate);
    const auto trial = std::chrono::steady_clock::now();
    double simulated = 0;
    while (simulated < TrialSeconds && !m_estimateCancel) {
        simulated += engine_loader::runFrame(simulator);
        simulator->synthesizer().readAudioOutput((int)rear.size(), rear.data(), front.data());
    }
    if (!m_estimateCancel && simulated > 0) {
        m_loadTime = loading;
        m_cost = std::chrono::duration<double>(std::chrono::steady_clock::now() - trial).count() / simulated;
    }
    m_estimating = false;
}

void SoundRenderer::wait() {
    if (m_thread.joinable()) m_thread.join();
}

void SoundRenderer::start(const Job &job) {
    if (m_running) return;
    wait();
    stopEstimate();
    m_started = std::chrono::steady_clock::now();
    m_error.clear();
    m_files.clear();
    m_progress = 0;
    m_cancel = false;
    m_running = true;
    m_thread = std::thread(&SoundRenderer::run, this, job);
}

std::string SoundRenderer::getError() const {
    std::lock_guard<std::mutex> lock(m_lock);
    return m_error;
}

std::vector<std::string> SoundRenderer::getFiles() const {
    std::lock_guard<std::mutex> lock(m_lock);
    return m_files;
}

std::vector<std::string> SoundRenderer::write(
    const Recording &recording, const SoundMix &mix, bool stems, const std::string &folder, const std::string &name)
{
    std::error_code error;
    fs::create_directories(folder, error);
    const std::string base = (fs::path(folder) / name).string();
    std::string path = base;
    for (int i = 2; fs::exists(path + ".wav", error); ++i) path = base + "-" + std::to_string(i);

    std::vector<std::string> files = { path + ".wav" };
    bool written = wave_file::write(files[0], recording.mix(mix), Recording::SampleRate);
    if (stems) {
        files.push_back(path + "-exhaust.wav");
        files.push_back(path + "-engine-bay.wav");
        written = written && wave_file::write(files[1], recording.exhaust, Recording::SampleRate)
            && wave_file::write(files[2], recording.engineBay, Recording::SampleRate);
    }

    if (!written) files.clear();
    return files;
}

void SoundRenderer::run(Job job) {
    engine_loader::lowerPriority();
    const auto finish = [this](const std::string &error, const std::vector<std::string> &files) {
        std::lock_guard<std::mutex> lock(m_lock);
        m_error = error;
        m_files = files;
        m_running = false;
    };

    const std::unique_ptr<LoadedEngine> loaded =
        engine_loader::load(job.script, job.scriptPath, job.simulation);
    if (!loaded->errors.empty()) return finish(loaded->errors, {});

    Engine *engine = loaded->engine;
    Simulator *simulator = loaded->simulator;
    Synthesizer::AudioParameters audio = job.useEngineAudio ? engine_loader::defaultAudio(*loaded) : job.audio;
    engine_loader::applyMix(job.mix, &audio);
    simulator->synthesizer().setAudioParameters(audio);
    simulator->setPipeThreads(threadsFor(job));

    // The engine is warm and its sound under way before the recording starts, but for a cold start.
    engine->getIgnitionModule()->m_enabled = true;
    simulator->m_dyno.m_maxTorque = units::torque(10000.0, units::ft_lb);
    if (job.scene == Scene::Steady || job.scene == Scene::Pull) {
        engine_loader::warmUp(loaded.get(), job.rpm, job.throttle, warmUpSeconds(job.scene), &m_cancel);
        simulator->m_dyno.m_enabled = simulator->m_dyno.m_hold = true;
    }
    else if (job.scene != Scene::Start) {
        engine_loader::warmUp(
            loaded.get(), units::toRpm(0.25 * engine->getRedline()), 0.05, warmUpSeconds(job.scene), &m_cancel);
    }

    const double settle = settleSeconds(job.scene);
    const double liftOff = liftOffSeconds(job);
    const double total = job.seconds + liftOff;

    Recording recording;
    std::vector<int16_t> rear(Recording::SampleRate), front(Recording::SampleRate);
    // For the report: the dyno's torque, the air drawn in per cycle (a cycle is two turns) and the frames.
    double torqueSum = 0, airSum = 0, recorded = 0;
    const auto started = std::chrono::steady_clock::now();
    std::chrono::steady_clock::time_point recording0 = started;
    IdleControl idle;
    StarterControl starter;
    double t = -settle;
    while (t < total) {
        if (m_cancel) return finish("Cancelled", {});

        double throttle = 0;
        if (job.scene == Scene::Start) {
            // Half a second of silence, then the starter until it fires, with a little throttle.
            if (starter.hasStarted()) simulator->m_starterMotor.m_enabled = false;
            else if (t > 0.5) starter.update(simulator, 1 / 60.0);
            throttle = starter.hasStarted() ? 0.0 : 0.05;
        }
        else if (job.scene == Scene::Revs) {
            // A blip every two seconds, each held a little longer: 0.15 s, 0.3 s...
            const double since = std::fmod(t - 1.0, 2.0);
            const int blip = (int)((t - 1.0) / 2.0);
            if (t >= 1.0 && since < 0.15 * (1 + blip % 4)) throttle = job.throttle;
        }
        else if (job.scene == Scene::Steady) {
            throttle = job.throttle;
        }
        else if (job.scene == Scene::Pull) {
            const double s = (t < job.seconds) ? t / job.seconds : 1 - (t - job.seconds) / liftOff;
            simulator->m_dyno.m_rotationSpeed = units::rpm(job.rpm + (job.endRpm - job.rpm) * std::clamp(s, 0.0, 1.0));
            throttle = (t < job.seconds) ? job.throttle : 0.0;
        }
        if (job.idleControl) throttle = idle.update(engine, throttle, 1 / 60.0);
        engine->setSpeedControl(throttle);

        const double frame = engine_loader::runFrame(simulator);
        if (t <= 0 && t + frame > 0) recording0 = std::chrono::steady_clock::now();
        t += frame;
        const int n = simulator->synthesizer().readAudioOutput((int)rear.size(), rear.data(), front.data());
        if (t > 0) {
            const double speed = std::max(std::abs(engine->getSpeed()), 1.0);
            torqueSum += frame * simulator->getFilteredDynoTorque();
            airSum += frame * engine->getIntakeFlowRate() * units::AirMolecularMass * (4 * constants::pi / speed);
            recorded += frame;
            recording.exhaust.insert(recording.exhaust.end(), rear.begin(), rear.begin() + n);
            recording.engineBay.insert(recording.engineBay.end(), front.begin(), front.begin() + n);
        }
        m_progress = (float)std::clamp((t + settle) / (total + settle), 0.0, 1.0);
    }

    if (!std::isfinite(engine->getSpeed())) return finish("The simulation became unstable", {});
    if (job.report && recorded > 0) {
        const auto now = std::chrono::steady_clock::now();
        fprintf(stderr, "report: %.0f rpm, torque %.1f N m, air %.1f mg per cycle, %.3f s per second of sound, "
            "redline %.0f rpm\n",
            units::toRpm(engine->getSpeed()), torqueSum / recorded, 1e6 * airSum / recorded,
            std::chrono::duration<double>(now - recording0).count() / recorded, units::toRpm(engine->getRedline()));
    }

    // The ends are faded, so that they don't click.
    const size_t fade = std::min<size_t>(Recording::SampleRate / 100, recording.exhaust.size() / 2);
    for (std::vector<int16_t> *samples : { &recording.exhaust, &recording.engineBay }) {
        for (size_t i = 0; i < fade; ++i) {
            const float s = i / (float)fade;
            (*samples)[i] = (int16_t)((*samples)[i] * s);
            int16_t &last = (*samples)[samples->size() - 1 - i];
            last = (int16_t)(last * s);
        }
    }

    const std::vector<std::string> files =
        write(recording, job.mix, job.stems, job.folder, job.name + "-" + getSceneName(job.scene));
    finish(files.empty() ? "Can't write to " + job.folder : "", files);
}
