#include "../include/engine_sim_application.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <thread>

namespace {
    const char *Usage =
        "Usage: engine-sim-app [engine.mr]\n"
        "       engine-sim-app --render <start|idle|revs|steady|pull> [options] [engine.mr]\n"
        "\n"
        "Without --render it opens the simulator's window. With it, it writes the engine's sound to files and quits:\n"
        "  --out <folder>       where to (default: this one)\n"
        "  --seconds <s>        how long (10)\n"
        "  --rpm <rpm>          the speed to hold, or that a pull starts at\n"
        "  --end-rpm <rpm>      the speed that a pull goes up to\n"
        "  --throttle <0..1>    how far it is open (1)\n"
        "  --gain <gain>        a fixed loudness, instead of evening it out\n"
        "  --as-written         leaves the script's sound as it is, rather than adding what it lacks\n"
        "  --pipes <model>      the pipe model: euler, waveguide or lumped (as the script has it)\n"
        "  --frequency <hz>     steps a second, in place of the script's simulation_frequency\n"
        "  --fluid-steps <n>    the gas's steps within each (4); the pipes step at the product of the two\n"
        "  --threads <n>        steps the pipes on up to this many threads (all but one core)\n"
        "  --estimate           measures how long it will take first, and says how long it took\n"
        "  --report             writes the mean torque, the air drawn in per cycle and the time it took\n";

    int render(SoundRenderer::Job job, const std::string &path, bool asWritten, bool rpmSet, bool endRpmSet,
        bool estimate)
    {
        EngineDocument document;
        if (!document.open(path)) {
            fprintf(stderr, "Can't read %s\n", path.c_str());
            return 1;
        }
        if (!asWritten) document.addFullSound();

        if (!rpmSet || !endRpmSet) {
            const std::unique_ptr<LoadedEngine> loaded =
                engine_loader::load(document.getText(), path, job.simulation);
            if (!loaded->errors.empty()) {
                fprintf(stderr, "%s\n", loaded->errors.c_str());
                return 1;
            }
            fputs(loaded->warnings.c_str(), stderr);
            const double redline = units::toRpm(loaded->engine->getRedline());
            if (!rpmSet) job.rpm = 0.3 * redline;
            if (!endRpmSet) job.endRpm = 0.97 * redline;
        }

        job.script = document.getText();
        job.scriptPath = path;
        job.name = document.getName();
        job.useEngineAudio = true;
        SoundRenderer renderer;
        if (estimate) {
            renderer.estimate(job);
            while (renderer.isEstimating()) std::this_thread::sleep_for(std::chrono::milliseconds(20));
            fprintf(stderr, "estimate: %.1f s, %.3f s for each second simulated\n", renderer.getEstimate(job),
                renderer.getEstimatedCost());
        }
        const auto started = std::chrono::steady_clock::now();
        renderer.start(job);
        renderer.wait();
        if (estimate) {
            fprintf(stderr, "took: %.1f s\n",
                std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
        }
        if (!renderer.getError().empty()) {
            fprintf(stderr, "%s\n", renderer.getError().c_str());
            return 1;
        }
        for (const std::string &file : renderer.getFiles()) printf("%s\n", file.c_str());
        return 0;
    }
}

// The whole of the text as a number.
static bool readNumber(const char *text, double *number) {
    char *end = nullptr;
    *number = strtod(text, &end);
    return end != text && *end == '\0' && std::isfinite(*number);
}

int main(int argc, char **argv) {
    std::string engine;
    SoundRenderer::Job job;
    job.folder = ".";
    bool rendering = false, asWritten = false, rpmSet = false, endRpmSet = false, estimate = false;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        const char *value = (i + 1 < argc) ? argv[i + 1] : nullptr;
        if (argument == "--help" || argument == "-h") {
            fputs(Usage, stdout);
            return 0;
        }
        else if (argument == "--as-written") {
            asWritten = true;
            continue;
        }
        else if (argument == "--report") {
            job.report = true;
            continue;
        }
        else if (argument == "--estimate") {
            estimate = true;
            continue;
        }
        else if (argument.compare(0, 2, "--") != 0) {
            engine = argument;
            continue;
        }

        bool known = value != nullptr;
        if (known) {
            ++i;
            double number = 0;
            const bool isNumber = readNumber(value, &number);
            if (argument == "--render") {
                rendering = true;
                known = false;
                for (int scene = 0; scene < (int)SoundRenderer::Scene::Count; ++scene) {
                    if (strcmp(value, SoundRenderer::getSceneName((SoundRenderer::Scene)scene)) != 0) continue;
                    job.scene = (SoundRenderer::Scene)scene;
                    known = true;
                }
            }
            else if (argument == "--out") job.folder = value;
            else if (argument == "--seconds") { job.seconds = std::max(0.1, number); known = isNumber; }
            else if (argument == "--rpm") { job.rpm = std::max(100.0, number); known = rpmSet = isNumber; }
            else if (argument == "--end-rpm") { job.endRpm = std::max(100.0, number); known = endRpmSet = isNumber; }
            else if (argument == "--throttle") { job.throttle = std::clamp(number, 0.0, 1.0); known = isNumber; }
            else if (argument == "--gain") {
                job.mix.automaticLevel = false;
                job.mix.gain = (float)number;
                known = isNumber;
            }
            else if (argument == "--pipes") {
                known = job.simulation.setsPipes = pipe_model::fromName(value, &job.simulation.pipes);
            }
            else if (argument == "--frequency") known = isNumber && (job.simulation.frequency = number) >= 1000;
            else if (argument == "--fluid-steps") known = (job.simulation.fluidSteps = atoi(value)) > 0;
            else if (argument == "--threads") known = (job.threads = atoi(value)) > 0;
            else known = false;
        }
        if (!known) {
            fputs(Usage, stderr);
            fprintf(stderr, "\nCan't use %s%s%s.\n", argument.c_str(), value != nullptr ? " " : "", value != nullptr ? value : "");
            return 2;
        }
    }

    if (!engine_loader::findDataPath(argv[0])) {
        fprintf(stderr, "Can't find the es and assets folders. Set ENGINE_SIM_DATA to the folder that holds them.\n");
        return 1;
    }

    if (rendering) {
        return render(
            job, engine.empty() ? engine_loader::defaultEngine() : engine, asWritten, rpmSet, endRpmSet, estimate);
    }

    EngineSimApplication application;
    if (!application.initialize(engine)) return 1;
    application.run();
    application.destroy();
    return 0;
}
