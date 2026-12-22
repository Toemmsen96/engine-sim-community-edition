// Sends the same pulse through a GasPipe and a WaveguidePipe of the same sections and prints, in third octaves,
// how much of it each passes, and the difference: what the waveguide's losses are fitted against.
//
//   waveguide-fit <case> [temperature K] [Euler cell m] [pulse Pa] [pulse s] [steady Pa]
//       from a volume at one end to the open air at the other, radiated. The cases are the M50's exhaust
//       (m50, m50-nomuffler, m50-muffleronly) and intake ducts (m50-intake, at 298 K), a plain pipe (plain), a
//       silencer of absorption 0.3, 0.5 and 0.8 (packed03, packed05, packed08) and a catalyst (honeycomb).
//   waveguide-fit transmission <packed|honeycomb|plain|wide> [absorption] [temperature K] [outer in] [length m] [pulse Pa]
//       through one section between plain pipes of 2 in, measured before and after it, the echoes gated out.
//       wide is a plain section `outer` wide, into which the pipe widens at once.
//   waveguide-fit fit <packed|honeycomb> [absorption] [temperature K] [outer in] [length m] [order]
//       searches the loss filter that passes most nearly what the GasPipe section does.
//
// It isn't part of the build:
//   clang++ -O3 -std=c++17 -Iinclude tools/waveguide_fit.cpp src/gas_pipe.cpp src/waveguide_pipe.cpp \
//       src/gas_system.cpp -o build/waveguide-fit

#include "../include/gas_pipe.h"
#include "../include/waveguide_pipe.h"
#include "../include/constants.h"
#include "../include/units.h"

#include <cmath>
#include <complex>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {
    constexpr double Atmosphere = 101325.0;
    constexpr double Step = 1.0 / 80000;
    constexpr double Seconds = 0.25;

    double area(double diameter) { return constants::pi * diameter * diameter / 4; }

    GasPipe::Section plain(double length, double diameter) {
        GasPipe::Section s;
        s.length = length;
        s.area = area(diameter);
        return s;
    }

    GasPipe::Section packed(double length, double core, double outer, double absorption) {
        GasPipe::Section s = plain(length, core);
        s.kind = GasPipe::Kind::Packed;
        s.packingArea = area(outer) - area(core);
        s.packing = absorption;
        return s;
    }

    GasPipe::Section honeycomb(double length, double diameter) {
        GasPipe::Section s = plain(length, diameter);
        s.kind = GasPipe::Kind::Honeycomb;
        s.channelDiameter = 0.0011;
        return s;
    }

    std::vector<GasPipe::Section> sections(const std::string &name) {
        const double inch = 0.0254, pipe = 2 * inch;
        if (name == "plain") return { plain(2.0, pipe) };
        if (name == "packed03") return { plain(0.5, pipe), packed(0.45, pipe, 5.5 * inch, 0.3), plain(0.5, pipe) };
        if (name == "packed05") return { plain(0.5, pipe), packed(0.45, pipe, 5.5 * inch, 0.5), plain(0.5, pipe) };
        if (name == "packed08") return { plain(0.5, pipe), packed(0.45, pipe, 5.5 * inch, 0.8), plain(0.5, pipe) };
        if (name == "honeycomb") return { plain(0.5, pipe), honeycomb(0.3, 4.5 * inch), plain(0.5, pipe) };
        if (name == "m50-nomuffler") {
            return { plain(0.3, pipe), honeycomb(0.3, 2.3 * inch), plain(1.1, pipe), packed(0.45, pipe, 2.3 * inch, 0.5),
                     plain(1.3, pipe), plain(0.45, pipe), plain(0.25 + 0.3 * pipe, pipe) };
        }
        if (name == "m50-muffleronly") {
            return { plain(3.15, pipe), packed(0.45, pipe, 5.5 * inch, 0.3), plain(0.25 + 0.3 * pipe, pipe) };
        }
        if (name == "m50-intake") {
            // From the throttle out: the tube, the airbox and the snorkel, which the air outside lengthens.
            return { plain(0.5, 0.075), plain(0.42, 0.2), plain(0.25 + 0.3 * 0.07, 0.07) };
        }
        if (name == "m50") {
            return { plain(0.3, pipe), honeycomb(0.3, 2.3 * inch), plain(1.1, pipe), packed(0.45, pipe, 2.3 * inch, 0.5),
                     plain(1.3, pipe), packed(0.45, pipe, 5.5 * inch, 0.3), plain(0.25 + 0.3 * pipe, pipe) };
        }
        return {};
    }

    // The radiated sound at 1 m from the outside air pushed away each step, and the pulse that made it.
    template <typename Pipe, typename Params>
    std::vector<double> radiate(Pipe &pipe, Params params, double temperature, std::vector<double> *input,
                                double amplitude = 100.0, double width = 3e-5, double steady = 0) {
        params.temperature = params.wallTemperature = temperature;
        params.heatTransfer = 0;
        pipe.initialize(params);
        GasSystem tank;
        const int n = static_cast<int>(Seconds / Step);
        std::vector<double> out;
        double last = 0;
        input->clear();
        for (int k = 0; k < n; ++k) {
            // A pulse of 100 Pa and 0.03 ms, from a volume that stays: short enough to carry the highs up to
            // 8 kHz well above what the solvers leave behind.
            const double t = k * Step - 6 * width;
            const double pulse = amplitude * std::exp(-0.5 * t * t / (width * width));
            input->push_back(pulse);
            tank.initialize(Atmosphere + steady + pulse, 1000.0, temperature);
            typename Pipe::End start, end;
            start.type = Pipe::End::Type::Volume;
            start.volume = &tank;
            end.type = Pipe::End::Type::Open;
            pipe.step(Step, start, end);
            const double flow = pipe.endDisplaced() / Step;
            out.push_back((flow - last) / Step / (4 * constants::pi));
            last = flow;
        }
        return out;
    }

    // Third-octave levels (dB) of out over in, from 100 Hz to 10 kHz.
    std::vector<double> response(const std::vector<double> &out, const std::vector<double> &in, std::vector<double> *centres) {
        const int n = static_cast<int>(out.size());
        std::vector<double> levels;
        centres->clear();
        for (double c = 100; c < 10500; c *= std::pow(2.0, 1.0 / 3)) {
            double num = 0, den = 0;
            for (double f = c / std::pow(2.0, 1.0 / 6); f < c * std::pow(2.0, 1.0 / 6); f += 1.0 / Seconds) {
                std::complex<double> o = 0, i = 0;
                const std::complex<double> w = std::polar(1.0, -2 * constants::pi * f * Step);
                std::complex<double> z = 1;
                for (int k = 0; k < n; ++k, z *= w) {
                    o += out[k] * z;
                    i += in[k] * z;
                }
                num += std::norm(o);
                den += std::norm(i);
            }
            centres->push_back(c);
            levels.push_back(10 * std::log10(num / den + 1e-30));
        }
        return levels;
    }
}

// The transmission of one section (dB, third octaves): a pulse along 6 m of plain pipe into it and 6 m out of
// it, the pressure 1 m after it over that 1 m before it, each only until the ends' reflections come back.
// How loud the pulse of transmission() is (Pa): low enough to stay linear unless asked otherwise.
double Loudness = 100.0;

std::vector<double> transmission(bool waveguide, const GasPipe::Section &section, double temperature, std::vector<double> *centres,
                                 const WaveguidePipe::Loss *loss = nullptr) {
    const double pipe = 0.0508, lead = 6.0, probe = 1.0;
    std::vector<GasPipe::Section> s = { plain(lead, pipe), section, plain(lead, pipe) };
    std::vector<double> before, after;
    GasSystem tank;
    // The speed of sound, near enough for timing (the ends' answers and the gate).
    const double c = std::sqrt(1.38 * 8.314 / 0.029 * temperature);
    const int n = static_cast<int>(2 * (lead - probe) / c / Step);  // before the far ends answer
    GasPipe euler;
    WaveguidePipe wave;
    // A wave pipe split where the probes are, so that its pressure there can be read.
    std::vector<GasPipe::Section> split = { plain(lead - probe, pipe), plain(probe, pipe), section, plain(probe, pipe), plain(lead - probe, pipe) };
    if (waveguide) {
        WaveguidePipe::Parameters p;
        p.sections = split;
        if (loss != nullptr) p.losses = { {}, {}, *loss, {}, {} };
        p.temperature = p.wallTemperature = temperature;
        p.heatTransfer = 0;
        wave.initialize(p);
    }
    else {
        GasPipe::Parameters p;
        p.sections = s;
        p.cellLength = GasPipe::CellLength;
        p.temperature = p.wallTemperature = temperature;
        p.heatTransfer = 0;
        euler.initialize(p);
    }
    const int first = static_cast<int>(std::lround((lead - probe) / GasPipe::CellLength));
    const int last = first + static_cast<int>(std::lround((probe + section.length + probe) / GasPipe::CellLength));
    for (int k = 0; k < n; ++k) {
        const double t = (k - 40) * Step;
        tank.initialize(Atmosphere + Loudness * std::exp(-0.5 * t * t / (1e-4 * 1e-4)), 1000.0, temperature);
        GasPipe::End start;
        start.type = GasPipe::End::Type::Volume;
        start.volume = &tank;
        if (waveguide) {
            wave.step(Step, start, {});
            before.push_back(wave.pressureAt(1) - Atmosphere);
            after.push_back(wave.pressureAt(4) - Atmosphere);
        }
        else {
            euler.step(Step, start, {});
            before.push_back(euler.pressure(first) - Atmosphere);
            after.push_back(euler.pressure(last) - Atmosphere);
        }
    }
    // Each probe only until the wave back from the section reaches the first (it would count twice).
    const int back = static_cast<int>(2 * probe / c / Step);
    std::vector<double> gated(before);
    for (size_t k = 0; k < gated.size(); ++k) {
        double peak = 0;
        size_t at = 0;
        for (size_t j = 0; j < before.size(); ++j) if (std::abs(before[j]) > peak) { peak = std::abs(before[j]); at = j; }
        if (k > at + back / 2) gated[k] = 0;
    }
    return response(after, gated, centres);
}

// The loss that brings the waveguide's transmission of a section nearest GasPipe's, in the RMS of their
// difference in dB over the third octaves from 100 Hz to 4 kHz.
void fit(const GasPipe::Section &section, double temperature, int onlyOrder) {
    std::vector<double> centres;
    const std::vector<double> target = transmission(false, section, temperature, &centres);
    double best = 1e9;
    WaveguidePipe::Loss bestLoss;
    for (int order = 0; order <= WaveguidePipe::MaxLossOrder; ++order) {
        if (onlyOrder >= 0 && order != onlyOrder) continue;
        for (double cutoff = 30; cutoff < 6000; cutoff *= std::pow(2.0, 1.0 / 4)) {
            for (double pass : { 0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9 }) {
                if (order == 0 && (cutoff > 30 || pass > 0)) continue;
                const WaveguidePipe::Loss loss = { cutoff, pass, static_cast<double>(order) };
                const std::vector<double> got = transmission(true, section, temperature, &centres, &loss);
                double error = 0;
                int n = 0;
                for (size_t i = 0; i < centres.size(); ++i) {
                    if (centres[i] < 95 || centres[i] > 4100) continue;
                    error += (got[i] - target[i]) * (got[i] - target[i]);
                    ++n;
                }
                error = std::sqrt(error / n);
                if (error < best) {
                    best = error;
                    bestLoss = loss;
                }
            }
        }
    }
    const std::vector<double> got = transmission(true, section, temperature, &centres, &bestLoss);
    printf("best: cutoff %.0f Hz, pass %.3f, order %.0f: %.2f dB RMS\n", bestLoss.cutoff, bestLoss.pass, bestLoss.order, best);
    for (size_t i = 0; i < centres.size(); ++i) {
        if (centres[i] < 95 || centres[i] > 4100) continue;
        printf("%8.0f %8.1f %8.1f %+8.1f\n", centres[i], target[i], got[i], got[i] - target[i]);
    }
}

int main(int argc, char **argv) {
    if (argc > 1 && std::string(argv[1]) == "fit") {
        // waveguide-fit fit <packed|honeycomb> [absorption] [temperature] [outer diameter, inches] [length, m] [order]
        const std::string kind = argv[2];
        const double absorption = (argc > 3) ? atof(argv[3]) : 0.5;
        const double temperature = (argc > 4) ? atof(argv[4]) : 600.0;
        const double outer = (argc > 5) ? atof(argv[5]) : 5.5;
        const double length = (argc > 6) ? atof(argv[6]) : 0.45;
        const int order = (argc > 7) ? atoi(argv[7]) : -1;
        fit((kind == "packed") ? packed(length, 0.0508, outer * 0.0254, absorption) : honeycomb(0.3, 4.5 * 0.0254), temperature, order);
        return 0;
    }
    if (argc > 1 && std::string(argv[1]) == "transmission") {
        // waveguide-fit transmission <packed|honeycomb|plain> [absorption] [temperature] [outer, inches] [length]
        //     [loudness, Pa]
        const std::string kind = argv[2];
        const double absorption = (argc > 3) ? atof(argv[3]) : 0.5;
        const double temperature = (argc > 4) ? atof(argv[4]) : 600.0;
        const double outer = (argc > 5) ? atof(argv[5]) : (kind == "packed") ? 5.5 : 4.5;
        const double length = (argc > 6) ? atof(argv[6]) : 0.45;
        if (argc > 7) Loudness = atof(argv[7]);
        const GasPipe::Section section = (kind == "packed") ? packed(length, 0.0508, outer * 0.0254, absorption)
            : (kind == "honeycomb") ? honeycomb(length, outer * 0.0254)
            : (kind == "wide") ? plain(length, outer * 0.0254) : plain(1.0, 0.0508);
        std::vector<double> centres;
        const std::vector<double> a = transmission(false, section, temperature, &centres);
        const std::vector<double> b = transmission(true, section, temperature, &centres);
        printf("%8s %8s %8s %8s\n", "Hz", "euler", "wave", "diff");
        for (size_t i = 0; i < centres.size(); ++i) printf("%8.0f %8.1f %8.1f %+8.1f\n", centres[i], a[i], b[i], b[i] - a[i]);
        return 0;
    }
    if (argc < 2) {
        fprintf(stderr, "waveguide-fit <m50|plain|packed03|packed05|packed08|honeycomb> [temperature]\n");
        return 1;
    }
    const std::vector<GasPipe::Section> s = sections(argv[1]);
    if (s.empty()) return 1;
    const double temperature = (argc > 2) ? atof(argv[2]) : 600.0;

    std::vector<double> in, centres;
    GasPipe euler;
    GasPipe::Parameters ep;
    ep.sections = s;
    // A finer grid for Euler, to see what its cells leave out.
    ep.cellLength = (argc > 3) ? atof(argv[3]) : GasPipe::CellLength;
    ep.ambientTemperature = 298.15;
    // A pulse as loud and as long as an exhaust valve's, to see what the waves' own steepening adds.
    const double amplitude = (argc > 4) ? atof(argv[4]) : 100.0;
    const double width = (argc > 5) ? atof(argv[5]) : 3e-5;
    // A steady overpressure behind it (Pa), which blows gas through as an engine's exhaust does.
    const double steady = (argc > 6) ? atof(argv[6]) : 0.0;
    const std::vector<double> a = response(radiate(euler, ep, temperature, &in, amplitude, width, steady), in, &centres);

    WaveguidePipe wave;
    WaveguidePipe::Parameters wp;
    wp.sections = s;
    // The waveguide's open end lags by itself as the air outside moves with it (see ExhaustSystem).
    const std::string name = argv[1];
    if (name == "m50-intake") wp.sections.back().length -= 0.3 * 0.07;
    else if (name.rfind("m50", 0) == 0) wp.sections.back().length -= 0.3 * 0.0508;
    wp.ambientTemperature = 298.15;
    const std::vector<double> b = response(radiate(wave, wp, temperature, &in, amplitude, width, steady), in, &centres);

    printf("%8s %8s %8s %8s\n", "Hz", "euler", "wave", "diff");
    for (size_t i = 0; i < centres.size(); ++i) printf("%8.0f %8.1f %8.1f %+8.1f\n", centres[i], a[i], b[i], b[i] - a[i]);
    return 0;
}
