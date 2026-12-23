#include <gtest/gtest.h>

#include "../include/waveguide_pipe.h"
#include "../include/constants.h"

#include <algorithm>
#include <cmath>
#include <type_traits>
#include <vector>

namespace {
    constexpr double Atmosphere = 101325.0;
    constexpr double Room = 300.0;
    constexpr double Step = 1.0 / 48000;

    WaveguidePipe::Section plain(double length, double diameter) {
        WaveguidePipe::Section s;
        s.length = length;
        s.area = constants::pi * diameter * diameter / 4;
        return s;
    }

    void initialize(WaveguidePipe &p, std::vector<WaveguidePipe::Section> sections, double pressure = Atmosphere) {
        WaveguidePipe::Parameters params;
        params.sections = sections;
        params.pressure = pressure;
        params.temperature = Room;
        params.wallTemperature = Room;
        params.heatTransfer = 0;
        params.ambientTemperature = Room;
        p.initialize(params);
    }

    double soundSpeed(double T) {
        const double gamma = GasSystem::heatCapacityRatioAt(T);
        return std::sqrt(gamma * constants::R * T / WaveguidePipe::molarMass());
    }

    // A wide volume whose pressure makes a smooth pulse of this height and width (s) about the air's, and is
    // then shut: its sound in the pipe, step after step.
    struct Pulser {
        GasSystem tank;
        double height, width;
        int k = 0;

        WaveguidePipe::End next() {
            WaveguidePipe::End e;
            const double t = k++ * Step - 4 * width;
            if (t > 4 * width) return e;
            tank.initialize(Atmosphere + height * std::exp(-0.5 * t * t / (width * width)), 1000.0, Room);
            e.type = WaveguidePipe::End::Type::Volume;
            e.volume = &tank;
            return e;
        }
    };

    double level(const std::vector<double> &x, double frequency) {
        double re = 0, im = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            const double phase = 2 * constants::pi * frequency * i * Step;
            re += x[i] * std::cos(phase);
            im += x[i] * std::sin(phase);
        }
        return std::hypot(re, im);
    }
}

TEST(WaveguidePipeTests, GasAtRestStaysAtRest) {
    WaveguidePipe p;
    initialize(p, { plain(0.5, 0.05), plain(0.3, 0.15), plain(0.4, 0.04) });
    for (int k = 0; k < 4800; ++k) p.step(Step, {}, {});
    for (int i = 0; i < p.sectionCount(); ++i) {
        EXPECT_NEAR(p.pressureAt(i), Atmosphere, 1e-3);
        EXPECT_NEAR(p.flowAt(i), 0.0, 1e-9);
    }
}

// A pipe shut at one end and open at the other sounds at c / 4L and its odd multiples, L a little longer than
// the pipe for the air just outside its mouth that moves with it (0.6 of its radius).
TEST(WaveguidePipeTests, AClosedOpenPipeSoundsAtItsQuarterWaves) {
    const double length = 1.0, diameter = 0.05;
    WaveguidePipe p;
    initialize(p, { plain(length, diameter) });
    Pulser pulser{ {}, 200.0, 0.0002 };
    WaveguidePipe::End open;
    open.type = WaveguidePipe::End::Type::Open;
    std::vector<double> pressure;
    for (int k = 0; k < 48000; ++k) {
        p.step(Step, pulser.next(), open);
        pressure.push_back(p.pressureAt(0) - Atmosphere);
    }
    const double fundamental = soundSpeed(Room) / (4 * (length + 0.3 * diameter));
    for (int n = 1; n <= 5; n += 2) {
        double best = 0, at = 0;
        for (double f = 0.8 * n * fundamental; f < 1.2 * n * fundamental; f += 0.25) {
            const double l = level(pressure, f);
            if (l > best) { best = l; at = f; }
        }
        EXPECT_NEAR(at / (n * fundamental), 1.0, 0.03) << "the resonance near " << n * fundamental << " Hz";
    }
}

// Steady flow from one closed volume to another through a pipe that widens and narrows, for ten seconds: what
// leaves one arrives in the other or is in the pipe.
TEST(WaveguidePipeTests, FlowBetweenVolumesKeepsTheMass) {
    WaveguidePipe p;
    initialize(p, { plain(0.4, 0.04), plain(0.3, 0.12), plain(0.5, 0.05) });
    GasSystem from, to;
    from.initialize(Atmosphere + 20000.0, 0.5, Room);
    to.initialize(Atmosphere, 0.5, Room);
    WaveguidePipe::End start, end;
    start.type = WaveguidePipe::End::Type::Volume;
    start.volume = &from;
    end.type = WaveguidePipe::End::Type::Orifice;
    end.volume = &to;
    end.flowK = 0.3 * plain(0.5, 0.05).area / std::sqrt(WaveguidePipe::molarMass());
    p.step(Step, start, end);
    const double mass = from.mass() + to.mass() + p.totalMass();
    for (int k = 0; k < 480000; ++k) p.step(Step, start, end);
    EXPECT_GT(to.mass() - 0.5 * Atmosphere * WaveguidePipe::molarMass() / (constants::R * Room), 0.01);
    EXPECT_NEAR((from.mass() + to.mass() + p.totalMass()) / mass, 1.0, 1e-4);
}

// A small volume (5 cc, as a cylinder near the top) at 3 bar behind a wide pipe that is open at its far end, in
// steps of 25 us: in one step the pipe could take more than would bring the volume down to its face. The
// volume must empty smoothly, not fall below nothing, nor swing about from one step to the next.
TEST(WaveguidePipeTests, ASmallVolumeEmptiesSmoothlyIntoAWidePipe) {
    constexpr double Coarse = 25e-6;
    WaveguidePipe p;
    initialize(p, { plain(0.3, 0.05) });
    GasSystem small;
    small.initialize(3 * Atmosphere, 5e-6, Room);
    WaveguidePipe::End start;
    start.type = WaveguidePipe::End::Type::Volume;
    start.volume = &small;
    WaveguidePipe::End open;
    open.type = WaveguidePipe::End::Type::Open;
    std::vector<double> pressure;
    for (int k = 0; k < 400; ++k) {
        p.step(Coarse, start, open);
        pressure.push_back(small.pressure());
    }
    int swings = 0;
    for (size_t k = 0; k < pressure.size(); ++k) {
        ASSERT_TRUE(std::isfinite(pressure[k]));
        EXPECT_GT(pressure[k], 0.5 * Atmosphere);
        if (k >= 2 && (pressure[k] - pressure[k - 1]) * (pressure[k - 1] - pressure[k - 2]) < 0
            && std::abs(pressure[k] - pressure[k - 1]) > 1000) {
            ++swings;
        }
    }
    EXPECT_LE(swings, 2);
    EXPECT_LT(pressure.back(), 1.3 * Atmosphere);
}

// An intake runner with a silencer, under the plenum's vacuum, between the plenum and a cylinder that breathes
// through its valve, for ten seconds: the vacuum must not leak away through the losses, which would make air
// from nothing. What changes the mass a little is the gas warming, as the piston's work is lost in the valve.
TEST(WaveguidePipeTests, ARunnerUnderVacuumKeepsTheMass) {
    WaveguidePipe p;
    WaveguidePipe::Section runner = plain(0.35, 0.04);
    WaveguidePipe::Section packed = plain(0.2, 0.08);
    packed.kind = WaveguidePipe::Kind::Packed;
    packed.packing = 0.5;
    packed.packingArea = packed.area;
    WaveguidePipe::Parameters params;
    params.sections = { runner, packed, runner };
    params.pressure = Atmosphere - 50000.0;
    params.temperature = params.wallTemperature = params.ambientTemperature = Room;
    p.initialize(params);
    GasSystem plenum, cylinder;
    plenum.initialize(Atmosphere - 50000.0, 0.004, Room);
    cylinder.initialize(Atmosphere - 50000.0, 0.0005, Room);
    WaveguidePipe::End start, valve;
    start.type = WaveguidePipe::End::Type::Volume;
    start.volume = &plenum;
    valve.type = WaveguidePipe::End::Type::Orifice;
    valve.volume = &cylinder;
    const double wide = runner.area / std::sqrt(WaveguidePipe::molarMass());
    p.step(Step, start, valve);
    const double mass = plenum.mass() + cylinder.mass() + p.totalMass();
    for (int k = 0; k < 480000; ++k) {
        // The cylinder sweeps a tenth of itself 50 times a second, its valve open while it grows.
        const double phase = 2 * constants::pi * (k % 960) / 960.0;
        cylinder.changeVolume(0.00005 * (std::cos(phase) - std::cos(phase - 2 * constants::pi / 960)));
        valve.flowK = (std::sin(phase) < 0) ? 0.5 * wide : 0.0;
        p.step(Step, start, valve);
        ASSERT_TRUE(std::isfinite(p.endMassFlow()));
    }
    EXPECT_NEAR((plenum.mass() + cylinder.mass() + p.totalMass()) / mass, 1.0, 0.005);
    EXPECT_LT(plenum.pressure(), Atmosphere - 40000.0);
}

// A pulse between two closed ends, in a plain pipe, loses nothing but what the reading between samples takes;
// a silencer's packing takes its moving part but not the gas it brought, which stays in the pipe.
TEST(WaveguidePipeTests, APulseLosesOnlyWhatTheSectionsTake) {
    for (const bool packed : { false, true }) {
        WaveguidePipe p;
        WaveguidePipe::Section middle = plain(0.5, 0.05);
        if (packed) {
            // A silencer of 5.5 inches around a 2 inch core.
            middle.kind = WaveguidePipe::Kind::Packed;
            middle.packing = 0.5;
            middle.packingArea = plain(0.5, 5.5 * 0.0254).area - middle.area;
        }
        initialize(p, { plain(0.5, 0.05), middle, plain(0.5, 0.05) });
        Pulser pulser{ {}, 300.0, 0.0002 };
        const double before = p.totalMass();
        double first = 0, last = 0, after = 0;
        const int roundTrip = static_cast<int>(2 * 1.5 / soundSpeed(Room) / Step);
        for (int k = 0; k < 21 * roundTrip; ++k) {
            p.step(Step, pulser.next(), {});
            const double at = std::abs(p.endPressure() - Atmosphere);
            if (k < roundTrip) first = std::max(first, at);
            if (k == roundTrip) after = p.totalMass();
            if (k >= 20 * roundTrip) last = std::max(last, at);
            ASSERT_TRUE(std::isfinite(at));
        }
        if (!packed) {
            // Its front steepens on the way, which sharpens its peak: with nothing to lose at a shock, a little
            // higher than it started.
            EXPECT_GT(last / first, 0.9);
            EXPECT_LT(last / first, 1.08);
        }
        else {
            EXPECT_LT(last / first, 0.5);
        }
        EXPECT_GT(after - before, 0.0);
        EXPECT_NEAR((p.totalMass() - before) / (after - before), 1.0, 0.05);
    }
}

// A strong steady flow (about Mach 0.35) through many junctions: every section counts the gas that its pressure and
// temperature say it holds. The walls' friction lowers the density along the pipe, and each side of a junction must
// count the flow at its own: at one density for both, the waves lost gas at every junction, each section counted a
// tenth more than it held (four times as much under a full load), and the pipes blew up in the end.
TEST(WaveguidePipeTests, SectionsHoldTheGasTheyCountInAStrongFlow) {
    WaveguidePipe p;
    const WaveguidePipe::Section piece = plain(0.25, 0.05);
    initialize(p, std::vector<WaveguidePipe::Section>(8, piece));
    GasSystem tank;
    WaveguidePipe::End start, end;
    start.type = WaveguidePipe::End::Type::Orifice;
    start.volume = &tank;
    start.flowK = 0.4 * piece.area / std::sqrt(WaveguidePipe::molarMass());
    end.type = WaveguidePipe::End::Type::Open;
    for (int k = 0; k < 48000; ++k) {
        tank.initialize(Atmosphere + 60000.0, 1000.0, Room);
        p.step(Step, start, end);
    }
    EXPECT_GT(p.endMassFlow(), 0.2);
    double held = 0;
    for (int i = 0; i < p.sectionCount(); ++i) {
        held += p.pressureAt(i) * WaveguidePipe::molarMass() / (constants::R * p.temperature(i)) * piece.area * piece.length;
    }
    EXPECT_NEAR(p.totalMass() / held, 1.0, 0.02);
}

// A steady flow passes a change of width as easily as GasPipe's: speeding up into the narrower pipe takes
// pressure, and slowing down into the wider gives some of it back. With the jet's loss alone, a pipe that widens
// let a fifth too little through, and one that narrows a third too much.
TEST(WaveguidePipeTests, ASteadyFlowPassesAChangeOfWidthAsGasPipesDoes) {
    for (const bool widens : { true, false }) {
        const std::vector<WaveguidePipe::Section> sections =
            widens ? std::vector<WaveguidePipe::Section>{ plain(0.7, 0.05), plain(0.7, 0.075) }
                   : std::vector<WaveguidePipe::Section>{ plain(0.7, 0.075), plain(0.7, 0.05) };
        WaveguidePipe wave;
        initialize(wave, sections);
        GasPipe gas;
        GasPipe::Parameters params;
        params.sections = sections;
        params.temperature = params.wallTemperature = params.ambientTemperature = Room;
        params.heatTransfer = 0;
        gas.initialize(params);

        GasSystem tank;
        WaveguidePipe::End start, end;
        start.type = WaveguidePipe::End::Type::Orifice;
        start.volume = &tank;
        start.flowK = 0.8 * sections[0].area / std::sqrt(WaveguidePipe::molarMass());
        end.type = WaveguidePipe::End::Type::Open;
        double byWave = 0, byGas = 0;
        constexpr int Steps = 28800;
        for (int k = 0; k < Steps; ++k) {
            tank.initialize(Atmosphere + 5000.0, 1000.0, Room);
            wave.step(Step, start, end);
            gas.step(Step, start, end);
            if (k < Steps / 2) continue;
            byWave += wave.endMass();
            byGas += gas.endMass();
        }
        EXPECT_GT(byGas, 0.0);
        EXPECT_NEAR(byWave / byGas, 1.0, 0.05) << (widens ? "widens" : "narrows");
    }
}

// A silencer with a strong flow through it (about Mach 0.2) takes as much of a tone as GasPipe's: the gas that comes
// back out of the packing has no speed along the pipe, and a wave that rides the flow loses less by that. Without
// it, half a metre took 41 dB of 1 kHz instead of 29, and exhausts at full load were dull.
TEST(WaveguidePipeTests, ASilencerInAFlowTakesAsMuchAsGasPipes) {
    constexpr double Frequency = 1000.0, T = 600.0, FluidStep = 12.5e-6;
    WaveguidePipe::Section packed = plain(0.4, 0.05);
    packed.kind = GasPipe::Kind::Packed;
    packed.packingArea = constants::pi * (0.14 * 0.14 - 0.05 * 0.05) / 4;
    packed.packing = 0.5;
    const std::vector<WaveguidePipe::Section> sections = { plain(0.5, 0.05), packed, plain(0.5, 0.05) };
    const auto levelOf = [&](auto &pipe) {
        GasSystem tank;
        WaveguidePipe::End start, end;
        start.type = WaveguidePipe::End::Type::Orifice;
        start.volume = &tank;
        start.flowK = 0.4 * packed.area / std::sqrt(WaveguidePipe::molarMass());
        end.type = WaveguidePipe::End::Type::Open;
        std::vector<double> flow;
        constexpr int Steps = 20000, Kept = 8000;
        for (int k = 0; k < Steps; ++k) {
            const double t = k * FluidStep;
            tank.initialize(
                Atmosphere + 20000.0 + 200.0 * std::sin(2 * constants::pi * Frequency * t), 1000.0, T);
            pipe.step(FluidStep, start, end);
            if (k >= Steps - Kept) flow.push_back(pipe.endDisplaced() / FluidStep);
        }
        double re = 0, im = 0;
        for (int k = 0; k < Kept; ++k) {
            const double window = 1 - std::cos(2 * constants::pi * k / Kept);
            re += window * flow[k] * std::cos(2 * constants::pi * Frequency * k * FluidStep);
            im += window * flow[k] * std::sin(2 * constants::pi * Frequency * k * FluidStep);
        }
        return 10 * std::log10(re * re + im * im);
    };
    WaveguidePipe wave;
    WaveguidePipe::Parameters waveParams;
    waveParams.sections = sections;
    waveParams.temperature = waveParams.wallTemperature = T;
    wave.initialize(waveParams);
    GasPipe gas;
    GasPipe::Parameters gasParams;
    gasParams.sections = sections;
    gasParams.temperature = gasParams.wallTemperature = T;
    gas.initialize(gasParams);
    EXPECT_NEAR(levelOf(wave), levelOf(gas), 3.5);
}

// An exhaust that draws in cold air between its pulses has to push it out with the next one, three times as dense as its
// gas. Mixed into the sections' gas instead, the air made harmonics of its own; and with the waves' means turned as the
// air came in, they passed it in a third of their time.
TEST(WaveguidePipeTests, AirDrawnIntoAnExhaustSoundsAsInGasPipes) {
    constexpr double Frequency = 100.0, T = 1000.0, FluidStep = 12.5e-6;
    constexpr int Harmonics = 12, Period = 800;
    const auto levels = [&](auto &pipe) {
        GasSystem tank;
        WaveguidePipe::End start, end;
        start.type = WaveguidePipe::End::Type::Volume;
        start.volume = &tank;
        end.type = WaveguidePipe::End::Type::Open;
        std::vector<double> flow;
        for (int k = 0; k < 20 * Period; ++k) {
            const double phase = 2 * constants::pi * Frequency * k * FluidStep;
            tank.initialize(Atmosphere + 30000.0 * (0.2 + std::sin(phase) + 0.5 * std::sin(2 * phase)), 1000.0, T);
            pipe.step(FluidStep, start, end);
            if (k >= 16 * Period) flow.push_back(pipe.endDisplaced());
        }
        std::vector<double> result;
        for (int h = 1; h <= Harmonics; ++h) {
            double re = 0, im = 0;
            for (size_t k = 0; k < flow.size(); ++k) {
                const double phase = 2 * constants::pi * h * static_cast<double>(k) / Period;
                re += flow[k] * std::cos(phase);
                im += flow[k] * std::sin(phase);
            }
            result.push_back(20 * std::log10(std::hypot(re, im)));
        }
        return result;
    };
    const std::vector<WaveguidePipe::Section> sections = { plain(0.6, 0.05), plain(0.25, 0.05) };
    const auto wave = [&](bool drawsAir) {
        WaveguidePipe pipe;
        WaveguidePipe::Parameters params;
        params.sections = sections;
        params.temperature = params.wallTemperature = T;
        params.drawsAir = drawsAir;
        pipe.initialize(params);
        return levels(pipe);
    };
    GasPipe gas;
    GasPipe::Parameters params;
    params.sections = sections;
    params.temperature = params.wallTemperature = T;
    gas.initialize(params);
    const std::vector<double> right = levels(gas), with = wave(true), without = wave(false);
    double off = 0, offWithout = 0;
    for (int h = 0; h < Harmonics; ++h) {
        off += std::abs(with[h] - right[h]) / Harmonics;
        offWithout += std::abs(without[h] - right[h]) / Harmonics;
    }
    EXPECT_NEAR(with[0], right[0], 2.5);
    EXPECT_NEAR(with[1], right[1], 2.5);
    // 3.8 dB, 5.7 with the means turned as the waves, and 8.8 without following it.
    EXPECT_LT(off, 4.7);
    EXPECT_GT(offWithout, 7.0);
}

// As the last of the air drawn in leaves again, the flow jumps: most of what an exhaust sounds of above 1 kHz at low
// speeds. With the front of it 4 cm wide at the open end, it left without a sound.
TEST(WaveguidePipeTests, TheAirLeavingAnExhaustClicksAsInGasPipes) {
    constexpr double Frequency = 50.0, T = 900.0, FluidStep = 12.5e-6;
    constexpr int Period = 1600, Cycles = 4;
    const auto level = [&](auto &pipe) {
        GasSystem tank;
        WaveguidePipe::End start, end;
        start.type = WaveguidePipe::End::Type::Volume;
        start.volume = &tank;
        end.type = WaveguidePipe::End::Type::Open;
        std::vector<double> flow;
        for (int k = 0; k < 16 * Period; ++k) {
            const double phase = 2 * constants::pi * Frequency * k * FluidStep;
            tank.initialize(Atmosphere + 9000.0 * (0.15 + std::sin(phase) + 0.4 * std::sin(2 * phase)), 1000.0, T);
            pipe.step(FluidStep, start, end);
            if (k >= (16 - Cycles) * Period) flow.push_back(pipe.endDisplaced());
        }
        // The power from 2 to 5 kHz.
        double power = 0;
        for (int h = 40; h <= 100; ++h) {
            double re = 0, im = 0;
            for (size_t k = 0; k < flow.size(); ++k) {
                const double phase = 2 * constants::pi * h * static_cast<double>(k) / Period;
                re += flow[k] * std::cos(phase);
                im += flow[k] * std::sin(phase);
            }
            power += re * re + im * im;
        }
        return 10 * std::log10(power);
    };
    const std::vector<WaveguidePipe::Section> sections = { plain(1.3, 0.05) };
    WaveguidePipe wave;
    WaveguidePipe::Parameters waveParams;
    waveParams.sections = sections;
    waveParams.temperature = waveParams.wallTemperature = T;
    waveParams.drawsAir = true;
    wave.initialize(waveParams);
    GasPipe gas;
    GasPipe::Parameters params;
    params.sections = sections;
    params.temperature = params.wallTemperature = T;
    gas.initialize(params);
    // 13 dB below; 25 with its front 4 cm wide.
    EXPECT_NEAR(level(wave), level(gas), 17);
}

// A plenum that swings pushes warm gas a short way into its tube and draws the same gas back out, and air that is
// drawn in fast is cold while it is fast. With what came in mixed at once with all of a section, and counted as warm
// at speed as it was at rest, the tubes and what the engines breathed from them were tens of kelvin too warm.
TEST(WaveguidePipeTests, ASwingingPlenumWarmsItsTubeAsGasPipes) {
    constexpr double FluidStep = 25e-6, Frequency = 150.0;
    const std::vector<WaveguidePipe::Section> sections = { plain(0.4, 0.07), plain(0.3, 0.2), plain(0.2, 0.06) };
    const auto temperatureOf = [&](auto &pipe, const auto &temperature) {
        GasSystem plenum;
        plenum.initialize(Atmosphere, 1.3e-3, 298.0);
        WaveguidePipe::End start, end;
        start.type = WaveguidePipe::End::Type::Orifice;
        start.volume = &plenum;
        start.flowK = GasSystem::k_carb(800.0);
        end.type = WaveguidePipe::End::Type::Open;
        double sum = 0;
        constexpr int Steps = 32000;
        for (int k = 0; k < Steps; ++k) {
            const double drawn = 0.1 * (1 + std::sin(2 * constants::pi * Frequency * k * FluidStep));
            plenum.loseN(drawn * FluidStep / WaveguidePipe::molarMass(), plenum.kineticEnergyPerMol());
            pipe.step(FluidStep, start, end);
            if (k >= Steps / 2) sum += temperature(pipe);
        }
        return sum / (Steps - Steps / 2);
    };
    WaveguidePipe wave;
    WaveguidePipe::Parameters waveParams;
    waveParams.sections = sections;
    waveParams.temperature = 298.0;
    waveParams.wallTemperature = 313.0;
    wave.initialize(waveParams);
    GasPipe gas;
    GasPipe::Parameters gasParams;
    gasParams.sections = sections;
    gasParams.temperature = 298.0;
    gasParams.wallTemperature = 313.0;
    gas.initialize(gasParams);
    // In the middle of the airbox: it was at 335 K, GasPipe's at 299.
    const double waveBox = temperatureOf(wave, [](const WaveguidePipe &p) { return p.temperature(1); });
    const double gasBox = temperatureOf(gas, [](const GasPipe &p) { return p.temperature(p.cellCount() * 11 / 18); });
    EXPECT_NEAR(waveBox, gasBox, 10.0);
}

// Pipes that share a plenum are worked out one after the other in a step. None may gain by its place in that order.
TEST(WaveguidePipeTests, RunnersOnAPlenumShareItsAirEvenly) {
    constexpr double FluidStep = 25e-6, Frequency = 50.0;
    constexpr int Runners = 6, Steps = 24000;
    GasSystem plenum;
    plenum.initialize(Atmosphere, 1e-3, 298.0);
    std::vector<GasSystem> cylinders(Runners);
    std::vector<WaveguidePipe> runners(Runners);
    WaveguideBank bank;
    WaveguidePipe::Parameters params;
    params.sections = { plain(0.5, 0.04) };
    params.temperature = params.wallTemperature = 298.0;
    for (WaveguidePipe &runner : runners) {
        runner.initialize(params);
        bank.add(&runner);
    }
    std::vector<double> air(Runners);
    for (int k = 0; k < Steps; ++k) {
        plenum.initialize(plenum.pressure(), 1e-3, 298.0);
        plenum.gainN((Atmosphere - plenum.pressure()) * 2e-7, plenum.kineticEnergyPerMol());
        for (int i = 0; i < Runners; ++i) {
            // Each draws in its turn.
            const double phase = 2 * constants::pi * (Frequency * k * FluidStep + i / static_cast<double>(Runners));
            cylinders[i].initialize(Atmosphere - 15000.0 * std::max(0.0, std::sin(phase)), 1.0, 298.0);
            WaveguidePipe::End start, end;
            start.type = end.type = WaveguidePipe::End::Type::Orifice;
            start.volume = &plenum;
            start.flowK = GasSystem::k_carb(200.0);
            end.volume = &cylinders[i];
            end.flowK = GasSystem::k_carb(100.0);
            runners[i].prepare(FluidStep, start, end);
        }
        bank.run();
        for (int i = 0; i < Runners; ++i) {
            runners[i].finish();
            if (k >= Steps / 2) air[i] += runners[i].endMass();
        }
    }
    const auto [least, most] = std::minmax_element(air.begin(), air.end());
    EXPECT_GT(*least, 0.0);
    EXPECT_LT(*most / *least - 1, 0.002);
}

// However many threads step the pipes, and when that changes on the way, the gas is the same: also at the volumes that
// pipes on two threads share.
TEST(WaveguidePipeTests, ThreadsGiveTheSameGasToTheBit) {
    constexpr double FluidStep = 25e-6;
    constexpr int Cylinders = 6, Steps = 3000;
    int most = 0;
    const auto gasOf = [&](const std::vector<int> &threads) {
        GasSystem plenum, collectors[2];
        plenum.initialize(Atmosphere, 1e-3, Room);
        for (GasSystem &collector : collectors) collector.initialize(Atmosphere, 5e-4, 900.0);
        std::vector<GasSystem> cylinders(Cylinders);
        // Two exhausts with silencers, an intake, and each cylinder's runner and primary.
        std::vector<WaveguidePipe> pipes(3 + 2 * Cylinders);
        WaveguideBank bank;
        WaveguidePipe::Section silencer = plain(0.6, 0.05);
        silencer.kind = WaveguidePipe::Kind::Packed;
        silencer.packing = 10000;
        silencer.packingArea = 3 * silencer.area;
        for (size_t i = 0; i < pipes.size(); ++i) {
            if (i < 2) initialize(pipes[i], { plain(0.8, 0.05), silencer, plain(0.4, 0.05) });
            else initialize(pipes[i], { plain((i == 2) ? 0.6 : 0.4, (i == 2) ? 0.07 : 0.04) });
            bank.add(&pipes[i]);
        }
        const auto at = [](GasSystem *volume, double cfm) {
            WaveguidePipe::End e;
            e.type = WaveguidePipe::End::Type::Orifice;
            e.volume = volume;
            e.flowK = GasSystem::k_carb(cfm);
            return e;
        };
        WaveguidePipe::End open;
        open.type = WaveguidePipe::End::Type::Open;
        std::vector<double> gas;
        for (int k = 0; k < Steps; ++k) {
            bank.setThreads(threads[k * threads.size() / Steps]);
            for (int i = 0; i < 2; ++i) pipes[i].prepare(FluidStep, at(&collectors[i], 400.0), open);
            pipes[2].prepare(FluidStep, open, at(&plenum, 300.0));
            for (int i = 0; i < Cylinders; ++i) {
                const double phase = 2 * constants::pi * (50.0 * k * FluidStep + i / static_cast<double>(Cylinders));
                cylinders[i].initialize(Atmosphere * (1 + 1.5 * std::sin(phase) * std::sin(phase / 2)), 5e-4, 700.0);
                pipes[3 + 2 * i].prepare(FluidStep, at(&plenum, 200.0), at(&cylinders[i], 100.0));
                pipes[4 + 2 * i].prepare(FluidStep, at(&cylinders[i], 100.0), at(&collectors[i % 2], 300.0));
            }
            bank.run();
            most = std::max(most, bank.threads());
            for (WaveguidePipe &pipe : pipes) {
                pipe.finish();
                gas.push_back(pipe.startMass());
                gas.push_back(pipe.endMass());
            }
        }
        return gas;
    };
    const std::vector<double> alone = gasOf({ 1 });
    ASSERT_EQ(most, 1);
    ASSERT_TRUE(std::all_of(alone.begin(), alone.end(), [](double m) { return std::isfinite(m); }));
    for (const std::vector<int> &threads : { std::vector<int>{ 2 }, { 3 }, { 8 }, { 1, 4, 2, 1, 3 } }) {
        EXPECT_TRUE(gasOf(threads) == alone) << threads[0] << " threads";
    }
    EXPECT_GT(most, 2);
}

// Pulses of several bars through a pipe that gets narrow, and through a narrow silencer: no faster than its sound, and
// as much gas out as in. Both blew up, with hundreds of kg/s and more.
TEST(WaveguidePipeTests, StrongPulsesThroughANarrowPipeStayWithinTheSpeedOfSound) {
    constexpr double T = 900.0, FluidStep = 25e-6, Frequency = 217.0;
    WaveguidePipe::Section packed = plain(1.5, 0.03);
    packed.kind = GasPipe::Kind::Packed;
    packed.packingArea = constants::pi * (0.1 * 0.1 - 0.03 * 0.03) / 4;
    packed.packing = 0.3;
    const std::vector<std::vector<WaveguidePipe::Section>> pipes = {
        { plain(2.0, 0.1), plain(1.0, 0.04) }, { plain(0.5, 0.03), packed, plain(0.3, 0.03) } };
    for (const auto &sections : pipes) {
        WaveguidePipe pipe;
        WaveguidePipe::Parameters params;
        params.sections = sections;
        params.temperature = params.wallTemperature = T;
        pipe.initialize(params);
        GasSystem cylinder;
        WaveguidePipe::End start, end;
        start.type = WaveguidePipe::End::Type::Orifice;
        start.volume = &cylinder;
        end.type = WaveguidePipe::End::Type::Open;
        // At 6 bar the silencer takes longer to fill.
        const double peak = (sections.size() == 2) ? 600000.0 : 300000.0;
        double in = 0, out = 0, fastest = 0;
        constexpr int Steps = 80000, Kept = 20000;
        for (int k = 0; k < Steps; ++k) {
            const double cycle = std::fmod(k * FluidStep * Frequency, 1.0);
            cylinder.initialize(Atmosphere + peak * std::exp(-cycle / 0.2), 1000.0, T);
            start.flowK = (cycle < 0.35)
                ? std::sin(constants::pi * cycle / 0.35) * sections[0].area / std::sqrt(WaveguidePipe::molarMass()) : 0.0;
            pipe.step(FluidStep, start, end);
            fastest = std::max(fastest, std::abs(pipe.endMassFlow()));
            if (k >= Steps - Kept) in -= pipe.startMass(), out += pipe.endMass();
        }
        // What the cylinder's highest pressure would push through the end at the speed of sound, cooled to 400 K.
        const double choked = 0.685 * (Atmosphere + peak) * sections.back().area
            * std::sqrt(WaveguidePipe::molarMass() / (constants::R * 400.0));
        EXPECT_LT(fastest, choked);
        EXPECT_NEAR(out / in, 1.0, 0.1);
    }
}

// A strong suction and then as much pressure: the crest travels at twice the trough's speed and catches up with it, and
// the shock between them goes as fast as the mean of the two. Held to the trough's speed, it came 0.9 ms late.
TEST(WaveguidePipeTests, AShockBehindASuctionArrivesAsInGasPipes) {
    constexpr double T = 1229.0, FluidStep = 12.5e-6;
    const auto arrivalOf = [&](auto pipe) {
        using Pipe = decltype(pipe);
        typename Pipe::Parameters params;
        params.sections = { plain(1.67, 0.057) };
        params.temperature = params.wallTemperature = params.ambientTemperature = T;
        params.heatTransfer = 0;
        pipe.initialize(params);
        GasSystem tank;
        typename Pipe::End start, end;
        start.type = Pipe::End::Type::Volume;
        start.volume = &tank;
        end.type = Pipe::End::Type::Open;
        // When the flow at the open end turns outwards.
        for (int k = 0; k < 1000; ++k) {
            const double t = (k * FluidStep - 0.001) / 0.004;
            const double swing = (t > 0 && t < 1) ? std::sin(2 * constants::pi * t) : 0.0;
            tank.initialize(Atmosphere * (1 - 0.4 * swing), 1000.0, T);
            pipe.step(FluidStep, start, end);
            if (k * FluidStep > 0.004 && pipe.endDisplaced() > 0) return 1000 * k * FluidStep;
        }
        return 0.0;
    };
    const double expected = arrivalOf(GasPipe());
    EXPECT_GT(expected, 5.0);
    EXPECT_NEAR(arrivalOf(WaveguidePipe()), expected, 0.15);
}

// While both valves are open, burnt gas blows back into the runner. It is a quarter as dense as the charge there, takes four
// times the room and pushes that much of it back into the plenum; then the piston draws it out again first. A waveguide
// that counted it as dense as the charge pushed half of that out, and gave the cylinder a third too much gas.
TEST(WaveguidePipeTests, HotGasBlownBackPushesTheChargeOut) {
    constexpr double FluidStep = 12.5e-6, Cycle = 0.017;
    struct Result { double pushed = 0, net = 0; };
    const auto run = [&](auto pipe, bool follows) {
        using Pipe = decltype(pipe);
        typename Pipe::Parameters params;
        params.sections = { plain(0.29, 0.0508) };
        params.temperature = 300.0;
        params.wallTemperature = 313.0;
        if constexpr (std::is_same_v<Pipe, WaveguidePipe>) params.followsHotGas = follows;
        pipe.initialize(params);
        GasSystem plenum, cylinder;
        plenum.initialize(0.97 * Atmosphere, 1000.0, 300.0);
        typename Pipe::End start, end;
        start.type = Pipe::End::Type::Volume;
        start.volume = &plenum;
        end.type = Pipe::End::Type::Orifice;
        end.volume = &cylinder;
        Result result;
        const int cycle = static_cast<int>(std::lround(Cycle / FluidStep));
        for (int k = 0; k < 4 * cycle; ++k) {
            const double t = (k % cycle) * FluidStep - 0.001;
            const double lift = (t > 0 && t < 0.0065) ? std::sin(constants::pi * t / 0.0065) : 0.0;
            // 1100 K at up to 1.2 bar for 1.2 ms, then down to 0.6 bar as the piston goes.
            const double stroke = std::clamp((t - 0.0012) / 0.0036, 0.0, 1.0);
            const double pressure = 1 + 0.2 * std::sin(constants::pi * std::clamp(t / 0.0012, 0.0, 1.0))
                - 0.4 * std::sin(constants::pi * stroke) + 0.25 * stroke * stroke;
            cylinder.initialize(pressure * Atmosphere, 1000.0, 1100 - 620 * std::min(2 * stroke, 1.0));
            end.flowK = 0.9 * lift * plain(1, 0.0508).area / std::sqrt(GasPipe::molarMass());
            pipe.step(FluidStep, start, end);
            if (k < 3 * cycle) continue;
            result.net += pipe.endMass();
            if (t > 0 && t < 0.0065) result.pushed += std::max(pipe.startMass(), 0.0);
        }
        return result;
    };
    const Result expected = run(GasPipe(), false), followed = run(WaveguidePipe(), true), plainly = run(WaveguidePipe(), false);
    EXPECT_NEAR(followed.pushed / expected.pushed, 1.0, 0.2);
    EXPECT_LT(plainly.pushed, 0.75 * expected.pushed);
    // (With the pressure in the cylinder given, nothing evens out what is wrong: whole engines come closer.)
    EXPECT_NEAR(followed.net / expected.net, 1.0, 0.15);
    EXPECT_GT(plainly.net, 1.25 * expected.net);
}

// What a catalyst's channels take goes with the speed of the gas. Taken from its mass flow at the mean density, a pulse was
// held back as if it were as thin as the gas between the pulses: the flow was 4.8 % off, against 2.9.
TEST(WaveguidePipeTests, StrongPulsesPassACatalystAsInGasPipes) {
    constexpr double T = 700.0;
    constexpr int Cycle = 2400;
    const auto flowOf = [&](auto pipe) {
        using Pipe = decltype(pipe);
        GasPipe::Section catalyst = plain(0.3, 0.1);
        catalyst.kind = GasPipe::Kind::Honeycomb;
        catalyst.channelDiameter = 0.0011;
        typename Pipe::Parameters params;
        params.sections = { plain(0.4, 0.05), catalyst, plain(0.6, 0.05) };
        params.temperature = params.wallTemperature = params.ambientTemperature = T;
        pipe.initialize(params);
        GasSystem collector;
        typename Pipe::End start, end;
        start.type = Pipe::End::Type::Volume;
        start.volume = &collector;
        end.type = Pipe::End::Type::Open;
        std::vector<double> flow;
        for (int k = 0; k < 6 * Cycle; ++k) {
            const double pulse = std::pow(0.5 + 0.5 * std::sin(2 * constants::pi * k / Cycle), 4);
            collector.initialize(Atmosphere * (1.02 + pulse), 1000.0, T);
            pipe.step(Step, start, end);
            if (k >= 5 * Cycle) flow.push_back(pipe.endMassFlow());
        }
        return flow;
    };
    const std::vector<double> expected = flowOf(GasPipe()), flow = flowOf(WaveguidePipe());
    double off = 0, all = 0;
    for (size_t i = 0; i < flow.size(); ++i) {
        off += (flow[i] - expected[i]) * (flow[i] - expected[i]);
        all += expected[i] * expected[i];
    }
    EXPECT_LT(std::sqrt(off / all), 0.038);
}

// At high revs the wave that the piston's suction sends up a runner comes back to fill the cylinder before the valve shuts,
// and what it meets on its way sets when. In a single piece the waves met each other too late: this runner's flow was 16 %
// off, and a 4AGE at 7500 rpm made 15 % too much torque.
TEST(WaveguidePipeTests, ARunnerFillsTheCylinderInTimeAtHighRevs) {
    constexpr double FluidStep = 12.5e-6, Cycle = 0.016, Open = 0.0056;
    const auto flowOf = [&](auto pipe) {
        using Pipe = decltype(pipe);
        typename Pipe::Parameters params;
        params.sections = { plain(0.33, 0.0458) };
        params.temperature = 300.0;
        params.wallTemperature = 333.0;
        if constexpr (std::is_same_v<Pipe, WaveguidePipe>) params.followsHotGas = true;
        pipe.initialize(params);
        GasSystem plenum, cylinder;
        plenum.initialize(0.97 * Atmosphere, 1000.0, 300.0);
        typename Pipe::End start, end;
        start.type = Pipe::End::Type::Volume;
        start.volume = &plenum;
        end.type = Pipe::End::Type::Orifice;
        end.volume = &cylinder;
        std::vector<double> flow;
        const int cycle = static_cast<int>(std::lround(Cycle / FluidStep));
        for (int k = 0; k < 6 * cycle; ++k) {
            const double t = std::min((k % cycle) * FluidStep / Open, 1.0);
            // Down to half a bar as the piston goes, and up to 1.45 as the runner fills it.
            const double pressure = 1 - 0.6 * std::sin(constants::pi * std::min(1.25 * t, 1.0)) + 0.45 * t * t;
            cylinder.initialize(pressure * Atmosphere, 1000.0, 330.0);
            end.flowK = 1.2 * std::sin(constants::pi * t) * plain(1, 0.0458).area / std::sqrt(GasPipe::molarMass());
            pipe.step(FluidStep, start, end);
            if (k >= 5 * cycle) flow.push_back(pipe.endMassFlow());
        }
        return flow;
    };
    const std::vector<double> expected = flowOf(GasPipe()), flow = flowOf(WaveguidePipe());
    double off = 0, all = 0;
    for (size_t i = 0; i < flow.size(); ++i) {
        off += (flow[i] - expected[i]) * (flow[i] - expected[i]);
        all += expected[i] * expected[i];
    }
    EXPECT_LT(std::sqrt(off / all), 0.1);
}

// The gas a cylinder draws through a long runner without any heat, at 4500 rpm: how warm it comes in (K), at rest.
template <typename Pipe>
static double arrivingThroughARunner() {
    GasPipe::Section runner;
    runner.length = 1.0;
    runner.area = constants::pi * 0.045 * 0.045 / 4;
    typename Pipe::Parameters params;
    params.sections = { runner };
    params.heatTransfer = 0;
    if constexpr (std::is_same_v<Pipe, WaveguidePipe>) params.followsHotGas = true;
    Pipe pipe;
    pipe.initialize(params);

    constexpr double Dt = 1 / 40000.0, Clearance = 50e-6, Stroke = 500e-6, Cv = 2.5 * constants::R;
    const double opens = -15 * constants::pi / 180, closes = 230 * constants::pi / 180;
    GasSystem plenum, cylinder;
    cylinder.initialize(101325, Clearance, 298.15);
    typename Pipe::End start, end;
    start.type = Pipe::End::Type::Volume;
    start.volume = &plenum;
    end.type = Pipe::End::Type::Orifice;
    end.volume = &cylinder;

    double volume = Clearance, energy = 0, moles = 0, work = 0, sum = 0;
    bool open = false;
    int cycles = 0;
    for (double angle = -0.35; cycles < 12;) {
        plenum.initialize(101325, 1000, 298.15);
        angle += 4500 * 2 * constants::pi / 60 * Dt;
        const double x = std::fmod(angle + 4 * constants::pi + 1, 4 * constants::pi) - 1;
        const double next = Clearance + Stroke * 0.5 * (1 - std::cos(x));
        const bool in = x > opens && x < closes;
        if (in && !open) {
            cylinder.initialize(101325, next, 298.15);
            volume = next, work = 0, moles = cylinder.n(), energy = Cv * moles * cylinder.temperature();
        }
        else if (open) {
            const double before = cylinder.pressure();
            cylinder.changeVolume(next - volume);
            work += 0.5 * (before + cylinder.pressure()) * (next - volume);
            volume = next;
        }
        if (open && !in && ++cycles > 6) {
            sum += (Cv * cylinder.n() * cylinder.temperature() - energy + work)
                / ((Cv + constants::R) * (cylinder.n() - moles));
        }
        open = in;
        const double lift = in ? std::sin((x - opens) / (closes - opens) * constants::pi) : 0.0;
        end.flowK = GasSystem::k_28inH2O(200) * lift * lift * (2 - lift * lift);
        pipe.step(Dt, start, end);
    }
    return sum / 6;
}

// Its waves made a little gas as they passed through each other, and the pipe warmed as it was taken back: 304 K.
TEST(WaveguidePipeTests, ALongRunnerDoesNotWarmItsGas) {
    const double euler = arrivingThroughARunner<GasPipe>();
    EXPECT_LT(euler, 295);
    EXPECT_NEAR(arrivingThroughARunner<WaveguidePipe>(), euler, 4);
}

// A runner's mouth radiates short waves into the plenum. Reflected in full, they rang on between it and the shut valve,
// and engine bays whistled at 4 to 8 kHz. Long ones still come back: they are what fills the cylinders.
TEST(WaveguidePipeTests, ARunnersMouthRadiatesShortWaves) {
    constexpr double FluidStep = 12.5e-6, T = 300.0;
    // The third echo of four swings of the plenum in the flow through the mouth, next to the swings; of long ones, what
    // rings on after them.
    const auto left = [&](double frequency, bool isRunner) {
        WaveguidePipe pipe;
        WaveguidePipe::Parameters params;
        params.sections = { plain(0.29, 0.04) };
        params.temperature = params.wallTemperature = T;
        params.followsHotGas = isRunner;
        pipe.initialize(params);
        GasSystem plenum;
        WaveguidePipe::End start, end;
        start.type = WaveguidePipe::End::Type::Volume;
        start.volume = &plenum;
        end.type = WaveguidePipe::End::Type::Closed;
        double first = 0, later = 0;
        const double burst = 4 / frequency, after = std::max(3 * 2 * 0.29 / 347, burst);
        for (int k = 0; k * FluidStep < after + burst; ++k) {
            const double t = k * FluidStep;
            const double swing = (t < burst)
                ? std::sin(2 * constants::pi * t * frequency) * std::pow(std::sin(constants::pi * t / burst), 2) : 0.0;
            plenum.initialize(Atmosphere * (1 + 0.02 * swing), 1000.0, T);
            pipe.step(FluidStep, start, end);
            const double flow = std::abs(pipe.startMass());
            if (t < burst) first = std::max(first, flow);
            if (t > after) later = std::max(later, flow);
        }
        return later / first;
    };
    // The mouth sends 0.41 of a wave at 6 kHz back, twice until then.
    EXPECT_LT(left(6000.0, true), 0.3);
    EXPECT_GT(left(6000.0, false), 1.5);
    EXPECT_GT(left(300.0, true), 0.4);
    EXPECT_NEAR(left(300.0, true) / left(300.0, false), 1.0, 0.1);
}

// With the throttle shut, a runner holds a sixth of its usual gas, and what blows back into it is as much again. What the
// waves gave back for the room it had taken was more than the runner held, and an F136 blew up at 8500 rpm.
TEST(WaveguidePipeTests, HotGasBlownBackAtAShutThrottleKeepsTheRunnerFilled) {
    constexpr double FluidStep = 12.5e-6, Cycle = 0.014;
    struct Result { double net = 0, least = 1e9, most = 0; };
    const auto run = [&](auto pipe) {
        using Pipe = decltype(pipe);
        typename Pipe::Parameters params;
        params.sections = { plain(0.35, 0.063) };
        params.pressure = 0.15 * Atmosphere;
        params.temperature = 400.0;
        params.wallTemperature = 330.0;
        if constexpr (std::is_same_v<Pipe, WaveguidePipe>) params.followsHotGas = true;
        pipe.initialize(params);
        GasSystem plenum, cylinder;
        plenum.initialize(0.15 * Atmosphere, 1000.0, 450.0);
        typename Pipe::End start, end;
        start.type = Pipe::End::Type::Volume;
        start.volume = &plenum;
        end.type = Pipe::End::Type::Orifice;
        end.volume = &cylinder;
        Result result;
        const int cycle = static_cast<int>(std::lround(Cycle / FluidStep));
        for (int k = 0; k < 12 * cycle; ++k) {
            const double t = (k % cycle) * FluidStep - 0.001;
            const double lift = (t > 0 && t < 0.0055) ? std::sin(constants::pi * t / 0.0055) : 0.0;
            // From 1.2 bar and 1200 K down to 0.1 bar.
            const double stroke = std::clamp(t / 0.002, 0.0, 1.0);
            cylinder.initialize((1.2 - 1.1 * stroke) * Atmosphere, 1000.0, 1200 - 600 * stroke);
            end.flowK = 0.7 * lift * plain(1, 0.063).area / std::sqrt(GasPipe::molarMass());
            pipe.step(FluidStep, start, end);
            if (k < 6 * cycle) continue;
            result.net += pipe.endMass() / 6;
            double p = 0;
            if constexpr (std::is_same_v<Pipe, WaveguidePipe>) p = pipe.pressureAt(0);
            else p = pipe.pressure(pipe.cellCount() / 2);
            result.least = std::min(result.least, p);
            result.most = std::max(result.most, p);
        }
        return result;
    };
    const Result expected = run(GasPipe()), found = run(WaveguidePipe());
    EXPECT_NEAR(found.net, expected.net, 6e-5);
    EXPECT_GT(found.least, 0.05 * Atmosphere);
    EXPECT_LT(found.most, 0.5 * Atmosphere);
}

// Behind a restriction with many bars before it, all that the choked nozzle lets through goes through the pipe, whatever
// is in it. A waveguide's flow stuck where its open end first reached the speed of sound, at 0.4 of that with 14 bar;
// and where it ends in a volume, the gas that leaves it at the speed of sound counted only as dense as the volume's.
TEST(WaveguidePipeTests, AChokedRestrictionSetsTheFlow) {
    constexpr double T = 900.0, FluidStep = 12.5e-6;
    const auto flowOf = [&](auto pipe, double pressure, bool isPacked, bool isOpen) {
        using Pipe = decltype(pipe);
        GasPipe::Section section = plain(0.45, 0.05);
        if (isPacked) {
            section.kind = GasPipe::Kind::Packed;
            section.packingArea = 5.25 * section.area;
            section.packing = 0.5;
        }
        typename Pipe::Parameters params;
        params.sections = { section };
        params.temperature = params.wallTemperature = T;
        params.heatTransfer = 0;
        pipe.initialize(params);
        GasSystem tank;
        tank.initialize(pressure, 1000.0, T);
        typename Pipe::End start, end;
        start.type = Pipe::End::Type::Orifice;
        start.volume = &tank;
        start.flowK = 0.4 * section.area / std::sqrt(GasPipe::molarMass());
        GasSystem collector;
        collector.initialize(Atmosphere, 1000.0, T);
        end.type = isOpen ? Pipe::End::Type::Open : Pipe::End::Type::Volume;
        end.volume = &collector;
        constexpr int Steps = 12000;
        double gas = 0;
        for (int k = 0; k < Steps; ++k) {
            pipe.step(FluidStep, start, end);
            if (k >= Steps / 2) gas += pipe.endMass();
        }
        const double gamma = GasSystem::heatCapacityRatioAt(T);
        const double choked = GasPipe::molarMass() * GasSystem::flowRate(start.flowK, pressure, Atmosphere, T, T, gamma,
            GasSystem::chokedFlowLimitFor(gamma), GasSystem::chokedFlowRateFor(gamma));
        return gas / (Steps / 2 * FluidStep) / choked;
    };
    for (const double pressure : { 5e5, 9e5, 15e5 }) {
        for (const bool isPacked : { false, true }) {
            for (const bool isOpen : { false, true }) {
                EXPECT_NEAR(flowOf(WaveguidePipe(), pressure, isPacked, isOpen), 1.0, 0.03)
                    << pressure << " Pa, packed: " << isPacked << ", open: " << isOpen;
                EXPECT_NEAR(flowOf(GasPipe(), pressure, isPacked, isOpen), 1.0, 0.03)
                    << pressure << " Pa, GasPipe, packed: " << isPacked << ", open: " << isOpen;
            }
        }
    }
}

// Strong pulses through a silencer that ends in a small volume let through as much gas as in GasPipe's. Where the waves
// had reached the speed of sound, the packing was credited with gas that they never brought: 12 % too little came through.
// And with 14 bar 38 % too much seemed to: GasPipe took no more than the speed of sound carried at the pressure it had.
TEST(WaveguidePipeTests, StrongPulsesThroughASilencerCarryAsMuchGasAsGasPipes) {
    constexpr double T = 547.0, FluidStep = 12.5e-6, Rate = 13.0;
    const auto gasThrough = [&](auto pipe, double peak, double packing) {
        using Pipe = decltype(pipe);
        GasPipe::Section silencer = plain(0.22, 0.024);
        silencer.kind = GasPipe::Kind::Packed;
        silencer.packingArea = constants::pi * (0.06 * 0.06 - 0.024 * 0.024) / 4;
        silencer.packing = packing;
        typename Pipe::Parameters params;
        params.sections = { silencer };
        params.temperature = params.wallTemperature = T;
        pipe.initialize(params);
        GasSystem cylinder, box;
        box.initialize(Atmosphere, 0.001, T);
        typename Pipe::End start, end;
        start.type = Pipe::End::Type::Orifice;
        start.volume = &cylinder;
        end.type = Pipe::End::Type::Volume;
        end.volume = &box;
        // Two cycles to fill the packing, and four that count.
        const int cycle = static_cast<int>(1 / (Rate * FluidStep));
        double gas = 0;
        for (int k = 0; k < 6 * cycle; ++k) {
            const double phase = std::fmod(k * FluidStep * Rate, 1.0);
            cylinder.initialize(Atmosphere + peak * std::exp(-phase / 0.2), 1000.0, T);
            start.flowK = (phase < 0.35)
                ? 0.88 * std::sin(constants::pi * phase / 0.35) * silencer.area / std::sqrt(GasPipe::molarMass()) : 0.0;
            // The box leaks to the outside.
            box.initialize(box.pressure() + (Atmosphere - box.pressure()) * FluidStep * 200, 0.001, T);
            pipe.step(FluidStep, start, end);
            if (k >= 2 * cycle) gas -= pipe.startMassFlow() * FluidStep;
        }
        return gas;
    };
    const double cases[][2] = { { 300000.0, 0.15 }, { 600000.0, 0.5 }, { 600000.0, 0.15 }, { 1400000.0, 0.5 } };
    for (const auto &c : cases) {
        const double expected = gasThrough(GasPipe(), c[0], c[1]);
        EXPECT_NEAR(gasThrough(WaveguidePipe(), c[0], c[1]) / expected, 1.0, 0.08) << c[0] << " Pa, packing " << c[1];
    }
}
