#include <gtest/gtest.h>

#include "../include/gas_pipe.h"
#include "../include/intake.h"
#include "../include/pipe_threads.h"
#include "../include/constants.h"
#include "../include/units.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <thread>

namespace {
    constexpr double Atmosphere = 101325.0;
    constexpr double Room = 300.0;
    constexpr double Step = 1.0 / 160000;

    GasPipe::Section plain(double length, double diameter) {
        GasPipe::Section s;
        s.length = length;
        s.area = constants::pi * diameter * diameter / 4;
        return s;
    }

    GasPipe pipe(std::vector<GasPipe::Section> sections, double heat = 0) {
        GasPipe p;
        GasPipe::Parameters params;
        params.sections = sections;
        params.temperature = Room;
        params.wallTemperature = Room;
        params.heatTransfer = heat;
        params.ambientTemperature = Room;
        p.initialize(params);
        return p;
    }

    double soundSpeed(double T) {
        const double gamma = GasSystem::heatCapacityRatioAt(T);
        return std::sqrt(gamma * constants::R * T / GasPipe::molarMass());
    }

    // A pulse of a few hundred pascals travelling towards the end of the pipe, centred on cell `at`.
    void pulse(GasPipe &p, int at, double amplitude) {
        const double rho = Atmosphere * GasPipe::molarMass() / (constants::R * Room);
        const double c = soundSpeed(Room);
        const double gamma = GasSystem::heatCapacityRatioAt(Room);
        for (int i = 0; i < p.cellCount(); ++i) {
            const double x = (i - at) / 6.0;
            const double dp = amplitude * std::exp(-x * x);
            // Isentropic, so that nothing but the forward wave starts.
            const double T = Room * std::pow((Atmosphere + dp) / Atmosphere, (gamma - 1) / gamma);
            p.setState(i, Atmosphere + dp, T, dp / (rho * c));
        }
    }

    int peak(const GasPipe &p, bool lowest = false) {
        int best = 0;
        for (int i = 1; i < p.cellCount(); ++i) {
            const bool better = lowest ? p.pressure(i) < p.pressure(best) : p.pressure(i) > p.pressure(best);
            if (better) best = i;
        }
        return best;
    }
}

TEST(GasPipeTests, GasAtRestStaysAtRestAcrossChangesOfWidth) {
    GasPipe p = pipe({ plain(0.5, 0.05), plain(0.3, 0.14), plain(0.4, 0.03), plain(0.2, 0.05) });
    for (int k = 0; k < 2000; ++k) p.step(Step, {}, {});
    for (int i = 0; i < p.cellCount(); ++i) {
        EXPECT_NEAR(p.velocity(i), 0.0, 1e-9);
        EXPECT_NEAR(p.pressure(i), Atmosphere, 1e-6);
    }
}

TEST(GasPipeTests, ClosedPipeKeepsItsMassAndEnergy) {
    GasPipe p = pipe({ plain(0.5, 0.05), plain(0.3, 0.14), plain(0.4, 0.03) });
    for (int i = 0; i < 20; ++i) p.setState(i, 3 * Atmosphere, 900.0, 0.0);
    const double mass = p.totalMass(), energy = p.totalEnergy();
    for (int k = 0; k < 4000; ++k) p.step(Step, {}, {});
    EXPECT_NEAR(p.totalMass() / mass, 1.0, 1e-12);
    EXPECT_NEAR(p.totalEnergy() / energy, 1.0, 1e-12);
}

// Made of cells of just 1 cm, a 35.5 cm runner was 36 cm long and out of tune.
TEST(GasPipeTests, APipeIsAsLongAsAskedFor) {
    for (const double length : { 0.355, 0.3527, 0.2449, 1.0 }) {
        const GasPipe one = pipe({ plain(length, 0.05) });
        EXPECT_NEAR(one.cellCount() * one.cellLength(), length, 1e-9);
        const GasPipe three = pipe({ plain(0.3 * length, 0.05), plain(0.144, 0.1), plain(length, 0.05) });
        EXPECT_NEAR(three.cellCount() * three.cellLength(), 1.3 * length + 0.144, 1e-9);
    }
}

TEST(GasPipeTests, SoundTravelsAtTheSpeedOfSound) {
    GasPipe p = pipe({ plain(3.0, 0.05) });
    pulse(p, 50, 200.0);
    const double time = 0.004;
    for (int k = 0; k < static_cast<int>(time / Step); ++k) p.step(Step, {}, {});
    const double travelled = (peak(p) - 50) * p.cellLength();
    EXPECT_NEAR(travelled / time, soundSpeed(Room), 0.01 * soundSpeed(Room));
    // A weak wave keeps most of its height over 1.4 m.
    double highest = 0;
    for (int i = 0; i < p.cellCount(); ++i) highest = std::max(highest, p.pressure(i) - Atmosphere);
    EXPECT_GT(highest, 0.9 * 200.0);
}

// A pressure that alternates from cell to cell is none of the gas's sounds. On top of a stronger sound every stencil
// still counts, and the central interpolation alone carried it on as it was: here all of it was left.
TEST(GasPipeTests, AZigzagBetweenCellsDiesOut) {
    GasPipe p = pipe({ plain(2.0, 0.05) });
    const int n = p.cellCount();
    const double gamma = GasSystem::heatCapacityRatioAt(Room);
    for (int i = 0; i < n; ++i) {
        const double dp = 2000 * std::sin(2 * constants::pi * i / 100.0) + ((i % 2 == 0) ? 50.0 : -50.0);
        p.setState(i, Atmosphere + dp, Room * std::pow(1 + dp / Atmosphere, (gamma - 1) / gamma), 0.0);
    }
    const auto zigzag = [&]() {
        double sum = 0;
        for (int i = n / 2 - 20; i < n / 2 + 20; ++i) {
            // The fourth difference, which the sound has next to nothing of.
            sum += std::abs(p.pressure(i - 2) - 4 * p.pressure(i - 1) + 6 * p.pressure(i) - 4 * p.pressure(i + 1)
                            + p.pressure(i + 2)) / 16;
        }
        return sum / 40;
    };
    EXPECT_NEAR(zigzag(), 50.0, 0.1);
    for (int k = 0; k < 160; ++k) p.step(Step, {}, {});
    EXPECT_LT(zigzag(), 5.0);
}

TEST(GasPipeTests, OpenEndSendsBackARarefactionAndAClosedOneACompression) {
    for (bool open : { true, false }) {
        GasPipe p = pipe({ plain(1.0, 0.05) });
        pulse(p, 50, 200.0);
        GasPipe::End end;
        end.type = open ? GasPipe::End::Type::Open : GasPipe::End::Type::Closed;
        // Out to the end (0.5 m) and 0.3 m back.
        for (int k = 0; k < static_cast<int>(0.8 / soundSpeed(Room) / Step); ++k) p.step(Step, {}, end);
        if (open) {
            EXPECT_LT(p.pressure(peak(p, true)) - Atmosphere, -0.7 * 200.0);
            EXPECT_NEAR(peak(p, true), 70, 3);
        }
        else {
            EXPECT_GT(p.pressure(peak(p)) - Atmosphere, 0.7 * 200.0);
            EXPECT_NEAR(peak(p), 70, 3);
        }
    }
}

TEST(GasPipeTests, AnOpenEndLetsShortWavesOut) {
    // Levine and Schwinger's share of a wave that the open end of a pipe sends back, by its radius times the wave number.
    GasPipe p = pipe({ plain(3.0, 0.1) });
    pulse(p, 60, 200.0);
    GasPipe::End start, end;
    start.type = GasPipe::End::Type::Closed;
    end.type = GasPipe::End::Type::Open;
    // At 1.8 m the pulse passes after 3.5 ms, comes back after 10.5, and once more from the other end after 21.
    std::vector<double> passing, back;
    for (int k = 0; k < static_cast<int>(0.014 / Step); ++k) {
        p.step(Step, start, end);
        (k * Step < 0.007 ? passing : back).push_back(p.pressure(180) - Atmosphere);
    }
    const auto level = [&](const std::vector<double> &x, double frequency) {
        std::complex<double> sum = 0;
        for (size_t k = 0; k < x.size(); ++k) sum += x[k] * std::polar(1.0, -2 * constants::pi * frequency * k * Step);
        return std::abs(sum);
    };
    for (const auto &[numbers, share] : { std::pair{ 0.25, 0.97 }, { 0.5, 0.89 }, { 1.0, 0.68 } }) {
        const double frequency = numbers * soundSpeed(Room) / (2 * constants::pi * 0.05);
        EXPECT_NEAR(level(back, frequency) / level(passing, frequency), share, 0.05) << numbers;
    }
}

TEST(GasPipeTests, FlowFromAVolumeFollowsBernoulli) {
    GasPipe p = pipe({ plain(1.0, 0.05) });
    GasSystem tank;
    tank.initialize(Atmosphere + 2000.0, 1000.0, Room);
    GasPipe::End start;
    start.type = GasPipe::End::Type::Volume;
    start.volume = &tank;
    GasPipe::End end;
    end.type = GasPipe::End::Type::Open;
    for (int k = 0; k < 30000; ++k) p.step(Step, start, end);
    const double rho = Atmosphere * GasPipe::molarMass() / (constants::R * Room);
    const double area = constants::pi * 0.05 * 0.05 / 4;
    const double ideal = rho * area * std::sqrt(2 * 2000.0 / rho);
    // Friction along a metre of pipe takes some of it.
    EXPECT_GT(p.endMassFlow(), 0.8 * ideal);
    EXPECT_LT(p.endMassFlow(), 1.0 * ideal);
    EXPECT_NEAR(p.startMassFlow(), -p.endMassFlow(), 0.01 * ideal);
}

TEST(GasPipeTests, MassMovedIntoAVolumeIsKept) {
    GasPipe p = pipe({ plain(0.6, 0.05) });
    GasSystem box;
    box.initialize(Atmosphere, 0.002, Room);
    for (int i = 0; i < 20; ++i) p.setState(i, 2 * Atmosphere, 600.0, 0.0);
    GasPipe::End end;
    end.type = GasPipe::End::Type::Volume;
    end.volume = &box;
    const double mass = p.totalMass() + box.mass();
    const double energy = p.totalEnergy() + box.totalEnergy();
    for (int k = 0; k < 4000; ++k) p.step(Step, {}, end);
    EXPECT_NEAR((p.totalMass() + box.mass()) / mass, 1.0, 1e-9);
    EXPECT_NEAR((p.totalEnergy() + box.totalEnergy()) / energy, 1.0, 1e-3);
}

TEST(GasPipeTests, PackingAbsorbsSoundButNotTheMeanPressure) {
    GasPipe::Section packed = plain(0.5, 0.057);
    packed.kind = GasPipe::Kind::Packed;
    packed.packingArea = constants::pi * (0.14 * 0.14 - 0.057 * 0.057) / 4;
    packed.packing = 0.6;
    GasPipe bare = pipe({ plain(0.5, 0.057), plain(0.5, 0.057), plain(1.0, 0.057) });
    GasPipe lined = pipe({ plain(0.5, 0.057), packed, plain(1.0, 0.057) });
    pulse(bare, 30, 200.0);
    pulse(lined, 30, 200.0);
    for (int k = 0; k < static_cast<int>(1.2 / soundSpeed(Room) / Step); ++k) {
        bare.step(Step, {}, {});
        lined.step(Step, {}, {});
    }
    const double a = bare.pressure(peak(bare)) - Atmosphere;
    const double b = lined.pressure(peak(lined)) - Atmosphere;
    EXPECT_LT(b, 0.8 * a);
    EXPECT_GT(b, 0.05 * a);

    for (int k = 0; k < 40000; ++k) lined.step(Step, {}, {});
    for (int i = 0; i < lined.cellCount(); ++i) EXPECT_NEAR(lined.pressure(i), Atmosphere + 0.0, 40.0);
}

TEST(GasPipeTests, AWideningReflectsAsAcousticsSays) {
    // From a pipe into one of four times the area, (A1 - A2) / (A1 + A2) = -0.6 of what a closed end
    // would send back comes back.
    double back[2] = { 0, 0 };
    for (int widening = 0; widening < 2; ++widening) {
        GasPipe p = widening ? pipe({ plain(1.0, 0.05), plain(1.0, 0.10) }) : pipe({ plain(1.0, 0.05) });
        pulse(p, 50, 200.0);
        for (int k = 0; k < static_cast<int>(0.8 / soundSpeed(Room) / Step); ++k) p.step(Step, {}, {});
        for (int i = 0; i < 100; ++i) {
            const double d = p.pressure(i) - Atmosphere;
            if (std::abs(d) > std::abs(back[widening])) back[widening] = d;
        }
    }
    EXPECT_NEAR(back[1] / back[0], -0.6, 0.02);
}

TEST(GasPipeTests, StepsInWidthDoNotClick) {
    // A slow swell through a throttle's tube, an airbox and a snorkel leaves no treble at the mouth. The cells beside a
    // step used to leave out all their stencils for a moment, twice a cycle, and clicked.
    GasPipe p = pipe({ plain(0.4, 0.07), plain(0.3, 0.2), plain(0.2, 0.06) });
    GasSystem plenum;
    GasPipe::End start;
    start.type = GasPipe::End::Type::Volume;
    start.volume = &plenum;
    GasPipe::End end;
    end.type = GasPipe::End::Type::Open;
    const int cycle = static_cast<int>(0.01 / Step);
    std::vector<double> flow;
    for (int k = 0; k < 24 * cycle; ++k) {
        const double swell = 5000.0 * std::sin(2 * constants::pi * k / cycle);
        plenum.initialize(Atmosphere + swell, 1000.0, Room * std::pow(1 + swell / Atmosphere, 2 / 7.0));
        p.step(Step, start, end);
        if (k >= 16 * cycle) flow.push_back(p.endMass() / Step);
    }
    double treble = 0;  // 4 to 8 kHz
    for (int f = 40; f < 80; ++f) {
        std::complex<double> sum = 0;
        for (int k = 0; k < static_cast<int>(flow.size()); ++k) sum += flow[k] * std::polar(1.0, -2 * constants::pi * f * k / cycle);
        treble += std::norm(2.0 * sum / static_cast<double>(flow.size()));
    }
    // 3e-5 kg/s with the clicks, 3e-6 without, 2e-6 with cells a quarter as long.
    EXPECT_LT(std::sqrt(treble), 1e-5);
}

TEST(GasPipeTests, ALinedAirboxDoesNotTrumpet) {
    // The airbox_absorption of an intake was only heard with lumped pipes: with the simulated ones every airbox was a
    // hard, empty box, which lets the note through whole of which half a wave fits into it, here 450 Hz.
    const auto heard = [](double absorption, double frequency) {
        Intake::Parameters params;
        params.volume = units::volume(2.0, units::L);
        params.CrossSectionArea = units::area(40.0, units::cm2);
        params.InputFlowK = GasSystem::k_carb(400.0);
        params.IdleFlowK = 0;
        params.RunnerFlowRate = GasSystem::k_carb(100.0);
        params.TubeLength = 0.5;
        params.AirboxLength = 0.38;
        params.AirboxDiameter = 0.2;
        params.AirboxAbsorption = absorption;
        Intake intake;
        intake.initialize(params);
        intake.m_throttle = 0;
        const double step = 1.0 / 40000;
        const int length = static_cast<int>(0.3 / step);
        std::complex<double> sum = 0;
        for (int k = 0; k < length; ++k) {
            const double phase = 2 * constants::pi * frequency * k * step;
            const double swell = 1000.0 * std::sin(phase);
            intake.m_system.initialize(Atmosphere + swell, params.volume, Room * std::pow(1 + swell / Atmosphere, 2 / 7.0));
            intake.process(step);
            const double flow = intake.takeMouthMass() / step;
            if (k >= length / 2) sum += flow * std::polar(1.0, -phase);
        }
        return std::abs(sum);
    };
    EXPECT_LT(heard(0.6, 450.0), 0.25 * heard(0.0, 450.0));
}

TEST(GasPipeTests, AnExhaustDoesNotHiss) {
    // A gentle swell of 100 Hz on a steady flow through two silencers leaves no treble at the open end. Ripples far too
    // small to be fronts used to switch stencils on and off, and hissed.
    const auto packed = [](double length, double diameter) {
        GasPipe::Section s = plain(length, 0.05);
        s.kind = GasPipe::Kind::Packed;
        s.packingArea = plain(1, diameter).area - s.area;
        s.packing = 0.5;
        return s;
    };
    GasPipe p = pipe({ plain(1.0, 0.05), packed(0.4, 0.1), plain(1.0, 0.05), packed(0.5, 0.15), plain(0.5, 0.05) });
    GasSystem collector;
    GasPipe::End start;
    start.type = GasPipe::End::Type::Volume;
    start.volume = &collector;
    GasPipe::End end;
    end.type = GasPipe::End::Type::Open;
    const int cycle = static_cast<int>(0.01 / Step), cycles = 4;
    std::vector<double> flow;
    for (int k = 0; k < (16 + cycles) * cycle; ++k) {
        collector.initialize(Atmosphere * (1.06 + 0.05 * std::sin(2 * constants::pi * k / cycle)), 1000.0, Room);
        p.step(Step, start, end);
        if (k >= 16 * cycle) flow.push_back(p.endMass() / Step);
    }
    const int samples = static_cast<int>(flow.size());
    const auto level = [&](int harmonic) {
        std::complex<double> sum = 0;
        for (int k = 0; k < samples; ++k) {
            const double window = 0.5 - 0.5 * std::cos(2 * constants::pi * k / samples);
            sum += window * flow[k] * std::polar(1.0, -2 * constants::pi * harmonic * k / samples);
        }
        return std::abs(sum);
    };
    double treble = 0;  // 3 to 9 kHz, between the harmonics too
    for (int k = 30 * cycles; k < 90 * cycles; ++k) treble += level(k) * level(k);
    EXPECT_LT(std::sqrt(treble) / level(cycles), 1e-4);
}

// Hot gas blown back from a cylinder lies in the last cells of a runner, at the open valve. The stencils there leaned
// ahead of the flow with nothing behind them, and the pressure chattered from step to step, by 20 kPa in a 4AGE.
TEST(GasPipeTests, HotGasAtAnOpenValveDoesNotChatter) {
    constexpr double Frequency = 150.0;
    GasPipe runner = pipe({ plain(0.3, 0.04) });
    GasSystem plenum, cylinder;
    plenum.initialize(Atmosphere, 1000.0, Room);
    GasPipe::End start, end;
    start.type = GasPipe::End::Type::Volume;
    start.volume = &plenum;
    end.type = GasPipe::End::Type::Orifice;
    end.volume = &cylinder;
    end.flowK = 0.4 * plain(1, 0.04).area / std::sqrt(GasPipe::molarMass());
    // How much the pressure at the valve zigzags: its fourth difference over 50 microseconds, which leaves out what
    // the swing of the cylinder's makes of it.
    std::vector<double> p;
    for (int k = 0; k < 4000; ++k) {
        cylinder.initialize(Atmosphere + 20000.0 * std::sin(2 * constants::pi * Frequency * k * Step), 1000.0, 1500.0);
        runner.step(Step, start, end);
        if (k % 4 == 0) p.push_back(runner.pressure(runner.cellCount() - 1));
    }
    double most = 0;
    for (size_t k = 100; k + 4 < p.size(); ++k) {
        most = std::max(most, std::abs(p[k] - 4 * p[k + 1] + 6 * p[k + 2] - 4 * p[k + 3] + p[k + 4]) / 16);
    }
    // 110 Pa; 2200 with those stencils.
    EXPECT_LT(most, 400);
}

TEST(GasPipeTests, ANarrowingCostsOnlyWhatTheAirGainsInSpeed) {
    // Air drawn from the open end of a wide box through a narrow tube into a tank below the atmosphere.
    GasPipe p = pipe({ plain(0.4, 0.07), plain(0.3, 0.19) });
    GasSystem tank;
    tank.initialize(Atmosphere - 1500.0, 1000.0, Room);
    GasPipe::End start;
    start.type = GasPipe::End::Type::Volume;
    start.volume = &tank;
    GasPipe::End end;
    end.type = GasPipe::End::Type::Open;
    for (int k = 0; k < 30000; ++k) p.step(Step, start, end);
    const double rho = Atmosphere * GasPipe::molarMass() / (constants::R * Room);
    const double u = p.velocity(20);
    // Into the tank, and the tube's pressure is the air's less its speed's dynamic pressure and some
    // friction: nowhere near the 1500 Pa a step that holds the air back would take.
    EXPECT_LT(u, -20.0);
    EXPECT_GT(p.pressure(39) - Atmosphere, -0.5 * rho * u * u - 150.0);
}

TEST(GasPipeTests, ThreadsGiveTheSameGasToTheBit) {
    // Hot gas from a tank through a silencer and a widening, with the walls taking heat, and a short pipe
    // into a box: the long pipe is cut between threads.
    GasPipe::Section packed = plain(0.5, 0.057);
    packed.kind = GasPipe::Kind::Packed;
    packed.packingArea = constants::pi * (0.14 * 0.14 - 0.057 * 0.057) / 4;
    packed.packing = 0.6;
    const std::vector<GasPipe::Section> longOne = { plain(0.5, 0.05), packed, plain(1.0, 0.1) };
    GasPipe alone[2] = { pipe(longOne, 1.0), pipe({ plain(0.3, 0.04) }, 1.0) };
    GasPipe shared[2] = { pipe(longOne, 1.0), pipe({ plain(0.3, 0.04) }, 1.0) };
    GasSystem tanks[2], boxes[2];
    for (int i = 0; i < 2; ++i) {
        tanks[i].initialize(Atmosphere + 30000.0, 0.01, 900.0);
        boxes[i].initialize(Atmosphere, 0.002, Room);
    }
    const auto ends = [&](int i, GasPipe::End *start, GasPipe::End *end, GasPipe::End *boxEnd) {
        start->type = GasPipe::End::Type::Orifice;
        start->volume = &tanks[i];
        start->flowK = GasSystem::k_carb(200.0);
        end->type = GasPipe::End::Type::Open;
        boxEnd->type = GasPipe::End::Type::Volume;
        boxEnd->volume = &boxes[i];
    };
    GasPipe::End start[2], end[2], boxEnd[2];
    for (int i = 0; i < 2; ++i) ends(i, &start[i], &end[i], &boxEnd[i]);
    pulse(alone[1], 10, 500.0);
    pulse(shared[1], 10, 500.0);

    PipeThreads threads({ &shared[0], &shared[1] }, 3);
    ASSERT_EQ(threads.threads(), 3);
    for (int k = 0; k < 3000; ++k) {
        // Pauses as long as a window's frame, in which the other threads fall asleep and must wake again.
        if (k % 1000 == 500) std::this_thread::sleep_for(std::chrono::milliseconds(20));
        alone[0].step(Step, start[0], end[0]);
        alone[1].step(Step, {}, boxEnd[0]);
        shared[0].prepare(Step, start[1], end[1]);
        shared[1].prepare(Step, {}, boxEnd[1]);
        threads.run();
        shared[0].finish();
        shared[1].finish();
    }
    for (int p = 0; p < 2; ++p) {
        for (int i = 0; i < alone[p].cellCount(); ++i) {
            ASSERT_EQ(alone[p].pressure(i), shared[p].pressure(i)) << "pipe " << p << " cell " << i;
            ASSERT_EQ(alone[p].velocity(i), shared[p].velocity(i)) << "pipe " << p << " cell " << i;
            ASSERT_EQ(alone[p].wallTemperature(i), shared[p].wallTemperature(i)) << "pipe " << p << " cell " << i;
        }
    }
    EXPECT_EQ(tanks[0].mass(), tanks[1].mass());
    EXPECT_EQ(boxes[0].mass(), boxes[1].mass());
    // And something happened.
    EXPECT_GT(alone[0].temperature(alone[0].cellCount() / 2), Room + 50);
}

// A narrow core with a thick, light packing around it: 16 times the pipe's gas a hand's breadth away. The packing's
// solve took the core's pressure to change as at an even temperature, and it blew up.
TEST(GasPipeTests, AThickLightPackingStaysCalm) {
    constexpr double T = 500.0, FluidStep = 25e-6, Peak = 10000.0;
    GasPipe::Section packed = plain(0.5, 0.022);
    packed.kind = GasPipe::Kind::Packed;
    packed.packingArea = constants::pi * (0.088 * 0.088 - 0.022 * 0.022) / 4;
    packed.packing = 0.05;
    GasPipe pipe;
    GasPipe::Parameters params;
    params.sections = { plain(0.3, 0.022), packed, plain(0.3, 0.022) };
    params.temperature = params.wallTemperature = T;
    params.heatTransfer = 0;
    pipe.initialize(params);
    GasSystem cylinder;
    GasPipe::End start, end;
    start.type = GasPipe::End::Type::Orifice;
    start.volume = &cylinder;
    end.type = GasPipe::End::Type::Open;
    double highest = 0;
    for (int k = 0; k < 6000; ++k) {
        const double cycle = std::fmod(k * FluidStep * 41, 1.0);
        cylinder.initialize(Atmosphere + Peak * std::exp(-cycle / 0.2), 1000.0, T);
        start.flowK = (cycle < 0.35)
            ? 0.3 * std::sin(constants::pi * cycle / 0.35) * packed.area / std::sqrt(GasPipe::molarMass()) : 0.0;
        pipe.step(FluidStep, start, end);
        for (int i = 0; i < pipe.cellCount(); ++i) {
            ASSERT_TRUE(std::isfinite(pipe.pressure(i))) << "step " << k << " cell " << i;
            highest = std::max(highest, pipe.pressure(i));
        }
    }
    EXPECT_LT(highest, Atmosphere + 2 * Peak);
}
