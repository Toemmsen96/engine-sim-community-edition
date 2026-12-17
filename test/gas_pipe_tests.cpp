#include <gtest/gtest.h>

#include "../include/gas_pipe.h"
#include "../include/constants.h"
#include "../include/units.h"

#include <cmath>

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
