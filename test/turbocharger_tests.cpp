#include <gtest/gtest.h>

#include "../include/constants.h"
#include "../include/turbocharger.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {
    constexpr double Dt = 1.0 / 160000;
    const double Outside = units::pressure(1.0, units::atm);

    // A turbocharger between volumes: exhaust is pushed into the first, and the charge leaves through a throttle.
    struct Bench {
        Turbocharger turbo;
        GasSystem inlet, charge, manifold, outlet;
        double throttle = 0;        // m^2
        double exhaust = 0;         // kg/s, at 800 C

        explicit Bench(const Turbocharger::Parameters &params) {
            turbo.initialize(params);
            inlet.initialize(Outside, 0.00015, units::celcius(25.0));
            charge.initialize(Outside, 0.007, units::celcius(25.0));
            manifold.initialize(Outside, 0.002, units::celcius(800.0));
            outlet.initialize(Outside, 0.0006, units::celcius(500.0));
            for (GasSystem *gas : { &inlet, &charge, &manifold, &outlet }) gas->setGeometry(0.1, 0.1, 1.0, 0.0);
        }

        void step(bool isOpen = true) {
            if (isOpen) {
                manifold.gainN(exhaust * Dt / 0.0286, 2.5 * constants::R * units::celcius(800.0) + constants::R * units::celcius(800.0));
                inlet.reset(Outside, units::celcius(25.0));
                outlet.reset(Outside, units::celcius(500.0));
                charge.flow(throttle / std::sqrt(0.029), Dt, Outside, units::celcius(25.0));
            }
            Turbocharger::Gas gas;
            gas.inlet = &inlet;
            gas.charge = &charge;
            gas.manifold = &manifold;
            gas.outlet = &outlet;
            turbo.step(gas, Dt);
        }

        void run(double seconds) {
            for (int i = 0; i < seconds / Dt; ++i) step();
        }

        double boost() const { return charge.pressure() - Outside; }
    };

    double toneOf(const std::vector<double> &x, double frequency, double dt) {
        double s = 0, c = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            const double window = 1 - std::cos(2 * constants::pi * i / x.size());
            s += window * x[i] * std::sin(2 * constants::pi * frequency * i * dt);
            c += window * x[i] * std::cos(2 * constants::pi * frequency * i * dt);
        }
        return 2 * std::hypot(s, c) / x.size();
    }
}

TEST(TurbochargerTests, TakesItsTimeToMakeTheBoostAndHoldsIt) {
    Turbocharger::Parameters params;
    params.boost = 8.0e4;
    Bench bench(params);
    bench.throttle = 4.0e-4;
    bench.exhaust = 0.15;
    bench.run(0.1);
    EXPECT_LT(bench.boost(), 0.5 * params.boost);
    bench.run(3.0);
    EXPECT_NEAR(bench.boost(), params.boost, 0.2 * params.boost);
    EXPECT_GT(bench.turbo.wastegate(), 0.05);
    EXPECT_GT(bench.turbo.speed(), units::rpm(70000));
    EXPECT_LT(bench.turbo.speed(), units::rpm(180000));
}

TEST(TurbochargerTests, FluttersWhenTheThrottleShuts) {
    Turbocharger::Parameters params;
    Bench bench(params);
    bench.throttle = 4.0e-4;
    bench.exhaust = 0.15;
    bench.run(3.0);
    double least = 1;
    for (int i = 0; i < 0.3 / Dt; ++i) {
        bench.step();
        least = std::min(least, bench.turbo.airFlow());
    }
    EXPECT_GT(least, 0.05);

    // The flow turns round again and again, some ten to thirty times a second.
    bench.throttle = 1.0e-6;
    bench.exhaust = 0.02;
    int turns = 0;
    double last = bench.turbo.airFlow();
    for (int i = 0; i < 0.5 / Dt; ++i) {
        bench.step();
        const double flow = bench.turbo.airFlow();
        if (last >= 0 && flow < 0) ++turns;
        last = flow;
    }
    EXPECT_GE(turns, 4);
    EXPECT_LE(turns, 16);
}

TEST(TurbochargerTests, NeitherMakesNorLosesGas) {
    Bench bench({});
    bench.manifold.reset(3 * Outside, units::celcius(800.0));
    const double air = bench.inlet.n() + bench.charge.n(), exhaust = bench.manifold.n() + bench.outlet.n();
    for (int i = 0; i < 20000; ++i) bench.step(false);
    EXPECT_NEAR(bench.inlet.n() + bench.charge.n(), air, 1e-9 * air);
    EXPECT_NEAR(bench.manifold.n() + bench.outlet.n(), exhaust, 1e-9 * exhaust);
    for (const GasSystem *gas : { &bench.inlet, &bench.charge, &bench.manifold, &bench.outlet }) {
        EXPECT_TRUE(std::isfinite(gas->pressure()));
        EXPECT_GT(gas->temperature(), 50);
    }
}

TEST(TurbochargerTests, WhistlesAtTheSpeedOfItsShaft) {
    auto whistle = [](double spread, double order) {
        Turbocharger::Parameters params;
        params.bladeSpread = spread;
        Bench bench(params);
        bench.throttle = 4.0e-4;
        bench.exhaust = 0.15;
        bench.run(4.0);
        std::vector<double> sound;
        double turned = 0;
        bench.turbo.takeSound();
        constexpr int Steps = 8;
        for (int i = 0; i < 4000; ++i) {
            for (int j = 0; j < Steps; ++j) bench.step();
            turned += bench.turbo.speed();
            sound.push_back(bench.turbo.takeSound());
        }
        return toneOf(sound, order * turned / sound.size() / (2 * constants::pi), Steps * Dt);
    };
    const double once = whistle(0.01, 1);
    EXPECT_GT(once, 10 * whistle(0.01, 1.37));
    // Blades that are all alike leave nothing at the speed of the shaft.
    EXPECT_LT(whistle(0, 1), 0.05 * once);
}
