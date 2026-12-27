#include <gtest/gtest.h>

#include "../include/constants.h"
#include "../include/supercharger.h"
#include "../include/units.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {
    constexpr double Dt = 1.0 / 160000;
    const double Outside = units::pressure(1.0, units::atm), Warm = units::celcius(25.0);

    // A supercharger from the outside air into a charge that is held at one pressure.
    struct Bench {
        Supercharger supercharger;
        GasSystem inlet, charge;
        double pressure;
        double torque = 0, moved = 0;       // on average (N m), and in all (kg)
        std::vector<double> inletPressure, chargeFlow;

        Bench(const Supercharger::Parameters &params, double pressure) : pressure(pressure) {
            supercharger.initialize(params);
            inlet.initialize(Outside, 0.001, Warm);
            charge.initialize(pressure, 0.003, Warm);
            for (GasSystem *gas : { &inlet, &charge }) gas->setGeometry(0.1, 0.1, 1.0, 0.0);
        }

        void run(double speed, double seconds) {
            const int steps = static_cast<int>(seconds / Dt);
            torque = moved = 0;
            for (int i = 0; i < steps; ++i) {
                Supercharger::Gas gas;
                gas.inlet = &inlet;
                gas.charge = &charge;
                torque += supercharger.step(gas, speed, Dt) / steps;
                inletPressure.push_back(inlet.pressure());
                const double before = charge.n();
                charge.reset(pressure, Warm);
                chargeFlow.push_back((before - charge.n()) * 0.029 / Dt);
                moved += chargeFlow.back() * Dt;
                inlet.reset(Outside, Warm);
            }
        }
    };

    double toneOf(const std::vector<double> &x, double frequency) {
        double s = 0, c = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            const double window = 1 - std::cos(2 * constants::pi * i / x.size());
            s += window * x[i] * std::sin(2 * constants::pi * frequency * i * Dt);
            c += window * x[i] * std::cos(2 * constants::pi * frequency * i * Dt);
        }
        return 2 * std::hypot(s, c) / x.size();
    }
}

TEST(SuperchargerTests, MovesItsDisplacementInEachTurn) {
    Supercharger::Parameters params;
    params.leakage = 0;
    params.friction = 0;
    Bench bench(params, Outside);
    // 50 turns of the crank a second, 100 of the rotors.
    bench.run(100 * constants::pi, 0.1);
    bench.run(100 * constants::pi, 0.5);
    const double full = 50 * params.displacement * Outside * 0.029 / (constants::R * Warm);
    EXPECT_NEAR(bench.moved, full, 0.05 * full);
}

TEST(SuperchargerTests, TakesMoreTorqueWithMoreBoost) {
    Supercharger::Parameters params;
    params.friction = 0;
    const double boost = 6.0e4;
    Bench bench(params, Outside + boost);
    bench.run(100 * constants::pi, 0.1);
    bench.run(100 * constants::pi, 0.5);
    // A Roots supercharger pushes all of its air against the whole boost.
    const double needed = boost * params.displacement * params.driveRatio / (2 * constants::pi);
    EXPECT_NEAR(bench.torque, needed, 0.12 * needed);
}

TEST(SuperchargerTests, WhinesAsItsPocketsOpen) {
    Supercharger::Parameters params;
    auto whine = [&](double pressure, double order) {
        Bench bench(params, pressure);
        bench.run(100 * constants::pi, 0.1);
        bench.chargeFlow.clear();
        bench.run(100 * constants::pi, 0.4);
        return toneOf(bench.chargeFlow, 100 * order);
    };
    // Six pockets in each turn.
    const double boosted = whine(Outside + 6.0e4, 6);
    EXPECT_GT(boosted, 20 * whine(Outside + 6.0e4, 5));
    EXPECT_LT(whine(Outside, 6), 0.2 * boosted);
}

TEST(SuperchargerTests, DoesNotHiss) {
    Bench bench({}, Outside + 6.0e4);
    bench.run(100 * constants::pi, 0.1);
    bench.inletPressure.clear();
    bench.run(100 * constants::pi, 0.2);
    // From one step to the next, the inlet's pressure hardly changes against how much it swings in all.
    double jump = 0;
    const auto [least, most] = std::minmax_element(bench.inletPressure.begin(), bench.inletPressure.end());
    for (size_t i = 1; i < bench.inletPressure.size(); ++i) {
        jump = std::max(jump, std::abs(bench.inletPressure[i] - bench.inletPressure[i - 1]));
    }
    EXPECT_LT(jump, 0.1 * (*most - *least));
}
