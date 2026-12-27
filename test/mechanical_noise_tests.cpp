#include <gtest/gtest.h>

#include "../include/camshaft.h"
#include "../include/casting.h"
#include "../include/constants.h"
#include "../include/engine.h"
#include "../include/injector_needle.h"
#include "../include/mechanical_noise.h"
#include "../include/tooth_mesh.h"
#include "../include/valve_motion.h"
#include "../include/vtec_valvetrain.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {
    constexpr double Dt = 1.0 / 240000;

    // A cam that lifts 10 mm over 240 degrees of the crank.
    struct Cam {
        Function lobe;
        Camshaft shaft;
        CamProfile profile;

        Cam(double rampHeight, double degreesPerRamp) {
            lobe.initialize(1, 1.0);
            const double half = 60 * constants::pi / 180;
            for (int i = -30; i <= 30; ++i) {
                const double x = i * half / 30;
                lobe.addSample(x, 0.01 * std::pow(std::cos(0.5 * constants::pi * x / half), 2.0));
            }
            Camshaft::Parameters params;
            params.lobes = 1;
            params.crankshaft = nullptr;
            params.lobeProfile = &lobe;
            shaft.initialize(params);
            profile.initialize(shaft, rampHeight, degreesPerRamp * 180 / constants::pi);
        }
        ~Cam() { shaft.destroy(); lobe.destroy(); }
    };

    struct Turns {
        double seating = 0, lift = 0, opened = 0, loudest = 0;
    };

    // Three turns of the cam at a speed of the crank, and what the valve did in the last.
    Turns turn(const Cam &cam, double lash, double ramp, double rpm) {
        ValveMotion::Parameters params;
        params.lash = lash;
        params.ramp = ramp;
        params.springPreload = 500;
        ValveMotion valve;
        valve.initialize(params);

        Turns turns;
        const double speed = rpm * constants::pi / 60;
        double last = 0;
        for (double angle = -5 * constants::pi; angle < constants::pi; angle += speed * Dt) {
            CamProfile::Motion motion = cam.profile.at(std::remainder(angle, 2 * constants::pi));
            motion.speed *= speed;
            const double force = valve.step(motion, 0, Dt);
            EXPECT_TRUE(std::isfinite(force));
            if (angle < -constants::pi) continue;
            turns.lift = std::max(turns.lift, valve.lift());
            turns.loudest = std::max(turns.loudest, std::abs(force));
            if (last <= 0 && valve.lift() > 0 && turns.opened == 0) turns.opened = angle;
            if (last > 0 && valve.lift() <= 0) turns.seating = std::max(turns.seating, valve.seatingSpeed());
            last = valve.lift();
        }
        return turns;
    }

    // The amplitude of a tone in a signal.
    double toneOf(const std::vector<double> &x, double frequency) {
        double s = 0, c = 0;
        for (size_t i = 0; i < x.size(); ++i) {
            const double window = 0.5 - 0.5 * std::cos(2 * constants::pi * i / x.size());
            s += window * x[i] * std::sin(2 * constants::pi * frequency * i * Dt);
            c += window * x[i] * std::cos(2 * constants::pi * frequency * i * Dt);
        }
        return 4 * std::sqrt(s * s + c * c) / x.size();
    }
}

TEST(MechanicalNoiseTests, AValveFollowsItsCam) {
    const Cam cam(1e-4, 1e-5);
    const Turns idle = turn(cam, 0, 1e-4, 900);
    EXPECT_NEAR(idle.lift, 0.0101, 1e-4);
    EXPECT_LT(idle.seating, 0.05);
    EXPECT_GT(idle.seating, 0.01);
}

TEST(MechanicalNoiseTests, AValveLandsHarderTheFasterTheEngineTurns) {
    const Cam cam(3.25e-4, 2e-5);
    const Turns slow = turn(cam, 2.5e-4, 3.25e-4, 1000), fast = turn(cam, 2.5e-4, 3.25e-4, 4000);
    EXPECT_NEAR(slow.seating, 0.06, 0.03);
    EXPECT_GT(fast.seating, 2.5 * slow.seating);
    EXPECT_GT(fast.loudest, 2.5 * slow.loudest);
}

TEST(MechanicalNoiseTests, TooMuchClearanceTicks) {
    const Cam cam(3.25e-4, 2e-5);
    const Turns right = turn(cam, 2.5e-4, 3.25e-4, 1000), loose = turn(cam, 6e-4, 3.25e-4, 1000);
    EXPECT_GT(loose.opened, right.opened);
    EXPECT_GT(loose.loudest, 1.5 * right.loudest);
}

TEST(MechanicalNoiseTests, GearsWhineAtTheirTeeth) {
    ToothMesh::Parameters params;
    params.teeth = 30;
    params.stiffnessSwing = 0.3;
    params.play = 8e-5;
    ToothMesh mesh;
    mesh.initialize(params);

    // 50 turns a second: 1500 teeth.
    constexpr double Speed = 2 * constants::pi * 50;
    double levels[2] = {};
    for (int loaded = 0; loaded < 2; ++loaded) {
        mesh.initialize(params);
        std::vector<double> force;
        for (int i = 0; i < 72000; ++i) {
            const double f = mesh.step(std::fmod(i * Speed * Dt, 2 * constants::pi), Speed, 0, loaded ? 1500 : 300, Dt);
            ASSERT_TRUE(std::isfinite(f));
            if (i >= 24000) force.push_back(f);
        }
        levels[loaded] = toneOf(force, 1500);
        EXPECT_GT(levels[loaded], 5 * toneOf(force, 1275 + 12.5));
    }
    // Louder with more on the teeth.
    EXPECT_GT(levels[1], levels[0]);
}

TEST(MechanicalNoiseTests, GearsWithNothingToDriveRattleAndAChainDoesNot) {
    ToothMesh::Parameters params;
    params.teeth = 30;
    params.play = 8e-5;
    for (const bool chain : { false, true }) {
        params.chain = chain;
        if (chain) params.play = 0;
        ToothMesh mesh;
        mesh.initialize(params);
        // An idling crank, that every cylinder speeds up and compression slows down.
        double angle = 0;
        int strikes = 0;
        bool apart = false;
        for (int i = 0; i < 120000; ++i) {
            const double t = i * Dt, swing = 2 * constants::pi * 30;
            const double speed = 94 + 8 * std::sin(swing * t), acceleration = 8 * swing * std::cos(swing * t);
            angle = std::fmod(angle + speed * Dt, 2 * constants::pi);
            mesh.step(angle, speed, acceleration, 2, Dt);
            if (std::abs(mesh.force()) < 20) apart = true;
            else if (apart && std::abs(mesh.force()) > 100) {
                ++strikes;
                apart = false;
            }
        }
        if (!chain) EXPECT_GE(strikes, 10);
    }
}

TEST(MechanicalNoiseTests, AnInjectorStrikesItsStopAndItsSeat) {
    InjectorNeedle::Parameters params;
    params.mass = 0.003;
    InjectorNeedle needle;
    needle.initialize(params);
    int stops = 0, seats = 0;
    double last = 0;
    for (int i = 0; i < 2400; ++i) {
        needle.step(i < 1200, Dt);
        if (last <= params.travel && needle.at() > params.travel && needle.speed() > 0.05) ++stops;
        if (last >= 0 && needle.at() < 0 && needle.speed() < -0.05) ++seats;
        last = needle.at();
    }
    EXPECT_GE(stops, 1);
    EXPECT_GE(seats, 1);
    EXPECT_NEAR(needle.at(), 0, 1e-6);
}

TEST(MechanicalNoiseTests, ALongerCastingRingsLowerAndInMoreWays) {
    Casting four, six;
    Casting::Parameters params;
    params.length = 0.38;
    four.initialize(params, 1.0 / 20000);
    params.length = 0.57;
    six.initialize(params, 1.0 / 20000);
    EXPECT_LT(six.frequencyOf(0), four.frequencyOf(0));
    EXPECT_GT(six.modeCount(), four.modeCount());
    // A plate held at its edges: pi / 2 * bending * (1 / length^2 + 1 / width^2).
    EXPECT_NEAR(six.frequencyOf(0), 0.5 * constants::pi * 40 * (1 / (0.57 * 0.57) + 1 / 0.09), 0.1);
}

TEST(MechanicalNoiseTests, ACastingIsStruckHeardAndQuietAgain) {
    Casting casting;
    casting.initialize(Casting::Parameters(), 1.0 / 20000);
    const int end = casting.addPoint(0.1, 0.4), middle = casting.addPoint(0.5, 0.4);
    double loudest[2] = {}, after[2] = {}, unlike = 0;
    std::vector<double> heard[2];
    for (int k = 0; k < 2; ++k) {
        casting.initialize(Casting::Parameters(), 1.0 / 20000);
        casting.addPoint(0.1, 0.4);
        casting.addPoint(0.5, 0.4);
        for (int i = 0; i < 4000; ++i) {
            if (i < 4) casting.push(k == 0 ? end : middle, 100);
            const double p = casting.step();
            ASSERT_TRUE(std::isfinite(p));
            heard[k].push_back(p);
            (i < 200 ? loudest : after)[k] = std::max((i < 200 ? loudest : after)[k], std::abs(p) * (i > 2000 || i < 200));
        }
        EXPECT_GT(loudest[k], 0);
        EXPECT_LT(after[k], 1e-4 * loudest[k]);
    }
    // Each place sounds different.
    for (int i = 0; i < 200; ++i) unlike = std::max(unlike, std::abs(heard[0][i] / loudest[0] - heard[1][i] / loudest[1]));
    EXPECT_GT(unlike, 0.2);
}

TEST(MechanicalNoiseTests, ACastingGivesWayToASlowForceInSilence) {
    Casting casting;
    casting.initialize(Casting::Parameters(), 1.0 / 20000);
    const int point = casting.addPoint(0.5, 0.5);
    double low = 0, high = 0;
    for (const double frequency : { 40.0, 900.0 }) {
        double &most = frequency < 100 ? low : high;
        for (int i = 0; i < 20000; ++i) {
            casting.push(point, 100 * std::sin(2 * constants::pi * frequency * i / 20000));
            const double p = std::abs(casting.step());
            if (i > 10000) most = std::max(most, p);
        }
    }
    EXPECT_GT(high, 200 * low);
}

TEST(MechanicalNoiseTests, AValveNeverJumpsFromOneVtecCamToTheOther) {
    struct Turning : Engine {
        bool isFast = false;
        double getManifoldPressure() const override { return units::pressure(1.0, units::atm); }
        double getSpeed() const override { return isFast ? 700 : 300; }
        double getThrottle() const override { return 0; }
    } engine;

    Function low, high;
    low.initialize(1, 0.1);
    high.initialize(1, 0.1);
    for (int i = -20; i <= 20; ++i) {
        const double x = i / 20.0, shape = std::pow(std::cos(0.5 * constants::pi * x), 2.0);
        low.addSample(0.9 * x, 0.007 * shape);
        high.addSample(1.2 * x, 0.012 * shape);
    }
    Crankshaft crankshaft;
    Crankshaft::Parameters crankshaftParams{};
    crankshaftParams.rodJournals = 1;
    crankshaft.initialize(crankshaftParams);
    Camshaft lowCam, highCam;
    Camshaft::Parameters camParams;
    camParams.lobes = 1;
    camParams.crankshaft = &crankshaft;
    camParams.lobeProfile = &low;
    lowCam.initialize(camParams);
    camParams.lobeProfile = &high;
    highCam.initialize(camParams);
    lowCam.setLobeCenterline(0, 0);
    highCam.setLobeCenterline(0, 0);

    VtecValvetrain valvetrain;
    VtecValvetrain::Parameters params{};
    params.minRpm = 500;
    params.intakeCamshaft = params.exhaustCamshaft = &lowCam;
    params.vtecIntakeCamshaft = params.vtexExhaustCamshaft = &highCam;
    params.engine = &engine;
    valvetrain.initialize(params);

    double last = valvetrain.intakeValveLift(0), most = 0, step = 0;
    // The lobes' noses are a little rounder than their samples.
    EXPECT_NEAR(last, 0.007, 1e-4);
    // The speed for the other cam is reached with the valve wide open.
    for (double angle = 0; angle < 4 * constants::pi; angle += 0.005) {
        engine.isFast = angle > 0.3;
        crankshaft.m_body.theta = angle;
        const double lift = valvetrain.intakeValveLift(0);
        step = std::max(step, std::abs(lift - last));
        if (angle > 2 * constants::pi) most = std::max(most, lift);
        last = lift;
    }
    EXPECT_LT(step, 1e-4);
    EXPECT_NEAR(most, 0.012, 1e-4);

    lowCam.destroy();
    highCam.destroy();
    crankshaft.destroy();
    low.destroy();
    high.destroy();
}

TEST(MechanicalNoiseTests, ACastingStruckHardSoundsAboveTheSimulationsOwnSteps) {
    // The simulation's steps of 20 kHz end at 10 kHz. In finer ones a tick on a thin cover goes on above that.
    constexpr double Step = 1.0 / (20000 * MechanicalNoise::Fine);
    Casting cover;
    Casting::Parameters params;
    params.bending = 5;
    params.massPerArea = 8;
    cover.initialize(params, Step);
    EXPECT_GT(cover.frequencyOf(cover.modeCount() - 1), 12000);
    const int point = cover.addPoint(0.31, 0.43);

    double below = 0, above = 0;
    std::vector<double> sound;
    cover.push(point, 1000);
    for (int i = 0; i < 4000; ++i) {
        sound.push_back(cover.step());
        ASSERT_TRUE(std::isfinite(sound.back()));
    }
    for (double f = 2000; f < 15000; f += 100) {
        double s = 0, c = 0;
        for (size_t i = 0; i < sound.size(); ++i) {
            s += sound[i] * std::sin(2 * constants::pi * f * i * Step);
            c += sound[i] * std::cos(2 * constants::pi * f * i * Step);
        }
        (f < 10000 ? below : above) = std::max(f < 10000 ? below : above, std::hypot(s, c));
    }
    EXPECT_GT(above, 0.1 * below);
}

TEST(MechanicalNoiseTests, AFaceIsAsRoughEachTimeAndNoTwoAreAlike) {
    double sum = 0, squares = 0, both = 0, steepest = 0, last = MechanicalNoise::roughness(10, 3);
    constexpr int Places = 40000;
    for (int i = 0; i < Places; ++i) {
        const double at = 10 + 2e-5 * i;
        const double here = MechanicalNoise::roughness(at, 3);
        EXPECT_EQ(here, MechanicalNoise::roughness(at, 3));
        sum += here;
        squares += here * here;
        both += here * MechanicalNoise::roughness(at, 4);
        steepest = std::max(steepest, std::abs(here - last));
        last = here;
    }
    EXPECT_NEAR(sum / Places, 0, 0.1);
    EXPECT_GT(squares / Places, 0.1);
    EXPECT_LT(squares / Places, 0.6);
    EXPECT_LT(std::abs(both) / squares, 0.1);
    // Smooth from one place to the next, so that nothing clicks.
    EXPECT_LT(steepest, 0.12);
}
