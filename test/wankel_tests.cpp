#include <gtest/gtest.h>

#include "../scripting/include/compiler.h"

#include "../include/constants.h"
#include "../include/simulator.h"
#include "../include/units.h"
#include "../include/wankel_engine.h"

#include <cmath>

namespace {
    // Mazda's 13B-REW, of the engines that come with the simulator.
    class WankelTests : public ::testing::Test {
    protected:
        void SetUp() override {
            es_script::Compiler compiler;
            compiler.initialize();
            compiler.setLogPath("");
            compiler.addSearchPath(ENGINE_SIM_ES_PATH);
            ASSERT_TRUE(compiler.compile(ENGINE_SIM_ES_PATH "../assets/engines/touge2k/mazda_13b_rew.mr"))
                << compiler.getErrors();
            const es_script::Compiler::Output output = compiler.execute();
            compiler.destroy();
            engine = dynamic_cast<WankelEngine *>(output.engine);
            ASSERT_NE(engine, nullptr);

            Vehicle::Parameters car;
            car.mass = 1300;
            car.diffRatio = 4.1;
            car.tireRadius = 0.32;
            car.dragCoefficient = 0.31;
            car.crossSectionArea = 1.8;
            car.rollingResistance = 200;
            vehicle.initialize(car);
            static const double ratios[] = { 3.48, 2.02, 1.39, 1.0, 0.72 };
            Transmission::Parameters gears;
            gears.GearCount = 5;
            gears.GearRatios = ratios;
            gears.MaxClutchTorque = 400;
            transmission.initialize(gears);
            transmission.changeGear(-1);
        }

        WankelEngine *engine = nullptr;
        Vehicle vehicle;
        Transmission transmission;
    };
}

TEST_F(WankelTests, TheChambersHaveTheSizeOfA13B) {
    for (int i = 0; i < 2; ++i) {
        const WankelRotor *rotor = engine->getRotor(i);
        EXPECT_NEAR(units::convert(rotor->getMaxVolume() - rotor->getMinVolume(), units::cc), 654, 3);
        EXPECT_NEAR(rotor->getMaxVolume() / rotor->getMinVolume(), 9.0, 0.05);
    }
}

TEST_F(WankelTests, ASidePortOpensAndClosesByItsAngles) {
    const WankelRotorHousing *housing = engine->getHousing(0);
    const WankelPeripheralPort *side = nullptr;
    for (int i = 0; i < housing->getPortCount(); ++i) {
        if (housing->getPort(i)->isSide()) side = housing->getPort(i);
    }
    ASSERT_NE(side, nullptr);

    // The bottom dead centre comes 270 degrees of the shaft after the top one.
    constexpr double Degree = constants::pi / 180;
    EXPECT_EQ(side->sideFlowRate(31 * Degree), 0);
    EXPECT_GT(side->sideFlowRate(40 * Degree), 0);
    EXPECT_GT(side->sideFlowRate(200 * Degree), side->sideFlowRate(40 * Degree));
    EXPECT_GT(side->sideFlowRate(315 * Degree), 0);
    EXPECT_EQ(side->sideFlowRate(321 * Degree), 0);
    EXPECT_EQ(side->sideFlowRate(700 * Degree), 0);
}

TEST_F(WankelTests, ItsPipesAreSimulatedAndItRuns) {
    Simulator *simulator = engine->createSimulator(&vehicle, &transmission);
    simulator->setSimulationFrequency(engine->getSimulationFrequency());
    simulator->setTargetSynthesizerLatency(10.0);
    engine->calculateDisplacement();
    for (int i = 0; i < 2; ++i) {
        EXPECT_TRUE(engine->getRotorChamber(i)->m_exhaustPipe.isPiped());
        EXPECT_TRUE(engine->getRotorChamber(i)->m_intakePipe.isPiped());
    }
    EXPECT_TRUE(engine->getExhaustSystem(0)->simulatesPipes());

    engine->getCrankshaft(0)->m_body.v_theta = -units::rpm(4000);
    simulator->m_dyno.m_enabled = true;
    simulator->m_dyno.m_hold = true;
    simulator->m_dyno.m_rotationSpeed = units::rpm(4000);
    engine->getIgnitionModule()->m_enabled = true;
    engine->setSpeedControl(1.0);

    double hottest = 0;
    for (int frame = 0; frame < 12; ++frame) {
        simulator->startFrame(1 / 60.0);
        while (simulator->simulateStep()) {
            for (int j = 0; j < 3; ++j) {
                const double pressure = engine->getRotorChamber(0)->m_chambers[j].pressure();
                ASSERT_TRUE(std::isfinite(pressure));
                hottest = std::fmax(hottest, pressure);
            }
        }
        simulator->endFrame();
        simulator->synthesizer().endInputBlock();
    }
    // It fires: far more than compression alone makes (about 18 bar).
    EXPECT_GT(units::convert(hottest, units::bar), 30);
    EXPECT_LT(units::convert(hottest, units::bar), 100);

    simulator->releaseSimulation();
    delete simulator;
}
