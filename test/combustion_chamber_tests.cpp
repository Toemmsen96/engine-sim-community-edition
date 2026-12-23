#include <gtest/gtest.h>

#include "../include/combustion_chamber.h"

// What a cylinder blew back into its runner came back as fresh charge, and a 4AGE made 8 % too much torque at 3000 rpm.
TEST(CombustionChamberTests, GasBlownBackKeepsItsMix) {
    const GasSystem::Mix burnt = { 0.0, 1.0, 0.0 }, half = { 0.01, 0.89, 0.1 };
    CombustionChamber::BlownBack gas;
    gas.count(1.0, half, 10.0);
    EXPECT_EQ(gas.moles, 0.0);

    gas.count(-1.0, burnt, 10.0);
    gas.count(-1.0, half, 10.0);
    EXPECT_DOUBLE_EQ(gas.moles, 2.0);
    EXPECT_DOUBLE_EQ(gas.mix.p_fuel, 0.005);
    EXPECT_DOUBLE_EQ(gas.mix.p_inert, 0.945);
    EXPECT_DOUBLE_EQ(gas.mix.p_o2, 0.05);

    // Drawn in again it keeps its mix until it is gone, and what comes after that is a new start.
    gas.count(1.5, burnt, 10.0);
    EXPECT_DOUBLE_EQ(gas.moles, 0.5);
    EXPECT_DOUBLE_EQ(gas.mix.p_o2, 0.05);
    gas.count(1.0, burnt, 10.0);
    EXPECT_EQ(gas.moles, 0.0);
    gas.count(-0.5, burnt, 10.0);
    EXPECT_DOUBLE_EQ(gas.mix.p_inert, 1.0);

    // No more than the runner holds.
    gas.count(-20.0, burnt, 3.0);
    EXPECT_DOUBLE_EQ(gas.moles, 3.0);
}
