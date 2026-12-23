#include <gtest/gtest.h>

#include "../include/direct_throttle_linkage.h"
#include "../include/engine.h"

// A plate that jumped open from one step to the next let the air crash into the vacuum behind it: a bang at full scale.
TEST(ThrottleTests, ThePlateFollowsTheLeverWithoutAJump) {
    Engine engine;
    DirectThrottleLinkage linkage;
    linkage.initialize({ 1.0 });
    linkage.setSpeedControl(0.0);
    linkage.update(1e-4, &engine);
    EXPECT_NEAR(engine.getThrottle(), 1.0, 1e-9);

    linkage.setSpeedControl(1.0);
    double last = engine.getThrottle();
    for (int i = 0; i < 2000; ++i) {
        linkage.update(1e-4, &engine);
        EXPECT_LE(engine.getThrottle(), last);
        EXPECT_LT(last - engine.getThrottle(), 0.003);
        last = engine.getThrottle();
    }
    // And after 0.2 s it is open.
    EXPECT_NEAR(last, 0.0, 0.002);
}
