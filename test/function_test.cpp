#include <gtest/gtest.h>

#include "../include/function.h"

#include <cmath>
#include <stdlib.h>

TEST(FunctionTests, FunctionSanityCheck) {
    Function f;
    f.initialize(16, 1.0);
    f.destroy();
}

TEST(FunctionTests, FunctionTriangleFilterTest) {
    Function f;
    f.initialize(0, 1.0);
    for (int i = 0; i < 10; ++i) {
        f.addSample((double)i, (double)i * 2);
    }

    EXPECT_NEAR(f.sampleTriangle(-1.0), 0.0, 1E-6);
    EXPECT_NEAR(f.sampleTriangle(11.0), 18.0, 1E-6);

    for (int i = 0; i < 10; ++i) {
        EXPECT_NEAR(f.sampleTriangle((double)i), (double)i * 2, 1E-6);
    }

    f.destroy();
}

TEST(FunctionTests, LookingUpAmongSamplesThatAreNoNumbersEnds) {
    Function f;
    f.initialize(0, 1.0);
    f.addSample(0.0, 1.0);
    for (int i = 0; i < 8; ++i) f.addSample(std::nan(""), 1.0);
    f.addSample(5.0, 1.0);
    f.sampleTriangle(2.5);
    f.destroy();
}

TEST(FunctionTests, FunctionClosestTest) {
    Function f;
    f.initialize(0, 1.0);
    f.addSample(0.0, 1.0);
    f.addSample(2.0, 1.0);
    f.addSample(3.0, 1.1);
    f.addSample(1.0, 1.0);
    f.addSample(5.0, 10.0);
    f.addSample(4.0, 9.0);

    EXPECT_EQ(f.closestSample(2.4), 2);
    EXPECT_EQ(f.closestSample(6.0), 5);

    f.destroy();
}

TEST(FunctionTests, FunctionRandomAddTest) {
    Function f;
    f.initialize(0, 1.0);

    for (int i = 0; i < 1000; ++i) {
        f.addSample(rand() % 1000, i);
    }

    EXPECT_TRUE(f.isOrdered());

    f.destroy();
}

TEST(FunctionTests, FunctionGaussianTest) {
    Function f;
    f.initialize(0, 1.0);
    f.addSample(0.0, 1.0);
    f.addSample(2.0, 1.0);
    f.addSample(3.0, 5.0);
    f.addSample(1.0, 1.0);
    f.addSample(5.0, 10.0);
    f.addSample(4.0, 9.0);

    // Past its ends it keeps their values.
    EXPECT_NEAR(f.sampleGaussian(100.0), 10.0, 1E-3);
    EXPECT_NEAR(f.sampleGaussian(-100.0), 1.0, 1E-3);

    // Between them it is a mean of the samples around, which takes the corners off: it lies above the corner at 2
    // and below the one at 4, and rises all the way between.
    EXPECT_GT(f.sampleGaussian(2.0), 1.0);
    EXPECT_LT(f.sampleGaussian(2.0), 3.0);
    EXPECT_LT(f.sampleGaussian(4.0), 9.0);
    EXPECT_GT(f.sampleGaussian(4.0), 7.0);
    double last = f.sampleGaussian(1.0);
    for (double s = 1.01; s <= 4.0; s += 0.01) {
        const double v = f.sampleGaussian(s);
        EXPECT_GE(v, last);
        EXPECT_LT(v - last, 0.1);
        last = v;
    }

    f.destroy();
}
