#include <gtest/gtest.h>

#include "../dependencies/submodules/simple-2d-constraint-solver/include/gauss_seidel_sle_solver.h"

#include <cmath>

// Which constraints share a body is found once and kept: the solution has to be that of the whole system, and still
// be when the constraints join other bodies.
TEST(ConstraintSolverTests, LimitsThatDontBindGiveTheSolutionOfTheWholeSystem) {
    constexpr int Constraints = 7, Bodies = 5;
    atg_scs::SparseMatrix<3> J;
    atg_scs::Matrix W, right, limits, result, whole;
    J.initialize(3 * Bodies, Constraints);
    W.initialize(1, 3 * Bodies);
    right.initialize(1, Constraints);
    limits.initialize(2, Constraints);
    for (int i = 0; i < 3 * Bodies; ++i) W.set(0, i, 1.0 + 0.1 * i);
    atg_scs::GaussSeidelSleSolver solver;
    solver.m_maxIterations = 10000;
    solver.m_minDelta = 1e-13;
    for (int links = 0; links < 2; ++links) {
        for (int i = 0; i < Constraints; ++i) {
            J.setBlock(i, 0, static_cast<uint8_t>(i % Bodies));
            if (i % 3 == 0) J.setEmpty(i, 1);
            else J.setBlock(i, 1, static_cast<uint8_t>((i + 1 + links) % Bodies));
            for (int k = 0; k < 3; ++k) {
                J.set(i, 0, k, std::sin(1.0 + 3 * i + k));
                if (i % 3 != 0) J.set(i, 1, k, std::cos(2.0 + 5 * i + k));
            }
            right.set(0, i, std::sin(7.0 * i + 1));
            limits.set(0, i, -1e9);
            limits.set(1, i, 1e9);
        }
        ASSERT_TRUE(solver.solveWithLimits(J, W, right, limits, &result, nullptr));

        // J W J^T x, with every zero.
        atg_scs::SparseMatrix<3> scaled;
        J.rightScale(W, &scaled);
        scaled.multiplyTranspose(J, &whole);
        for (int i = 0; i < Constraints; ++i) {
            double sum = 0;
            for (int j = 0; j < Constraints; ++j) sum += whole.get(j, i) * result.get(0, j);
            EXPECT_NEAR(sum, right.get(0, i), 1e-9);
        }
        scaled.destroy();
    }
    J.destroy();
    for (atg_scs::Matrix *m : { &W, &right, &limits, &result, &whole }) m->destroy();
}
