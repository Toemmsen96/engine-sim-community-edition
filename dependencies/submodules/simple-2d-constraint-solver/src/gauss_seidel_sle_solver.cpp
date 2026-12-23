#include "../include/gauss_seidel_sle_solver.h"

#include <algorithm>
#include <cmath>
#include <assert.h>

atg_scs::GaussSeidelSleSolver::GaussSeidelSleSolver()
    : atg_scs::SleSolver(true)
{
    m_maxIterations = 128;
    m_minDelta = 1E-1;

    m_M.initialize(1, 1);
}

atg_scs::GaussSeidelSleSolver::~GaussSeidelSleSolver() {
    m_M.destroy();
    m_reg.destroy();
}

bool atg_scs::GaussSeidelSleSolver::solve(
        SparseMatrix<3> &J,
        Matrix &W,
        Matrix &right,
        Matrix *previous,
        Matrix *result)
{
    const int n = right.getHeight();
    
    result->resize(1, n);

    if (previous != nullptr && previous->getHeight() == n) {
        result->set(previous);
    }

    J.rightScale(W, &m_reg);
    m_reg.multiplyTranspose(J, &m_M);

    for (int i = 0; i < m_maxIterations; ++i) {
        const double maxDelta = solveIteration(
                m_M,
                right,
                result,
                result);

        if (maxDelta < m_minDelta) {
            return true;
        }
    }

    return false;
}

bool atg_scs::GaussSeidelSleSolver::solveWithLimits(
    SparseMatrix<3> &J,
    Matrix &W,
    Matrix &right,
    Matrix &limits,
    Matrix *result,
    Matrix *previous)
{
    const int n = right.getHeight();
    if (result->getHeight() != n) {
        result->initialize(1, n);
    }

    if (previous != nullptr && previous->getHeight() == n) {
        result->set(previous);
    }

    J.rightScale(W, &m_reg);
    findNeighbours(J);
    for (int i = 0; i < n; ++i) {
        for (int e = m_rows[i]; e < m_rows[i + 1]; ++e) {
            m_values[e] = m_reg.dotRows(i, J, m_columns[e]);
        }
    }

    for (int i = 0; i < m_maxIterations; ++i) {
        const double maxDelta = solveIteration(
            right,
            limits,
            result);

        if (maxDelta < m_minDelta) {
            return true;
        }
    }

    return false;
}

double atg_scs::GaussSeidelSleSolver::solveIteration(
        Matrix &left,
        Matrix &right,
        Matrix *k_next,
        Matrix *k)
{
    double maxDifference = 0.0;
    const int n = k->getHeight();

    for (int i = 0; i < n; ++i) {
        double s0 = 0.0, s1 = 0.0;
        for (int j = 0; j < i; ++j) {
            s0 += left.get(j, i) * k_next->get(0, j);
        }

        for (int j = i + 1; j < n; ++j) {
            s1 += left.get(j, i) * k->get(0, j);
        }

        const double k_next_i =
            (1 / left.get(i, i)) * (right.get(0, i) - s0 - s1);

        const double min_k = std::fmax(1E-3, k->get(0, i));
        const double delta = (std::abs(k_next_i) - min_k) / min_k;
        maxDifference = (delta > maxDifference)
            ? delta
            : maxDifference;

        k_next->set(0, i, k_next_i);
    }

    return maxDifference;
}

double atg_scs::GaussSeidelSleSolver::solveIteration(
        Matrix &right,
        Matrix &limits,
        Matrix *k)
{
    double maxDifference = 0.0;
    const int n = k->getHeight();

    for (int i = 0; i < n; ++i) {
        // The sums before and after the diagonal are kept apart, as they always were: the same to the bit.
        double s0 = 0.0, s1 = 0.0, diagonal = 0.0;
        const int end = m_rows[i + 1];
        int e = m_rows[i];
        for (; e < end && m_columns[e] < i; ++e) {
            s0 += m_values[e] * k->get(0, m_columns[e]);
        }

        if (e < end && m_columns[e] == i) diagonal = m_values[e++];

        for (; e < end; ++e) {
            s1 += m_values[e] * k->get(0, m_columns[e]);
        }

        const double k_next_i =
            (1 / diagonal) * (right.get(0, i) - s0 - s1);

        const double limitMin = limits.get(0, i);
        const double limitMax = limits.get(1, i);
        const double x = std::fmax(limitMin, std::fmin(limitMax, k_next_i));

        const double min_k = std::fmax(1E-3, std::abs(k->get(0, i)));
        const double delta = std::abs(x - k->get(0, i)) / min_k;
        maxDifference = (delta > maxDifference)
            ? delta
            : maxDifference;

        k->set(0, i, x);
    }

    return maxDifference;
}

void atg_scs::GaussSeidelSleSolver::findNeighbours(const SparseMatrix<3> &J) {
    constexpr int Entries = 2;
    const int n = J.getHeight();
    const uint8_t *blocks = J.blocks();
    if (m_blocks.size() == static_cast<size_t>(n) * Entries
        && std::equal(m_blocks.begin(), m_blocks.end(), blocks))
    {
        return;
    }

    m_blocks.assign(blocks, blocks + static_cast<size_t>(n) * Entries);
    m_rows.assign(1, 0);
    m_columns.clear();
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            bool shared = false;
            for (int k = 0; k < Entries; ++k) {
                for (int l = 0; l < Entries; ++l) {
                    const uint8_t block = blocks[i * Entries + k];
                    shared = shared || (block != 0xFF && block == blocks[j * Entries + l]);
                }
            }

            if (shared) m_columns.push_back(j);
        }

        m_rows.push_back(static_cast<int>(m_columns.size()));
    }

    m_values.resize(m_columns.size());
}
