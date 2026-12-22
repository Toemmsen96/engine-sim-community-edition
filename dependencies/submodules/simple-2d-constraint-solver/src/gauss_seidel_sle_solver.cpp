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

    if (previous != nullptr && previous != result && previous->getHeight() == n) {
        result->set(previous);
    }

    if (n == 0) return true;

    J.rightScale(W, &m_reg);
    updatePattern(J);
    updateElements(J);

    for (int i = 0; i < m_maxIterations; ++i) {
        if (solveIteration(right.getData(), limits.getData(), result->getData())) {
            return true;
        }
    }

    return false;
}

void atg_scs::GaussSeidelSleSolver::updatePattern(const SparseMatrix<3> &J) {
    const int n = J.getHeight();
    const uint8_t *blocks = J.getBlocks();
    if (static_cast<int>(m_patternBlocks.size()) == 2 * n
        && std::equal(m_patternBlocks.begin(), m_patternBlocks.end(), blocks))
    {
        return;
    }

    m_patternBlocks.assign(blocks, blocks + 2 * n);
    m_rowStart.assign(1, 0);
    m_columns.clear();
    m_products.clear();
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            bool meet = false;
            for (int k = 0; k < 2; ++k) {
                if (blocks[i * 2 + k] == 0xFF) continue;
                for (int l = 0; l < 2; ++l) {
                    if (blocks[i * 2 + k] != blocks[j * 2 + l]) continue;
                    const int element = (i == j) ? -1 : static_cast<int>(m_columns.size());
                    m_products.push_back({ element, i, k * 3, j, l * 3 });
                    meet = true;
                }
            }

            if (meet && i != j) m_columns.push_back(j);
        }

        m_rowStart.push_back(static_cast<int>(m_columns.size()));
    }

    m_elements.resize(m_columns.size());
    m_inverseDiagonal.resize(n);
}

void atg_scs::GaussSeidelSleSolver::updateElements(const SparseMatrix<3> &J) {
    std::fill(m_elements.begin(), m_elements.end(), 0.0);
    std::fill(m_inverseDiagonal.begin(), m_inverseDiagonal.end(), 0.0);
    for (const Product &p : m_products) {
        const double *a = m_reg.getRow(p.row) + p.block0;
        const double *b = J.getRow(p.column) + p.block1;
        double &element = (p.element < 0) ? m_inverseDiagonal[p.row] : m_elements[p.element];
        element += a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    for (double &d : m_inverseDiagonal) {
        d = 1 / d;
    }
}

// One pass over all rows. Returns whether every one has settled, to within m_minDelta of its size.
bool atg_scs::GaussSeidelSleSolver::solveIteration(
        const double *right,
        const double *limits,
        double *k) const
{
    bool settled = true;
    const int n = static_cast<int>(m_inverseDiagonal.size());
    const int *columns = m_columns.data();
    const double *elements = m_elements.data();

    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int e = m_rowStart[i]; e < m_rowStart[i + 1]; ++e) {
            s += elements[e] * k[columns[e]];
        }

        const double next = m_inverseDiagonal[i] * (right[i] - s);
        const double x = std::fmax(limits[i * 2], std::fmin(limits[i * 2 + 1], next));

        const double min_k = std::fmax(1E-3, std::abs(k[i]));
        if (std::abs(x - k[i]) >= m_minDelta * min_k) settled = false;

        k[i] = x;
    }

    return settled;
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
