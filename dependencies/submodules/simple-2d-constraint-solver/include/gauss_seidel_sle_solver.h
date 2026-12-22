#ifndef ATG_SIMPLE_2D_CONSTRAINT_SOLVER_SEIDEL_SLE_SOLVER_H
#define ATG_SIMPLE_2D_CONSTRAINT_SOLVER_SEIDEL_SLE_SOLVER_H

#include "sle_solver.h"

#include <cstdint>
#include <vector>

namespace atg_scs {
    class GaussSeidelSleSolver : public SleSolver {
        public:
            GaussSeidelSleSolver();
            virtual ~GaussSeidelSleSolver();

            virtual bool solve(
                    SparseMatrix<3> &J,
                    Matrix &W,
                    Matrix &right,
                    Matrix *result,
                    Matrix *previous);
            virtual bool solveWithLimits(
                SparseMatrix<3> &J,
                Matrix &W,
                Matrix &right,
                Matrix &limits,
                Matrix *result,
                Matrix *previous);

            int m_maxIterations;
            double m_minDelta;

        protected:
            double solveIteration(
                    Matrix &left,
                    Matrix &right,
                    Matrix *result,
                    Matrix *previous);
            // For solveWithLimits, the system's matrix J W J^T with only the elements that aren't zero: two
            // rows meet only where their constraints share a body, which is a few per row, so working on all
            // n^2 elements would mostly add up zeros.
            void updatePattern(const SparseMatrix<3> &J);
            void updateElements(const SparseMatrix<3> &J);
            bool solveIteration(const double *right, const double *limits, double *k) const;

            // Which blocks the pattern below was worked out for; it changes only with the constraints.
            std::vector<uint8_t> m_patternBlocks;
            // The elements of row i are m_rowStart[i] to m_rowStart[i + 1], in order of column, without the
            // diagonal, which comes separately and inverted.
            std::vector<int> m_rowStart;
            std::vector<int> m_columns;
            std::vector<double> m_elements;
            std::vector<double> m_inverseDiagonal;
            // The products that add up to the elements: a block of J in row i with one in row j.
            struct Product {
                int element;    // -1 for the diagonal
                int row;
                int block0;     // offset into the row's values
                int column;
                int block1;
            };
            std::vector<Product> m_products;

            Matrix m_M;
            SparseMatrix<3> m_reg;
    };
} /* namespace atg_scs */

#endif /* ATG_SIMPLE_2D_CONSTRAINT_SOLVER_SEIDEL_SLE_SOLVER_H */
