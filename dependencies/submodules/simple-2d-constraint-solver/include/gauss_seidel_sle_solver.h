#ifndef ATG_SIMPLE_2D_CONSTRAINT_SOLVER_SEIDEL_SLE_SOLVER_H
#define ATG_SIMPLE_2D_CONSTRAINT_SOLVER_SEIDEL_SLE_SOLVER_H

#include "sle_solver.h"

#include <stdint.h>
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
            // One pass over the rows with their limits, of the system in m_values.
            double solveIteration(
                    Matrix &right,
                    Matrix &limits,
                    Matrix *k);
            // Notes which constraints share a body, if that has changed.
            void findNeighbours(const SparseMatrix<3> &J);

            Matrix m_M;
            SparseMatrix<3> m_reg;

            // J W J^T without its zeros, for solveWithLimits(): two constraints that share no body have none.
            // For row i, its columns are m_columns from m_rows[i] to m_rows[i + 1], in order, and beside them
            // their values. m_blocks is what they were found from.
            std::vector<uint8_t> m_blocks;
            std::vector<int> m_rows, m_columns;
            std::vector<double> m_values;
    };
} /* namespace atg_scs */

#endif /* ATG_SIMPLE_2D_CONSTRAINT_SOLVER_SEIDEL_SLE_SOLVER_H */
