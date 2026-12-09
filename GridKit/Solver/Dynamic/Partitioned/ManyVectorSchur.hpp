/**
 * @file ManyVectorSchur.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Schur complement solver for the coupled algebraic system of the partitioned integrator
 */
#pragma once

#include <sundials/sundials_context.h>
#include <sundials/sundials_linearsolver.h>
#include <sundials/sundials_matrix.h>
#include <sundials/sundials_nvector.h>

namespace AnalysisManager
{
  namespace Sundials
  {
    /**
     * @brief Creates a Schur complement solver for the coupled algebraic system.
     *
     * Subvectors 0 to P - 1 of the template are the partition blocks and
     * subvector P is the coupling block. Each partition block is factored with
     * KLU and the coupling block is solved through its Schur complement, also
     * with KLU. Partition rows may reference only their own block and the
     * coupling block. Returns a null pointer on failure or when SUNDIALS was
     * built without KLU.
     */
    SUNLinearSolver createManyVectorSchur(N_Vector many_template, SUNMatrix matrix, SUNContext context);
  } // namespace Sundials
} // namespace AnalysisManager
