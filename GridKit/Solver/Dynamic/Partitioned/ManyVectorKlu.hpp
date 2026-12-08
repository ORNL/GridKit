/**
 * @file ManyVectorKlu.hpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 * @brief KLU linear solver for systems with ManyVector right-hand sides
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
     * @brief Creates a KLU solver that accepts ManyVector right-hand sides.
     *
     * KLU needs flat arrays, so the solver copies ManyVectors to serial vectors.
     * Returns a null pointer on failure or when SUNDIALS was built without KLU.
     *
     * @todo Remove once the stepper's linear systems can reach KLU without copies.
     */
    SUNLinearSolver createManyVectorKlu(N_Vector many_template, SUNMatrix matrix, SUNContext context);

    /**
     * @brief Returns whether SUNDIALS was built with KLU.
     */
    bool manyVectorKluAvailable();
  } // namespace Sundials
} // namespace AnalysisManager
