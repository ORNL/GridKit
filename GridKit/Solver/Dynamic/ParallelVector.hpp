/**
 * @file ParallelVector.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief SUNDIALS serial vector whose operations use the threads of OpenMP.
 */

#pragma once

#include <sundials/sundials_context.h>
#include <sundials/sundials_nvector.h>
#include <sundials/sundials_types.h>

namespace AnalysisManager
{
  namespace Sundials
  {
    /**
     * @brief Vector over `data`, which it does not own.
     *
     * The operations are those of the serial vector, applied to blocks, and
     * the clones have them too. SUNDIALS supplies the weighted RMS norms.
     *
     * @param[in] size Number of entries.
     * @param[in] data Values, which outlive the vector.
     * @param[in] context SUNDIALS context.
     * @return The vector, or null if it cannot be allocated.
     */
    N_Vector makeParallelVector(sunindextype size, sunrealtype* data, SUNContext context);
  } // namespace Sundials
} // namespace AnalysisManager
