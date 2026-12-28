/**
 * @file Mmc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT modular multilevel converter instantiation with dependency-tracking derivatives.
 */

// Before `CommonMath.hpp`, which must find `abs` and `exp` of the tracking type
#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "MmcImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the Jacobian entries of the converter.
     *
     * The converter is nonlinear, so its partials are evaluated at every call.
     */
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluatePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Mmc<double, size_t>;
  } // namespace EMT
} // namespace GridKit
