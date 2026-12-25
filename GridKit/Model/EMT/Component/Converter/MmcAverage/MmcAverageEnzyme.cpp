/**
 * @file MmcAverageEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT average modular multilevel converter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "MmcAverageImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Add the residual to the system residual, at the current time.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::evaluateResidual()
    {
      return ComponentT::evaluateResidual(*this);
    }

    /**
     * @brief Set the Jacobian entries with Enzyme at the current values.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    // Available template instantiations
    template class MmcAverage<double, size_t>;
  } // namespace EMT
} // namespace GridKit
