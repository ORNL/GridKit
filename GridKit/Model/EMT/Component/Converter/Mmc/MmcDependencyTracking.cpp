/**
 * @file MmcDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT modular multilevel converter instantiation with dependency-tracking derivatives.
 */

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>

#include "MmcImpl.hpp"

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
    int Mmc<scalar_type, index_type>::evaluateResidual()
    {
      return ComponentT::evaluateResidual(*this);
    }

    /**
     * @brief Allocate the derivative entries.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::allocate()
    {
      return ComponentT::allocate(*this);
    }

    /**
     * @brief Set the Jacobian entries from the partials at the current values.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    // Available template instantiations
    template class Mmc<double, size_t>;
  } // namespace EMT
} // namespace GridKit
