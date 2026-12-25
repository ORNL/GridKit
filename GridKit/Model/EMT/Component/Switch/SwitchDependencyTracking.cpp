/**
 * @file SwitchDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT switch instantiation with dependency-tracking derivatives.
 */

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>

#include "SwitchImpl.hpp"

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
    int Switch<scalar_type, index_type>::evaluateResidual()
    {
      return ComponentT::evaluateResidual(*this);
    }

    /**
     * @brief Allocate the derivative entries and store the partials at the
     *        current values.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::allocate()
    {
      return ComponentT::allocate(*this);
    }

    /**
     * @brief Store the partials, which depend on `open`, then set the
     *        Jacobian entries.
     *
     * @return 0 on success, or the status of `evaluatePartials`.
     */
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    // Available template instantiations
    template class Switch<double, size_t>;
  } // namespace EMT
} // namespace GridKit
