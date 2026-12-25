/**
 * @file LineDistributedDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT distributed line instantiation with dependency-tracking derivatives.
 */

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>

#include "LineDistributedImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Allocate the derivative entries and store the partials of zero weights.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::allocate()
    {
      constant_partials_ = true;
      return ComponentT::allocate(*this);
    }

    /**
     * @brief Add the residual to the system residual, at the current time.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::evaluateResidual()
    {
      readDelays();
      return ComponentT::evaluateResidual(*this);
    }

    /**
     * @brief Set the Jacobian entries, from new partials if a step is longer
     *        than a delay.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::evaluateJacobian()
    {
      readDelays();
      const bool constant = std::ranges::all_of(terminals_, [](const Terminal& terminal)
                                                {
        const RealT* weight = terminal.weight.getData();
        return std::all_of(weight, weight + terminal.weight.getSize(), [](RealT value)
                           { return value == ZERO<RealT>; }); });
      if (constant && constant_partials_)
      {
        return ComponentT::evaluateJacobian();
      }
      constant_partials_ = constant;
      return ComponentT::evaluateJacobian(*this);
    }

    // Available template instantiations
    template class LineDistributed<double, size_t>;
  } // namespace EMT
} // namespace GridKit
