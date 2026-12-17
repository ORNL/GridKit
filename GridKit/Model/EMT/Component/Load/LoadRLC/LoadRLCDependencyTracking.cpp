/**
 * @file LoadRLCDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT parallel RLC load instantiation with dependency-tracking derivatives.
 */

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>

#include "LoadRLCImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the output at the current values.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::evaluateOutputs()
    {
      return ComponentT::evaluateOutputs(*this);
    }

    /**
     * @brief Allocate the derivative entries and store the partials, which
     *        are constant.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::allocate()
    {
      return ComponentT::allocate(*this);
    }

    // Available template instantiations
    template class LoadRLC<double, size_t>;
  } // namespace EMT
} // namespace GridKit
