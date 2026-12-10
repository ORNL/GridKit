/**
 * @file VectorFitDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT VectorFit operator instantiation with dependency-tracking derivatives.
 */

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>

#include "VectorFitImpl.hpp"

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
    int VectorFit<scalar_type, index_type>::evaluateOutputs()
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
    int VectorFit<scalar_type, index_type>::allocate()
    {
      return ComponentT::allocate(*this);
    }

    // Available template instantiations
    template class VectorFit<double, size_t>;
  } // namespace EMT
} // namespace GridKit
