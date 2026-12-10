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
    template <typename scalar_type, typename index_type>
    int VectorFit<scalar_type, index_type>::evaluateOutputs()
    {
      return ComponentT::evaluateOutputs(*this);
    }

    template <typename scalar_type, typename index_type>
    int VectorFit<scalar_type, index_type>::allocate()
    {
      return ComponentT::allocate(*this);
    }

    // Available template instantiations
    template class VectorFit<double, size_t>;
  } // namespace EMT
} // namespace GridKit
