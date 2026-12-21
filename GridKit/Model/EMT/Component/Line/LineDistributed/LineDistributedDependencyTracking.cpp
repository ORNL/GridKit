/**
 * @file LineDistributedDependencyTracking.cpp
 * @brief EMT distributed line instantiation with dependency-tracking derivatives.
 */

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>

#include "LineDistributedImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::allocate()
    {
      return ComponentT::allocate(*this);
    }

    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::evaluateOutputs()
    {
      return ComponentT::evaluateOutputs(*this);
    }

    template class LineDistributed<double, size_t>;
  } // namespace EMT
} // namespace GridKit
