/**
 * @file PropagationDependencyTracking.cpp
 * @brief EMT propagation instantiation with dependency-tracking derivatives.
 */

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>

#include "PropagationImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    template class Propagation<double, size_t>;
  } // namespace EMT
} // namespace GridKit
