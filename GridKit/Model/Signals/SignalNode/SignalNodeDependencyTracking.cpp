/**
 * @file SignalNodeDependencyTracking.cpp
 */

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "SignalNode.hpp"

namespace GridKit
{
  namespace Signals
  {
    // Available template instantiations
    template class SignalNode<DependencyTracking::Variable, size_t>;
    template class SignalNode<DependencyTracking::Variable, long>;

  } // namespace Signals
} // namespace GridKit
