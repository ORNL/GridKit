/**
 * @file SignalConnectorDependencyTracking.cpp
 */

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>

#include "SignalConnector.hpp"

namespace GridKit
{
  namespace Signals
  {
    // Available template instantiations
    template class SignalConnector<DependencyTracking::Variable, size_t>;
    template class SignalConnector<DependencyTracking::Variable, long>;

  } // namespace Signals
} // namespace GridKit
