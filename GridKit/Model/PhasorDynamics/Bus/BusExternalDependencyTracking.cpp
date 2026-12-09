#include "BusExternalImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    // Available template instantiations
    template class BusExternal<DependencyTracking::Variable, long int>;
    template class BusExternal<DependencyTracking::Variable, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
