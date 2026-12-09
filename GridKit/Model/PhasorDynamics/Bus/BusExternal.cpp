#include "BusExternalImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    // Available template instantiations
    template class BusExternal<double, long int>;
    template class BusExternal<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
