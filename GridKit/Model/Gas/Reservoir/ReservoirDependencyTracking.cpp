#include "ReservoirImpl.hpp"

namespace GridKit::Gas
{
  template class Reservoir<DependencyTracking::Variable, long int>;
  template class Reservoir<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
