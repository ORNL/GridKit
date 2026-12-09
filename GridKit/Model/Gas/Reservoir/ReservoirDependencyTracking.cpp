#include "ReservoirImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Reservoir<DependencyTracking::Variable, long int>;
  template class Reservoir<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
