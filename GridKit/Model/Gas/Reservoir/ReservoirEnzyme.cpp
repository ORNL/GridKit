#include "ReservoirImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->constructCoo();
  }

  template class Reservoir<double, long int>;
  template class Reservoir<double, size_t>;
} // namespace GridKit::Gas
