#include "JunctionImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Junction<DependencyTracking::Variable, long int>;
  template class Junction<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
