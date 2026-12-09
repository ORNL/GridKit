#include "InjectionImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Injection<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Injection<DependencyTracking::Variable, long int>;
  template class Injection<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
