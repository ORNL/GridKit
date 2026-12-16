#include "InjectionImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Injection<DependencyTracking::Variable, long int>;
  template class Injection<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
