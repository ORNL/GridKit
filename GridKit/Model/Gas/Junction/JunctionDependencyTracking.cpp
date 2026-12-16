#include "JunctionImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Junction<DependencyTracking::Variable, long int>;
  template class Junction<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
