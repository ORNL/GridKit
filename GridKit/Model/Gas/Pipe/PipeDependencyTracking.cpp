#include "PipeImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Pipe<DependencyTracking::Variable, long int>;
  template class Pipe<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
