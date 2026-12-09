#include "PipeImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Pipe<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Pipe<DependencyTracking::Variable, long int>;
  template class Pipe<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
