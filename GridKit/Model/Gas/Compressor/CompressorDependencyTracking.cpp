#include "CompressorImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Compressor<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Compressor<DependencyTracking::Variable, long int>;
  template class Compressor<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
