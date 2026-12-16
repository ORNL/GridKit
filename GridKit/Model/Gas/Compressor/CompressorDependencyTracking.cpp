#include "CompressorImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class Compressor<DependencyTracking::Variable, long int>;
  template class Compressor<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
