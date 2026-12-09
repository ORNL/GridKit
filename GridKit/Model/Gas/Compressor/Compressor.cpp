#include "CompressorImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Compressor<ScalarT, IdxT>::evaluateJacobian()
  {
    return 0;
  }

  template class Compressor<double, long int>;
  template class Compressor<double, size_t>;
} // namespace GridKit::Gas
