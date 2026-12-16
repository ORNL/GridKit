#include "CompressorImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::evaluateJacobian()
  {
    return 0;
  }

  template class Compressor<double, long int>;
  template class Compressor<double, size_t>;
} // namespace GridKit::Gas
