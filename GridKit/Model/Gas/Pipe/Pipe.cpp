#include "PipeImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::evaluateJacobian()
  {
    return 0;
  }

  template class Pipe<double, long int>;
  template class Pipe<double, size_t>;
} // namespace GridKit::Gas
