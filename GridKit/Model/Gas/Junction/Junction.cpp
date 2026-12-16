#include "JunctionImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::evaluateJacobian()
  {
    return 0;
  }

  template class Junction<double, long int>;
  template class Junction<double, size_t>;
} // namespace GridKit::Gas
