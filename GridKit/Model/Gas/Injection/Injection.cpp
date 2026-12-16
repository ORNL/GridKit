#include "InjectionImpl.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::evaluateJacobian()
  {
    return 0;
  }

  template class Injection<double, long int>;
  template class Injection<double, size_t>;
} // namespace GridKit::Gas
