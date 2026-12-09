#include "InjectionImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Injection<ScalarT, IdxT>::evaluateJacobian()
  {
    return 0;
  }

  template class Injection<double, long int>;
  template class Injection<double, size_t>;
} // namespace GridKit::Gas
