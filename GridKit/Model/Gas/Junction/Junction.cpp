#include "JunctionImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::evaluateJacobian()
  {
    return 0;
  }

  template class Junction<double, long int>;
  template class Junction<double, size_t>;
} // namespace GridKit::Gas
