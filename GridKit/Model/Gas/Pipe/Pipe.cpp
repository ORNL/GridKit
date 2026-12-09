#include "PipeImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Pipe<ScalarT, IdxT>::evaluateJacobian()
  {
    return 0;
  }

  template class Pipe<double, long int>;
  template class Pipe<double, size_t>;
} // namespace GridKit::Gas
