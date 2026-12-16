#include "TradingHubImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int TradingHub<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->constructCsr();
  }

  template class TradingHub<DependencyTracking::Variable, long int>;
  template class TradingHub<DependencyTracking::Variable, size_t>;
} // namespace GridKit::Gas
