#include "TradingHubImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int TradingHub<ScalarT, IdxT>::evaluateJacobian()
  {
    return this->massBalanceJacobian();
  }

  template class TradingHub<double, long int>;
  template class TradingHub<double, size_t>;
} // namespace GridKit::Gas
