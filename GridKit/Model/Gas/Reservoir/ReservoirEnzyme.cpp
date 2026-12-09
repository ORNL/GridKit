#include "ReservoirImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::evaluateJacobian()
  {
    this->beginJacobian(1);
    this->addPartial(this->getResidualIndex(0), this->getVariableIndex(0), -this->alpha_);
    return this->constructCoo();
  }

  template class Reservoir<double, long int>;
  template class Reservoir<double, size_t>;
} // namespace GridKit::Gas
