#include "JunctionImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::evaluateJacobian()
  {
    this->beginJacobian(1 + static_cast<IdxT>(this->flows_.size()));
    const auto row = this->getResidualIndex(0);
    this->addPartial(row, this->getVariableIndex(0), -this->slope_ * this->yp_.getData()[0] - this->alpha_ * this->storage(this->pressure()));
    for (const auto& terminal : this->flows_)
    {
      this->addPartial(row, terminal.owner->getVariableIndex(terminal.slot), terminal.sign);
    }
    return this->constructCoo();
  }

  template class Junction<double, long int>;
  template class Junction<double, size_t>;
} // namespace GridKit::Gas
