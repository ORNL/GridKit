#include <GridKit/Model/Gas/StencilDerivative.hpp>

#include "PipeImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Pipe<ScalarT, IdxT>::evaluateJacobian()
  {
    this->beginJacobian(3 * this->size_);
    for (IdxT j = 1; j < segments_; ++j)
    {
      const auto x   = nodeInputs(j);
      const auto row = this->getResidualIndex(j - 1);
      this->addPartial(row, pressureIndex(j), partial<continuity>(this, x, 0) - this->alpha_);
      this->addPartial(row, this->getVariableIndex(flowSlot(j - 1)), partial<continuity>(this, x, 1));
      this->addPartial(row, this->getVariableIndex(flowSlot(j)), partial<continuity>(this, x, 2));
    }
    for (IdxT k = 0; k < segments_; ++k)
    {
      const auto x   = segmentInputs(k);
      const auto row = this->getResidualIndex(flowSlot(k));
      this->addPartial(row, pressureIndex(k), partial<momentum>(this, x, 0));
      this->addPartial(row, pressureIndex(k + 1), partial<momentum>(this, x, 1));
      this->addPartial(row, this->getVariableIndex(flowSlot(k)), partial<momentum>(this, x, 2) - this->alpha_);
    }
    return this->constructCoo();
  }

  template class Pipe<double, long int>;
  template class Pipe<double, size_t>;
} // namespace GridKit::Gas
