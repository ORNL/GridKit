#include "CompressorImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Compressor<ScalarT, IdxT>::evaluateJacobian()
  {
    this->beginJacobian(2);
    const auto row = this->getResidualIndex(0);
    this->addPartial(row, this->getVariableIndex(0), -1);
    this->addPartial(row, suction()->getVariableIndex(0), this->ratio_);
    return this->constructCoo();
  }

  template class Compressor<double, long int>;
  template class Compressor<double, size_t>;
} // namespace GridKit::Gas
