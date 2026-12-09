#include <GridKit/Model/Gas/StencilDerivative.hpp>

#include "InjectionImpl.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  int Injection<ScalarT, IdxT>::evaluateJacobian()
  {
    this->beginJacobian(3);
    const auto x   = inputs();
    const auto row = this->getResidualIndex(0);
    this->addPartial(row, this->getVariableIndex(0), -1);
    if (Preg_ > 0)
    {
      this->addPartial(row, pressure_ports_[InjectionBuses::junction]->getVariableIndex(0), partial<delivery>(this, x, 0));
    }
    const auto column = ports_.in[InjectionSignalInputs::m_inj].signalVariableIndex();
    if (column != INVALID_INDEX<IdxT>)
    {
      this->addPartial(row, column, partial<delivery>(this, x, 1));
    }
    return this->constructCoo();
  }

  template class Injection<double, long int>;
  template class Injection<double, size_t>;
} // namespace GridKit::Gas
