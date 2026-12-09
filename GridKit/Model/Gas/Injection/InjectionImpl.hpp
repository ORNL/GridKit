#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Injection.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  Injection<ScalarT, IdxT>::Injection(const ModelDataT& data)
    : Base(1), Preg_(Model::ParameterReader(data, "Injection").readNonNegative(InjectionParameters::Preg).value_or(0)), monitor_(std::make_unique<MonitorT>(data))
  {
    monitor_->set(InjectionMonitorableVariables::m, [this]
                  { return this->y_.getData()[0]; });
  }

  template <typename ScalarT, typename IdxT>
  int Injection<ScalarT, IdxT>::allocate()
  {
    Base::allocate();
    if (pressure_ports_[InjectionBuses::junction].connected())
    {
      pressure_ports_[InjectionBuses::junction]->connectTerminal(*this, 0, 1);
    }
    auto& output = ports_.out[InjectionSignalOutputs::m];
    if (output)
    {
      output.link(this->y_.getData(), &this->getVariableIndex(0));
    }
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  Model::ConfigurationChecks Injection<ScalarT, IdxT>::verify() const
  {
    Model::ConfigurationChecks checks("Injection");
    checks.check(ports_.in[InjectionSignalInputs::m_inj].linked(), "m_inj requires a linked source");
    pressure_ports_.verify(checks);
    return checks;
  }

  template <typename ScalarT, typename IdxT>
  int Injection<ScalarT, IdxT>::initialize()
  {
    this->y_.getData()[0]  = delivery(this, inputs().data());
    this->yp_.getData()[0] = 0.0;
    return this->finishInitialization();
  }

  template <typename ScalarT, typename IdxT>
  int Injection<ScalarT, IdxT>::tagDifferentiable()
  {
    this->tag_.assign(static_cast<std::size_t>(this->size_), false);
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Injection<ScalarT, IdxT>::evaluateResidual()
  {
    this->f_.getData()[0] = -this->y_.getData()[0] + delivery(this, inputs().data());
    this->f_.setDataUpdated();
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  const Model::VariableMonitorBase* Injection<ScalarT, IdxT>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename ScalarT, typename IdxT>
  std::array<ScalarT, 2> Injection<ScalarT, IdxT>::inputs() const
  {
    return {pressure_ports_[InjectionBuses::junction]->pressure(), ports_.in[InjectionSignalInputs::m_inj].readSignal()};
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Injection<ScalarT, IdxT>::delivery(const Injection* model, const ScalarT* x)
  {
    if (model->Preg_ == 0)
    {
      return x[1];
    }
    return Math::min(1.0, x[0] / model->Preg_) * x[1];
  }

  template <typename ScalarT, typename IdxT>
  Injection<ScalarT, IdxT>::~Injection() = default;
} // namespace GridKit::Gas
