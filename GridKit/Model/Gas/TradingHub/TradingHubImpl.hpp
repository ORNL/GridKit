#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "TradingHub.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  TradingHub<ScalarT, IdxT>::TradingHub(const ModelDataT& data)
    : p_(Model::InitialValueReader(data, "TradingHub").readReal(TradingHubInitialValues::p).value_or(0)), monitor_(std::make_unique<MonitorT>(data))
  {
    monitor_->set(TradingHubMonitorableVariables::p, [this]
                  { return this->pressure(); });
  }

  template <typename ScalarT, typename IdxT>
  int TradingHub<ScalarT, IdxT>::allocate()
  {
    Base::allocate();
    auto& output = ports_.out[TradingHubSignalOutputs::p];
    if (output)
    {
      output.link(this->y_.getData(), &this->getVariableIndex(0));
    }
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  Model::ConfigurationChecks TradingHub<ScalarT, IdxT>::verify() const
  {
    Model::ConfigurationChecks checks("TradingHub");
    checks.check(p_ > 0, "initial pressure must be positive");
    this->verifyStorage(checks);
    return checks;
  }

  template <typename ScalarT, typename IdxT>
  int TradingHub<ScalarT, IdxT>::initialize()
  {
    this->y_.getData()[0]  = p_;
    this->yp_.getData()[0] = 0.0;
    return this->finishInitialization();
  }

  template <typename ScalarT, typename IdxT>
  int TradingHub<ScalarT, IdxT>::tagDifferentiable()
  {
    this->tag_.assign(static_cast<std::size_t>(this->size_), true);
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int TradingHub<ScalarT, IdxT>::evaluateResidual()
  {
    this->f_.getData()[0] = this->massBalance(this->yp_.getData()[0]);
    this->f_.setDataUpdated();
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  const Model::VariableMonitorBase* TradingHub<ScalarT, IdxT>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename ScalarT, typename IdxT>
  TradingHub<ScalarT, IdxT>::~TradingHub() = default;
} // namespace GridKit::Gas
