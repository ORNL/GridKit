#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Junction.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  Junction<ScalarT, IdxT>::Junction(const ModelDataT& data)
    : p_(Model::InitialValueReader(data, "Junction").readReal(JunctionInitialValues::p).value_or(0)), monitor_(std::make_unique<MonitorT>(data))
  {
    monitor_->set(JunctionMonitorableVariables::p, [this]
                  { return this->pressure(); });
  }

  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::allocate()
  {
    Base::allocate();
    auto& output = ports_.out[JunctionSignalOutputs::p];
    if (output)
    {
      output.link(this->y_.getData(), &this->getVariableIndex(0));
    }
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::setWithdrawal(RealT w)
  {
    if (!std::isfinite(w))
    {
      return 1;
    }
    withdrawal_ = w;
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  Model::ConfigurationChecks Junction<ScalarT, IdxT>::verify() const
  {
    Model::ConfigurationChecks checks("Junction");
    checks.check(p_ > 0, "initial pressure must be positive");
    checks.check(std::isfinite(this->constant_) && this->constant_ > 0 && std::isfinite(this->slope_), "invalid connected pipe storage");
    return checks;
  }

  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::initialize()
  {
    this->y_.getData()[0]  = p_;
    this->yp_.getData()[0] = 0.0;
    return this->finishInitialization();
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Junction<ScalarT, IdxT>::pressureRate() const
  {
    return (this->netFlow() - withdrawal_) / this->storage(this->pressure());
  }

  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::initializePressureRate()
  {
    this->yp_.getData()[0] = static_cast<RealT>(pressureRate());
    return this->finishInitialization();
  }

  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::tagDifferentiable()
  {
    this->tag_.assign(static_cast<std::size_t>(this->size_), true);
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Junction<ScalarT, IdxT>::evaluateResidual()
  {
    this->f_.getData()[0] = -this->storage(this->pressure()) * this->yp_.getData()[0] - withdrawal_ + this->netFlow();
    this->f_.setDataUpdated();
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  const Model::VariableMonitorBase* Junction<ScalarT, IdxT>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename ScalarT, typename IdxT>
  Junction<ScalarT, IdxT>::~Junction() = default;
} // namespace GridKit::Gas
