#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Reservoir.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  Reservoir<ScalarT, IdxT>::Reservoir(const ModelDataT& data)
    : p_(Model::InitialValueReader(data, "Reservoir").readReal(ReservoirInitialValues::p).value_or(0)), monitor_(std::make_unique<MonitorT>(data))
  {
    monitor_->set(ReservoirMonitorableVariables::p, [this]
                  { return this->pressure(); });
    monitor_->set(ReservoirMonitorableVariables::m, [this]
                  { return -this->netFlow(); });
  }

  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::allocate()
  {
    Base::allocate();
    auto& output = ports_.out[ReservoirSignalOutputs::p];
    if (output)
    {
      output.link(this->y_.getData(), &this->getVariableIndex(0));
    }
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  Model::ConfigurationChecks Reservoir<ScalarT, IdxT>::verify() const
  {
    Model::ConfigurationChecks checks("Reservoir");
    checks.check(p_ > 0, "initial pressure must be positive");
    return checks;
  }

  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::initialize()
  {
    this->y_.getData()[0]  = p_;
    this->yp_.getData()[0] = 0.0;
    return this->finishInitialization();
  }

  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::tagDifferentiable()
  {
    this->tag_.assign(static_cast<std::size_t>(this->size_), true);
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::evaluateResidual()
  {
    this->f_.getData()[0] = -this->yp_.getData()[0];
    this->f_.setDataUpdated();
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  const Model::VariableMonitorBase* Reservoir<ScalarT, IdxT>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename ScalarT, typename IdxT>
  Reservoir<ScalarT, IdxT>::~Reservoir() = default;
} // namespace GridKit::Gas
