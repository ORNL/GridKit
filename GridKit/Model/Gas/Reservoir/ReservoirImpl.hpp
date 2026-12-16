#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Reservoir.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  Reservoir<ScalarT, IdxT>::Reservoir(const ModelDataT& data)
    : Base(0), p_(Model::InitialValueReader(data, "Reservoir").readReal(ReservoirInitialValues::p).value_or(0)), monitor_(std::make_unique<MonitorT>(data))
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
      output.link(&p_, &p_index_);
    }
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  Model::ConfigurationChecks Reservoir<ScalarT, IdxT>::verify() const
  {
    Model::ConfigurationChecks checks("Reservoir");
    checks.check(p_ > 0, "pressure must be positive");
    return checks;
  }

  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::initialize()
  {
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::tagDifferentiable()
  {
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Reservoir<ScalarT, IdxT>::evaluateResidual()
  {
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
