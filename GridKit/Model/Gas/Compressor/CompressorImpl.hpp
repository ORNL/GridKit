#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Compressor.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  Compressor<ScalarT, IdxT>::Compressor(const ModelDataT& data)
    : Base(1, Model::InitialValueReader(data, "Compressor").readReal(CompressorInitialValues::alpha).value_or(0)), monitor_(std::make_unique<MonitorT>(data))
  {
    monitor_->set(CompressorMonitorableVariables::p, [this]
                  { return this->pressure(); });
    monitor_->set(CompressorMonitorableVariables::m, [this]
                  { return this->storage(this->pressure()) * this->pressureRate() - this->netFlow(); });
  }

  template <typename ScalarT, typename IdxT>
  auto Compressor<ScalarT, IdxT>::suction() const -> NodeT*
  {
    const auto& port = node_ports_[CompressorNodes::node];
    return port.connected() ? port.operator->() : nullptr;
  }

  template <typename ScalarT, typename IdxT>
  int Compressor<ScalarT, IdxT>::allocate()
  {
    Base::allocate();
    auto& output = ports_.out[CompressorSignalOutputs::p];
    if (output)
    {
      output.link(this->y_.getData(), &this->getVariableIndex(0));
    }
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  Model::ConfigurationChecks Compressor<ScalarT, IdxT>::verify() const
  {
    Model::ConfigurationChecks checks("Compressor");
    checks.check(this->ratio_ > 0, "alpha must be positive");
    node_ports_.verify(checks);
    checks.check(this->terminalCount() == 1, "exactly one discharge terminal is required");
    return checks;
  }

  template <typename ScalarT, typename IdxT>
  int Compressor<ScalarT, IdxT>::initialize()
  {
    this->y_.getData()[0]  = this->ratio_ * suction()->pressure();
    this->yp_.getData()[0] = 0.0;
    return this->finishInitialization();
  }

  template <typename ScalarT, typename IdxT>
  int Compressor<ScalarT, IdxT>::tagDifferentiable()
  {
    this->tag_.assign(static_cast<std::size_t>(this->size_), false);
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Compressor<ScalarT, IdxT>::evaluateResidual()
  {
    this->f_.getData()[0] = -this->pressure() + this->ratio_ * suction()->pressure();
    this->f_.setDataUpdated();
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  const Model::VariableMonitorBase* Compressor<ScalarT, IdxT>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename ScalarT, typename IdxT>
  Compressor<ScalarT, IdxT>::~Compressor() = default;
} // namespace GridKit::Gas
