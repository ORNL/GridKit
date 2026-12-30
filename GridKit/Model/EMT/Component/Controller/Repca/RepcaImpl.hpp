/**
 * @file RepcaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT REPCA plant controller.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Repca/Repca.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Repca<scalar_type, index_type>::Repca(const ModelDataT& data)
      : equations_(data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[ModelDataT::SignalInputs::v]       = {EquationsT::V, 1};
      this->inputs_[ModelDataT::SignalInputs::p]       = {EquationsT::P, 1};
      this->inputs_[ModelDataT::SignalInputs::q]       = {EquationsT::Q, 1};
      this->inputs_[ModelDataT::SignalInputs::freq]    = {EquationsT::FREQ, 1};
      this->inputs_[ModelDataT::SignalInputs::vref]    = {EquationsT::VREF, 1};
      this->inputs_[ModelDataT::SignalInputs::pref]    = {EquationsT::PREF, 1};
      this->inputs_[ModelDataT::SignalInputs::qref]    = {EquationsT::QREF, 1};
      this->inputs_[ModelDataT::SignalInputs::freqref] = {EquationsT::FREQREF, 1};
      this->outputs_[ModelDataT::SignalOutputs::qext]  = {EquationsT::QEXT, 1};
      this->outputs_[ModelDataT::SignalOutputs::pext]  = {EquationsT::PEXT, 1};

      if (!data.initial_values.empty())
      {
        using InitialValueT                  = typename ModelDataT::InitialValues;
        initial_inputs_[EquationsT::V]       = requireInitialReal(data, InitialValueT::v);
        initial_inputs_[EquationsT::P]       = requireInitialReal(data, InitialValueT::p);
        initial_inputs_[EquationsT::Q]       = requireInitialReal(data, InitialValueT::q);
        initial_inputs_[EquationsT::FREQ]    = requireInitialReal(data, InitialValueT::freq);
        initial_inputs_[EquationsT::VREF]    = requireInitialReal(data, InitialValueT::vref);
        initial_inputs_[EquationsT::PREF]    = requireInitialReal(data, InitialValueT::pref);
        initial_inputs_[EquationsT::QREF]    = requireInitialReal(data, InitialValueT::qref);
        initial_inputs_[EquationsT::FREQREF] = requireInitialReal(data, InitialValueT::freqref);
        qext_                                = requireInitialReal(data, InitialValueT::qext);
        pext_                                = requireInitialReal(data, InitialValueT::pext);
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Repca<scalar_type, index_type>::~Repca() = default;

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Repca<scalar_type, index_type>::verify() const
    {
      auto checks = equations_.verify();
      checks.check(this->getPorts().in[ModelDataT::SignalInputs::v].connected(), "v input signal must be assigned");
      checks.check(this->getPorts().in[ModelDataT::SignalInputs::p].connected(), "p input signal must be assigned");
      checks.check(this->getPorts().in[ModelDataT::SignalInputs::q].connected(), "q input signal must be assigned");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Repca<scalar_type, index_type>::initialize()
    {
      if (!qext_)
      {
        Log::error() << "Repca: missing initial values\n";
        return -1;
      }

      auto* w = this->w_.getData();
      for (const auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
      {
        if (!this->getPorts().in[key].connected())
        {
          const auto offset = this->inputs_[key].offset;
          w[offset]         = initial_inputs_[offset];
        }
      }
      this->w_.setDataUpdated();
      this->yp_.setToZero();

      const int status = equations_.initialize(this->y_.getData(), initial_inputs_.data(), *qext_, pext_, this->va_system_base_);
      this->y_.setDataUpdated();
      return status;
    }

    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Repca<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      return equations_.evaluateInternalResidual(y, yp, w, f, this->va_system_base_);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Repca<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Repca<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::qext, [this]
                    { return this->y_.getData()[EquationsT::QEXT]; });
      monitor_->set(VariableT::pext, [this]
                    { return this->y_.getData()[EquationsT::PEXT]; });
      monitor_->set(VariableT::vmeas, [this]
                    { return this->y_.getData()[EquationsT::VMEAS]; });
      monitor_->set(VariableT::qmeas, [this]
                    { return this->y_.getData()[EquationsT::QMEAS]; });
      monitor_->set(VariableT::pmeas, [this]
                    { return this->y_.getData()[EquationsT::PMEAS]; });
    }
  } // namespace EMT
} // namespace GridKit
