/**
 * @file GastPtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT GASTPTI turbine governor.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/GastPti/GastPti.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    GastPti<scalar_type, index_type>::GastPti(const ModelDataT& data)
      : equations_(data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[ModelDataT::SignalInputs::speed]   = {EquationsT::OMEGA, 1};
      this->inputs_[ModelDataT::SignalInputs::pref]    = {EquationsT::PREF, 1};
      this->outputs_[ModelDataT::SignalOutputs::pmech] = {EquationsT::PMECH, 1};

      if (!data.initial_values.empty())
      {
        using InitialValueT                = typename ModelDataT::InitialValues;
        initial_inputs_[EquationsT::OMEGA] = requireInitialReal(data, InitialValueT::speed);
        initial_inputs_[EquationsT::PREF]  = requireInitialReal(data, InitialValueT::pref);
        pmech_                             = requireInitialReal(data, InitialValueT::pmech);
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    GastPti<scalar_type, index_type>::~GastPti() = default;

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks GastPti<scalar_type, index_type>::verify() const
    {
      auto checks = equations_.verify();
      checks.check(this->getPorts().out[ModelDataT::SignalOutputs::pmech].connected(), "pmech output signal must be assigned");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int GastPti<scalar_type, index_type>::initialize()
    {
      if (!pmech_)
      {
        Log::error() << "GastPti: missing initial values\n";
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

      const int status = equations_.initialize(this->y_.getData(), initial_inputs_.data(), *pmech_, this->va_system_base_);
      this->y_.setDataUpdated();
      return status;
    }

    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int GastPti<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      return equations_.evaluateInternalResidual(y, yp, w, f, this->va_system_base_);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* GastPti<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void GastPti<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::pmech, [this]
                    { return this->y_.getData()[EquationsT::PMECH]; });
      monitor_->set(VariableT::xvalve, [this]
                    { return this->y_.getData()[EquationsT::XVALVE]; });
      monitor_->set(VariableT::xflow, [this]
                    { return this->y_.getData()[EquationsT::XFLOW]; });
      monitor_->set(VariableT::xtemp, [this]
                    { return this->y_.getData()[EquationsT::XTEMP]; });
      monitor_->set(VariableT::vload, [this]
                    { return this->y_.getData()[EquationsT::VLOAD]; });
      monitor_->set(VariableT::vtemp, [this]
                    { return this->y_.getData()[EquationsT::VTEMP]; });
    }
  } // namespace EMT
} // namespace GridKit
