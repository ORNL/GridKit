/**
 * @file Ggov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT GGOV1 turbine governor.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Ggov1/Ggov1.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Ggov1<scalar_type, index_type>::Ggov1(const ModelDataT& data)
      : equations_(data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[ModelDataT::SignalInputs::speed]   = {EquationsT::OMEGA, 1};
      this->inputs_[ModelDataT::SignalInputs::pelec]   = {EquationsT::PELEC, 1};
      this->inputs_[ModelDataT::SignalInputs::pref]    = {EquationsT::PREF, 1};
      this->inputs_[ModelDataT::SignalInputs::paux]    = {EquationsT::PAUX, 1};
      this->inputs_[ModelDataT::SignalInputs::pmwset]  = {EquationsT::PMWSET, 1};
      this->outputs_[ModelDataT::SignalOutputs::pmech] = {EquationsT::PMECH, 1};

      if (!data.initial_values.empty())
      {
        using InitialValueT                 = typename ModelDataT::InitialValues;
        initial_inputs_[EquationsT::OMEGA]  = requireInitialReal(data, InitialValueT::speed);
        initial_inputs_[EquationsT::PELEC]  = requireInitialReal(data, InitialValueT::pelec);
        initial_inputs_[EquationsT::PREF]   = requireInitialReal(data, InitialValueT::pref);
        initial_inputs_[EquationsT::PAUX]   = requireInitialReal(data, InitialValueT::paux);
        initial_inputs_[EquationsT::PMWSET] = requireInitialReal(data, InitialValueT::pmwset);
        pmech_                              = requireInitialReal(data, InitialValueT::pmech);
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Ggov1<scalar_type, index_type>::~Ggov1() = default;

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ggov1<scalar_type, index_type>::verify() const
    {
      auto checks = equations_.verify();
      checks.check(this->getPorts().out[ModelDataT::SignalOutputs::pmech].connected(), "pmech output signal must be assigned");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Ggov1<scalar_type, index_type>::initialize()
    {
      if (!pmech_)
      {
        Log::error() << "Ggov1: missing initial values\n";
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
    [[gnu::always_inline]] inline int Ggov1<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      return equations_.evaluateInternalResidual(y, yp, w, f, this->va_system_base_);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ggov1<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Ggov1<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::pmech, [this]
                    { return this->y_.getData()[EquationsT::PMECH]; });
      monitor_->set(VariableT::pelec_meas, [this]
                    { return this->y_.getData()[EquationsT::PMEAS]; });
      monitor_->set(VariableT::xd, [this]
                    { return this->y_.getData()[EquationsT::XD]; });
      monitor_->set(VariableT::xi, [this]
                    { return this->y_.getData()[EquationsT::XI]; });
      monitor_->set(VariableT::valve, [this]
                    { return this->y_.getData()[EquationsT::XACT]; });
      monitor_->set(VariableT::turbine_ll, [this]
                    { return this->y_.getData()[EquationsT::XTURB]; });
      monitor_->set(VariableT::load_limiter, [this]
                    { return this->y_.getData()[EquationsT::XLOAD]; });
      monitor_->set(VariableT::load_int, [this]
                    { return this->y_.getData()[EquationsT::XLDINT]; });
      monitor_->set(VariableT::mw_control, [this]
                    { return this->y_.getData()[EquationsT::XMW]; });
      monitor_->set(VariableT::accel_control, [this]
                    { return this->y_.getData()[EquationsT::XACC]; });
      monitor_->set(VariableT::temp_ll, [this]
                    { return this->y_.getData()[EquationsT::XTEMP]; });
      monitor_->set(VariableT::fsrn, [this]
                    { return this->y_.getData()[EquationsT::FSRN]; });
      monitor_->set(VariableT::fsrt, [this]
                    { return this->y_.getData()[EquationsT::FSRT]; });
      monitor_->set(VariableT::fsr, [this]
                    { return this->y_.getData()[EquationsT::FSR]; });
    }
  } // namespace EMT
} // namespace GridKit
