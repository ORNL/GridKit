/**
 * @file Ieeeg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT IEEEG1 turbine governor.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Ieeeg1/Ieeeg1.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Ieeeg1<scalar_type, index_type>::Ieeeg1(const ModelDataT& data)
      : equations_(data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[ModelDataT::SignalInputs::speed]      = {EquationsT::OMEGA, 1};
      this->inputs_[ModelDataT::SignalInputs::pref]       = {EquationsT::PREF, 1};
      this->inputs_[ModelDataT::SignalInputs::paux]       = {EquationsT::PAUX, 1};
      this->outputs_[ModelDataT::SignalOutputs::pmech_hp] = {EquationsT::PMECH_HP, 1};
      this->outputs_[ModelDataT::SignalOutputs::pmech_lp] = {EquationsT::PMECH_LP, 1};

      if (!data.initial_values.empty())
      {
        using InitialValueT                = typename ModelDataT::InitialValues;
        initial_inputs_[EquationsT::OMEGA] = requireInitialReal(data, InitialValueT::speed);
        initial_inputs_[EquationsT::PREF]  = requireInitialReal(data, InitialValueT::pref);
        initial_inputs_[EquationsT::PAUX]  = requireInitialReal(data, InitialValueT::paux);
        pmech_hp_                          = requireInitialReal(data, InitialValueT::pmech_hp);
        pmech_lp_                          = requireInitialReal(data, InitialValueT::pmech_lp);
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Ieeeg1<scalar_type, index_type>::~Ieeeg1() = default;

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ieeeg1<scalar_type, index_type>::verify() const
    {
      auto checks = equations_.verify();
      checks.check(this->getPorts().out[ModelDataT::SignalOutputs::pmech_hp].connected(), "pmech_hp output signal must be assigned");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Ieeeg1<scalar_type, index_type>::initialize()
    {
      if (!pmech_hp_)
      {
        Log::error() << "Ieeeg1: missing initial values\n";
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

      const int status = equations_.initialize(this->y_.getData(), initial_inputs_.data(), *pmech_hp_, pmech_lp_, this->va_system_base_);
      this->y_.setDataUpdated();
      return status;
    }

    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Ieeeg1<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      return equations_.evaluateInternalResidual(y, yp, w, f, this->va_system_base_);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ieeeg1<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Ieeeg1<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::pmech_hp, [this]
                    { return this->y_.getData()[EquationsT::PMECH_HP]; });
      monitor_->set(VariableT::pmech_lp, [this]
                    { return this->y_.getData()[EquationsT::PMECH_LP]; });
      monitor_->set(VariableT::pgv, [this]
                    { return this->y_.getData()[EquationsT::PGV]; });
      monitor_->set(VariableT::leadlag, [this]
                    { return this->y_.getData()[EquationsT::XLL]; });
      monitor_->set(VariableT::bowl, [this]
                    { return this->y_.getData()[EquationsT::X4]; });
      monitor_->set(VariableT::reheater, [this]
                    { return this->y_.getData()[EquationsT::X5]; });
      monitor_->set(VariableT::crossover, [this]
                    { return this->y_.getData()[EquationsT::X6]; });
      monitor_->set(VariableT::double_reheat, [this]
                    { return this->y_.getData()[EquationsT::X7]; });
    }
  } // namespace EMT
} // namespace GridKit
