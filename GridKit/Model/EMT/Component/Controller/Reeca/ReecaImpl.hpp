/**
 * @file ReecaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT REECA electrical controller.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Reeca/Reeca.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Reeca<scalar_type, index_type>::Reeca(const ModelDataT& data)
      : equations_(data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[ModelDataT::SignalInputs::vt]      = {EquationsT::VT, 1};
      this->inputs_[ModelDataT::SignalInputs::pe]      = {EquationsT::PE, 1};
      this->inputs_[ModelDataT::SignalInputs::qgen]    = {EquationsT::QGEN, 1};
      this->inputs_[ModelDataT::SignalInputs::qext]    = {EquationsT::QEXT, 1};
      this->inputs_[ModelDataT::SignalInputs::pfaref]  = {EquationsT::PFAREF, 1};
      this->inputs_[ModelDataT::SignalInputs::pref]    = {EquationsT::PREF, 1};
      this->inputs_[ModelDataT::SignalInputs::speed]   = {EquationsT::OMEGA, 1};
      this->outputs_[ModelDataT::SignalOutputs::iqcmd] = {EquationsT::IQCMD, 1};
      this->outputs_[ModelDataT::SignalOutputs::ipcmd] = {EquationsT::IPCMD, 1};

      if (!data.initial_values.empty())
      {
        using InitialValueT                 = typename ModelDataT::InitialValues;
        initial_inputs_[EquationsT::VT]     = requireInitialReal(data, InitialValueT::vt);
        initial_inputs_[EquationsT::PE]     = requireInitialReal(data, InitialValueT::pe);
        initial_inputs_[EquationsT::QGEN]   = requireInitialReal(data, InitialValueT::qgen);
        initial_inputs_[EquationsT::QEXT]   = requireInitialReal(data, InitialValueT::qext);
        initial_inputs_[EquationsT::PFAREF] = requireInitialReal(data, InitialValueT::pfaref);
        initial_inputs_[EquationsT::PREF]   = requireInitialReal(data, InitialValueT::pref);
        initial_inputs_[EquationsT::OMEGA]  = requireInitialReal(data, InitialValueT::speed);
        iqcmd_                              = requireInitialReal(data, InitialValueT::iqcmd);
        ipcmd_                              = requireInitialReal(data, InitialValueT::ipcmd);
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Reeca<scalar_type, index_type>::~Reeca() = default;

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Reeca<scalar_type, index_type>::verify() const
    {
      auto checks = equations_.verify();
      checks.check(this->getPorts().in[ModelDataT::SignalInputs::vt].connected(), "vt input signal must be assigned");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Reeca<scalar_type, index_type>::initialize()
    {
      if (!iqcmd_)
      {
        Log::error() << "Reeca: missing initial values\n";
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

      const int status = equations_.initialize(this->y_.getData(), initial_inputs_.data(), *iqcmd_, ipcmd_, this->va_system_base_);
      this->y_.setDataUpdated();
      return status;
    }

    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Reeca<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      return equations_.evaluateInternalResidual(y, yp, w, f, this->va_system_base_);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Reeca<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Reeca<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::iqcmd, [this]
                    { return this->y_.getData()[EquationsT::IQCMD]; });
      monitor_->set(VariableT::ipcmd, [this]
                    { return this->y_.getData()[EquationsT::IPCMD]; });
      monitor_->set(VariableT::vmeas, [this]
                    { return this->y_.getData()[EquationsT::VMEAS]; });
      monitor_->set(VariableT::pmeas, [this]
                    { return this->y_.getData()[EquationsT::PMEAS]; });
    }
  } // namespace EMT
} // namespace GridKit
