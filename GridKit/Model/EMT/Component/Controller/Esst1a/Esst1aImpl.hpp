/**
 * @file Esst1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT ESST1A exciter.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Esst1a/Esst1a.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Esst1a<scalar_type, index_type>::Esst1a(const ModelDataT& data)
      : equations_(data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[ModelDataT::SignalInputs::ec]    = {EquationsT::EC, 1};
      this->inputs_[ModelDataT::SignalInputs::ifd]   = {EquationsT::IFD, 1};
      this->inputs_[ModelDataT::SignalInputs::vref]  = {EquationsT::VREF, 1};
      this->inputs_[ModelDataT::SignalInputs::vs]    = {EquationsT::VS, 1};
      this->inputs_[ModelDataT::SignalInputs::vuel]  = {EquationsT::VUEL, 1};
      this->inputs_[ModelDataT::SignalInputs::voel]  = {EquationsT::VOEL, 1};
      this->outputs_[ModelDataT::SignalOutputs::efd] = {EquationsT::EFD, 1};

      if (!data.initial_values.empty())
      {
        using InitialValueT               = typename ModelDataT::InitialValues;
        initial_inputs_[EquationsT::EC]   = requireInitialReal(data, InitialValueT::ec);
        initial_inputs_[EquationsT::IFD]  = requireInitialReal(data, InitialValueT::ifd);
        initial_inputs_[EquationsT::VREF] = requireInitialReal(data, InitialValueT::vref);
        initial_inputs_[EquationsT::VS]   = requireInitialReal(data, InitialValueT::vs);
        initial_inputs_[EquationsT::VUEL] = requireInitialReal(data, InitialValueT::vuel);
        initial_inputs_[EquationsT::VOEL] = requireInitialReal(data, InitialValueT::voel);
        efd_                              = requireInitialReal(data, InitialValueT::efd);
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Esst1a<scalar_type, index_type>::~Esst1a() = default;

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Esst1a<scalar_type, index_type>::verify() const
    {
      auto checks = equations_.verify();
      checks.check(this->getPorts().out[ModelDataT::SignalOutputs::efd].connected(), "efd output signal must be assigned");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Esst1a<scalar_type, index_type>::initialize()
    {
      if (!efd_)
      {
        Log::error() << "Esst1a: missing initial values\n";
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

      const int status = equations_.initialize(this->y_.getData(), initial_inputs_.data(), *efd_);
      this->y_.setDataUpdated();
      return status;
    }

    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Esst1a<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      return equations_.evaluateInternalResidual(y, yp, w, f);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Esst1a<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Esst1a<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::efd, [this]
                    { return this->y_.getData()[EquationsT::EFD]; });
      monitor_->set(VariableT::vc, [this]
                    { return this->y_.getData()[EquationsT::VC]; });
      monitor_->set(VariableT::xll, [this]
                    { return this->y_.getData()[EquationsT::XLL]; });
      monitor_->set(VariableT::xll1, [this]
                    { return this->y_.getData()[EquationsT::XLL1]; });
      monitor_->set(VariableT::va, [this]
                    { return this->y_.getData()[EquationsT::VA]; });
      monitor_->set(VariableT::xf, [this]
                    { return this->y_.getData()[EquationsT::XF]; });
      monitor_->set(VariableT::vi, [this]
                    { return this->y_.getData()[EquationsT::VI]; });
      monitor_->set(VariableT::vg, [this]
                    { return this->y_.getData()[EquationsT::VG]; });
    }
  } // namespace EMT
} // namespace GridKit
