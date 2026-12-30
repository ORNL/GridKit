/**
 * @file IeeestImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT IEEEST stabilizer.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Ieeest/Ieeest.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Ieeest<scalar_type, index_type>::Ieeest(const ModelDataT& data)
      : equations_(data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[ModelDataT::SignalInputs::input]    = {EquationsT::U, 1};
      this->outputs_[ModelDataT::SignalOutputs::output] = {EquationsT::VSS, 1};

      if (!data.initial_values.empty())
      {
        using InitialValueT            = typename ModelDataT::InitialValues;
        initial_inputs_[EquationsT::U] = requireInitialReal(data, InitialValueT::input);
        output_                        = requireInitialReal(data, InitialValueT::output);
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Ieeest<scalar_type, index_type>::~Ieeest() = default;

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ieeest<scalar_type, index_type>::verify() const
    {
      auto checks = equations_.verify();
      checks.check(this->getPorts().in[ModelDataT::SignalInputs::input].connected(), "input signal must be assigned");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Ieeest<scalar_type, index_type>::initialize()
    {
      if (!output_)
      {
        Log::error() << "Ieeest: missing initial values\n";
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

      const int status = equations_.initialize(this->y_.getData(), initial_inputs_.data(), *output_);
      this->y_.setDataUpdated();
      return status;
    }

    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Ieeest<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      return equations_.evaluateInternalResidual(y, yp, w, f);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ieeest<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Ieeest<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::vss, [this]
                    { return this->y_.getData()[EquationsT::VSS]; });
    }
  } // namespace EMT
} // namespace GridKit
