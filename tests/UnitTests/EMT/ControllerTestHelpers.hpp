/**
 * @file ControllerTestHelpers.hpp
 * @brief Scalar signal sources and comparisons for EMT controller tests.
 */

#pragma once

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    /// Each inductor supplies a constant current signal at zero bus voltage.
    template <typename model_type>
    SystemDataT makeControllerSystem(typename model_type::ModelDataT controller)
    {
      using DataT = typename model_type::ModelDataT;

      std::vector<LoadZDataT> loads;
      double                  sum = 0.0;
      for (const auto input : Utilities::enum_values<typename DataT::SignalInputs>())
      {
        const auto  signal = static_cast<size_t>(input);
        const auto  key    = Utilities::enum_cast<typename DataT::InitialValues>(Utilities::enum_name(input)).value();
        const auto& value  = controller.initial_values.at(key);

        auto& load                                       = loads.emplace_back(makeLoadData(std::to_string(signal).c_str(), makeImpedance(0.0, 1.0), value));
        load.signal_outputs[EMT::LoadZSignalOutputs::i]  = signal;
        controller.signal_inputs[input]                  = signal;
        sum                                             += value.values[0][0];
      }
      loads.push_back(makeLoadData("sum", makeImpedance(0.0, 1.0), constant({-sum})));
      auto data = makeSystemData(constant({0.0}), loads);
      data.device.push_back(EMT::deviceData(model_type::MANIFEST, controller));
      return data;
    }

    /// Evaluate a controller through the system's connected inputs.
    inline std::vector<double> evaluateController(SystemT& system, const std::string& label, const std::vector<double>& inputs, const std::vector<double>& y, const std::vector<double>& yp)
    {
      auto& controller = *system.getComponent(label);
      if (inputs.size() != controller.inputSize() || y.size() != controller.size() || yp.size() > y.size())
      {
        throw std::invalid_argument("Invalid controller state size");
      }
      system.y().setToZero();
      system.yp().setToZero();
      for (size_t i = 0; i < inputs.size(); ++i)
      {
        system.getComponent("LoadZ_" + std::to_string(i))->y().setToConst(inputs[i]);
      }
      assign(controller.y(), y);
      assign(controller.yp(), yp);
      if (system.evaluateResidual() != 0)
      {
        throw std::runtime_error("Controller residual evaluation failed");
      }
      const auto* f = controller.getResidual().getData();
      return {f, f + controller.size()};
    }

    /// Differential tags in the controller's local variable order.
    inline std::vector<bool> controllerTags(const SystemT& system, const std::string& label)
    {
      auto&             controller = *system.getComponent(label);
      std::vector<bool> tags(controller.size());
      for (size_t i = 0; i < tags.size(); ++i)
      {
        tags[i] = system.tag()[controller.getVariableIndex(i)];
      }
      return tags;
    }
  } // namespace Testing
} // namespace GridKit
