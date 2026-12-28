/**
 * @file ControllerTestHelpers.hpp
 * @brief Signal sources and comparisons for EMT controller tests.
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
      std::vector<double>     sum;
      for (const auto input : Utilities::enum_values<typename DataT::SignalInputs>())
      {
        const auto  signal = static_cast<size_t>(input);
        const auto  key    = Utilities::enum_cast<typename DataT::InitialValues>(Utilities::enum_name(input)).value();
        const auto& value  = controller.initial_values.at(key);

        auto& load                                      = loads.emplace_back(makeLoadData(std::to_string(signal).c_str(), makeImpedance(0.0, 1.0, value.values.size()), value));
        load.signal_outputs[EMT::LoadZSignalOutputs::i] = signal;
        controller.signal_inputs[input]                 = signal;
        if (value.values.size() == 1)
        {
          load.buses[EMT::LoadZBuses::bus].phases = {1};
        }
        sum.resize(std::max(sum.size(), value.values.size()));
        for (size_t j = 0; j < value.values.size(); ++j)
        {
          sum[j] -= value.values[j][0];
        }
      }
      loads.push_back(makeLoadData("sum", makeImpedance(0.0, 1.0, sum.size()), constant(sum)));
      auto data = makeSystemData(constant(std::vector<double>(sum.size(), 0.0)), loads);
      data.device.push_back(EMT::deviceData(model_type::MANIFEST, controller));
      return data;
    }

    /// Resistance between a DC rail and ground, drawing current i at voltage v.
    inline auto makeRailLoad(const char* id, size_t bus_id, double v, double i)
    {
      auto load                               = makeLoadData(id, makeImpedance(v / i), constant({-i}));
      load.buses[EMT::LoadZBuses::bus].number = bus_id;
      return EMT::deviceData(EMT::LOADZ_MANIFEST, load);
    }

    /// The input vector lists terminal voltages in bus order, then the signals in port order.
    inline std::vector<double> evaluateController(SystemT& system, const std::string& label, const std::vector<double>& inputs, const std::vector<double>& y, const std::vector<double>& yp, size_t terminals = 0)
    {
      auto& controller = *system.getComponent(label);
      if (inputs.size() != controller.inputSize() || y.size() != controller.size() || yp.size() > y.size())
      {
        throw std::invalid_argument("Invalid controller state size");
      }
      system.y().setToZero();
      system.yp().setToZero();
      std::span<const double> values(inputs);
      const auto              supply = [&values](VectorT& target)
      {
        if (target.getSize() > values.size())
        {
          throw std::invalid_argument("Invalid input width");
        }
        std::ranges::copy(values.first(target.getSize()), target.getData());
        target.setDataUpdated();
        values = values.subspan(target.getSize());
      };
      for (size_t bus = 0; bus < terminals; ++bus)
      {
        supply(system.getBus(2 + bus)->y());
      }
      for (size_t signal = 0; !values.empty(); ++signal)
      {
        supply(system.getComponent("LoadZ_" + std::to_string(signal))->y());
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
