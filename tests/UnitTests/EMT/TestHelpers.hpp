/**
 * @file TestHelpers.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Model data and comparisons for the EMT tests.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <numbers>
#include <random>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Testing/Tokenizer.hpp>
#include <GridKit/Utilities/EnumMap.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using SystemT       = EMT::SystemModel<double, size_t>;
    using SystemDataT   = EMT::SystemModelData<double, size_t>;
    using LoadZDataT    = EMT::LoadZData<double, size_t>;
    using VectorFitData = EMT::VectorFitData<double, size_t>;
    using InitialValue  = EMT::InitialValue<double>;
    using VectorT       = LinearAlgebra::Vector<double, size_t>;

    /// Constant initial value
    inline InitialValue constant(const std::vector<double>& entries)
    {
      InitialValue result;
      for (const double entry : entries)
      {
        result.values.push_back({entry, 0.0});
      }
      return result;
    }

    /// Balanced phasors of phases a, b and c, of which the first is `re + j im`
    inline InitialValue balanced(double omega, double re, double im)
    {
      constexpr double C = -0.5;
      constexpr double S = 0.5 * std::numbers::sqrt3;
      return {.omega  = omega,
              .values = {{re, im},
                         {C * re + S * im, C * im - S * re},
                         {C * re - S * im, C * im + S * re}}};
    }

    /// Impedance `D + E s` of each phase
    inline VectorFitData makeImpedance(double D, double E = 0.0, size_t num_phases = 1)
    {
      VectorFitData data;
      data.D.assign(num_phases, std::vector<double>(num_phases, 0.0));
      data.E = data.D;
      for (size_t phase = 0; phase < num_phases; ++phase)
      {
        data.D[phase][phase] = D;
        data.E[phase][phase] = E;
      }
      return data;
    }

    /// Impedance `residue / (s - pole)` of one phase
    inline VectorFitData makePoleImpedance(double residue, double pole)
    {
      VectorFitData data;
      data.poles    = {{pole, 0.0}};
      data.residues = {{{{residue, 0.0}}}};
      return data;
    }

    /// Load at bus 1 with impedance `Z` and one phase per entry of the current `i`
    inline LoadZDataT makeLoadData(const char* id, const VectorFitData& Z, const InitialValue& i)
    {
      LoadZDataT data;
      data.device_class          = "LoadZ";
      data.disambiguation_string = id;
      data.parameters            = {{EMT::LoadZParameters::num_phases, i.values.size()},
                                    {EMT::LoadZParameters::Z, Z}};
      data.buses                 = {{EMT::LoadZBuses::bus, {1, {}}}};
      data.initial_values        = {{EMT::LoadZInitialValues::i, i}};
      return data;
    }

    /// Bus with one phase per entry of the voltage `v`
    inline SystemDataT::BusDataT makeBusData(size_t bus_id, const InitialValue& v)
    {
      SystemDataT::BusDataT data;
      data.device_class          = "Bus";
      data.disambiguation_string = std::to_string(bus_id);
      data.bus_id                = bus_id;
      data.parameters            = {{EMT::BusParameters::num_phases, v.values.size()},
                                    {EMT::BusParameters::base_voltage_kv, 1.0}};
      data.initial_values        = {{EMT::BusInitialValues::v, v}};
      return data;
    }

    /// Bus 1 with the voltage `v`, and the given loads
    inline SystemDataT makeSystemData(const InitialValue& v, const std::vector<LoadZDataT>& loads = {})
    {
      SystemDataT data;
      data.freq_base = 60.0;
      data.va_base   = 1.0e6;
      data.bus       = {makeBusData(1, v)};
      for (const auto& load : loads)
      {
        data.device.push_back(EMT::deviceData(EMT::LOADZ_MANIFEST, load));
      }
      return data;
    }

    /// Whether the system allocates and its initial values are a consistent state
    inline bool initializes(const SystemDataT& data)
    {
      SystemT system(data);
      return system.allocate() == 0 && system.initialize() == 0;
    }

    /// Whether the system does not accept the data
    inline bool rejects(const SystemDataT& data)
    {
      return throws([&data]
                    { SystemT(data).allocate(); });
    }

    inline void assign(VectorT& vector, const std::vector<double>& values)
    {
      std::ranges::copy(values, vector.getData());
      vector.setDataUpdated();
    }

    /// Compare entries with their expected values, and print both when they differ.
    inline bool matches(std::string_view label, std::span<const double> actual, const std::vector<double>& expected, double tol = std::numeric_limits<double>::epsilon())
    {
      const bool equal = std::ranges::equal(actual, expected, [tol](double value, double reference)
                                            { return isEqual(value, reference, tol); });
      if (!equal)
      {
        std::ostringstream message;
        message << label << " is";
        for (const double value : actual)
        {
          message << ' ' << value;
        }
        message << ", expected";
        for (const double value : expected)
        {
          message << ' ' << value;
        }
        Utilities::Logger::error() << message.str() << '\n';
      }
      return equal;
    }

    inline bool matches(std::string_view label, const VectorT& actual, const std::vector<double>& expected, double tol = std::numeric_limits<double>::epsilon())
    {
      return matches(label, std::span(actual.getData(), actual.getSize()), expected, tol);
    }

    /// Monitor every monitorable variable of a model.
    template <typename data_type>
    void monitorAll(data_type& data)
    {
      for (const auto variable : Utilities::enum_values<typename data_type::MonitorableVariables>())
      {
        data.monitored_variables.insert(variable);
      }
    }

    /// Check selected monitor columns and one sample in case order.
    inline bool monitorsMatch(const SystemT&             system,
                              double                     time,
                              const std::string&         expected_names,
                              const std::vector<double>& expected_values,
                              double                     tol = std::numeric_limits<double>::epsilon())
    {
      std::ostringstream                       output;
      Model::VariableMonitorController<double> controller(time);
      controller.addMonitor(system.getMonitor());
      controller.addSink({Model::VariableMonitorFormat::CSV}, output);
      controller.start();
      controller.print();

      std::istringstream lines(output.str());
      std::string        names;
      std::string        values;
      std::getline(lines, names);
      std::getline(lines, values);
      return names == expected_names
             && matches("monitors", Tokenizer<double>(values, ',')(), expected_values, tol);
    }

    /// Each output must link to its declared variables in order.
    template <typename model_type>
    bool outputsMatch(
        const typename model_type::ModelDataT&                                               data,
        const std::map<typename model_type::ModelDataT::SignalOutputs, std::vector<size_t>>& expected)
    {
      using OutputT = typename model_type::ModelDataT::SignalOutputs;
      using SignalT = Signals::SignalConnector<double, size_t>;

      Utilities::EnumMap<OutputT, SignalT> signals;
      model_type                           model(data);
      for (const auto key : Utilities::enum_values<OutputT>())
      {
        model.getPorts().out[key].connect(&signals[key]);
      }
      if (model.allocate() != 0 || expected.size() != signals.size())
      {
        return false;
      }
      for (const auto& [key, variables] : expected)
      {
        const auto& signal = signals[key];
        if (!signal.linked() || signal.variableIndices().size() != variables.size())
        {
          return false;
        }
        for (size_t i = 0; i < variables.size(); ++i)
        {
          if (signal.variableIndices()[i] != model.getVariableIndex(variables[i]))
          {
            return false;
          }
        }
      }
      return true;
    }

    /// Rows of dF/dy + alpha dF/dy', each with its values by column
    inline auto evaluateJacobian(SystemT& system, double alpha = 0.5, double time = 0.0)
    {
      system.updateTime(time, alpha);
      if (system.evaluateJacobian() != 0)
      {
        throw std::runtime_error("EMT Jacobian evaluation failed");
      }
      return MapFromCsr(system.getCsrJacobian());
    }

    /// Compare each Jacobian entry with a central difference of the residual at random states.
    inline bool jacobianMatchesResidual(SystemT& system, double step = 1.0e-4, double time = 0.0)
    {
      constexpr size_t STATES    = 20;
      constexpr double TOLERANCE = 1.0e-6;

      std::mt19937                           generator;
      std::uniform_real_distribution<double> distribution(-2.0, 2.0);

      auto*               y    = system.y().getData();
      auto*               yp   = system.yp().getData();
      const auto*         f    = system.getResidual().getData();
      const auto          size = system.size();
      std::vector<double> after(size);

      for (size_t state = 0; state < STATES; ++state)
      {
        std::generate_n(y, size, [&]
                        { return distribution(generator); });
        std::generate_n(yp, size, [&]
                        { return distribution(generator); });

        system.y().setDataUpdated();
        system.yp().setDataUpdated();

        // Vary alpha to check the state and derivative partials independently.
        const double alpha    = state % 2 == 0 ? 0.0 : 0.5;
        auto         jacobian = evaluateJacobian(system, alpha, time);
        for (size_t column = 0; column < size; ++column)
        {
          const double value   = y[column];
          const double rate    = yp[column];
          const auto   perturb = [&](double delta)
          {
            y[column]  = value + delta;
            yp[column] = rate + alpha * delta;
            system.y().setDataUpdated();
            system.yp().setDataUpdated();
            if (system.evaluateResidual() != 0)
            {
              throw std::runtime_error("EMT residual evaluation failed");
            }
          };

          perturb(step);
          std::copy_n(f, size, after.begin());
          perturb(-step);
          y[column]  = value;
          yp[column] = rate;
          system.y().setDataUpdated();
          system.yp().setDataUpdated();
          for (size_t row = 0; row < size; ++row)
          {
            const double expected = (after[row] - f[row]) / (2.0 * step);
            const double actual   = jacobian[row][column];
            if (!std::isfinite(actual) || !std::isfinite(expected)
                || std::abs(actual - expected) > TOLERANCE * (1.0 + std::abs(expected)))
            {
              Utilities::Logger::error() << "Jacobian entry " << row << ", " << column
                                         << " is " << actual << ", expected " << expected << '\n';
              return false;
            }
          }
        }
      }
      return true;
    }
  } // namespace Testing
} // namespace GridKit
