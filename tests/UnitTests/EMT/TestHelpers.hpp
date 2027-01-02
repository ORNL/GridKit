/**
 * @file TestHelpers.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Model data and comparisons for the EMT tests.
 */

#pragma once

#include <algorithm>
#include <cstddef>
#include <map>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/EMT/StateData.hpp>
#include <GridKit/Model/EMT/SystemModel.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using SystemT       = EMT::SystemModel<double, size_t>;
    using SystemDataT   = EMT::SystemModelData<double, size_t>;
    using StateDataT    = EMT::StateData<double, size_t>;
    using DeviceStateT  = EMT::DeviceState<double>;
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

    /// Impedance `D + E s` of one phase
    inline VectorFitData makeImpedance(double D, double E = 0.0)
    {
      VectorFitData data;
      data.D = {{D}};
      data.E = {{E}};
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

    /// Load at bus 1 with impedance `Z`
    inline LoadZDataT makeLoadData(const char*          id,
                                   const VectorFitData& Z,
                                   size_t               num_phases = 1)
    {
      LoadZDataT data;
      data.device_class          = "LoadZ";
      data.disambiguation_string = id;
      data.parameters            = {{EMT::LoadZParameters::num_phases, num_phases},
                                    {EMT::LoadZParameters::Z, Z}};
      data.buses                 = {{EMT::LoadZBuses::bus, {1, {}}}};
      return data;
    }

    /// Bus 1 and the given loads
    inline SystemDataT makeSystemData(size_t                         num_phases,
                                      const std::vector<LoadZDataT>& loads = {})
    {
      EMT::BusData<double, size_t> bus;
      bus.device_class          = "Bus";
      bus.disambiguation_string = "1";
      bus.bus_id                = 1;
      bus.parameters            = {{EMT::BusParameters::num_phases, num_phases},
                                   {EMT::BusParameters::base_voltage_kv, 1.0}};

      SystemDataT data;
      data.freq_base = 60.0;
      data.va_base   = 1.0e6;
      data.bus       = {bus};
      for (const auto& load : loads)
      {
        data.device.push_back(EMT::deviceData(EMT::LOADZ_MANIFEST, load));
      }
      return data;
    }

    /// State of bus 1 and of each device by ID
    inline StateDataT makeState(const InitialValue&                        v,
                                const std::map<std::string, DeviceStateT>& devices = {})
    {
      return {.buses = {{1, {v}}}, .devices = devices};
    }

    /// Whether the system allocates and its initial values are a consistent state
    inline bool initializes(const SystemDataT& data, const StateDataT& state)
    {
      SystemT system(data);
      system.applyState(state);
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
    inline bool matches(std::string_view label, std::span<const double> actual, const std::vector<double>& expected)
    {
      const bool equal = std::ranges::equal(actual, expected, [](double value, double reference)
                                            { return isEqual(value, reference); });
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

    inline bool matches(std::string_view label, const VectorT& actual, const std::vector<double>& expected)
    {
      return matches(label, std::span(actual.getData(), actual.getSize()), expected);
    }

    /// Rows of dF/dy + alpha dF/dy', each with its values by column
    inline auto evaluateJacobian(SystemT& system, double alpha = 0.5)
    {
      system.updateTime(0.0, alpha);
      if (system.evaluateJacobian() != 0)
      {
        throw std::runtime_error("EMT Jacobian evaluation failed");
      }
      return MapFromCsr(system.getCsrJacobian());
    }
  } // namespace Testing
} // namespace GridKit
