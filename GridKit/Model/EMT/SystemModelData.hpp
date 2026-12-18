/**
 * @file SystemModelData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Data of an EMT system.
 */

#pragma once

#include <cstddef>
#include <filesystem>
#include <istream>
#include <map>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Bus or device of a case
    template <typename real_type, typename index_type>
    struct DeviceData
    {
      std::string                                    device_class;
      std::string                                    id;
      nlohmann::json                                 params;
      std::map<std::string, std::string>             buses;   ///< Number of each bus
      std::map<std::string, std::string>             inputs;  ///< What each input reads: a bus, or `owner.name`
      std::map<std::string, std::string>             outputs; ///< Bus whose current balance each output is added to
      std::vector<std::string>                       mon;     ///< Variables and outputs, with those of a submodel as `symbol.name`
      std::map<std::string, InitialValue<real_type>> initial_values;
    };

    template <typename real_type = double, typename index_type = size_t>
    struct SystemModelData
    {
      using RealT           = real_type;
      using IdxT            = index_type;
      using MonitorSinkSpec = Model::VariableMonitorBase::SinkSpec;

      RealT freq_base{ZERO<RealT>}; ///< System frequency base [Hz]
      RealT va_base{ZERO<RealT>};   ///< System power base [VA]

      std::vector<DeviceData<RealT, IdxT>> buses; ///< Each with its number as id
      std::vector<DeviceData<RealT, IdxT>> devices;

      bool                         has_state{false};
      std::vector<MonitorSinkSpec> monitor_sink;
    };

    /// @throw nlohmann::json::exception for a missing or mistyped value
    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream);
    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& file);

    void applyState(const std::filesystem::path& file, SystemModelData<double, size_t>& data);
  } // namespace EMT
} // namespace GridKit
