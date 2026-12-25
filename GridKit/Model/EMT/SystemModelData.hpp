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

#include <GridKit/Constants.hpp>
#include <GridKit/Model/EMT/ComponentLibrary.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Data of the bus or of any device model
    template <typename RealT, typename IdxT>
    using ModelData = typename ComponentLibrary<RealT, IdxT>::ModelDataT;

    /// Bus or device of a case
    template <typename real_type, typename index_type, typename model_data = ModelData<real_type, index_type>>
    struct DeviceData
    {
      using ModelDataT = model_data;

      std::string                       id;
      ModelDataT                        model; ///< Parameters and initial values of the model
      std::map<std::string, index_type> ports; ///< Bus number at each bus port, and signal number at each signal port
      std::vector<std::string>          mon;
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

    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream);
    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& file);

    void applyState(std::istream& stream, SystemModelData<double, size_t>& data);
    void applyState(const std::filesystem::path& file, SystemModelData<double, size_t>& data);
  } // namespace EMT
} // namespace GridKit
