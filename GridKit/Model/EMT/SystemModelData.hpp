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
#include <GridKit/Model/EMT/Bus/BusData.hpp>
#include <GridKit/Model/EMT/DeviceData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// A structure containing all of the data needed to reproduce a system model
    template <typename real_type = double, typename index_type = size_t>
    struct SystemModelData
    {
      using RealT       = real_type;
      using IdxT        = index_type;
      using BusDataT    = BusData<RealT, IdxT>;
      using DeviceDataT = DeviceData<RealT, IdxT>;
      using SignalDataT = Signals::SignalConnectorData<RealT, IdxT>;

      RealT freq_base{ZERO<RealT>}; ///< System frequency base in Hz
      RealT va_base{ZERO<RealT>};   ///< System power base in VA

      std::vector<BusDataT>    bus;     ///< Buses in case order
      std::vector<DeviceDataT> device;  ///< Devices in case order
      std::vector<SignalDataT> signals; ///< Optional connector names and IDs

      /// Check the keys used by state files and the sources of connected inputs.
      void checkConnections() const;
    };

    /// Lists of variables by model class and bus number or device ID.
    using MonitorSelection =
        std::map<std::string, std::map<std::string, std::vector<std::string>>>;

    bool applyMonitors(const MonitorSelection& monitors, SystemModelData<>& model);

    /**
     * @brief Generate system model data from a JSON input file
     */
    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream);
    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& file);

    /**
     * @brief Apply a JSON state file to system model data
     */
    void applyState(std::istream& stream, SystemModelData<double, size_t>& data);
    void applyState(const std::filesystem::path& file, SystemModelData<double, size_t>& data);
  } // namespace EMT
} // namespace GridKit
