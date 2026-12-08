#pragma once

#include <filesystem>
#include <istream>
#include <optional>
#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// A structure containing all of the data needed to reproduce a
    /// system model
    ///
    /// In particular, this structure is modeled after the grid dynamics
    /// case format, which is described within `INPUT_FORMAT.md`
    template <typename real_type = double, typename index_type = size_t>
    struct SystemModelData
    {
      using RealT           = real_type;
      using IdxT            = index_type;
      using BusDataT        = BusData<RealT, IdxT>;
      using DeviceDataT     = DeviceData<RealT, IdxT>;
      using SignalDataT     = SignalNodeData<RealT, IdxT>;
      using MonitorSinkSpec = Model::VariableMonitorBase::SinkSpec;

      /// The version of the grid dynamics case format this system model was
      /// parsed from
      ///
      /// If not relevant (i.e. if not working in the context of the case
      /// format), this will not contain a value
      std::optional<double> format_version;

      /// The revision of the grid dynamics case format this system model was
      /// parsed from
      ///
      /// If not relevant (i.e. not working in the context of the case
      /// format), this will not contain a value
      std::optional<unsigned short> format_revision;

      /// A name for the case this model describes
      std::string case_name;

      /// A date and time relevant to the case being described by this model
      ///
      /// TODO: this should probably use the chrono header instead of just
      ///       being a string
      std::optional<std::string> case_date_time;

      /// A description of the case this model describes
      std::string case_description;

      /// Additional comments about the case being described by this model
      std::string case_comments;

      RealT freq_base{60.0};  ///< System frequency base in Hz
      RealT va_base{100.0e6}; ///< System power base in VA

      std::vector<BusDataT>    bus;     ///< Buses within the model
      std::vector<DeviceDataT> devices; ///< Devices within the model, in case order
      std::vector<SignalDataT> signal;  ///< Signal nodes

      /// Monitor sink specs
      std::vector<MonitorSinkSpec> monitor_sink;

      /// Subsystem ID, unique in the hierarchy; empty for the top system
      std::string id;

      /// Hierarchy level: 0 for the top system, parent level + 1 for a subsystem
      IdxT level{0};

      /// Hierarchical subsystems; devices may use buses of this system and
      /// its ancestors. System bases must match this system's.
      std::vector<SystemModelData> subsystems;
    };

    /**
     * @brief Generate system model data from a JSON input file
     */
    SystemModelData<double, size_t> parseSystemModelData(std::istream& stream);
    SystemModelData<double, size_t> parseSystemModelData(std::istream&& stream);
    SystemModelData<double, size_t> parseSystemModelData(const std::filesystem::path& filePath);

    /**
     * @brief Apply a JSON state file to system model data
     */
    void applyState(const std::filesystem::path& filePath, SystemModelData<double, size_t>& data);
  } // namespace PhasorDynamics
} // namespace GridKit
