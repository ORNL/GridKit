#pragma once

#include <filesystem>
#include <istream>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorData.hpp>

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
      using RealT       = real_type;
      using IdxT        = index_type;
      using DeviceT     = DeviceData<RealT, IdxT>;
      using BusDataT    = BusData<RealT, IdxT>;
      using SignalDataT = Signals::SignalConnectorData<RealT, IdxT>;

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

      std::vector<BusDataT>    bus;
      std::vector<SignalDataT> signal;

      std::vector<DeviceT> devices;

      /// Append a device in case order and populate it using the model's enums.
      template <typename Manifest>
      auto add(const Manifest& manifest, std::string id)
      {
        devices.emplace_back(manifest, std::move(id));
        return DeviceEditor<DeviceT, Manifest>(devices, devices.size() - 1);
      }

      /// Add the same typed data used to construct a standalone component.
      template <typename Manifest>
      auto add(const Manifest& manifest, const typename Manifest::template Data<RealT, IdxT>& data)
      {
        if (!data.device_class.empty() && data.device_class != manifest.class_name)
        {
          throw std::invalid_argument("Device class does not match its manifest");
        }
        auto       device = add(manifest, data.disambiguation_string);
        const auto assign = [&](const auto& fields)
        {
          for (const auto& [key, value] : fields)
          {
            device.set(key, value);
          }
        };
        assign(data.parameters);
        assign(data.buses);
        assign(data.signal_inputs);
        assign(data.signal_outputs);
        assign(data.initial_values);
        for (const auto key : data.monitored_variables)
        {
          device.monitor(key);
        }
        return device;
      }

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
