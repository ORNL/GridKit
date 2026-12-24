#pragma once

#include <cstddef>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Testing
  {
    enum class ExampleParameters : size_t
    {
      gain,
      time_constant,
    };

    enum class ExampleBuses : size_t
    {
      bus,
      remote_bus,
    };

    enum class ExampleSignalInputs : size_t
    {
    };

    enum class ExampleSignalOutputs : size_t
    {
      output,
      status,
    };

    enum class ExampleMonitorableVariables : size_t
    {
      state,
    };

    enum class ExampleInitialValues : size_t
    {
      state,
    };

    using ExampleManifest = PhasorDynamics::ComponentManifest<ExampleParameters,
                                                              ExampleBuses,
                                                              ExampleSignalInputs,
                                                              ExampleSignalOutputs,
                                                              ExampleMonitorableVariables,
                                                              ExampleInitialValues>;

    inline constexpr ExampleManifest EXAMPLE_MANIFEST{
        .class_name     = "Example",
        .description    = "Example component",
        .parameters     = {{
            {ExampleParameters::gain, "p.u.", "K", "Gain"},
            {ExampleParameters::time_constant, "s", "T", "Time constant"},
        }},
        .buses          = {{
            {ExampleBuses::bus, "Terminal bus"},
            {ExampleBuses::remote_bus, "Remote bus"},
        }},
        .inputs         = {},
        .outputs        = {{
            {ExampleSignalOutputs::output, "Output signal"},
            {ExampleSignalOutputs::status, "Status signal"},
        }},
        .monitors       = {{
            {ExampleMonitorableVariables::state, "p.u.", "State"},
        }},
        .initial_values = {{
            {ExampleInitialValues::state, "p.u.", "Initial state"},
        }},
    };
    static_assert(EXAMPLE_MANIFEST.complete());
    static_assert(EXAMPLE_MANIFEST.inputs.empty());
    static_assert(PhasorDynamics::PortEntry<ExampleSignalInputs>{}.name().empty());

    consteval bool rejectsSwap(auto manifest, auto member)
    {
      auto& entries = manifest.*member;
      std::swap(entries[0], entries[1]);
      return !manifest.complete();
    }

    static_assert(rejectsSwap(EXAMPLE_MANIFEST, &ExampleManifest::parameters));
    static_assert(rejectsSwap(EXAMPLE_MANIFEST, &ExampleManifest::buses));
    static_assert(rejectsSwap(EXAMPLE_MANIFEST, &ExampleManifest::outputs));

    using PhasorDynamics::GENROU_MANIFEST;
    using PhasorDynamics::GenrouManifest;

    static_assert(rejectsSwap(GENROU_MANIFEST, &GenrouManifest::inputs));
    static_assert(rejectsSwap(GENROU_MANIFEST, &GenrouManifest::monitors));
    static_assert(rejectsSwap(GENROU_MANIFEST, &GenrouManifest::initial_values));

    /// Single-entry monitor table left out, so its entry is value-initialized and undescribed
    inline constexpr ExampleManifest INCOMPLETE_MANIFEST{
        .class_name     = "Example",
        .description    = "Example component",
        .parameters     = EXAMPLE_MANIFEST.parameters,
        .buses          = EXAMPLE_MANIFEST.buses,
        .inputs         = {},
        .outputs        = EXAMPLE_MANIFEST.outputs,
        .monitors       = {},
        .initial_values = EXAMPLE_MANIFEST.initial_values,
    };
    static_assert(!INCOMPLETE_MANIFEST.complete());

    /// Checks `ComponentManifest` entries and the `DeviceLibrary` model list.
    class ComponentManifestTests
    {
    public:
      TestOutcome manifest()
      {
        TestStatus success = true;

        const auto& manifest = EXAMPLE_MANIFEST;

        success *= (manifest.parameters.size() == Utilities::enum_size<ExampleParameters>());
        success *= (manifest.parameters[1].name() == "time_constant");
        success *= (manifest.buses[0].name() == "bus");
        success *= (manifest.outputs[0].name() == "output");
        success *= (manifest.monitors[0].name() == "state");
        success *= (manifest.initial_values[0].name() == "state");

        return success.report(__func__);
      }

      TestOutcome deviceData()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModelData<> system;
        auto                              first = system.add(EXAMPLE_MANIFEST, "A");
        system.add(EXAMPLE_MANIFEST, "B");

        // A later addition can reallocate the device list.
        first.set(ExampleParameters::gain, 0.0);
        first.set(ExampleBuses::bus, 0);
        first.set(ExampleSignalOutputs::status, 1);
        first.set(ExampleInitialValues::state, false);
        first.monitor(ExampleMonitorableVariables::state);
        first.monitor(ExampleMonitorableVariables::state);

        const auto device  = EXAMPLE_MANIFEST.view(system.devices.at(0));
        success           *= device.disambiguation_string == "A";
        success           *= std::get<double>(device.parameters.at(ExampleParameters::gain)) == 0.0;
        success           *= !device.parameters.contains(ExampleParameters::time_constant);
        success           *= device.buses.at(ExampleBuses::bus) == 0;
        success           *= device.signal_outputs.at(ExampleSignalOutputs::status) == 1;
        success           *= !std::get<bool>(device.initial_values.at(ExampleInitialValues::state));
        success           *= device.selectedMonitors() == std::vector{ExampleMonitorableVariables::state};

        auto& second         = system.devices.at(1);
        success             *= !EXAMPLE_MANIFEST.view(second).parameters.contains(ExampleParameters::gain);
        second.device_class  = "Other";
        success             *= throws<std::invalid_argument>([&]()
                                                 { EXAMPLE_MANIFEST.view(second); });
        second.device_class  = "Example";
        second.parameters.pop_back();
        success *= throws<std::invalid_argument>([&]()
                                                 { EXAMPLE_MANIFEST.view(second); });

        return success.report(__func__);
      }

      TestOutcome library()
      {
        TestStatus success = true;

        std::set<std::string_view> class_names;
        const auto                 library = PhasorDynamics::deviceLibrary<double, size_t>();
        for (const auto& entry : library)
        {
          const auto& manifest  = entry.manifest;
          success              *= entry.create != nullptr;
          success              *= &PhasorDynamics::findManifest(manifest.class_name) == &manifest;
          success              *= class_names.insert(manifest.class_name).second;
          for (const auto input : manifest.inputs)
          {
            success *= PhasorDynamics::fieldIndex(manifest.initial_values, input).has_value();
          }
          for (const auto output : manifest.outputs)
          {
            success *= PhasorDynamics::fieldIndex(manifest.initial_values, output).has_value();
          }
        }

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
