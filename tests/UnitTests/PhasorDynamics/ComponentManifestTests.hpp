#pragma once

#include <cstddef>
#include <set>
#include <string_view>
#include <type_traits>
#include <utility>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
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
      output,
      status,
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
            {ExampleInitialValues::output, "p.u.", "Output signal"},
            {ExampleInitialValues::status, "-", "Status signal"},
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

    /// Both signals are described, but neither has an initial value.
    using MissingSignalValues = PhasorDynamics::ComponentManifest<ExampleParameters,
                                                                  ExampleBuses,
                                                                  ExampleSignalInputs,
                                                                  ExampleSignalOutputs,
                                                                  ExampleMonitorableVariables,
                                                                  Utilities::EmptyEnum>;
    inline constexpr MissingSignalValues MISSING_SIGNAL_VALUES{
        .class_name     = EXAMPLE_MANIFEST.class_name,
        .description    = EXAMPLE_MANIFEST.description,
        .parameters     = EXAMPLE_MANIFEST.parameters,
        .buses          = EXAMPLE_MANIFEST.buses,
        .inputs         = EXAMPLE_MANIFEST.inputs,
        .outputs        = EXAMPLE_MANIFEST.outputs,
        .monitors       = EXAMPLE_MANIFEST.monitors,
        .initial_values = {},
    };
    static_assert(!MISSING_SIGNAL_VALUES.complete());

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

    /// Checks `ComponentManifest` entries and the `ComponentLibrary` model list.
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

      TestOutcome library()
      {
        TestStatus success = true;

        std::size_t                visited = 0;
        std::set<std::string_view> class_names;
        PhasorDynamics::ComponentLibrary<>::forEach(
            [&]<typename model_type, typename data_type>(std::type_identity<model_type>,
                                                         std::type_identity<data_type>,
                                                         const auto& model_manifest)
            {
              class_names.insert(model_manifest.class_name);
              ++visited;

              using InitialValues = typename data_type::InitialValues;
              for (const auto& input : model_manifest.inputs)
                success *= Utilities::enum_cast<InitialValues>(input.name()).has_value();
              for (const auto& output : model_manifest.outputs)
                success *= Utilities::enum_cast<InitialValues>(output.name()).has_value();
            });

        // Every model has its own class, so the parser can dispatch on it
        success *= (class_names.size() == visited);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
