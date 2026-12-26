#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class SignalObjectiveParameters : size_t
    {
      Kl,
      Kq,
      ref
    };

    enum class SignalObjectiveBuses : size_t
    {
    };

    enum class SignalObjectiveSignalInputs : size_t
    {
      input
    };

    enum class SignalObjectiveSignalOutputs : size_t
    {
    };

    enum class SignalObjectiveMonitorableVariables : size_t
    {
    };

    enum class SignalObjectiveInitialValues : size_t
    {
      input
    };

    template <typename real_type, typename index_type>
    using SignalObjectiveData =
        ComponentData<real_type,
                      index_type,
                      SignalObjectiveParameters,
                      SignalObjectiveBuses,
                      SignalObjectiveSignalInputs,
                      SignalObjectiveSignalOutputs,
                      SignalObjectiveMonitorableVariables,
                      SignalObjectiveInitialValues>;

    /// Type of the manifest of the SignalObjective data
    using SignalObjectiveManifest = ComponentManifest<SignalObjectiveParameters,
                                                      SignalObjectiveBuses,
                                                      SignalObjectiveSignalInputs,
                                                      SignalObjectiveSignalOutputs,
                                                      SignalObjectiveMonitorableVariables,
                                                      SignalObjectiveInitialValues>;

    /// Units, symbols and descriptions of the SignalObjective data
    inline constexpr SignalObjectiveManifest SIGNAL_OBJECTIVE_MANIFEST{
        .class_name     = "SignalObjective",
        .description    = "Integrand of the objective in the deviation of a signal from its reference",
        .parameters     = {{
            {SignalObjectiveParameters::Kl, "unspecified", "K_l", "Linear weight"},
            {SignalObjectiveParameters::Kq, "unspecified", "K_q", "Quadratic weight"},
            {SignalObjectiveParameters::ref, "unspecified", "u^\\mathrm{ref}", "Reference of the signal"},
        }},
        .buses          = {},
        .inputs         = {{
            {SignalObjectiveSignalInputs::input, "Signal of the objective"},
        }},
        .outputs        = {},
        .monitors       = {},
        .initial_values = {{
            {SignalObjectiveInitialValues::input, "unspecified", "Signal of the objective"},
        }},
    };

    static_assert(SIGNAL_OBJECTIVE_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
