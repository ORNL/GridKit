#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::PhasorDynamics::Controller
{
  enum class TapControllerParameters : size_t
  {
    Vref,
    Tapmin,
    Tapmax,
    Dir,
    K,
    T,
    Rmax,
  };

  enum class TapControllerBuses : size_t
  {
    bus
  };
  enum class TapControllerSignalInputs : size_t
  {
  };
  enum class TapControllerSignalOutputs : size_t
  {
    tap
  };
  enum class TapControllerMonitorableVariables : size_t
  {
    tap
  };
  enum class TapControllerInitialValues : size_t
  {
    tap
  };

  template <typename real_type, typename index_type>
  using TapControllerData = ComponentData<real_type, index_type, TapControllerParameters, TapControllerBuses, TapControllerSignalInputs, TapControllerSignalOutputs, TapControllerMonitorableVariables, TapControllerInitialValues>;

  using TapControllerManifest = ComponentManifest<TapControllerParameters, TapControllerBuses, TapControllerSignalInputs, TapControllerSignalOutputs, TapControllerMonitorableVariables, TapControllerInitialValues>;

  inline constexpr TapControllerManifest TAPCONTROLLER_MANIFEST{
      .class_name     = "TapController",
      .description    = "Continuous transformer tap controller regulating bus voltage magnitude",
      .parameters     = {{
          {TapControllerParameters::Vref, "p.u.", "V^\\mathrm{ref}", "Regulated voltage target"},
          {TapControllerParameters::Tapmin, "p.u.", "\\tau_\\mathrm{min}", "Minimum tap position"},
          {TapControllerParameters::Tapmax, "p.u.", "\\tau_\\mathrm{max}", "Maximum tap position"},
          {TapControllerParameters::Dir, "-", "s", "Sign of the regulated voltage response to increasing tap"},
          {TapControllerParameters::K, "p.u./p.u.", "K", "Tap displacement per unit voltage error"},
          {TapControllerParameters::T, "s", "T", "Tap actuator response time"},
          {TapControllerParameters::Rmax, "p.u./s", "R_\\mathrm{max}", "Optional maximum tap speed"},
      }},
      .buses          = {{{TapControllerBuses::bus, "Required regulated bus"}}},
      .inputs         = {},
      .outputs        = {{{TapControllerSignalOutputs::tap, "Off-nominal tap magnitude"}}},
      .monitors       = {{{TapControllerMonitorableVariables::tap, "p.u.", "Tap position"}}},
      .initial_values = {{{TapControllerInitialValues::tap, "p.u.", "Initial tap position"}}},
  };

  static_assert(TAPCONTROLLER_MANIFEST.complete());
} // namespace GridKit::PhasorDynamics::Controller
