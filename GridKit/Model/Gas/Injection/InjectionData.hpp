#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit::Gas
{
  enum class InjectionParameters : size_t
  {
    Preg
  };

  enum class InjectionBuses : size_t
  {
    junction
  };

  enum class InjectionSignalInputs : size_t
  {
    m_inj
  };

  enum class InjectionSignalOutputs : size_t
  {
    m
  };

  enum class InjectionMonitorableVariables : size_t
  {
    m
  };

  template <typename RealT, typename IdxT>
  using InjectionData = PhasorDynamics::ComponentData<RealT, IdxT, InjectionParameters, InjectionBuses, InjectionSignalInputs, InjectionSignalOutputs, InjectionMonitorableVariables, Utilities::EmptyEnum, std::string>;

  inline constexpr PhasorDynamics::ComponentManifest<
      InjectionParameters,
      InjectionBuses,
      InjectionSignalInputs,
      InjectionSignalOutputs,
      InjectionMonitorableVariables,
      Utilities::EmptyEnum>
      INJECTION_MANIFEST{
          .class_name     = "Injection",
          .description    = "Pressure-limited signed mass flow",
          .parameters     = {{
              {InjectionParameters::Preg, "p.u.", "p^{\\mathrm{reg}}", "Regulated delivery pressure"},
          }},
          .buses          = {{
              {InjectionBuses::junction, "Junction terminal"},
          }},
          .inputs         = {{
              {InjectionSignalInputs::m_inj, "Requested mass flow"},
          }},
          .outputs        = {{
              {InjectionSignalOutputs::m, "Delivered mass flow"},
          }},
          .monitors       = {{
              {InjectionMonitorableVariables::m, "p.u.", "Delivered mass flow"},
          }},
          .initial_values = {},
      };
  static_assert(INJECTION_MANIFEST.complete());
} // namespace GridKit::Gas
