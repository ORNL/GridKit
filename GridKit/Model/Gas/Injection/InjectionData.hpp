#pragma once

#include <string>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit::Gas
{
  enum class InjectionParameters : size_t
  {
    Preg
  };

  enum class InjectionNodes : size_t
  {
    node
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
  struct InjectionData : PhasorDynamics::ComponentData<RealT, IdxT, InjectionParameters, Utilities::EmptyEnum, InjectionSignalInputs, InjectionSignalOutputs, InjectionMonitorableVariables, Utilities::EmptyEnum>
  {
    using Nodes = InjectionNodes;
    Utilities::EnumMap<Nodes, std::string> nodes;
  };

  inline constexpr PhasorDynamics::ComponentManifest<
      InjectionParameters,
      Utilities::EmptyEnum,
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
          .buses          = {},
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
