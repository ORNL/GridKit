#pragma once

#include <cstddef>
#include <string>

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit::Gas
{
  enum class PipeParameters : size_t
  {
    L,      ///< Pipe length [m]
    D,      ///< Pipe diameter [m]
    lambda, ///< Darcy friction factor [-]
    a,      ///< Reference isothermal speed of sound [m/s]
    b1,     ///< First density coefficient [-]
    b2,     ///< Second density coefficient [1/Pa]
    dxmax   ///< Maximum segment length [m]
  };

  enum class PipeNodes : size_t
  {
    node1, ///< Terminal at \f$x=0\f$
    node2  ///< Terminal at \f$x=L\f$
  };

  enum class PipeMonitorableVariables : size_t
  {
    mout1,   ///< Outflow at terminal 1 [p.u.]
    mout2,   ///< Outflow at terminal 2 [p.u.]
    linepack ///< Gas mass in the pipe [kg]
  };

  /// Pipe parameters and the gas node ID at each terminal.
  template <typename real_type, typename index_type>
  struct PipeData : PhasorDynamics::ComponentData<real_type,
                                                  index_type,
                                                  PipeParameters,
                                                  Utilities::EmptyEnum,
                                                  Utilities::EmptyEnum,
                                                  Utilities::EmptyEnum,
                                                  PipeMonitorableVariables,
                                                  Utilities::EmptyEnum>
  {
    using Nodes = PipeNodes;
    Utilities::EnumMap<Nodes, std::string> nodes;
  };

  using PipeManifest = PhasorDynamics::ComponentManifest<
      PipeParameters,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      Utilities::EmptyEnum,
      PipeMonitorableVariables,
      Utilities::EmptyEnum>;

  inline constexpr PipeManifest PIPE_MANIFEST{
      .class_name     = "Pipe",
      .description    = "Isothermal gas pipe",
      .parameters     = {{
          {PipeParameters::L, "m", "L", "Pipe length"},
          {PipeParameters::D, "m", "D", "Pipe diameter"},
          {PipeParameters::lambda, "-", "\\lambda", "Darcy friction factor"},
          {PipeParameters::a, "m/s", "a", "Reference isothermal speed of sound"},
          {PipeParameters::b1, "-", "b_1", "First density coefficient"},
          {PipeParameters::b2, "1/Pa", "b_2", "Second density coefficient"},
          {PipeParameters::dxmax, "m", "\\Delta x^{\\max}", "Maximum segment length"},
      }},
      .buses          = {},
      .inputs         = {},
      .outputs        = {},
      .monitors       = {{
          {PipeMonitorableVariables::mout1, "p.u.", "Outflow at terminal 1"},
          {PipeMonitorableVariables::mout2, "p.u.", "Outflow at terminal 2"},
          {PipeMonitorableVariables::linepack, "kg", "Gas mass in the pipe"},
      }},
      .initial_values = {},
  };
  static_assert(PIPE_MANIFEST.complete());
} // namespace GridKit::Gas
