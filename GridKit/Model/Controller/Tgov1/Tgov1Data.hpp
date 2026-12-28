/**
 * @file Tgov1Data.hpp
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the TGOV1 turbine-governor data.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `Tgov1`
      enum class Tgov1Parameters : size_t
      {
        Trate, ///< Turbine-rating power base
        R,     ///< Permanent droop
        T1,    ///< Steam-bowl time constant
        T2,    ///< Turbine numerator time constant
        T3,    ///< Reheater time constant
        Pvmax, ///< Maximum valve position
        Pvmin, ///< Minimum valve position
        Dt,    ///< Turbine damping coefficient
      };

      /// Buses of a `Tgov1`
      enum class Tgov1Buses : size_t
      {
      };

      /// Signal inputs of a `Tgov1`
      enum class Tgov1SignalInputs : size_t
      {
        speed, ///< Machine speed deviation
        pref,  ///< Governor reference
      };

      /// Signal outputs of a `Tgov1`
      enum class Tgov1SignalOutputs : size_t
      {
        pmech, ///< Mechanical power
      };

      /// Monitorable variables of a `Tgov1`
      enum class Tgov1MonitorableVariables : size_t
      {
        pmech, ///< Mechanical power
      };

      /// Initial values of a `Tgov1`
      enum class Tgov1InitialValues : size_t
      {
        speed, ///< Machine speed deviation
        pref,  ///< Governor reference
        pmech, ///< Mechanical power
      };

      /// Type of the manifest of a `Tgov1`
      using Tgov1Manifest = ComponentManifest<Tgov1Parameters,
                                              Tgov1Buses,
                                              Tgov1SignalInputs,
                                              Tgov1SignalOutputs,
                                              Tgov1MonitorableVariables,
                                              Tgov1InitialValues>;

      /// Units, symbols and descriptions of a `Tgov1`
      inline constexpr Tgov1Manifest TGOV1_MANIFEST{
          .class_name     = "Tgov1",
          .description    = "Steam turbine-governor model",
          .parameters     = {{
              {Tgov1Parameters::Trate, "MVA", "T_{\\mathrm{rate}}", "Governor component power base"},
              {Tgov1Parameters::R, "p.u.", "R", "Permanent droop"},
              {Tgov1Parameters::T1, "s", "T_1", "Steam-bowl time constant"},
              {Tgov1Parameters::T2, "s", "T_2", "Turbine numerator time constant"},
              {Tgov1Parameters::T3, "s", "T_3", "Reheater time constant"},
              {Tgov1Parameters::Pvmax, "p.u.", "P_\\mathrm{v}^{\\max}", "Maximum valve position"},
              {Tgov1Parameters::Pvmin, "p.u.", "P_\\mathrm{v}^{\\min}", "Minimum valve position"},
              {Tgov1Parameters::Dt, "p.u.", "D_\\mathrm{t}", "Turbine damping coefficient"},
          }},
          .buses          = {},
          .inputs         = {{
              {Tgov1SignalInputs::speed, "Machine speed deviation"},
              {Tgov1SignalInputs::pref, "Governor reference on system base"},
          }},
          .outputs        = {{
              {Tgov1SignalOutputs::pmech, "Mechanical power on system base"},
          }},
          .monitors       = {{
              {Tgov1MonitorableVariables::pmech, "p.u.", "Mechanical power on system base"},
          }},
          .initial_values = {{
              {Tgov1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Tgov1InitialValues::pref, "p.u.", "Governor reference on system base"},
              {Tgov1InitialValues::pmech, "p.u.", "Mechanical power on system base"},
          }},
      };

      static_assert(TGOV1_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
