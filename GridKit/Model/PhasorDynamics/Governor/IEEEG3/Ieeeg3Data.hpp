/**
 * @file Ieeeg3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEG3 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEEEG3 governor model.
      enum class Ieeeg3Parameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Tg,    ///< \f$T_G\f$ Gate servo time constant
        Tp,    ///< \f$T_P\f$ Pilot servo valve time constant
        Uo,    ///< \f$U_O\f$ Maximum valve opening velocity
        Uc,    ///< \f$U_C\f$ Maximum valve closing velocity
        Pmax,  ///< \f$P^{\max}\f$ Maximum gate opening
        Pmin,  ///< \f$P^{\min}\f$ Minimum gate opening
        Rperm, ///< \f$R_\mathrm{perm}\f$ Permanent droop
        Rtemp, ///< \f$R_\mathrm{temp}\f$ Temporary droop
        Tr,    ///< \f$T_R\f$ Dashpot time constant
        Tw,    ///< \f$T_W\f$ Water inertia time constant
        A11,   ///< \f$a_{11}\f$ Turbine flow coefficient of head
        A13,   ///< \f$a_{13}\f$ Turbine flow coefficient of gate
        A21,   ///< \f$a_{21}\f$ Turbine torque coefficient of head
        A23,   ///< \f$a_{23}\f$ Turbine torque coefficient of gate
      };

      /// Buses for the IEEEG3 governor model.
      enum class Ieeeg3Buses : size_t
      {
      };

      /// Signal inputs for the IEEEG3 governor model.
      enum class Ieeeg3SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEEEG3 governor model.
      enum class Ieeeg3SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeeg3MonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        gate,     ///< Gate position (component base)
        velocity, ///< Gate velocity
      };

      /// Initial values for the IEEEG3 governor model.
      enum class Ieeeg3InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for IEEEG3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeeg3
       */
      template <typename real_type, typename index_type>
      using Ieeeg3Data =
          ComponentData<real_type,
                        index_type,
                        Ieeeg3Parameters,
                        Ieeeg3Buses,
                        Ieeeg3SignalInputs,
                        Ieeeg3SignalOutputs,
                        Ieeeg3MonitorableVariables,
                        Ieeeg3InitialValues>;

      /// Type of the manifest of the IEEEG3 data
      using Ieeeg3Manifest = ComponentManifest<Ieeeg3Parameters,
                                               Ieeeg3Buses,
                                               Ieeeg3SignalInputs,
                                               Ieeeg3SignalOutputs,
                                               Ieeeg3MonitorableVariables,
                                               Ieeeg3InitialValues>;

      /// Units, symbols and descriptions of the IEEEG3 data
      inline constexpr Ieeeg3Manifest IEEEG3_MANIFEST{
          .class_name     = "Ieeeg3",
          .description    = "Hydro turbine-governor model with permanent and transient droop and a linear penstock",
          .parameters     = {{
              {Ieeeg3Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Ieeeg3Parameters::Tg, "s", "T_G", "Gate servo time constant"},
              {Ieeeg3Parameters::Tp, "s", "T_P", "Pilot servo valve time constant"},
              {Ieeeg3Parameters::Uo, "p.u./s", "U_O", "Maximum valve opening velocity"},
              {Ieeeg3Parameters::Uc, "p.u./s", "U_C", "Maximum valve closing velocity"},
              {Ieeeg3Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {Ieeeg3Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {Ieeeg3Parameters::Rperm, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {Ieeeg3Parameters::Rtemp, "p.u.", "R_\\mathrm{temp}", "Temporary droop"},
              {Ieeeg3Parameters::Tr, "s", "T_R", "Dashpot time constant"},
              {Ieeeg3Parameters::Tw, "s", "T_W", "Water inertia time constant"},
              {Ieeeg3Parameters::A11, "p.u.", "a_{11}", "Turbine flow coefficient of head"},
              {Ieeeg3Parameters::A13, "p.u.", "a_{13}", "Turbine flow coefficient of gate"},
              {Ieeeg3Parameters::A21, "p.u.", "a_{21}", "Turbine torque coefficient of head"},
              {Ieeeg3Parameters::A23, "p.u.", "a_{23}", "Turbine torque coefficient of gate"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeeg3SignalInputs::speed, "Machine speed deviation"},
              {Ieeeg3SignalInputs::pref, "Active-power reference, system base"},
              {Ieeeg3SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Ieeeg3SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Ieeeg3MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Ieeeg3MonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {Ieeeg3MonitorableVariables::velocity, "p.u./s", "Gate velocity"},
          }},
          .initial_values = {{
              {Ieeeg3InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Ieeeg3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeeg3InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ieeeg3InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(IEEEG3_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
