/**
 * @file Ieeeg3dData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEG3D governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEEEG3D governor model.
      enum class Ieeeg3dParameters : size_t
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
        dbH,   ///< \f$D_H\f$ Upper speed deadband
        dbL,   ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the IEEEG3D governor model.
      enum class Ieeeg3dBuses : size_t
      {
      };

      /// Signal inputs for the IEEEG3D governor model.
      enum class Ieeeg3dSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEEEG3D governor model.
      enum class Ieeeg3dSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeeg3dMonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        gate,     ///< Gate position (component base)
        velocity, ///< Gate velocity
      };

      /// Initial values for the IEEEG3D governor model.
      enum class Ieeeg3dInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for IEEEG3D: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeeg3d
       */
      template <typename real_type, typename index_type>
      using Ieeeg3dData =
          ComponentData<real_type,
                        index_type,
                        Ieeeg3dParameters,
                        Ieeeg3dBuses,
                        Ieeeg3dSignalInputs,
                        Ieeeg3dSignalOutputs,
                        Ieeeg3dMonitorableVariables,
                        Ieeeg3dInitialValues>;

      /// Type of the manifest of the IEEEG3D data
      using Ieeeg3dManifest = ComponentManifest<Ieeeg3dParameters,
                                                Ieeeg3dBuses,
                                                Ieeeg3dSignalInputs,
                                                Ieeeg3dSignalOutputs,
                                                Ieeeg3dMonitorableVariables,
                                                Ieeeg3dInitialValues>;

      /// Units, symbols and descriptions of the IEEEG3D data
      inline constexpr Ieeeg3dManifest IEEEG3D_MANIFEST{
          .class_name     = "Ieeeg3d",
          .description    = "IEEEG3D is the IEEEG3 hydro speed-governor model with a speed deadband",
          .parameters     = {{
              {Ieeeg3dParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Ieeeg3dParameters::Tg, "s", "T_G", "Gate servo time constant"},
              {Ieeeg3dParameters::Tp, "s", "T_P", "Pilot servo valve time constant"},
              {Ieeeg3dParameters::Uo, "p.u./s", "U_O", "Maximum valve opening velocity"},
              {Ieeeg3dParameters::Uc, "p.u./s", "U_C", "Maximum valve closing velocity"},
              {Ieeeg3dParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {Ieeeg3dParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {Ieeeg3dParameters::Rperm, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {Ieeeg3dParameters::Rtemp, "p.u.", "R_\\mathrm{temp}", "Temporary droop"},
              {Ieeeg3dParameters::Tr, "s", "T_R", "Dashpot time constant"},
              {Ieeeg3dParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {Ieeeg3dParameters::A11, "p.u.", "a_{11}", "Turbine flow coefficient of head"},
              {Ieeeg3dParameters::A13, "p.u.", "a_{13}", "Turbine flow coefficient of gate"},
              {Ieeeg3dParameters::A21, "p.u.", "a_{21}", "Turbine torque coefficient of head"},
              {Ieeeg3dParameters::A23, "p.u.", "a_{23}", "Turbine torque coefficient of gate"},
              {Ieeeg3dParameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {Ieeeg3dParameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeeg3dSignalInputs::speed, "Machine speed deviation"},
              {Ieeeg3dSignalInputs::pref, "Active-power reference, system base"},
              {Ieeeg3dSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Ieeeg3dSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Ieeeg3dMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Ieeeg3dMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {Ieeeg3dMonitorableVariables::velocity, "p.u./s", "Gate velocity"},
          }},
          .initial_values = {{
              {Ieeeg3dInitialValues::pmech, "p.u.", "Mechanical power output"},
              {Ieeeg3dInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeeg3dInitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ieeeg3dInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(IEEEG3D_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
