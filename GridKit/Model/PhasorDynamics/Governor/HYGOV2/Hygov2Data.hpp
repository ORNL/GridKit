/**
 * @file Hygov2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the HYGOV2 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the HYGOV2 governor model.
      enum class Hygov2Parameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Kp,    ///< \f$K_P\f$ Proportional gain
        Ki,    ///< \f$K_I\f$ Integral gain
        Ka,    ///< \f$K_A\f$ Governor gain
        T1,    ///< \f$T_1\f$ Governor lead time constant
        T2,    ///< \f$T_2\f$ Gate servo lead time constant
        T3,    ///< \f$T_3\f$ Governor integral time constant
        T4,    ///< \f$T_4\f$ Gate servo lag time constant
        T5,    ///< \f$T_5\f$ Penstock lead time constant
        T6,    ///< \f$T_6\f$ Penstock lag time constant
        Tr,    ///< \f$T_R\f$ Temporary droop time constant
        Rtemp, ///< \f$R_\mathrm{temp}\f$ Temporary droop
        R,     ///< \f$R\f$ Permanent droop
        Vgmax, ///< \f$V_G^{\max}\f$ Maximum gate velocity
        Gmax,  ///< \f$G^{\max}\f$ Maximum gate opening
        Gmin,  ///< \f$G^{\min}\f$ Minimum gate opening
        Pmax,  ///< \f$P^{\max}\f$ Turbine power at full gate
        dbH,   ///< \f$D_H\f$ Upper speed deadband
        dbL,   ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the HYGOV2 governor model.
      enum class Hygov2Buses : size_t
      {
      };

      /// Signal inputs for the HYGOV2 governor model.
      enum class Hygov2SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the HYGOV2 governor model.
      enum class Hygov2SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Hygov2MonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        gate,  ///< Gate position (component base)
      };

      /// Initial values for the HYGOV2 governor model.
      enum class Hygov2InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for HYGOV2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Hygov2
       */
      template <typename real_type, typename index_type>
      using Hygov2Data =
          ComponentData<real_type,
                        index_type,
                        Hygov2Parameters,
                        Hygov2Buses,
                        Hygov2SignalInputs,
                        Hygov2SignalOutputs,
                        Hygov2MonitorableVariables,
                        Hygov2InitialValues>;

      /// Type of the manifest of the HYGOV2 data
      using Hygov2Manifest = ComponentManifest<Hygov2Parameters,
                                               Hygov2Buses,
                                               Hygov2SignalInputs,
                                               Hygov2SignalOutputs,
                                               Hygov2MonitorableVariables,
                                               Hygov2InitialValues>;

      /// Units, symbols and descriptions of the HYGOV2 data
      inline constexpr Hygov2Manifest HYGOV2_MANIFEST{
          .class_name     = "Hygov2",
          .description    = "Hydro turbine-governor model with a proportional-integral speed signal and a linear penstock",
          .parameters     = {{
              {Hygov2Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Hygov2Parameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Hygov2Parameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {Hygov2Parameters::Ka, "p.u./s", "K_A", "Governor gain"},
              {Hygov2Parameters::T1, "s", "T_1", "Governor lead time constant"},
              {Hygov2Parameters::T2, "s", "T_2", "Gate servo lead time constant"},
              {Hygov2Parameters::T3, "s", "T_3", "Governor integral time constant"},
              {Hygov2Parameters::T4, "s", "T_4", "Gate servo lag time constant"},
              {Hygov2Parameters::T5, "s", "T_5", "Penstock lead time constant"},
              {Hygov2Parameters::T6, "s", "T_6", "Penstock lag time constant"},
              {Hygov2Parameters::Tr, "s", "T_R", "Temporary droop time constant"},
              {Hygov2Parameters::Rtemp, "p.u.", "R_\\mathrm{temp}", "Temporary droop"},
              {Hygov2Parameters::R, "p.u.", "R", "Permanent droop"},
              {Hygov2Parameters::Vgmax, "p.u./s", "V_G^{\\max}", "Maximum gate velocity"},
              {Hygov2Parameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {Hygov2Parameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {Hygov2Parameters::Pmax, "p.u.", "P^{\\max}", "Turbine power at full gate"},
              {Hygov2Parameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {Hygov2Parameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {Hygov2SignalInputs::speed, "Machine speed deviation"},
              {Hygov2SignalInputs::pref, "Active-power reference, system base"},
              {Hygov2SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Hygov2SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Hygov2MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Hygov2MonitorableVariables::gate, "p.u.", "Gate position, component base"},
          }},
          .initial_values = {{
              {Hygov2InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Hygov2InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Hygov2InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Hygov2InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(HYGOV2_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
