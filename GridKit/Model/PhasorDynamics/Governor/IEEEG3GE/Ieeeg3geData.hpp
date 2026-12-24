/**
 * @file Ieeeg3geData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEG3GE governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEEEG3GE governor model.
      enum class Ieeeg3geParameters : size_t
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
        Kturb, ///< \f$K_\mathrm{turb}\f$ Turbine gain
        Aturb, ///< \f$A_\mathrm{turb}\f$ Turbine lead factor
        Bturb, ///< \f$B_\mathrm{turb}\f$ Turbine lag factor
        db1,   ///< \f$D_1\f$ Speed deadband half-width
        Eps,   ///< \f$\epsilon\f$ Deadband hysteresis
        db2,   ///< \f$D_2\f$ Gate backlash width
        Gv1,   ///< \f$G_V^{(1)}\f$ Gate position of gain curve point 1
        Pgv1,  ///< \f$P_\mathrm{GV}^{(1)}\f$ Power of gain curve point 1
        Gv2,   ///< \f$G_V^{(2)}\f$ Gate position of gain curve point 2
        Pgv2,  ///< \f$P_\mathrm{GV}^{(2)}\f$ Power of gain curve point 2
        Gv3,   ///< \f$G_V^{(3)}\f$ Gate position of gain curve point 3
        Pgv3,  ///< \f$P_\mathrm{GV}^{(3)}\f$ Power of gain curve point 3
        Gv4,   ///< \f$G_V^{(4)}\f$ Gate position of gain curve point 4
        Pgv4,  ///< \f$P_\mathrm{GV}^{(4)}\f$ Power of gain curve point 4
        Gv5,   ///< \f$G_V^{(5)}\f$ Gate position of gain curve point 5
        Pgv5,  ///< \f$P_\mathrm{GV}^{(5)}\f$ Power of gain curve point 5
        Gv6,   ///< \f$G_V^{(6)}\f$ Gate position of gain curve point 6
        Pgv6,  ///< \f$P_\mathrm{GV}^{(6)}\f$ Power of gain curve point 6
      };

      /// Buses for the IEEEG3GE governor model.
      enum class Ieeeg3geBuses : size_t
      {
      };

      /// Signal inputs for the IEEEG3GE governor model.
      enum class Ieeeg3geSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEEEG3GE governor model.
      enum class Ieeeg3geSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeeg3geMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        gate,  ///< Gate position (component base)
        pilot, ///< Pilot valve position
      };

      /// Initial values for the IEEEG3GE governor model.
      enum class Ieeeg3geInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for IEEEG3GE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeeg3ge
       */
      template <typename real_type, typename index_type>
      using Ieeeg3geData =
          ComponentData<real_type,
                        index_type,
                        Ieeeg3geParameters,
                        Ieeeg3geBuses,
                        Ieeeg3geSignalInputs,
                        Ieeeg3geSignalOutputs,
                        Ieeeg3geMonitorableVariables,
                        Ieeeg3geInitialValues>;

      /// Type of the manifest of the IEEEG3GE data
      using Ieeeg3geManifest = ComponentManifest<Ieeeg3geParameters,
                                                 Ieeeg3geBuses,
                                                 Ieeeg3geSignalInputs,
                                                 Ieeeg3geSignalOutputs,
                                                 Ieeeg3geMonitorableVariables,
                                                 Ieeeg3geInitialValues>;

      /// Units, symbols and descriptions of the IEEEG3GE data
      inline constexpr Ieeeg3geManifest IEEEG3GE_MANIFEST{
          .class_name     = "Ieeeg3ge",
          .description    = "PSLF hydro turbine-governor model with permanent and transient droop, a gain curve, and a linear penstock",
          .parameters     = {{
              {Ieeeg3geParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Ieeeg3geParameters::Tg, "s", "T_G", "Gate servo time constant"},
              {Ieeeg3geParameters::Tp, "s", "T_P", "Pilot servo valve time constant"},
              {Ieeeg3geParameters::Uo, "p.u./s", "U_O", "Maximum valve opening velocity"},
              {Ieeeg3geParameters::Uc, "p.u./s", "U_C", "Maximum valve closing velocity"},
              {Ieeeg3geParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {Ieeeg3geParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {Ieeeg3geParameters::Rperm, "p.u.", "R_\\mathrm{perm}", "Permanent droop"},
              {Ieeeg3geParameters::Rtemp, "p.u.", "R_\\mathrm{temp}", "Temporary droop"},
              {Ieeeg3geParameters::Tr, "s", "T_R", "Dashpot time constant"},
              {Ieeeg3geParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {Ieeeg3geParameters::Kturb, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
              {Ieeeg3geParameters::Aturb, "-", "A_\\mathrm{turb}", "Turbine lead factor"},
              {Ieeeg3geParameters::Bturb, "-", "B_\\mathrm{turb}", "Turbine lag factor"},
              {Ieeeg3geParameters::db1, "Hz", "D_1", "Speed deadband half-width"},
              {Ieeeg3geParameters::Eps, "Hz", "\\epsilon", "Deadband hysteresis"},
              {Ieeeg3geParameters::db2, "MW", "D_2", "Gate backlash width"},
              {Ieeeg3geParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate position of gain curve point 1"},
              {Ieeeg3geParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {Ieeeg3geParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate position of gain curve point 2"},
              {Ieeeg3geParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {Ieeeg3geParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate position of gain curve point 3"},
              {Ieeeg3geParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {Ieeeg3geParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate position of gain curve point 4"},
              {Ieeeg3geParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {Ieeeg3geParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate position of gain curve point 5"},
              {Ieeeg3geParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {Ieeeg3geParameters::Gv6, "p.u.", "G_V^{(6)}", "Gate position of gain curve point 6"},
              {Ieeeg3geParameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Power of gain curve point 6"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeeg3geSignalInputs::speed, "Machine speed deviation"},
              {Ieeeg3geSignalInputs::pref, "Active-power reference, system base"},
              {Ieeeg3geSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Ieeeg3geSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Ieeeg3geMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Ieeeg3geMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {Ieeeg3geMonitorableVariables::pilot, "p.u.", "Pilot valve position"},
          }},
          .initial_values = {{
              {Ieeeg3geInitialValues::pmech, "p.u.", "Mechanical power output"},
              {Ieeeg3geInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeeg3geInitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ieeeg3geInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(IEEEG3GE_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
