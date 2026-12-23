/**
 * @file Wt2e1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT2E1 rotor-resistance control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT2E1 rotor-resistance control model.
      enum class Wt2e1Parameters : size_t
      {
        mva,         ///< \f$S^\mathrm{base}\f$ Component power base
        Tsp,         ///< \f$T_\mathrm{SP}\f$ Speed filter time constant
        Tpe,         ///< \f$T_\mathrm{PC}\f$ Power filter time constant
        Ti,          ///< \f$T_I\f$ Integrator time constant
        Kp,          ///< \f$K_P\f$ Proportional gain
        Rmax,        ///< \f$R^{\max}\f$ Maximum external rotor resistance
        Rmin,        ///< \f$R^{\min}\f$ Minimum external rotor resistance
        Power_Ref_1, ///< \f$P_{\mathrm{ref}1}\f$ Power at curve point 1
        Power_Ref_2, ///< \f$P_{\mathrm{ref}2}\f$ Power at curve point 2
        Power_Ref_3, ///< \f$P_{\mathrm{ref}3}\f$ Power at curve point 3
        Power_Ref_4, ///< \f$P_{\mathrm{ref}4}\f$ Power at curve point 4
        Power_Ref_5, ///< \f$P_{\mathrm{ref}5}\f$ Power at curve point 5
        Slip_1,      ///< \f$s_1\f$ Slip at curve point 1
        Slip_2,      ///< \f$s_2\f$ Slip at curve point 2
        Slip_3,      ///< \f$s_3\f$ Slip at curve point 3
        Slip_4,      ///< \f$s_4\f$ Slip at curve point 4
        Slip_5,      ///< \f$s_5\f$ Slip at curve point 5
      };

      /// Buses for the WT2E1 rotor-resistance control model.
      enum class Wt2e1Buses : size_t
      {
      };

      /// Signal inputs for the WT2E1 rotor-resistance control model.
      enum class Wt2e1SignalInputs : size_t
      {
        speed, ///< Required generator speed deviation signal ID
        pelec, ///< Required electrical power signal ID
      };

      /// Signal outputs for the WT2E1 rotor-resistance control model.
      enum class Wt2e1SignalOutputs : size_t
      {
        rext, ///< Required external rotor resistance output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt2e1MonitorableVariables : size_t
      {
        rext,  ///< External rotor resistance output (component base)
        error, ///< Power error (component base)
      };

      /// Initial values for the WT2E1 rotor-resistance control model.
      enum class Wt2e1InitialValues : size_t
      {
        rext,  ///< External rotor resistance output
        speed, ///< Generator speed deviation
        pelec, ///< Electrical power
      };

      /**
       * @brief Model data for WT2E1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt2e1
       */
      template <typename real_type, typename index_type>
      using Wt2e1Data =
          ComponentData<real_type,
                        index_type,
                        Wt2e1Parameters,
                        Wt2e1Buses,
                        Wt2e1SignalInputs,
                        Wt2e1SignalOutputs,
                        Wt2e1MonitorableVariables,
                        Wt2e1InitialValues>;

      /// Type of the manifest of the WT2E1 data
      using Wt2e1Manifest = ComponentManifest<Wt2e1Parameters,
                                              Wt2e1Buses,
                                              Wt2e1SignalInputs,
                                              Wt2e1SignalOutputs,
                                              Wt2e1MonitorableVariables,
                                              Wt2e1InitialValues>;

      /// Units, symbols and descriptions of the WT2E1 data
      inline constexpr Wt2e1Manifest WT2E1_MANIFEST{
          .class_name     = "Wt2e1",
          .description    = "Rotor-resistance control model of a type 2 wind turbine",
          .parameters     = {{
              {Wt2e1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt2e1Parameters::Tsp, "s", "T_\\mathrm{SP}", "Speed filter time constant"},
              {Wt2e1Parameters::Tpe, "s", "T_\\mathrm{PC}", "Power filter time constant"},
              {Wt2e1Parameters::Ti, "s", "T_I", "Integrator time constant"},
              {Wt2e1Parameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Wt2e1Parameters::Rmax, "p.u.", "R^{\\max}", "Maximum external rotor resistance"},
              {Wt2e1Parameters::Rmin, "p.u.", "R^{\\min}", "Minimum external rotor resistance"},
              {Wt2e1Parameters::Power_Ref_1, "p.u.", "P_{\\mathrm{ref}1}", "Power at curve point 1"},
              {Wt2e1Parameters::Power_Ref_2, "p.u.", "P_{\\mathrm{ref}2}", "Power at curve point 2"},
              {Wt2e1Parameters::Power_Ref_3, "p.u.", "P_{\\mathrm{ref}3}", "Power at curve point 3"},
              {Wt2e1Parameters::Power_Ref_4, "p.u.", "P_{\\mathrm{ref}4}", "Power at curve point 4"},
              {Wt2e1Parameters::Power_Ref_5, "p.u.", "P_{\\mathrm{ref}5}", "Power at curve point 5"},
              {Wt2e1Parameters::Slip_1, "p.u.", "s_1", "Slip at curve point 1"},
              {Wt2e1Parameters::Slip_2, "p.u.", "s_2", "Slip at curve point 2"},
              {Wt2e1Parameters::Slip_3, "p.u.", "s_3", "Slip at curve point 3"},
              {Wt2e1Parameters::Slip_4, "p.u.", "s_4", "Slip at curve point 4"},
              {Wt2e1Parameters::Slip_5, "p.u.", "s_5", "Slip at curve point 5"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt2e1SignalInputs::speed, "Generator speed deviation"},
              {Wt2e1SignalInputs::pelec, "Electrical power, system base"},
          }},
          .outputs        = {{
              {Wt2e1SignalOutputs::rext, "External rotor resistance output"},
          }},
          .monitors       = {{
              {Wt2e1MonitorableVariables::rext, "p.u.", "External rotor resistance output, component base"},
              {Wt2e1MonitorableVariables::error, "p.u.", "Power error, component base"},
          }},
          .initial_values = {{
              {Wt2e1InitialValues::rext, "p.u.", "External rotor resistance output"},
              {Wt2e1InitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt2e1InitialValues::pelec, "p.u.", "Electrical power"},
          }},
      };

      static_assert(WT2E1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
