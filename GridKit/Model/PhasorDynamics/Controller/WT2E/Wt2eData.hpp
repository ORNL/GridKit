/**
 * @file Wt2eData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT2E rotor-resistance control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT2E rotor-resistance control model.
      enum class Wt2eParameters : size_t
      {
        mva,         ///< \f$S^\mathrm{base}\f$ Component power base
        Tw,          ///< \f$T_w\f$ Speed filter time constant
        Kw,          ///< \f$K_w\f$ Speed gain
        Tp,          ///< \f$T_p\f$ Power filter time constant
        Kp,          ///< \f$K_p\f$ Power gain
        Kpp,         ///< \f$K_\mathrm{pp}\f$ Proportional gain
        Kip,         ///< \f$K_\mathrm{ip}\f$ Integral gain
        Rmax,        ///< \f$R^{\max}\f$ Maximum external rotor resistance
        Rmin,        ///< \f$R^{\min}\f$ Minimum external rotor resistance
        Slip_1,      ///< \f$s_1\f$ Slip at curve point 1
        Slip_2,      ///< \f$s_2\f$ Slip at curve point 2
        Slip_3,      ///< \f$s_3\f$ Slip at curve point 3
        Slip_4,      ///< \f$s_4\f$ Slip at curve point 4
        Slip_5,      ///< \f$s_5\f$ Slip at curve point 5
        Power_Ref_1, ///< \f$P_{\mathrm{ref}1}\f$ Power at curve point 1
        Power_Ref_2, ///< \f$P_{\mathrm{ref}2}\f$ Power at curve point 2
        Power_Ref_3, ///< \f$P_{\mathrm{ref}3}\f$ Power at curve point 3
        Power_Ref_4, ///< \f$P_{\mathrm{ref}4}\f$ Power at curve point 4
        Power_Ref_5, ///< \f$P_{\mathrm{ref}5}\f$ Power at curve point 5
      };

      /// Buses for the WT2E rotor-resistance control model.
      enum class Wt2eBuses : size_t
      {
      };

      /// Signal inputs for the WT2E rotor-resistance control model.
      enum class Wt2eSignalInputs : size_t
      {
        speed, ///< Required generator speed deviation signal ID
        pelec, ///< Required electrical power signal ID
      };

      /// Signal outputs for the WT2E rotor-resistance control model.
      enum class Wt2eSignalOutputs : size_t
      {
        rext, ///< Required external rotor resistance output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt2eMonitorableVariables : size_t
      {
        rext,  ///< External rotor resistance output (component base)
        error, ///< Power error (component base)
      };

      /// Initial values for the WT2E rotor-resistance control model.
      enum class Wt2eInitialValues : size_t
      {
        rext,  ///< External rotor resistance output
        speed, ///< Generator speed deviation
        pelec, ///< Electrical power
      };

      /**
       * @brief Model data for WT2E: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt2e
       */
      template <typename real_type, typename index_type>
      using Wt2eData =
          ComponentData<real_type,
                        index_type,
                        Wt2eParameters,
                        Wt2eBuses,
                        Wt2eSignalInputs,
                        Wt2eSignalOutputs,
                        Wt2eMonitorableVariables,
                        Wt2eInitialValues>;

      /// Type of the manifest of the WT2E data
      using Wt2eManifest = ComponentManifest<Wt2eParameters,
                                             Wt2eBuses,
                                             Wt2eSignalInputs,
                                             Wt2eSignalOutputs,
                                             Wt2eMonitorableVariables,
                                             Wt2eInitialValues>;

      /// Units, symbols and descriptions of the WT2E data
      inline constexpr Wt2eManifest WT2E_MANIFEST{
          .class_name     = "Wt2e",
          .description    = "Rotor-resistance control model of a type 2 wind turbine",
          .parameters     = {{
              {Wt2eParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt2eParameters::Tw, "s", "T_w", "Speed filter time constant"},
              {Wt2eParameters::Kw, "p.u.", "K_w", "Speed gain"},
              {Wt2eParameters::Tp, "s", "T_p", "Power filter time constant"},
              {Wt2eParameters::Kp, "p.u.", "K_p", "Power gain"},
              {Wt2eParameters::Kpp, "p.u.", "K_\\mathrm{pp}", "Proportional gain"},
              {Wt2eParameters::Kip, "p.u./s", "K_\\mathrm{ip}", "Integral gain"},
              {Wt2eParameters::Rmax, "p.u.", "R^{\\max}", "Maximum external rotor resistance"},
              {Wt2eParameters::Rmin, "p.u.", "R^{\\min}", "Minimum external rotor resistance"},
              {Wt2eParameters::Slip_1, "p.u.", "s_1", "Slip at curve point 1"},
              {Wt2eParameters::Slip_2, "p.u.", "s_2", "Slip at curve point 2"},
              {Wt2eParameters::Slip_3, "p.u.", "s_3", "Slip at curve point 3"},
              {Wt2eParameters::Slip_4, "p.u.", "s_4", "Slip at curve point 4"},
              {Wt2eParameters::Slip_5, "p.u.", "s_5", "Slip at curve point 5"},
              {Wt2eParameters::Power_Ref_1, "p.u.", "P_{\\mathrm{ref}1}", "Power at curve point 1"},
              {Wt2eParameters::Power_Ref_2, "p.u.", "P_{\\mathrm{ref}2}", "Power at curve point 2"},
              {Wt2eParameters::Power_Ref_3, "p.u.", "P_{\\mathrm{ref}3}", "Power at curve point 3"},
              {Wt2eParameters::Power_Ref_4, "p.u.", "P_{\\mathrm{ref}4}", "Power at curve point 4"},
              {Wt2eParameters::Power_Ref_5, "p.u.", "P_{\\mathrm{ref}5}", "Power at curve point 5"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt2eSignalInputs::speed, "Generator speed deviation"},
              {Wt2eSignalInputs::pelec, "Electrical power, system base"},
          }},
          .outputs        = {{
              {Wt2eSignalOutputs::rext, "External rotor resistance output"},
          }},
          .monitors       = {{
              {Wt2eMonitorableVariables::rext, "p.u.", "External rotor resistance output, component base"},
              {Wt2eMonitorableVariables::error, "p.u.", "Power error, component base"},
          }},
          .initial_values = {{
              {Wt2eInitialValues::rext, "p.u.", "External rotor resistance output"},
              {Wt2eInitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt2eInitialValues::pelec, "p.u.", "Electrical power"},
          }},
      };

      static_assert(WT2E_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
