/**
 * @file Wt2pData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT2P aerodynamic model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT2P aerodynamic model.
      enum class Wt2pParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Kdroop, ///< \f$K_\mathrm{droop}\f$ Droop gain
        Kp,     ///< \f$K_P\f$ Proportional gain
        Ki,     ///< \f$K_I\f$ Integral gain
        T1,     ///< \f$T_1\f$ First lag time constant
        T2,     ///< \f$T_2\f$ Second lag time constant
        Tpe,    ///< \f$T_\mathrm{PE}\f$ Power filter time constant
        Pimax,  ///< \f$\mathit{PI}^{\max}\f$ Maximum controller output
        Pimin,  ///< \f$\mathit{PI}^{\min}\f$ Minimum controller output
        Kw,     ///< \f$K_\omega\f$ Speed gain
      };

      /// Buses for the WT2P aerodynamic model.
      enum class Wt2pBuses : size_t
      {
      };

      /// Signal inputs for the WT2P aerodynamic model.
      enum class Wt2pSignalInputs : size_t
      {
        speed, ///< Required generator speed deviation signal ID
        pelec, ///< Required electrical power signal ID
        wref,  ///< Optional speed reference, deviation from synchronous speed signal ID
        pref,  ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the WT2P aerodynamic model.
      enum class Wt2pSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt2pMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        pc,    ///< Limited controller output (component base)
      };

      /// Initial values for the WT2P aerodynamic model.
      enum class Wt2pInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Generator speed deviation
        pelec, ///< Electrical power
        wref,  ///< Speed reference, deviation from synchronous speed
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for WT2P: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt2p
       */
      template <typename real_type, typename index_type>
      using Wt2pData =
          ComponentData<real_type,
                        index_type,
                        Wt2pParameters,
                        Wt2pBuses,
                        Wt2pSignalInputs,
                        Wt2pSignalOutputs,
                        Wt2pMonitorableVariables,
                        Wt2pInitialValues>;

      /// Type of the manifest of the WT2P data
      using Wt2pManifest = ComponentManifest<Wt2pParameters,
                                             Wt2pBuses,
                                             Wt2pSignalInputs,
                                             Wt2pSignalOutputs,
                                             Wt2pMonitorableVariables,
                                             Wt2pInitialValues>;

      /// Units, symbols and descriptions of the WT2P data
      inline constexpr Wt2pManifest WT2P_MANIFEST{
          .class_name     = "Wt2p",
          .description    = "Pseudo-governor model of type 2 wind turbines",
          .parameters     = {{
              {Wt2pParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt2pParameters::Kdroop, "p.u.", "K_\\mathrm{droop}", "Droop gain"},
              {Wt2pParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Wt2pParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {Wt2pParameters::T1, "s", "T_1", "First lag time constant"},
              {Wt2pParameters::T2, "s", "T_2", "Second lag time constant"},
              {Wt2pParameters::Tpe, "s", "T_\\mathrm{PE}", "Power filter time constant"},
              {Wt2pParameters::Pimax, "p.u.", "\\mathit{PI}^{\\max}", "Maximum controller output"},
              {Wt2pParameters::Pimin, "p.u.", "\\mathit{PI}^{\\min}", "Minimum controller output"},
              {Wt2pParameters::Kw, "p.u.", "K_\\omega", "Speed gain"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt2pSignalInputs::speed, "Generator speed deviation"},
              {Wt2pSignalInputs::pelec, "Electrical power, system base"},
              {Wt2pSignalInputs::wref, "Speed reference, deviation from synchronous speed"},
              {Wt2pSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {Wt2pSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Wt2pMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Wt2pMonitorableVariables::pc, "p.u.", "Limited controller output, component base"},
          }},
          .initial_values = {{
              {Wt2pInitialValues::pmech, "p.u.", "Mechanical power output"},
              {Wt2pInitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt2pInitialValues::pelec, "p.u.", "Electrical power"},
              {Wt2pInitialValues::wref, "p.u.", "Speed reference, deviation from synchronous speed"},
              {Wt2pInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(WT2P_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
