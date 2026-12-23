/**
 * @file Wt12a1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT12A1 aerodynamic model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT12A1 aerodynamic model.
      enum class Wt12a1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Kdroop, ///< \f$K_\mathrm{droop}\f$ Droop gain
        Kp,     ///< \f$K_P\f$ Proportional gain
        Ti,     ///< \f$T_I\f$ Integrator time constant
        T1,     ///< \f$T_1\f$ First lag time constant
        T2,     ///< \f$T_2\f$ Second lag time constant
        Tpe,    ///< \f$T_\mathrm{PE}\f$ Power filter time constant
        Pimax,  ///< \f$\mathit{PI}^{\max}\f$ Maximum controller output
        Pimin,  ///< \f$\mathit{PI}^{\min}\f$ Minimum controller output
        Ki,     ///< \f$K_\mathrm{i}\f$ Integral gain
        Kw,     ///< \f$K_\omega\f$ Speed gain
      };

      /// Buses for the WT12A1 aerodynamic model.
      enum class Wt12a1Buses : size_t
      {
      };

      /// Signal inputs for the WT12A1 aerodynamic model.
      enum class Wt12a1SignalInputs : size_t
      {
        speed, ///< Required generator speed deviation signal ID
        pelec, ///< Required electrical power signal ID
        wref,  ///< Optional speed reference, deviation from synchronous speed signal ID
        pref,  ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the WT12A1 aerodynamic model.
      enum class Wt12a1SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt12a1MonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        pc,    ///< Limited controller output (component base)
      };

      /// Initial values for the WT12A1 aerodynamic model.
      enum class Wt12a1InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Generator speed deviation
        pelec, ///< Electrical power
        wref,  ///< Speed reference, deviation from synchronous speed
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for WT12A1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt12a1
       */
      template <typename real_type, typename index_type>
      using Wt12a1Data =
          ComponentData<real_type,
                        index_type,
                        Wt12a1Parameters,
                        Wt12a1Buses,
                        Wt12a1SignalInputs,
                        Wt12a1SignalOutputs,
                        Wt12a1MonitorableVariables,
                        Wt12a1InitialValues>;

      /// Type of the manifest of the WT12A1 data
      using Wt12a1Manifest = ComponentManifest<Wt12a1Parameters,
                                               Wt12a1Buses,
                                               Wt12a1SignalInputs,
                                               Wt12a1SignalOutputs,
                                               Wt12a1MonitorableVariables,
                                               Wt12a1InitialValues>;

      /// Units, symbols and descriptions of the WT12A1 data
      inline constexpr Wt12a1Manifest WT12A1_MANIFEST{
          .class_name     = "Wt12a1",
          .description    = "Pseudo-governor model of type 1 and type 2 wind turbines",
          .parameters     = {{
              {Wt12a1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt12a1Parameters::Kdroop, "p.u.", "K_\\mathrm{droop}", "Droop gain"},
              {Wt12a1Parameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Wt12a1Parameters::Ti, "s", "T_I", "Integrator time constant"},
              {Wt12a1Parameters::T1, "s", "T_1", "First lag time constant"},
              {Wt12a1Parameters::T2, "s", "T_2", "Second lag time constant"},
              {Wt12a1Parameters::Tpe, "s", "T_\\mathrm{PE}", "Power filter time constant"},
              {Wt12a1Parameters::Pimax, "p.u.", "\\mathit{PI}^{\\max}", "Maximum controller output"},
              {Wt12a1Parameters::Pimin, "p.u.", "\\mathit{PI}^{\\min}", "Minimum controller output"},
              {Wt12a1Parameters::Ki, "p.u./s", "K_\\mathrm{i}", "Integral gain"},
              {Wt12a1Parameters::Kw, "p.u.", "K_\\omega", "Speed gain"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt12a1SignalInputs::speed, "Generator speed deviation"},
              {Wt12a1SignalInputs::pelec, "Electrical power, system base"},
              {Wt12a1SignalInputs::wref, "Speed reference, deviation from synchronous speed"},
              {Wt12a1SignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {Wt12a1SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Wt12a1MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Wt12a1MonitorableVariables::pc, "p.u.", "Limited controller output, component base"},
          }},
          .initial_values = {{
              {Wt12a1InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Wt12a1InitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt12a1InitialValues::pelec, "p.u.", "Electrical power"},
              {Wt12a1InitialValues::wref, "p.u.", "Speed reference, deviation from synchronous speed"},
              {Wt12a1InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(WT12A1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
