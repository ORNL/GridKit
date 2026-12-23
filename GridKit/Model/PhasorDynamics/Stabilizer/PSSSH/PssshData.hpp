/**
 * @file PssshData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PSSSH stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the PSSSH stabilizer model.
      enum class PssshParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{mach}\f$ Machine power base
        K,     ///< \f$K\f$ Main gain
        K0,    ///< \f$K_0\f$ Gain of the chain input
        K1,    ///< \f$K_1\f$ Gain of the first integrator
        K2,    ///< \f$K_2\f$ Gain of the second integrator
        K3,    ///< \f$K_3\f$ Gain of the third integrator
        K4,    ///< \f$K_4\f$ Gain of the fourth integrator
        Td,    ///< \f$T_d\f$ Input time constant
        T1,    ///< \f$T_1\f$ First integrator time constant
        T2,    ///< \f$T_2\f$ Second integrator time constant
        T3,    ///< \f$T_3\f$ Third integrator time constant
        T4,    ///< \f$T_4\f$ Fourth integrator time constant
        Vsmax, ///< \f$V_S^{\max}\f$ Maximum stabilizer output
        Vsmin, ///< \f$V_S^{\min}\f$ Minimum stabilizer output
      };

      /// Buses for the PSSSH stabilizer model.
      enum class PssshBuses : size_t
      {
      };

      /// Signal inputs for the PSSSH stabilizer model.
      enum class PssshSignalInputs : size_t
      {
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the PSSSH stabilizer model.
      enum class PssshSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class PssshMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the PSSSH stabilizer model.
      enum class PssshInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for PSSSH: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Psssh
       */
      template <typename real_type, typename index_type>
      using PssshData =
          ComponentData<real_type,
                        index_type,
                        PssshParameters,
                        PssshBuses,
                        PssshSignalInputs,
                        PssshSignalOutputs,
                        PssshMonitorableVariables,
                        PssshInitialValues>;

      /// Type of the manifest of the PSSSH data
      using PssshManifest = ComponentManifest<PssshParameters,
                                              PssshBuses,
                                              PssshSignalInputs,
                                              PssshSignalOutputs,
                                              PssshMonitorableVariables,
                                              PssshInitialValues>;

      /// Units, symbols and descriptions of the PSSSH data
      inline constexpr PssshManifest PSSSH_MANIFEST{
          .class_name     = "Psssh",
          .description    = "Siemens H-infinity stabilizer model",
          .parameters     = {{
              {PssshParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {PssshParameters::K, "p.u.", "K", "Main gain"},
              {PssshParameters::K0, "p.u.", "K_0", "Gain of the chain input"},
              {PssshParameters::K1, "p.u.", "K_1", "Gain of the first integrator"},
              {PssshParameters::K2, "p.u.", "K_2", "Gain of the second integrator"},
              {PssshParameters::K3, "p.u.", "K_3", "Gain of the third integrator"},
              {PssshParameters::K4, "p.u.", "K_4", "Gain of the fourth integrator"},
              {PssshParameters::Td, "s", "T_d", "Input time constant"},
              {PssshParameters::T1, "s", "T_1", "First integrator time constant"},
              {PssshParameters::T2, "s", "T_2", "Second integrator time constant"},
              {PssshParameters::T3, "s", "T_3", "Third integrator time constant"},
              {PssshParameters::T4, "s", "T_4", "Fourth integrator time constant"},
              {PssshParameters::Vsmax, "p.u.", "V_S^{\\max}", "Maximum stabilizer output"},
              {PssshParameters::Vsmin, "p.u.", "V_S^{\\min}", "Minimum stabilizer output"},
          }},
          .buses          = {},
          .inputs         = {{
              {PssshSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {PssshSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {PssshMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {PssshInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {PssshInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(PSSSH_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
