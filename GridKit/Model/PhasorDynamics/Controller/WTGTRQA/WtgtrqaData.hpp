/**
 * @file WtgtrqaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGTRQA torque-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WTGTRQA torque-control model.
      enum class WtgtrqaParameters : size_t
      {
        Flag,    ///< \f$s_T\f$ Controller input selector
        Kip,     ///< \f$K_\mathrm{ip}\f$ Integral gain
        Kpp,     ///< \f$K_\mathrm{pp}\f$ Proportional gain
        Tp,      ///< \f$T_p\f$ Power measurement lag time constant
        Twref,   ///< \f$T_{\omega\mathrm{ref}}\f$ Speed reference time constant
        Temax,   ///< \f$T_\mathrm{e}^{\max}\f$ Maximum torque
        Temin,   ///< \f$T_\mathrm{e}^{\min}\f$ Minimum torque
        P1,      ///< \f$P_1\f$ Power at lookup point 1
        Speed1,  ///< \f$\omega_1\f$ Speed at lookup point 1
        P2,      ///< \f$P_2\f$ Power at lookup point 2
        Speed2,  ///< \f$\omega_2\f$ Speed at lookup point 2
        P3,      ///< \f$P_3\f$ Power at lookup point 3
        Speed3,  ///< \f$\omega_3\f$ Speed at lookup point 3
        P4,      ///< \f$P_4\f$ Power at lookup point 4
        Speed4,  ///< \f$\omega_4\f$ Speed at lookup point 4
        MVABase, ///< \f$S^\mathrm{base}\f$ Component power base
      };

      /// Buses for the WTGTRQA torque-control model.
      enum class WtgtrqaBuses : size_t
      {
      };

      /// Signal inputs for the WTGTRQA torque-control model.
      enum class WtgtrqaSignalInputs : size_t
      {
        pelec,  ///< Required electrical power signal ID
        speedg, ///< Required generator speed, absolute per unit signal ID
        pref0,  ///< Optional active-power reference of the turbine signal ID
        sdip,   ///< Optional voltage-dip gate signal ID
      };

      /// Signal outputs for the WTGTRQA torque-control model.
      enum class WtgtrqaSignalOutputs : size_t
      {
        pref, ///< Required active-power reference output signal ID
        wref, ///< Optional speed reference output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgtrqaMonitorableVariables : size_t
      {
        pref, ///< Active-power reference output (system base)
        wref, ///< Speed reference (absolute)
        te,   ///< Torque command (component base)
      };

      /// Initial values for the WTGTRQA torque-control model.
      enum class WtgtrqaInitialValues : size_t
      {
        pref,   ///< Active-power reference output
        wref,   ///< Speed reference output, absolute per unit
        pelec,  ///< Electrical power
        speedg, ///< Generator speed, absolute per unit
        sdip,   ///< Voltage-dip gate
        pref0,  ///< Active-power reference of the turbine
      };

      /**
       * @brief Model data for WTGTRQA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgtrqa
       */
      template <typename real_type, typename index_type>
      using WtgtrqaData =
          ComponentData<real_type,
                        index_type,
                        WtgtrqaParameters,
                        WtgtrqaBuses,
                        WtgtrqaSignalInputs,
                        WtgtrqaSignalOutputs,
                        WtgtrqaMonitorableVariables,
                        WtgtrqaInitialValues>;

      /// Type of the manifest of the WTGTRQA data
      using WtgtrqaManifest = ComponentManifest<WtgtrqaParameters,
                                                WtgtrqaBuses,
                                                WtgtrqaSignalInputs,
                                                WtgtrqaSignalOutputs,
                                                WtgtrqaMonitorableVariables,
                                                WtgtrqaInitialValues>;

      /// Units, symbols and descriptions of the WTGTRQA data
      inline constexpr WtgtrqaManifest WTGTRQA_MANIFEST{
          .class_name     = "Wtgtrqa",
          .description    = "Wind-turbine torque controller with a power-dependent speed reference",
          .parameters     = {{
              {WtgtrqaParameters::Flag, "integer", "s_T", "Controller input selector"},
              {WtgtrqaParameters::Kip, "p.u./s", "K_\\mathrm{ip}", "Integral gain"},
              {WtgtrqaParameters::Kpp, "p.u.", "K_\\mathrm{pp}", "Proportional gain"},
              {WtgtrqaParameters::Tp, "s", "T_p", "Power measurement lag time constant"},
              {WtgtrqaParameters::Twref, "s", "T_{\\omega\\mathrm{ref}}", "Speed reference time constant"},
              {WtgtrqaParameters::Temax, "p.u.", "T_\\mathrm{e}^{\\max}", "Maximum torque"},
              {WtgtrqaParameters::Temin, "p.u.", "T_\\mathrm{e}^{\\min}", "Minimum torque"},
              {WtgtrqaParameters::P1, "p.u.", "P_1", "Power at lookup point 1"},
              {WtgtrqaParameters::Speed1, "p.u.", "\\omega_1", "Speed at lookup point 1"},
              {WtgtrqaParameters::P2, "p.u.", "P_2", "Power at lookup point 2"},
              {WtgtrqaParameters::Speed2, "p.u.", "\\omega_2", "Speed at lookup point 2"},
              {WtgtrqaParameters::P3, "p.u.", "P_3", "Power at lookup point 3"},
              {WtgtrqaParameters::Speed3, "p.u.", "\\omega_3", "Speed at lookup point 3"},
              {WtgtrqaParameters::P4, "p.u.", "P_4", "Power at lookup point 4"},
              {WtgtrqaParameters::Speed4, "p.u.", "\\omega_4", "Speed at lookup point 4"},
              {WtgtrqaParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgtrqaSignalInputs::pelec, "Electrical power, system base"},
              {WtgtrqaSignalInputs::speedg, "Generator speed, absolute per unit"},
              {WtgtrqaSignalInputs::pref0, "Active-power reference of the turbine, system base"},
              {WtgtrqaSignalInputs::sdip, "Voltage-dip gate"},
          }},
          .outputs        = {{
              {WtgtrqaSignalOutputs::pref, "Active-power reference output"},
              {WtgtrqaSignalOutputs::wref, "Speed reference output, absolute per unit"},
          }},
          .monitors       = {{
              {WtgtrqaMonitorableVariables::pref, "p.u.", "Active-power reference output, system base"},
              {WtgtrqaMonitorableVariables::wref, "p.u.", "Speed reference, absolute"},
              {WtgtrqaMonitorableVariables::te, "p.u.", "Torque command, component base"},
          }},
          .initial_values = {{
              {WtgtrqaInitialValues::pref, "p.u.", "Active-power reference output"},
              {WtgtrqaInitialValues::wref, "p.u.", "Speed reference output, absolute per unit"},
              {WtgtrqaInitialValues::pelec, "p.u.", "Electrical power"},
              {WtgtrqaInitialValues::speedg, "p.u.", "Generator speed, absolute per unit"},
              {WtgtrqaInitialValues::sdip, "-", "Voltage-dip gate"},
              {WtgtrqaInitialValues::pref0, "p.u.", "Active-power reference of the turbine"},
          }},
      };

      static_assert(WTGTRQA_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
