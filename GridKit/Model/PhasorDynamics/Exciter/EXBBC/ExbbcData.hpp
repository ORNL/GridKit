/**
 * @file ExbbcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXBBC exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXBBC exciter model.
      enum class ExbbcParameters : size_t
      {
        Tf,     ///< \f$T_F\f$ Voltage transducer time constant
        T1,     ///< \f$T_1\f$ Regulator denominator time constant
        T2,     ///< \f$T_2\f$ Regulator numerator time constant
        T3,     ///< \f$T_3\f$ Lead-lag numerator time constant
        T4,     ///< \f$T_4\f$ Lead-lag denominator time constant
        K,      ///< \f$K\f$ Steady-state regulator gain
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        Eefmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum field voltage at rated terminal voltage
        Eefmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage at rated terminal voltage
        Xe,     ///< \f$X_E\f$ Excitation transformer effective reactance
        Sisig,  ///< \f$I_\mathrm{sig}\f$ Supplementary signal routing
      };

      /// Buses for the EXBBC exciter model.
      enum class ExbbcBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXBBC exciter model.
      enum class ExbbcSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXBBC exciter model.
      enum class ExbbcSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ExbbcMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
      };

      /// Initial values for the EXBBC exciter model.
      enum class ExbbcInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXBBC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exbbc
       */
      template <typename real_type, typename index_type>
      using ExbbcData =
          ComponentData<real_type,
                        index_type,
                        ExbbcParameters,
                        ExbbcBuses,
                        ExbbcSignalInputs,
                        ExbbcSignalOutputs,
                        ExbbcMonitorableVariables,
                        ExbbcInitialValues>;

      /// Type of the manifest of the EXBBC data
      using ExbbcManifest = ComponentManifest<ExbbcParameters,
                                              ExbbcBuses,
                                              ExbbcSignalInputs,
                                              ExbbcSignalOutputs,
                                              ExbbcMonitorableVariables,
                                              ExbbcInitialValues>;

      /// Units, symbols and descriptions of the EXBBC data
      inline constexpr ExbbcManifest EXBBC_MANIFEST{
          .class_name     = "Exbbc",
          .description    = "Static transformer-fed excitation-system model with transient gain reduction in the regulator feedback",
          .parameters     = {{
              {ExbbcParameters::Tf, "s", "T_F", "Voltage transducer time constant"},
              {ExbbcParameters::T1, "s", "T_1", "Regulator denominator time constant"},
              {ExbbcParameters::T2, "s", "T_2", "Regulator numerator time constant"},
              {ExbbcParameters::T3, "s", "T_3", "Lead-lag numerator time constant"},
              {ExbbcParameters::T4, "s", "T_4", "Lead-lag denominator time constant"},
              {ExbbcParameters::K, "p.u.", "K", "Steady-state regulator gain"},
              {ExbbcParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {ExbbcParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {ExbbcParameters::Eefmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {ExbbcParameters::Eefmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {ExbbcParameters::Xe, "p.u.", "X_E", "Excitation transformer effective reactance"},
              {ExbbcParameters::Sisig, "integer", "I_\\mathrm{sig}", "Supplementary signal routing"},
          }},
          .buses          = {{
              {ExbbcBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ExbbcSignalInputs::ifd, "Machine field current"},
              {ExbbcSignalInputs::vref, "Voltage-control reference"},
              {ExbbcSignalInputs::vs, "Stabilizer input signal"},
              {ExbbcSignalInputs::vuel, "Under-excitation limiter input"},
              {ExbbcSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {ExbbcSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {ExbbcMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {ExbbcMonitorableVariables::vr, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {ExbbcInitialValues::efd, "p.u.", "Field-voltage output"},
              {ExbbcInitialValues::ifd, "p.u.", "Machine field current"},
              {ExbbcInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {ExbbcInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {ExbbcInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {ExbbcInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXBBC_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
