/**
 * @file Ac4cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC4C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC4C exciter model.
      enum class Ac4cParameters : size_t
      {
        OEL,   ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,   ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,   ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        ViMax, ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin, ///< \f$V_I^{\min}\f$ Minimum voltage error
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at zero field current
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
      };

      /// Buses for the AC4C exciter model.
      enum class Ac4cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC4C exciter model.
      enum class Ac4cSignalInputs : size_t
      {
        ifd,     ///< Optional machine field current signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the AC4C exciter model.
      enum class Ac4cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac4cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
      };

      /// Initial values for the AC4C exciter model.
      enum class Ac4cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        ifd,     ///< Machine field current
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
      };

      /**
       * @brief Model data for AC4C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac4c
       */
      template <typename real_type, typename index_type>
      using Ac4cData =
          ComponentData<real_type,
                        index_type,
                        Ac4cParameters,
                        Ac4cBuses,
                        Ac4cSignalInputs,
                        Ac4cSignalOutputs,
                        Ac4cMonitorableVariables,
                        Ac4cInitialValues>;

      /// Type of the manifest of the AC4C data
      using Ac4cManifest = ComponentManifest<Ac4cParameters,
                                             Ac4cBuses,
                                             Ac4cSignalInputs,
                                             Ac4cSignalOutputs,
                                             Ac4cMonitorableVariables,
                                             Ac4cInitialValues>;

      /// Units, symbols and descriptions of the AC4C data
      inline constexpr Ac4cManifest AC4C_MANIFEST{
          .class_name     = "Ac4c",
          .description    = "IEEE AC4C alternator-supplied controlled-rectifier excitation-system model with selectable limiter inputs",
          .parameters     = {{
              {Ac4cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac4cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac4cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac4cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac4cParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Ac4cParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Ac4cParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Ac4cParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Ac4cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ac4cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ac4cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at zero field current"},
              {Ac4cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage"},
              {Ac4cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
          }},
          .buses          = {{
              {Ac4cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac4cSignalInputs::ifd, "Machine field current"},
              {Ac4cSignalInputs::vref, "Voltage-control reference"},
              {Ac4cSignalInputs::vs, "Stabilizer input signal"},
              {Ac4cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac4cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac4cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac4cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac4cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac4cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac4cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac4cMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ac4cMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Ac4cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac4cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac4cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac4cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac4cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac4cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac4cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac4cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac4cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(AC4C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
