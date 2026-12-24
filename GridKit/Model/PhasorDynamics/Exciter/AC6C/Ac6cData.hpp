/**
 * @file Ac6cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC6C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC6C exciter model.
      enum class Ac6cParameters : size_t
      {
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ First lead-lag denominator time constant
        Tk,     ///< \f$T_K\f$ First lead-lag numerator time constant
        Tb,     ///< \f$T_B\f$ Second lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Second lead-lag numerator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Eefmax, ///< \f$E_\mathrm{FE}^{\max}\f$ Maximum exciter field voltage at rated terminal voltage
        Eefmin, ///< \f$E_\mathrm{FE}^{\min}\f$ Minimum exciter field voltage at rated terminal voltage
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfelim, ///< \f$V_\mathrm{FE}^\mathrm{lim}\f$ Exciter field-current limiter reference
        Kh,     ///< \f$K_H\f$ Exciter field-current limiter gain
        Vhmax,  ///< \f$V_H^{\max}\f$ Maximum exciter field-current limiter signal
        Th,     ///< \f$T_H\f$ Field-current limiter denominator time constant
        Tj,     ///< \f$T_J\f$ Field-current limiter numerator time constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC6C exciter model.
      enum class Ac6cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC6C exciter model.
      enum class Ac6cSignalInputs : size_t
      {
        speed,   ///< Optional machine speed deviation signal ID
        ifd,     ///< Optional machine field current signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the AC6C exciter model.
      enum class Ac6cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac6cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        efe, ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
        va,  ///< Voltage-regulator output
      };

      /// Initial values for the AC6C exciter model.
      enum class Ac6cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        speed,   ///< Machine speed deviation
        ifd,     ///< Machine field current
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
        ve,      ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for AC6C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac6c
       */
      template <typename real_type, typename index_type>
      using Ac6cData =
          ComponentData<real_type,
                        index_type,
                        Ac6cParameters,
                        Ac6cBuses,
                        Ac6cSignalInputs,
                        Ac6cSignalOutputs,
                        Ac6cMonitorableVariables,
                        Ac6cInitialValues>;

      /// Type of the manifest of the AC6C data
      using Ac6cManifest = ComponentManifest<Ac6cParameters,
                                             Ac6cBuses,
                                             Ac6cSignalInputs,
                                             Ac6cSignalOutputs,
                                             Ac6cMonitorableVariables,
                                             Ac6cInitialValues>;

      /// Units, symbols and descriptions of the AC6C data
      inline constexpr Ac6cManifest AC6C_MANIFEST{
          .class_name     = "Ac6c",
          .description    = "IEEE AC6C alternator-rectifier excitation-system model with a system-supplied regulator and selectable limiter inputs",
          .parameters     = {{
              {Ac6cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac6cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac6cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac6cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac6cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ac6cParameters::Ta, "s", "T_A", "First lead-lag denominator time constant"},
              {Ac6cParameters::Tk, "s", "T_K", "First lead-lag numerator time constant"},
              {Ac6cParameters::Tb, "s", "T_B", "Second lead-lag denominator time constant"},
              {Ac6cParameters::Tc, "s", "T_C", "Second lead-lag numerator time constant"},
              {Ac6cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Ac6cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Ac6cParameters::Eefmax, "p.u.", "E_\\mathrm{FE}^{\\max}", "Maximum exciter field voltage at rated terminal voltage"},
              {Ac6cParameters::Eefmin, "p.u.", "E_\\mathrm{FE}^{\\min}", "Minimum exciter field voltage at rated terminal voltage"},
              {Ac6cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac6cParameters::Vfelim, "p.u.", "V_\\mathrm{FE}^\\mathrm{lim}", "Exciter field-current limiter reference"},
              {Ac6cParameters::Kh, "p.u.", "K_H", "Exciter field-current limiter gain"},
              {Ac6cParameters::Vhmax, "p.u.", "V_H^{\\max}", "Maximum exciter field-current limiter signal"},
              {Ac6cParameters::Th, "s", "T_H", "Field-current limiter denominator time constant"},
              {Ac6cParameters::Tj, "s", "T_J", "Field-current limiter numerator time constant"},
              {Ac6cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac6cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac6cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac6cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac6cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac6cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac6cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac6cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac6cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac6cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac6cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac6cSignalInputs::speed, "Machine speed deviation"},
              {Ac6cSignalInputs::ifd, "Machine field current"},
              {Ac6cSignalInputs::vref, "Voltage-control reference"},
              {Ac6cSignalInputs::vs, "Stabilizer input signal"},
              {Ac6cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac6cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac6cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac6cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac6cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac6cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac6cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac6cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac6cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac6cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac6cMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
          }},
          .initial_values = {{
              {Ac6cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac6cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac6cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac6cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac6cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac6cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac6cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac6cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac6cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac6cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac6cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC6C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
