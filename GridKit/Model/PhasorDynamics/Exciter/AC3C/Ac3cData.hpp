/**
 * @file Ac3cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC3C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC3C exciter model.
      enum class Ac3cParameters : size_t
      {
        OEL,     ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,     ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,     ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,      ///< \f$T_R\f$ Voltage transducer time constant
        Tb,      ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,      ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,      ///< \f$K_A\f$ Voltage-regulator gain
        Ta,      ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax,   ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,   ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Te,      ///< \f$T_E\f$ Exciter time constant
        Vemin,   ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Kr,      ///< \f$K_R\f$ Field-voltage feedback gain
        Kf,      ///< \f$K_F\f$ Rate feedback gain below the break level
        Tf,      ///< \f$T_F\f$ Rate feedback time constant
        Kn,      ///< \f$K_N\f$ Rate feedback gain above the break level
        Efdn,    ///< \f$E_\mathrm{fdn}\f$ Rate feedback break level
        Kc,      ///< \f$K_C\f$ Rectifier loading factor
        Kd,      ///< \f$K_D\f$ Demagnetizing factor
        Ke,      ///< \f$K_E\f$ Exciter field resistance constant
        Vfemax,  ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        E1,      ///< \f$E_1\f$ First saturation voltage point
        SE1,     ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,      ///< \f$E_2\f$ Second saturation voltage point
        SE2,     ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kpr,     ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,     ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Kdr,     ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        Tdr,     ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vpidmax, ///< \f$V_\mathrm{PID}^{\max}\f$ Maximum PID regulator output
        Vpidmin, ///< \f$V_\mathrm{PID}^{\min}\f$ Minimum PID regulator output
        Spdmlt,  ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC3C exciter model.
      enum class Ac3cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC3C exciter model.
      enum class Ac3cSignalInputs : size_t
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

      /// Signal outputs for the AC3C exciter model.
      enum class Ac3cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac3cMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        ve,   ///< Alternator voltage behind commutation
        efe,  ///< Exciter field voltage
        vfe,  ///< Exciter field-current feedback
        vpid, ///< PID regulator output
        va,   ///< Voltage-regulator output
      };

      /// Initial values for the AC3C exciter model.
      enum class Ac3cInitialValues : size_t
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
       * @brief Model data for AC3C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac3c
       */
      template <typename real_type, typename index_type>
      using Ac3cData =
          ComponentData<real_type,
                        index_type,
                        Ac3cParameters,
                        Ac3cBuses,
                        Ac3cSignalInputs,
                        Ac3cSignalOutputs,
                        Ac3cMonitorableVariables,
                        Ac3cInitialValues>;

      /// Type of the manifest of the AC3C data
      using Ac3cManifest = ComponentManifest<Ac3cParameters,
                                             Ac3cBuses,
                                             Ac3cSignalInputs,
                                             Ac3cSignalOutputs,
                                             Ac3cMonitorableVariables,
                                             Ac3cInitialValues>;

      /// Units, symbols and descriptions of the AC3C data
      inline constexpr Ac3cManifest AC3C_MANIFEST{
          .class_name     = "Ac3c",
          .description    = "IEEE AC3C self-excited alternator-rectifier excitation-system model with a PID regulator and selectable limiter inputs",
          .parameters     = {{
              {Ac3cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac3cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac3cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac3cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac3cParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Ac3cParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Ac3cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ac3cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ac3cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Ac3cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Ac3cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac3cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac3cParameters::Kr, "p.u.", "K_R", "Field-voltage feedback gain"},
              {Ac3cParameters::Kf, "p.u.", "K_F", "Rate feedback gain below the break level"},
              {Ac3cParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Ac3cParameters::Kn, "p.u.", "K_N", "Rate feedback gain above the break level"},
              {Ac3cParameters::Efdn, "p.u.", "E_\\mathrm{fdn}", "Rate feedback break level"},
              {Ac3cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac3cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac3cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac3cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac3cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac3cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac3cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac3cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac3cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Ac3cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Ac3cParameters::Kdr, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Ac3cParameters::Tdr, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Ac3cParameters::Vpidmax, "p.u.", "V_\\mathrm{PID}^{\\max}", "Maximum PID regulator output"},
              {Ac3cParameters::Vpidmin, "p.u.", "V_\\mathrm{PID}^{\\min}", "Minimum PID regulator output"},
              {Ac3cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac3cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac3cSignalInputs::speed, "Machine speed deviation"},
              {Ac3cSignalInputs::ifd, "Machine field current"},
              {Ac3cSignalInputs::vref, "Voltage-control reference"},
              {Ac3cSignalInputs::vs, "Stabilizer input signal"},
              {Ac3cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac3cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac3cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac3cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac3cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac3cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac3cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac3cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac3cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac3cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac3cMonitorableVariables::vpid, "p.u.", "PID regulator output"},
              {Ac3cMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
          }},
          .initial_values = {{
              {Ac3cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac3cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac3cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac3cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac3cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac3cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac3cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac3cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac3cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac3cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac3cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC3C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
