/**
 * @file Ac5cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC5C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC5C exciter model.
      enum class Ac5cParameters : size_t
      {
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf1,    ///< \f$T_\mathrm{F1}\f$ Rate feedback washout time constant
        Tf2,    ///< \f$T_\mathrm{F2}\f$ Rate feedback lag time constant
        Tf3,    ///< \f$T_\mathrm{F3}\f$ Rate feedback lead time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC5C exciter model.
      enum class Ac5cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC5C exciter model.
      enum class Ac5cSignalInputs : size_t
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

      /// Signal outputs for the AC5C exciter model.
      enum class Ac5cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac5cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        efe, ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
        va,  ///< Voltage-regulator output
      };

      /// Initial values for the AC5C exciter model.
      enum class Ac5cInitialValues : size_t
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
       * @brief Model data for AC5C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac5c
       */
      template <typename real_type, typename index_type>
      using Ac5cData =
          ComponentData<real_type,
                        index_type,
                        Ac5cParameters,
                        Ac5cBuses,
                        Ac5cSignalInputs,
                        Ac5cSignalOutputs,
                        Ac5cMonitorableVariables,
                        Ac5cInitialValues>;

      /// Type of the manifest of the AC5C data
      using Ac5cManifest = ComponentManifest<Ac5cParameters,
                                             Ac5cBuses,
                                             Ac5cSignalInputs,
                                             Ac5cSignalOutputs,
                                             Ac5cMonitorableVariables,
                                             Ac5cInitialValues>;

      /// Units, symbols and descriptions of the AC5C data
      inline constexpr Ac5cManifest AC5C_MANIFEST{
          .class_name     = "Ac5c",
          .description    = "IEEE AC5C simplified rotating-rectifier excitation-system model with selectable limiter inputs",
          .parameters     = {{
              {Ac5cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac5cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac5cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac5cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac5cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ac5cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ac5cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Ac5cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Ac5cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac5cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac5cParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ac5cParameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback washout time constant"},
              {Ac5cParameters::Tf2, "s", "T_\\mathrm{F2}", "Rate feedback lag time constant"},
              {Ac5cParameters::Tf3, "s", "T_\\mathrm{F3}", "Rate feedback lead time constant"},
              {Ac5cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac5cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac5cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac5cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac5cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac5cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac5cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac5cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac5cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac5cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac5cSignalInputs::speed, "Machine speed deviation"},
              {Ac5cSignalInputs::ifd, "Machine field current"},
              {Ac5cSignalInputs::vref, "Voltage-control reference"},
              {Ac5cSignalInputs::vs, "Stabilizer input signal"},
              {Ac5cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac5cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac5cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac5cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac5cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac5cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac5cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac5cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac5cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac5cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac5cMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
          }},
          .initial_values = {{
              {Ac5cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac5cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac5cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac5cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac5cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac5cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac5cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac5cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac5cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac5cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac5cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC5C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
