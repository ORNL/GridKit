/**
 * @file Ac1cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC1C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC1C exciter model.
      enum class Ac1cParameters : size_t
      {
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Eefmax, ///< \f$E_\mathrm{FE}^{\max}\f$ Maximum exciter field voltage
        Eefmin, ///< \f$E_\mathrm{FE}^{\min}\f$ Minimum exciter field voltage
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC1C exciter model.
      enum class Ac1cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC1C exciter model.
      enum class Ac1cSignalInputs : size_t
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

      /// Signal outputs for the AC1C exciter model.
      enum class Ac1cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac1cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        efe, ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
        va,  ///< Voltage-regulator output
      };

      /// Initial values for the AC1C exciter model.
      enum class Ac1cInitialValues : size_t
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
       * @brief Model data for AC1C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac1c
       */
      template <typename real_type, typename index_type>
      using Ac1cData =
          ComponentData<real_type,
                        index_type,
                        Ac1cParameters,
                        Ac1cBuses,
                        Ac1cSignalInputs,
                        Ac1cSignalOutputs,
                        Ac1cMonitorableVariables,
                        Ac1cInitialValues>;

      /// Type of the manifest of the AC1C data
      using Ac1cManifest = ComponentManifest<Ac1cParameters,
                                             Ac1cBuses,
                                             Ac1cSignalInputs,
                                             Ac1cSignalOutputs,
                                             Ac1cMonitorableVariables,
                                             Ac1cInitialValues>;

      /// Units, symbols and descriptions of the AC1C data
      inline constexpr Ac1cManifest AC1C_MANIFEST{
          .class_name     = "Ac1c",
          .description    = "IEEE AC1C alternator-rectifier excitation-system model with selectable limiter inputs",
          .parameters     = {{
              {Ac1cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac1cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac1cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac1cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac1cParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Ac1cParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Ac1cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ac1cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ac1cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Ac1cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Ac1cParameters::Eefmax, "p.u.", "E_\\mathrm{FE}^{\\max}", "Maximum exciter field voltage"},
              {Ac1cParameters::Eefmin, "p.u.", "E_\\mathrm{FE}^{\\min}", "Minimum exciter field voltage"},
              {Ac1cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac1cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac1cParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ac1cParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Ac1cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac1cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac1cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac1cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac1cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac1cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac1cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac1cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac1cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac1cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac1cSignalInputs::speed, "Machine speed deviation"},
              {Ac1cSignalInputs::ifd, "Machine field current"},
              {Ac1cSignalInputs::vref, "Voltage-control reference"},
              {Ac1cSignalInputs::vs, "Stabilizer input signal"},
              {Ac1cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac1cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac1cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac1cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac1cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac1cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac1cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac1cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac1cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac1cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac1cMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
          }},
          .initial_values = {{
              {Ac1cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac1cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac1cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac1cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac1cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac1cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac1cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac1cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac1cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac1cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac1cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC1C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
