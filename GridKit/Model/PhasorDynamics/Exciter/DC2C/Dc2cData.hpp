/**
 * @file Dc2cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DC2C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the DC2C exciter model.
      enum class Dc2cParameters : size_t
      {
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf1,    ///< \f$T_{F1}\f$ Rate feedback time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Vemax,  ///< \f$V_E^{\max}\f$ Maximum exciter voltage
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum exciter voltage
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the DC2C exciter model.
      enum class Dc2cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the DC2C exciter model.
      enum class Dc2cSignalInputs : size_t
      {
        speed,   ///< Optional machine speed deviation signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the DC2C exciter model.
      enum class Dc2cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Dc2cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Exciter voltage
        vr,  ///< Regulator output
      };

      /// Initial values for the DC2C exciter model.
      enum class Dc2cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        speed,   ///< Machine speed deviation
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
      };

      /**
       * @brief Model data for DC2C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Dc2c
       */
      template <typename real_type, typename index_type>
      using Dc2cData =
          ComponentData<real_type,
                        index_type,
                        Dc2cParameters,
                        Dc2cBuses,
                        Dc2cSignalInputs,
                        Dc2cSignalOutputs,
                        Dc2cMonitorableVariables,
                        Dc2cInitialValues>;

      /// Type of the manifest of the DC2C data
      using Dc2cManifest = ComponentManifest<Dc2cParameters,
                                             Dc2cBuses,
                                             Dc2cSignalInputs,
                                             Dc2cSignalOutputs,
                                             Dc2cMonitorableVariables,
                                             Dc2cInitialValues>;

      /// Units, symbols and descriptions of the DC2C data
      inline constexpr Dc2cManifest DC2C_MANIFEST{
          .class_name     = "Dc2c",
          .description    = "IEEE DC2C DC-commutator excitation-system model with a bus-fed regulator and selectable limiter inputs",
          .parameters     = {{
              {Dc2cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Dc2cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Dc2cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Dc2cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Dc2cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Dc2cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Dc2cParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Dc2cParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Dc2cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Dc2cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Dc2cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Dc2cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Dc2cParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Dc2cParameters::Tf1, "s", "T_{F1}", "Rate feedback time constant"},
              {Dc2cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Dc2cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Dc2cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Dc2cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Dc2cParameters::Vemax, "p.u.", "V_E^{\\max}", "Maximum exciter voltage"},
              {Dc2cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum exciter voltage"},
              {Dc2cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Dc2cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Dc2cSignalInputs::speed, "Machine speed deviation"},
              {Dc2cSignalInputs::vref, "Voltage-control reference"},
              {Dc2cSignalInputs::vs, "Stabilizer input signal"},
              {Dc2cSignalInputs::vuel, "Under-excitation limiter input"},
              {Dc2cSignalInputs::voel, "Over-excitation limiter input"},
              {Dc2cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Dc2cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Dc2cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Dc2cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Dc2cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Dc2cMonitorableVariables::ve, "p.u.", "Exciter voltage"},
              {Dc2cMonitorableVariables::vr, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {Dc2cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Dc2cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Dc2cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Dc2cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Dc2cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Dc2cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Dc2cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Dc2cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Dc2cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(DC2C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
