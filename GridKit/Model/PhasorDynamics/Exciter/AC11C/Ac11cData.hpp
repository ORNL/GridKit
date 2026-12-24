/**
 * @file Ac11cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC11C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC11C exciter model.
      enum class Ac11cParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        VOS,    ///< \f$I_\mathrm{vos}\f$ Stabilizer input location
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,    ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kpa,    ///< \f$K_\mathrm{PA}\f$ Regulator proportional gain
        Tia,    ///< \f$T_\mathrm{IA}\f$ Regulator integral time constant
        KPU,    ///< \f$K_\mathrm{PU}\f$ Under-excitation regulator proportional gain
        TIU,    ///< \f$T_\mathrm{IU}\f$ Under-excitation regulator integral time constant
        Kb,     ///< \f$K_B\f$ Regulator lead gain
        Tb,     ///< \f$T_B\f$ Regulator lead time constant
        KPO,    ///< \f$K_\mathrm{PO}\f$ Over-excitation regulator proportional gain
        TIO,    ///< \f$T_\mathrm{IO}\f$ Over-excitation regulator integral time constant
        VRSmax, ///< \f$V_\mathrm{RS}^{\max}\f$ Maximum stabilizer path output
        VRSmin, ///< \f$V_\mathrm{RS}^{\min}\f$ Minimum stabilizer path output
        VRmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        VRmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum controller output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum controller output
        Te,     ///< \f$T_E\f$ Exciter time constant
        KC,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        KP,     ///< \f$K_P\f$ Potential source gain
        KI,     ///< \f$K_I\f$ Current gain of the first source
        XL,     ///< \f$X_L\f$ Potential source reactance
        ThetaP, ///< \f$\theta_P\f$ Potential source phase angle
        KC1,    ///< \f$K_\mathrm{C1}\f$ Potential source rectifier loading factor
        VbMax1, ///< \f$V_\mathrm{B1}^{\max}\f$ Maximum rectified voltage of the first source
        KI2,    ///< \f$K_\mathrm{I2}\f$ Current gain of the second source
        KC2,    ///< \f$K_\mathrm{C2}\f$ Current source rectifier loading factor
        VbMax2, ///< \f$V_\mathrm{B2}^{\max}\f$ Maximum rectified voltage of the second source
        KBOOST, ///< \f$K_\mathrm{BOOST}\f$ Constant boost source voltage
        VBOOST, ///< \f$V_\mathrm{BOOST}\f$ Terminal voltage below which the boost source is in service
      };

      /// Buses for the AC11C exciter model.
      enum class Ac11cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC11C exciter model.
      enum class Ac11cSignalInputs : size_t
      {
        ifd,     ///< Optional machine field current signal ID
        ir,      ///< Optional machine terminal current, real component signal ID
        ii,      ///< Optional machine terminal current, imaginary component signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the AC11C exciter model.
      enum class Ac11cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac11cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        efe, ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
        vr,  ///< Regulator output
        va,  ///< Controller output
        vb1, ///< Rectified voltage of the first source
        vb2, ///< Rectified voltage of the second source
      };

      /// Initial values for the AC11C exciter model.
      enum class Ac11cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        ifd,     ///< Machine field current
        ir,      ///< Machine terminal current, real component
        ii,      ///< Machine terminal current, imaginary component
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
       * @brief Model data for AC11C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac11c
       */
      template <typename real_type, typename index_type>
      using Ac11cData =
          ComponentData<real_type,
                        index_type,
                        Ac11cParameters,
                        Ac11cBuses,
                        Ac11cSignalInputs,
                        Ac11cSignalOutputs,
                        Ac11cMonitorableVariables,
                        Ac11cInitialValues>;

      /// Type of the manifest of the AC11C data
      using Ac11cManifest = ComponentManifest<Ac11cParameters,
                                              Ac11cBuses,
                                              Ac11cSignalInputs,
                                              Ac11cSignalOutputs,
                                              Ac11cMonitorableVariables,
                                              Ac11cInitialValues>;

      /// Units, symbols and descriptions of the AC11C data
      inline constexpr Ac11cManifest AC11C_MANIFEST{
          .class_name     = "Ac11c",
          .description    = "IEEE AC11C alternator-rectifier excitation-system model with limiter-dependent PI regulators and a boost source",
          .parameters     = {{
              {Ac11cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ac11cParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {Ac11cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac11cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac11cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac11cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {Ac11cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac11cParameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Regulator proportional gain"},
              {Ac11cParameters::Tia, "s", "T_\\mathrm{IA}", "Regulator integral time constant"},
              {Ac11cParameters::KPU, "p.u.", "K_\\mathrm{PU}", "Under-excitation regulator proportional gain"},
              {Ac11cParameters::TIU, "s", "T_\\mathrm{IU}", "Under-excitation regulator integral time constant"},
              {Ac11cParameters::Kb, "p.u.", "K_B", "Regulator lead gain"},
              {Ac11cParameters::Tb, "s", "T_B", "Regulator lead time constant"},
              {Ac11cParameters::KPO, "p.u.", "K_\\mathrm{PO}", "Over-excitation regulator proportional gain"},
              {Ac11cParameters::TIO, "s", "T_\\mathrm{IO}", "Over-excitation regulator integral time constant"},
              {Ac11cParameters::VRSmax, "p.u.", "V_\\mathrm{RS}^{\\max}", "Maximum stabilizer path output"},
              {Ac11cParameters::VRSmin, "p.u.", "V_\\mathrm{RS}^{\\min}", "Minimum stabilizer path output"},
              {Ac11cParameters::VRmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Ac11cParameters::VRmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Ac11cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum controller output"},
              {Ac11cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum controller output"},
              {Ac11cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac11cParameters::KC, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac11cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac11cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac11cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac11cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac11cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac11cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac11cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac11cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac11cParameters::KP, "p.u.", "K_P", "Potential source gain"},
              {Ac11cParameters::KI, "p.u.", "K_I", "Current gain of the first source"},
              {Ac11cParameters::XL, "p.u.", "X_L", "Potential source reactance"},
              {Ac11cParameters::ThetaP, "deg", "\\theta_P", "Potential source phase angle"},
              {Ac11cParameters::KC1, "p.u.", "K_\\mathrm{C1}", "Potential source rectifier loading factor"},
              {Ac11cParameters::VbMax1, "p.u.", "V_\\mathrm{B1}^{\\max}", "Maximum rectified voltage of the first source"},
              {Ac11cParameters::KI2, "p.u.", "K_\\mathrm{I2}", "Current gain of the second source"},
              {Ac11cParameters::KC2, "p.u.", "K_\\mathrm{C2}", "Current source rectifier loading factor"},
              {Ac11cParameters::VbMax2, "p.u.", "V_\\mathrm{B2}^{\\max}", "Maximum rectified voltage of the second source"},
              {Ac11cParameters::KBOOST, "p.u.", "K_\\mathrm{BOOST}", "Constant boost source voltage"},
              {Ac11cParameters::VBOOST, "p.u.", "V_\\mathrm{BOOST}", "Terminal voltage below which the boost source is in service"},
          }},
          .buses          = {{
              {Ac11cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac11cSignalInputs::ifd, "Machine field current"},
              {Ac11cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ac11cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ac11cSignalInputs::vref, "Voltage-control reference"},
              {Ac11cSignalInputs::vs, "Stabilizer input signal"},
              {Ac11cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac11cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac11cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac11cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac11cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac11cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac11cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac11cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac11cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac11cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac11cMonitorableVariables::vr, "p.u.", "Regulator output"},
              {Ac11cMonitorableVariables::va, "p.u.", "Controller output"},
              {Ac11cMonitorableVariables::vb1, "p.u.", "Rectified voltage of the first source"},
              {Ac11cMonitorableVariables::vb2, "p.u.", "Rectified voltage of the second source"},
          }},
          .initial_values = {{
              {Ac11cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac11cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac11cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ac11cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ac11cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac11cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac11cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac11cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac11cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac11cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac11cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac11cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC11C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
