/**
 * @file Esst4bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESST4B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESST4B exciter model.
      enum class Esst4bParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,       ///< \f$K_\mathrm{pr}\f$ Outer regulator proportional gain
        Kir,       ///< \f$K_\mathrm{ir}\f$ Outer regulator integral gain
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum outer regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum outer regulator output
        Ta,        ///< \f$T_A\f$ Regulator lag time constant
        Kpm,       ///< \f$K_\mathrm{pm}\f$ Inner regulator proportional gain
        Kim,       ///< \f$K_\mathrm{im}\f$ Inner regulator integral gain
        VmMax,     ///< \f$V_M^{\max}\f$ Maximum inner regulator output
        VmMin,     ///< \f$V_M^{\min}\f$ Minimum inner regulator output
        Kg,        ///< \f$K_G\f$ Field-voltage feedback gain
        Kp,        ///< \f$K_P\f$ Potential source gain
        Ki,        ///< \f$K_I\f$ Current source gain
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        Xl,        ///< \f$X_L\f$ Potential source reactance
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        VgMax,     ///< \f$V_G^{\max}\f$ Maximum field-voltage feedback
      };

      /// Buses for the ESST4B exciter model.
      enum class Esst4bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESST4B exciter model.
      enum class Esst4bSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        voel, ///< Optional over-excitation limiter input signal ID
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
      };

      /// Signal outputs for the ESST4B exciter model.
      enum class Esst4bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esst4bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vm,  ///< Inner regulator output
        vc,  ///< Filtered terminal voltage
        va,  ///< Lagged outer regulator output
        vr,  ///< Outer regulator output
        vg,  ///< Field-voltage feedback
        vlv, ///< Low-value gate output
        ve,  ///< Source voltage magnitude
        vb,  ///< Rectified source voltage
        in,  ///< Normalized rectifier loading current
        fex, ///< Rectifier loading factor
      };

      /// Initial values for the ESST4B exciter model.
      enum class Esst4bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vuel, ///< Under-excitation limiter input
        vs,   ///< Stabilizer input signal
        voel, ///< Over-excitation limiter input
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESST4B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esst4b
       */
      template <typename real_type, typename index_type>
      using Esst4bData =
          ComponentData<real_type,
                        index_type,
                        Esst4bParameters,
                        Esst4bBuses,
                        Esst4bSignalInputs,
                        Esst4bSignalOutputs,
                        Esst4bMonitorableVariables,
                        Esst4bInitialValues>;

      /// Type of the manifest of the ESST4B data
      using Esst4bManifest = ComponentManifest<Esst4bParameters,
                                               Esst4bBuses,
                                               Esst4bSignalInputs,
                                               Esst4bSignalOutputs,
                                               Esst4bMonitorableVariables,
                                               Esst4bInitialValues>;

      /// Units, symbols and descriptions of the ESST4B data
      inline constexpr Esst4bManifest ESST4B_MANIFEST{
          .class_name     = "Esst4b",
          .description    = "IEEE ST4B static excitation-system model with outer and inner proportional-integral regulators",
          .parameters     = {{
              {Esst4bParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Esst4bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esst4bParameters::Kpr, "p.u.", "K_\\mathrm{pr}", "Outer regulator proportional gain"},
              {Esst4bParameters::Kir, "p.u./s", "K_\\mathrm{ir}", "Outer regulator integral gain"},
              {Esst4bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum outer regulator output"},
              {Esst4bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum outer regulator output"},
              {Esst4bParameters::Ta, "s", "T_A", "Regulator lag time constant"},
              {Esst4bParameters::Kpm, "p.u.", "K_\\mathrm{pm}", "Inner regulator proportional gain"},
              {Esst4bParameters::Kim, "p.u./s", "K_\\mathrm{im}", "Inner regulator integral gain"},
              {Esst4bParameters::VmMax, "p.u.", "V_M^{\\max}", "Maximum inner regulator output"},
              {Esst4bParameters::VmMin, "p.u.", "V_M^{\\min}", "Minimum inner regulator output"},
              {Esst4bParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {Esst4bParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Esst4bParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Esst4bParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {Esst4bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esst4bParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {Esst4bParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {Esst4bParameters::VgMax, "p.u.", "V_G^{\\max}", "Maximum field-voltage feedback"},
          }},
          .buses          = {{
              {Esst4bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esst4bSignalInputs::vref, "Voltage-control reference"},
              {Esst4bSignalInputs::vuel, "Under-excitation limiter input"},
              {Esst4bSignalInputs::vs, "Stabilizer input signal"},
              {Esst4bSignalInputs::voel, "Over-excitation limiter input"},
              {Esst4bSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Esst4bSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Esst4bSignalInputs::ifd, "Machine field current"},
          }},
          .outputs        = {{
              {Esst4bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esst4bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esst4bMonitorableVariables::vm, "p.u.", "Inner regulator output"},
              {Esst4bMonitorableVariables::vc, "p.u.", "Filtered terminal voltage"},
              {Esst4bMonitorableVariables::va, "p.u.", "Lagged outer regulator output"},
              {Esst4bMonitorableVariables::vr, "p.u.", "Outer regulator output"},
              {Esst4bMonitorableVariables::vg, "p.u.", "Field-voltage feedback"},
              {Esst4bMonitorableVariables::vlv, "p.u.", "Low-value gate output"},
              {Esst4bMonitorableVariables::ve, "p.u.", "Source voltage magnitude"},
              {Esst4bMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
              {Esst4bMonitorableVariables::in, "p.u.", "Normalized rectifier loading current"},
              {Esst4bMonitorableVariables::fex, "-", "Rectifier loading factor"},
          }},
          .initial_values = {{
              {Esst4bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esst4bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esst4bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esst4bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esst4bInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Esst4bInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Esst4bInitialValues::ifd, "p.u.", "Machine field current"},
              {Esst4bInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESST4B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
