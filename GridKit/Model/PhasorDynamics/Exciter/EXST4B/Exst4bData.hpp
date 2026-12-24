/**
 * @file Exst4bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXST4B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXST4B exciter model.
      enum class Exst4bParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,       ///< \f$K_\mathrm{PR}\f$ Regulator proportional gain
        Kir,       ///< \f$K_\mathrm{IR}\f$ Regulator integral gain
        Ta,        ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum regulator output
        Kpm,       ///< \f$K_\mathrm{PM}\f$ Inner regulator proportional gain
        Kim,       ///< \f$K_\mathrm{IM}\f$ Inner regulator integral gain
        VmMax,     ///< \f$V_M^{\max}\f$ Maximum inner regulator output
        VmMin,     ///< \f$V_M^{\min}\f$ Minimum inner regulator output
        Kg,        ///< \f$K_G\f$ Field-voltage feedback gain
        Kp,        ///< \f$K_P\f$ Potential source gain
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Ki,        ///< \f$K_I\f$ Current source gain
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        Xl,        ///< \f$X_L\f$ Potential source reactance
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
      };

      /// Buses for the EXST4B exciter model.
      enum class Exst4bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXST4B exciter model.
      enum class Exst4bSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXST4B exciter model.
      enum class Exst4bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exst4bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vm,  ///< Inner regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the EXST4B exciter model.
      enum class Exst4bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXST4B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exst4b
       */
      template <typename real_type, typename index_type>
      using Exst4bData =
          ComponentData<real_type,
                        index_type,
                        Exst4bParameters,
                        Exst4bBuses,
                        Exst4bSignalInputs,
                        Exst4bSignalOutputs,
                        Exst4bMonitorableVariables,
                        Exst4bInitialValues>;

      /// Type of the manifest of the EXST4B data
      using Exst4bManifest = ComponentManifest<Exst4bParameters,
                                               Exst4bBuses,
                                               Exst4bSignalInputs,
                                               Exst4bSignalOutputs,
                                               Exst4bMonitorableVariables,
                                               Exst4bInitialValues>;

      /// Units, symbols and descriptions of the EXST4B data
      inline constexpr Exst4bManifest EXST4B_MANIFEST{
          .class_name     = "Exst4b",
          .description    = "IEEE type ST4B compound-source static excitation-system model with proportional-integral regulators",
          .parameters     = {{
              {Exst4bParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Exst4bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exst4bParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Regulator proportional gain"},
              {Exst4bParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Regulator integral gain"},
              {Exst4bParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exst4bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Exst4bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Exst4bParameters::Kpm, "p.u.", "K_\\mathrm{PM}", "Inner regulator proportional gain"},
              {Exst4bParameters::Kim, "p.u./s", "K_\\mathrm{IM}", "Inner regulator integral gain"},
              {Exst4bParameters::VmMax, "p.u.", "V_M^{\\max}", "Maximum inner regulator output"},
              {Exst4bParameters::VmMin, "p.u.", "V_M^{\\min}", "Minimum inner regulator output"},
              {Exst4bParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {Exst4bParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Exst4bParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {Exst4bParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Exst4bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst4bParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {Exst4bParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
          }},
          .buses          = {{
              {Exst4bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exst4bSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Exst4bSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Exst4bSignalInputs::ifd, "Machine field current"},
              {Exst4bSignalInputs::vref, "Voltage-control reference"},
              {Exst4bSignalInputs::vs, "Stabilizer input signal"},
              {Exst4bSignalInputs::vuel, "Under-excitation limiter input"},
              {Exst4bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exst4bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exst4bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exst4bMonitorableVariables::vr, "p.u.", "Regulator output"},
              {Exst4bMonitorableVariables::vm, "p.u.", "Inner regulator output"},
              {Exst4bMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Exst4bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exst4bInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Exst4bInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Exst4bInitialValues::ifd, "p.u.", "Machine field current"},
              {Exst4bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exst4bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exst4bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exst4bInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXST4B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
