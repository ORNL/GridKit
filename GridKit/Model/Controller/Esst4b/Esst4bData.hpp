/**
 * @file Esst4bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the ESST4B exciter data.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of an `Esst4b`
      enum class Esst4bParameters : size_t
      {
        mva,    ///< Machine power base
        Tr,     ///< Time constant for voltage sensing
        Kpr,    ///< Voltage regulator proportional gain
        Kir,    ///< Voltage regulator integral gain
        Vrmax,  ///< Maximum voltage regulator output
        Vrmin,  ///< Minimum voltage regulator output
        Ta,     ///< Voltage regulator time constant
        Kpm,    ///< Field regulator proportional gain
        Kim,    ///< Field regulator integral gain
        Vmmax,  ///< Maximum field regulator output
        Vmmin,  ///< Minimum field regulator output
        Kg,     ///< Field voltage feedback gain
        Kp,     ///< Potential source gain magnitude
        Ki,     ///< Current source gain
        Vbmax,  ///< Maximum rectifier source voltage
        Kc,     ///< Rectifier loading factor
        Xl,     ///< Potential source reactance
        ThetaP, ///< Potential source gain angle
        Vgmax,  ///< Maximum field voltage feedback
      };

      /// Buses of an `Esst4b`
      enum class Esst4bBuses : size_t
      {
      };

      /// Signal inputs of an `Esst4b`
      enum class Esst4bSignalInputs : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        p,    ///< Active power of the machine on system base
        q,    ///< Reactive power of the machine on system base
        ifd,  ///< Field current on the exciter base
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
      };

      /// Signal outputs of an `Esst4b`
      enum class Esst4bSignalOutputs : size_t
      {
        efd, ///< Field voltage
      };

      /// Monitorable variables of an `Esst4b`
      enum class Esst4bMonitorableVariables : size_t
      {
        efd, ///< Field voltage
        vc,  ///< Sensed terminal voltage
        xr,  ///< Voltage regulator integral state
        va,  ///< Voltage regulator output
        xm,  ///< Field regulator integral state
        vb,  ///< Rectifier source voltage
      };

      /// Initial values of an `Esst4b`
      enum class Esst4bInitialValues : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        p,    ///< Active power of the machine on system base
        q,    ///< Reactive power of the machine on system base
        ifd,  ///< Field current on the exciter base
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
        efd,  ///< Field voltage
      };

      /// Type of the manifest of an `Esst4b`
      using Esst4bManifest = ComponentManifest<Esst4bParameters,
                                               Esst4bBuses,
                                               Esst4bSignalInputs,
                                               Esst4bSignalOutputs,
                                               Esst4bMonitorableVariables,
                                               Esst4bInitialValues>;

      /// Units, symbols and descriptions of an `Esst4b`
      inline constexpr Esst4bManifest ESST4B_MANIFEST{
          .class_name     = "Esst4b",
          .description    = "IEEE type ST4B excitation-system model",
          .parameters     = {{
              {Esst4bParameters::mva, "MVA", "S^{\\mathrm{base}}", "Machine power base"},
              {Esst4bParameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
              {Esst4bParameters::Kpr, "p.u.", "K_{\\mathrm{pr}}", "Voltage regulator proportional gain"},
              {Esst4bParameters::Kir, "p.u./s", "K_{\\mathrm{ir}}", "Voltage regulator integral gain"},
              {Esst4bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage regulator output"},
              {Esst4bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage regulator output"},
              {Esst4bParameters::Ta, "s", "T_A", "Voltage regulator time constant"},
              {Esst4bParameters::Kpm, "p.u.", "K_{\\mathrm{pm}}", "Field regulator proportional gain"},
              {Esst4bParameters::Kim, "p.u./s", "K_{\\mathrm{im}}", "Field regulator integral gain"},
              {Esst4bParameters::Vmmax, "p.u.", "V_M^{\\max}", "Maximum field regulator output"},
              {Esst4bParameters::Vmmin, "p.u.", "V_M^{\\min}", "Minimum field regulator output"},
              {Esst4bParameters::Kg, "p.u.", "K_G", "Field voltage feedback gain"},
              {Esst4bParameters::Kp, "p.u.", "K_P", "Potential source gain magnitude"},
              {Esst4bParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Esst4bParameters::Vbmax, "p.u.", "V_B^{\\max}", "Maximum rectifier source voltage"},
              {Esst4bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esst4bParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {Esst4bParameters::ThetaP, "deg", "\\theta_P", "Potential source gain angle"},
              {Esst4bParameters::Vgmax, "p.u.", "V_G^{\\max}", "Maximum field voltage feedback"},
          }},
          .buses          = {},
          .inputs         = {{
              {Esst4bSignalInputs::ec, "Terminal-voltage magnitude"},
              {Esst4bSignalInputs::p, "Active power of the machine on system base"},
              {Esst4bSignalInputs::q, "Reactive power of the machine on system base"},
              {Esst4bSignalInputs::ifd, "Field current on the exciter base"},
              {Esst4bSignalInputs::vref, "Voltage-control reference"},
              {Esst4bSignalInputs::vs, "Stabilizer signal"},
              {Esst4bSignalInputs::vuel, "Under-excitation limiter signal"},
              {Esst4bSignalInputs::voel, "Over-excitation limiter signal"},
          }},
          .outputs        = {{
              {Esst4bSignalOutputs::efd, "Field voltage"},
          }},
          .monitors       = {{
              {Esst4bMonitorableVariables::efd, "p.u.", "Field voltage"},
              {Esst4bMonitorableVariables::vc, "p.u.", "Sensed terminal voltage"},
              {Esst4bMonitorableVariables::xr, "p.u.", "Voltage regulator integral state"},
              {Esst4bMonitorableVariables::va, "p.u.", "Voltage regulator output"},
              {Esst4bMonitorableVariables::xm, "p.u.", "Field regulator integral state"},
              {Esst4bMonitorableVariables::vb, "p.u.", "Rectifier source voltage"},
          }},
          .initial_values = {{
              {Esst4bInitialValues::ec, "p.u.", "Terminal-voltage magnitude"},
              {Esst4bInitialValues::p, "p.u.", "Active power of the machine on system base"},
              {Esst4bInitialValues::q, "p.u.", "Reactive power of the machine on system base"},
              {Esst4bInitialValues::ifd, "p.u.", "Field current on the exciter base"},
              {Esst4bInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esst4bInitialValues::vs, "p.u.", "Stabilizer signal"},
              {Esst4bInitialValues::vuel, "p.u.", "Under-excitation limiter signal"},
              {Esst4bInitialValues::voel, "p.u.", "Over-excitation limiter signal"},
              {Esst4bInitialValues::efd, "p.u.", "Field voltage"},
          }},
      };

      static_assert(ESST4B_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
