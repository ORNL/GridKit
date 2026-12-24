/**
 * @file BpafjData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFJ exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFJ exciter model.
      enum class BpafjParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,     ///< \f$R_C\f$ Load compensation resistance
        Xc,     ///< \f$X_C\f$ Load compensation reactance
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage at rated terminal voltage
        Efdmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum field voltage at rated terminal voltage
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAFJ exciter model.
      enum class BpafjBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFJ exciter model.
      enum class BpafjSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFJ exciter model.
      enum class BpafjSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafjMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
      };

      /// Initial values for the BPAFJ exciter model.
      enum class BpafjInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFJ: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafj
       */
      template <typename real_type, typename index_type>
      using BpafjData =
          ComponentData<real_type,
                        index_type,
                        BpafjParameters,
                        BpafjBuses,
                        BpafjSignalInputs,
                        BpafjSignalOutputs,
                        BpafjMonitorableVariables,
                        BpafjInitialValues>;

      /// Type of the manifest of the BPAFJ data
      using BpafjManifest = ComponentManifest<BpafjParameters,
                                              BpafjBuses,
                                              BpafjSignalInputs,
                                              BpafjSignalOutputs,
                                              BpafjMonitorableVariables,
                                              BpafjInitialValues>;

      /// Units, symbols and descriptions of the BPAFJ data
      inline constexpr BpafjManifest BPAFJ_MANIFEST{
          .class_name     = "Bpafj",
          .description    = "BPA type FJ WSCC type J excitation-system model",
          .parameters     = {{
              {BpafjParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafjParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafjParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafjParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafjParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpafjParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpafjParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafjParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafjParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpafjParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpafjParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {BpafjParameters::Efdmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {BpafjParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {BpafjParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpafjParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpafjBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafjSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafjSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafjSignalInputs::ifd, "Machine field current"},
              {BpafjSignalInputs::vref, "Voltage-control reference"},
              {BpafjSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafjSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafjMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafjMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
          }},
          .initial_values = {{
              {BpafjInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafjInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafjInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafjInitialValues::ifd, "p.u.", "Machine field current"},
              {BpafjInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafjInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFJ_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
