/**
 * @file ExeliData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXELI exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXELI exciter model.
      enum class ExeliParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tfv,   ///< \f$T_\mathrm{FV}\f$ Voltage transducer time constant
        Tfi,   ///< \f$T_\mathrm{FI}\f$ Current transducer time constant
        Tnu,   ///< \f$T_\mathrm{NU}\f$ Controller reset time constant
        Vpu,   ///< \f$V_\mathrm{PU}\f$ Voltage controller proportional gain
        Vpi,   ///< \f$V_\mathrm{PI}\f$ Current controller gain
        Vpnf,  ///< \f$V_\mathrm{PNF}\f$ Controller follow-up gain
        Dpnf,  ///< \f$D_\mathrm{PNF}\f$ Controller follow-up deadband
        Efmin, ///< \f$E_F^{\min}\f$ Minimum open-circuit excitation voltage
        Efmax, ///< \f$E_F^{\max}\f$ Maximum open-circuit excitation voltage
        Xe,    ///< \f$X_E\f$ Excitation transformer effective reactance
        Tw,    ///< \f$T_W\f$ Stabilizer washout time constant
        Ks1,   ///< \f$K_\mathrm{S1}\f$ Stabilizer gain 1
        Ks2,   ///< \f$K_\mathrm{S2}\f$ Stabilizer gain 2
        Ts1,   ///< \f$T_\mathrm{S1}\f$ Stabilizer phase lag time constant
        Ts2,   ///< \f$T_\mathrm{S2}\f$ Stabilizer filter time constant
        Smax,  ///< \f$S^{\max}\f$ Stabilizer output limit
      };

      /// Buses for the EXELI exciter model.
      enum class ExeliBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXELI exciter model.
      enum class ExeliSignalInputs : size_t
      {
        ifd,   ///< Required machine field current signal ID
        pelec, ///< Optional machine electrical power signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXELI exciter model.
      enum class ExeliSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ExeliMonitorableVariables : size_t
      {
        efd,   ///< Field-voltage output
        ifref, ///< Field-current reference integral state
        vpss,  ///< Limited stabilizer signal
      };

      /// Initial values for the EXELI exciter model.
      enum class ExeliInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        ifd,   ///< Machine field current
        pelec, ///< Machine electrical power
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXELI: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exeli
       */
      template <typename real_type, typename index_type>
      using ExeliData =
          ComponentData<real_type,
                        index_type,
                        ExeliParameters,
                        ExeliBuses,
                        ExeliSignalInputs,
                        ExeliSignalOutputs,
                        ExeliMonitorableVariables,
                        ExeliInitialValues>;

      /// Type of the manifest of the EXELI data
      using ExeliManifest = ComponentManifest<ExeliParameters,
                                              ExeliBuses,
                                              ExeliSignalInputs,
                                              ExeliSignalOutputs,
                                              ExeliMonitorableVariables,
                                              ExeliInitialValues>;

      /// Units, symbols and descriptions of the EXELI data
      inline constexpr ExeliManifest EXELI_MANIFEST{
          .class_name     = "Exeli",
          .description    = "Static PI transformer-fed excitation-system model with a power stabilizer",
          .parameters     = {{
              {ExeliParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {ExeliParameters::Tfv, "s", "T_\\mathrm{FV}", "Voltage transducer time constant"},
              {ExeliParameters::Tfi, "s", "T_\\mathrm{FI}", "Current transducer time constant"},
              {ExeliParameters::Tnu, "s", "T_\\mathrm{NU}", "Controller reset time constant"},
              {ExeliParameters::Vpu, "p.u.", "V_\\mathrm{PU}", "Voltage controller proportional gain"},
              {ExeliParameters::Vpi, "p.u.", "V_\\mathrm{PI}", "Current controller gain"},
              {ExeliParameters::Vpnf, "p.u.", "V_\\mathrm{PNF}", "Controller follow-up gain"},
              {ExeliParameters::Dpnf, "p.u.", "D_\\mathrm{PNF}", "Controller follow-up deadband"},
              {ExeliParameters::Efmin, "p.u.", "E_F^{\\min}", "Minimum open-circuit excitation voltage"},
              {ExeliParameters::Efmax, "p.u.", "E_F^{\\max}", "Maximum open-circuit excitation voltage"},
              {ExeliParameters::Xe, "p.u.", "X_E", "Excitation transformer effective reactance"},
              {ExeliParameters::Tw, "s", "T_W", "Stabilizer washout time constant"},
              {ExeliParameters::Ks1, "p.u.", "K_\\mathrm{S1}", "Stabilizer gain 1"},
              {ExeliParameters::Ks2, "p.u.", "K_\\mathrm{S2}", "Stabilizer gain 2"},
              {ExeliParameters::Ts1, "s", "T_\\mathrm{S1}", "Stabilizer phase lag time constant"},
              {ExeliParameters::Ts2, "s", "T_\\mathrm{S2}", "Stabilizer filter time constant"},
              {ExeliParameters::Smax, "p.u.", "S^{\\max}", "Stabilizer output limit"},
          }},
          .buses          = {{
              {ExeliBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ExeliSignalInputs::ifd, "Machine field current"},
              {ExeliSignalInputs::pelec, "Machine electrical power, system base"},
              {ExeliSignalInputs::vref, "Voltage-control reference"},
              {ExeliSignalInputs::vs, "Stabilizer input signal"},
              {ExeliSignalInputs::vuel, "Under-excitation limiter input"},
              {ExeliSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {ExeliSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {ExeliMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {ExeliMonitorableVariables::ifref, "p.u.", "Field-current reference integral state"},
              {ExeliMonitorableVariables::vpss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {ExeliInitialValues::efd, "p.u.", "Field-voltage output"},
              {ExeliInitialValues::ifd, "p.u.", "Machine field current"},
              {ExeliInitialValues::pelec, "p.u.", "Machine electrical power"},
              {ExeliInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {ExeliInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {ExeliInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {ExeliInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXELI_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
