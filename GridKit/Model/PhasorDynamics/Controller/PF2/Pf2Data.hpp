/**
 * @file Pf2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PF2 power factor controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the PF2 power factor controller model.
      enum class Pf2Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        VITmin, ///< \f$I_T^{\min}\f$ Minimum terminal current
        VVTmin, ///< \f$V_T^{\min}\f$ Minimum terminal voltage
        VVTmax, ///< \f$V_T^{\max}\f$ Maximum terminal voltage
        KPpf,   ///< \f$K_\mathrm{Ppf}\f$ Proportional gain
        KIpf,   ///< \f$K_\mathrm{Ipf}\f$ Integral gain
        VPFLMT, ///< \f$V_\mathrm{PF}^\mathrm{lim}\f$ Output limit
      };

      /// Buses for the PF2 power factor controller model.
      enum class Pf2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PF2 power factor controller model.
      enum class Pf2SignalInputs : size_t
      {
        ir,    ///< Required machine terminal current, real component signal ID
        ii,    ///< Required machine terminal current, imaginary component signal ID
        vuel,  ///< Optional under-excitation limiter output signal ID
        voel,  ///< Optional over-excitation limiter output signal ID
        vscl,  ///< Optional stator current limiter output signal ID
        pfref, ///< Optional normalized power factor reference signal ID
      };

      /// Signal outputs for the PF2 power factor controller model.
      enum class Pf2SignalOutputs : size_t
      {
        vref, ///< Required exciter voltage reference output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pf2MonitorableVariables : size_t
      {
        vref, ///< Exciter voltage reference output
        xi,   ///< Integral state
        qt,   ///< Machine reactive power (component base)
      };

      /// Initial values for the PF2 power factor controller model.
      enum class Pf2InitialValues : size_t
      {
        vref,  ///< Exciter voltage reference output
        ir,    ///< Machine terminal current, real component
        ii,    ///< Machine terminal current, imaginary component
        vuel,  ///< Under-excitation limiter output
        voel,  ///< Over-excitation limiter output
        vscl,  ///< Stator current limiter output
        pfref, ///< Normalized power factor reference
      };

      /**
       * @brief Model data for PF2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pf2
       */
      template <typename real_type, typename index_type>
      using Pf2Data =
          ComponentData<real_type,
                        index_type,
                        Pf2Parameters,
                        Pf2Buses,
                        Pf2SignalInputs,
                        Pf2SignalOutputs,
                        Pf2MonitorableVariables,
                        Pf2InitialValues>;

      /// Type of the manifest of the PF2 data
      using Pf2Manifest = ComponentManifest<Pf2Parameters,
                                            Pf2Buses,
                                            Pf2SignalInputs,
                                            Pf2SignalOutputs,
                                            Pf2MonitorableVariables,
                                            Pf2InitialValues>;

      /// Units, symbols and descriptions of the PF2 data
      inline constexpr Pf2Manifest PF2_MANIFEST{
          .class_name     = "Pf2",
          .description    = "IEEE type 2 power factor controller model",
          .parameters     = {{
              {Pf2Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Pf2Parameters::VITmin, "p.u.", "I_T^{\\min}", "Minimum terminal current"},
              {Pf2Parameters::VVTmin, "p.u.", "V_T^{\\min}", "Minimum terminal voltage"},
              {Pf2Parameters::VVTmax, "p.u.", "V_T^{\\max}", "Maximum terminal voltage"},
              {Pf2Parameters::KPpf, "p.u.", "K_\\mathrm{Ppf}", "Proportional gain"},
              {Pf2Parameters::KIpf, "p.u./s", "K_\\mathrm{Ipf}", "Integral gain"},
              {Pf2Parameters::VPFLMT, "p.u.", "V_\\mathrm{PF}^\\mathrm{lim}", "Output limit"},
          }},
          .buses          = {{
              {Pf2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Pf2SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Pf2SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Pf2SignalInputs::vuel, "Under-excitation limiter output"},
              {Pf2SignalInputs::voel, "Over-excitation limiter output"},
              {Pf2SignalInputs::vscl, "Stator current limiter output"},
              {Pf2SignalInputs::pfref, "Normalized power factor reference"},
          }},
          .outputs        = {{
              {Pf2SignalOutputs::vref, "Exciter voltage reference output"},
          }},
          .monitors       = {{
              {Pf2MonitorableVariables::vref, "p.u.", "Exciter voltage reference output"},
              {Pf2MonitorableVariables::xi, "p.u.", "Integral state"},
              {Pf2MonitorableVariables::qt, "p.u.", "Machine reactive power, component base"},
          }},
          .initial_values = {{
              {Pf2InitialValues::vref, "p.u.", "Exciter voltage reference output"},
              {Pf2InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Pf2InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Pf2InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Pf2InitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Pf2InitialValues::vscl, "p.u.", "Stator current limiter output"},
              {Pf2InitialValues::pfref, "p.u.", "Normalized power factor reference"},
          }},
      };

      static_assert(PF2_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
