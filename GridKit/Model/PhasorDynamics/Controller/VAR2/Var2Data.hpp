/**
 * @file Var2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VAR2 var controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the VAR2 var controller model.
      enum class Var2Parameters : size_t
      {
        mva,     ///< \f$S^\mathrm{rate}\f$ Machine power base
        VITmin,  ///< \f$I_T^{\min}\f$ Minimum terminal current
        VVTmin,  ///< \f$V_T^{\min}\f$ Minimum terminal voltage
        VVTmax,  ///< \f$V_T^{\max}\f$ Maximum terminal voltage
        KPvar,   ///< \f$K_\mathrm{Pvar}\f$ Proportional gain
        KIvar,   ///< \f$K_\mathrm{Ivar}\f$ Integral gain
        VVARLMT, ///< \f$V_\mathrm{VAR}^\mathrm{lim}\f$ Output limit
      };

      /// Buses for the VAR2 var controller model.
      enum class Var2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the VAR2 var controller model.
      enum class Var2SignalInputs : size_t
      {
        ir,   ///< Required machine terminal current, real component signal ID
        ii,   ///< Required machine terminal current, imaginary component signal ID
        vuel, ///< Optional under-excitation limiter output signal ID
        voel, ///< Optional over-excitation limiter output signal ID
        qref, ///< Optional reactive power reference signal ID
      };

      /// Signal outputs for the VAR2 var controller model.
      enum class Var2SignalOutputs : size_t
      {
        vref, ///< Required exciter voltage reference output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Var2MonitorableVariables : size_t
      {
        vref, ///< Exciter voltage reference output
        qt,   ///< Machine reactive power (component base)
      };

      /// Initial values for the VAR2 var controller model.
      enum class Var2InitialValues : size_t
      {
        vref, ///< Exciter voltage reference output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vuel, ///< Under-excitation limiter output
        voel, ///< Over-excitation limiter output
        qref, ///< Reactive power reference
      };

      /**
       * @brief Model data for VAR2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Var2
       */
      template <typename real_type, typename index_type>
      using Var2Data =
          ComponentData<real_type,
                        index_type,
                        Var2Parameters,
                        Var2Buses,
                        Var2SignalInputs,
                        Var2SignalOutputs,
                        Var2MonitorableVariables,
                        Var2InitialValues>;

      /// Type of the manifest of the VAR2 data
      using Var2Manifest = ComponentManifest<Var2Parameters,
                                             Var2Buses,
                                             Var2SignalInputs,
                                             Var2SignalOutputs,
                                             Var2MonitorableVariables,
                                             Var2InitialValues>;

      /// Units, symbols and descriptions of the VAR2 data
      inline constexpr Var2Manifest VAR2_MANIFEST{
          .class_name     = "Var2",
          .description    = "IEEE type 2 var controller model",
          .parameters     = {{
              {Var2Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Var2Parameters::VITmin, "p.u.", "I_T^{\\min}", "Minimum terminal current"},
              {Var2Parameters::VVTmin, "p.u.", "V_T^{\\min}", "Minimum terminal voltage"},
              {Var2Parameters::VVTmax, "p.u.", "V_T^{\\max}", "Maximum terminal voltage"},
              {Var2Parameters::KPvar, "p.u.", "K_\\mathrm{Pvar}", "Proportional gain"},
              {Var2Parameters::KIvar, "p.u./s", "K_\\mathrm{Ivar}", "Integral gain"},
              {Var2Parameters::VVARLMT, "p.u.", "V_\\mathrm{VAR}^\\mathrm{lim}", "Output limit"},
          }},
          .buses          = {{
              {Var2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Var2SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Var2SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Var2SignalInputs::vuel, "Under-excitation limiter output"},
              {Var2SignalInputs::voel, "Over-excitation limiter output"},
              {Var2SignalInputs::qref, "Reactive power reference, system base"},
          }},
          .outputs        = {{
              {Var2SignalOutputs::vref, "Exciter voltage reference output"},
          }},
          .monitors       = {{
              {Var2MonitorableVariables::vref, "p.u.", "Exciter voltage reference output"},
              {Var2MonitorableVariables::qt, "p.u.", "Machine reactive power, component base"},
          }},
          .initial_values = {{
              {Var2InitialValues::vref, "p.u.", "Exciter voltage reference output"},
              {Var2InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Var2InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Var2InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Var2InitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Var2InitialValues::qref, "p.u.", "Reactive power reference"},
          }},
      };

      static_assert(VAR2_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
