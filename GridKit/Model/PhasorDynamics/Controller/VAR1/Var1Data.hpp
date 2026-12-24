/**
 * @file Var1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VAR1 var controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the VAR1 var controller model.
      enum class Var1Parameters : size_t
      {
        mva,      ///< \f$S^\mathrm{rate}\f$ Machine power base
        VADJF,    ///< \f$s_\mathrm{ADJ}\f$ Bypass of the pulse generator
        Tslew,    ///< \f$T_\mathrm{slew}\f$ Travel time of the voltage adjuster
        VREFmax,  ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum voltage reference
        VREFmin,  ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum voltage reference
        Ton,      ///< \f$T_\mathrm{on}\f$ On time of the pulse generator
        Toff,     ///< \f$T_\mathrm{off}\f$ Off time of the pulse generator
        VITmin,   ///< \f$I_T^{\min}\f$ Minimum terminal current
        VVTmin,   ///< \f$V_T^{\min}\f$ Minimum terminal voltage
        VVTmax,   ///< \f$V_T^{\max}\f$ Maximum terminal voltage
        VVARC_BW, ///< \f$V_{\mathrm{VARC}}^\mathrm{BW}\f$ Half-width of the var band
        TVARC,    ///< \f$T_{\mathrm{VARC}}\f$ Delay of the controller logic
      };

      /// Buses for the VAR1 var controller model.
      enum class Var1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the VAR1 var controller model.
      enum class Var1SignalInputs : size_t
      {
        ir,   ///< Required machine terminal current, real component signal ID
        ii,   ///< Required machine terminal current, imaginary component signal ID
        vuel, ///< Optional under-excitation limiter output signal ID
        voel, ///< Optional over-excitation limiter output signal ID
        vscl, ///< Optional stator current limiter output signal ID
        qref, ///< Optional reactive power reference signal ID
      };

      /// Signal outputs for the VAR1 var controller model.
      enum class Var1SignalOutputs : size_t
      {
        vref, ///< Required exciter voltage reference output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Var1MonitorableVariables : size_t
      {
        vref, ///< Exciter voltage reference output
        qt,   ///< Machine reactive power (component base)
      };

      /// Initial values for the VAR1 var controller model.
      enum class Var1InitialValues : size_t
      {
        vref, ///< Exciter voltage reference output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vuel, ///< Under-excitation limiter output
        voel, ///< Over-excitation limiter output
        vscl, ///< Stator current limiter output
        qref, ///< Reactive power reference
      };

      /**
       * @brief Model data for VAR1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Var1
       */
      template <typename real_type, typename index_type>
      using Var1Data =
          ComponentData<real_type,
                        index_type,
                        Var1Parameters,
                        Var1Buses,
                        Var1SignalInputs,
                        Var1SignalOutputs,
                        Var1MonitorableVariables,
                        Var1InitialValues>;

      /// Type of the manifest of the VAR1 data
      using Var1Manifest = ComponentManifest<Var1Parameters,
                                             Var1Buses,
                                             Var1SignalInputs,
                                             Var1SignalOutputs,
                                             Var1MonitorableVariables,
                                             Var1InitialValues>;

      /// Units, symbols and descriptions of the VAR1 data
      inline constexpr Var1Manifest VAR1_MANIFEST{
          .class_name     = "Var1",
          .description    = "IEEE type 1 var controller model with a voltage adjuster",
          .parameters     = {{
              {Var1Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Var1Parameters::VADJF, "boolean", "s_\\mathrm{ADJ}", "Bypass of the pulse generator"},
              {Var1Parameters::Tslew, "s", "T_\\mathrm{slew}", "Travel time of the voltage adjuster"},
              {Var1Parameters::VREFmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum voltage reference"},
              {Var1Parameters::VREFmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum voltage reference"},
              {Var1Parameters::Ton, "s", "T_\\mathrm{on}", "On time of the pulse generator"},
              {Var1Parameters::Toff, "s", "T_\\mathrm{off}", "Off time of the pulse generator"},
              {Var1Parameters::VITmin, "p.u.", "I_T^{\\min}", "Minimum terminal current"},
              {Var1Parameters::VVTmin, "p.u.", "V_T^{\\min}", "Minimum terminal voltage"},
              {Var1Parameters::VVTmax, "p.u.", "V_T^{\\max}", "Maximum terminal voltage"},
              {Var1Parameters::VVARC_BW, "p.u.", "V_{\\mathrm{VARC}}^\\mathrm{BW}", "Half-width of the var band"},
              {Var1Parameters::TVARC, "s", "T_{\\mathrm{VARC}}", "Delay of the controller logic"},
          }},
          .buses          = {{
              {Var1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Var1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Var1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Var1SignalInputs::vuel, "Under-excitation limiter output"},
              {Var1SignalInputs::voel, "Over-excitation limiter output"},
              {Var1SignalInputs::vscl, "Stator current limiter output"},
              {Var1SignalInputs::qref, "Reactive power reference, system base"},
          }},
          .outputs        = {{
              {Var1SignalOutputs::vref, "Exciter voltage reference output"},
          }},
          .monitors       = {{
              {Var1MonitorableVariables::vref, "p.u.", "Exciter voltage reference output"},
              {Var1MonitorableVariables::qt, "p.u.", "Machine reactive power, component base"},
          }},
          .initial_values = {{
              {Var1InitialValues::vref, "p.u.", "Exciter voltage reference output"},
              {Var1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Var1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Var1InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Var1InitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Var1InitialValues::vscl, "p.u.", "Stator current limiter output"},
              {Var1InitialValues::qref, "p.u.", "Reactive power reference"},
          }},
      };

      static_assert(VAR1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
