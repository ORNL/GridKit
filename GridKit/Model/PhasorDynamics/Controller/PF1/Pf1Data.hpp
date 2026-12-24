/**
 * @file Pf1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PF1 power factor controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the PF1 power factor controller model.
      enum class Pf1Parameters : size_t
      {
        mva,     ///< \f$S^\mathrm{rate}\f$ Machine power base
        VADJF,   ///< \f$s_\mathrm{ADJ}\f$ Bypass of the pulse generator
        Tslew,   ///< \f$T_\mathrm{slew}\f$ Travel time of the voltage adjuster
        VREFmax, ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum voltage reference
        VREFmin, ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum voltage reference
        Ton,     ///< \f$T_\mathrm{on}\f$ On time of the pulse generator
        Toff,    ///< \f$T_\mathrm{off}\f$ Off time of the pulse generator
        VITmin,  ///< \f$I_T^{\min}\f$ Minimum terminal current
        VVTmin,  ///< \f$V_T^{\min}\f$ Minimum terminal voltage
        VVTmax,  ///< \f$V_T^{\max}\f$ Maximum terminal voltage
        VPFC_BW, ///< \f$V_{\mathrm{PFC}}^\mathrm{BW}\f$ Half-width of the power factor band
        TPFC,    ///< \f$T_{\mathrm{PFC}}\f$ Delay of the controller logic
      };

      /// Buses for the PF1 power factor controller model.
      enum class Pf1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PF1 power factor controller model.
      enum class Pf1SignalInputs : size_t
      {
        ir,    ///< Required machine terminal current, real component signal ID
        ii,    ///< Required machine terminal current, imaginary component signal ID
        vuel,  ///< Optional under-excitation limiter output signal ID
        voel,  ///< Optional over-excitation limiter output signal ID
        vscl,  ///< Optional stator current limiter output signal ID
        pfref, ///< Optional normalized power factor reference signal ID
      };

      /// Signal outputs for the PF1 power factor controller model.
      enum class Pf1SignalOutputs : size_t
      {
        vref, ///< Required exciter voltage reference output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pf1MonitorableVariables : size_t
      {
        vref, ///< Exciter voltage reference output
        qt,   ///< Machine reactive power (component base)
      };

      /// Initial values for the PF1 power factor controller model.
      enum class Pf1InitialValues : size_t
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
       * @brief Model data for PF1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pf1
       */
      template <typename real_type, typename index_type>
      using Pf1Data =
          ComponentData<real_type,
                        index_type,
                        Pf1Parameters,
                        Pf1Buses,
                        Pf1SignalInputs,
                        Pf1SignalOutputs,
                        Pf1MonitorableVariables,
                        Pf1InitialValues>;

      /// Type of the manifest of the PF1 data
      using Pf1Manifest = ComponentManifest<Pf1Parameters,
                                            Pf1Buses,
                                            Pf1SignalInputs,
                                            Pf1SignalOutputs,
                                            Pf1MonitorableVariables,
                                            Pf1InitialValues>;

      /// Units, symbols and descriptions of the PF1 data
      inline constexpr Pf1Manifest PF1_MANIFEST{
          .class_name     = "Pf1",
          .description    = "IEEE type 1 power factor controller model with a voltage adjuster",
          .parameters     = {{
              {Pf1Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Pf1Parameters::VADJF, "boolean", "s_\\mathrm{ADJ}", "Bypass of the pulse generator"},
              {Pf1Parameters::Tslew, "s", "T_\\mathrm{slew}", "Travel time of the voltage adjuster"},
              {Pf1Parameters::VREFmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum voltage reference"},
              {Pf1Parameters::VREFmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum voltage reference"},
              {Pf1Parameters::Ton, "s", "T_\\mathrm{on}", "On time of the pulse generator"},
              {Pf1Parameters::Toff, "s", "T_\\mathrm{off}", "Off time of the pulse generator"},
              {Pf1Parameters::VITmin, "p.u.", "I_T^{\\min}", "Minimum terminal current"},
              {Pf1Parameters::VVTmin, "p.u.", "V_T^{\\min}", "Minimum terminal voltage"},
              {Pf1Parameters::VVTmax, "p.u.", "V_T^{\\max}", "Maximum terminal voltage"},
              {Pf1Parameters::VPFC_BW, "p.u.", "V_{\\mathrm{PFC}}^\\mathrm{BW}", "Half-width of the power factor band"},
              {Pf1Parameters::TPFC, "s", "T_{\\mathrm{PFC}}", "Delay of the controller logic"},
          }},
          .buses          = {{
              {Pf1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Pf1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Pf1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Pf1SignalInputs::vuel, "Under-excitation limiter output"},
              {Pf1SignalInputs::voel, "Over-excitation limiter output"},
              {Pf1SignalInputs::vscl, "Stator current limiter output"},
              {Pf1SignalInputs::pfref, "Normalized power factor reference"},
          }},
          .outputs        = {{
              {Pf1SignalOutputs::vref, "Exciter voltage reference output"},
          }},
          .monitors       = {{
              {Pf1MonitorableVariables::vref, "p.u.", "Exciter voltage reference output"},
              {Pf1MonitorableVariables::qt, "p.u.", "Machine reactive power, component base"},
          }},
          .initial_values = {{
              {Pf1InitialValues::vref, "p.u.", "Exciter voltage reference output"},
              {Pf1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Pf1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Pf1InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Pf1InitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Pf1InitialValues::vscl, "p.u.", "Stator current limiter output"},
              {Pf1InitialValues::pfref, "p.u.", "Normalized power factor reference"},
          }},
      };

      static_assert(PF1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
