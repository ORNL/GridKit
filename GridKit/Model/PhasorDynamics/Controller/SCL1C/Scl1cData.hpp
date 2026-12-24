/**
 * @file Scl1cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SCL1C limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the SCL1C limiter model.
      enum class Scl1cParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{rate}\f$ Machine power base
        ISCLim,  ///< \f$I_\mathrm{SCL}^{\lim}\f$ Stator current limit
        TIT,     ///< \f$T_\mathrm{IT}\f$ Stator-current time constant
        K,       ///< \f$K\f$ Exponent of the currents
        TQSL,    ///< \f$T_\mathrm{QSCL}\f$ Reactive-current time constant
        IQmin,   ///< \f$I_\mathrm{Qmin}\f$ Dead band of the reactive current
        VSCLdb,  ///< \f$V_\mathrm{db}\f$ Dead band of the reactive power
        TINV,    ///< \f$T_\mathrm{INV}\f$ Inverse-time constant
        TDSCL,   ///< \f$T_\mathrm{DSCL}\f$ Fixed delay
        SW1,     ///< \f$I_\mathrm{SW1}\f$ Reactive signal selector
        SW2,     ///< \f$I_\mathrm{SW2}\f$ Delay selector
        KPoex,   ///< \f$K_\mathrm{POEX}\f$ Overexcited proportional gain
        KIoex,   ///< \f$K_\mathrm{IOEX}\f$ Overexcited integral gain
        KPuex,   ///< \f$K_\mathrm{PUEX}\f$ Underexcited proportional gain
        KIuex,   ///< \f$K_\mathrm{IUEX}\f$ Underexcited integral gain
        VSCLmax, ///< \f$V_\mathrm{SCL}^{\max}\f$ Maximum PI controller output
        VSCLmin, ///< \f$V_\mathrm{SCL}^{\min}\f$ Minimum PI controller output
      };

      /// Buses for the SCL1C limiter model.
      enum class Scl1cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SCL1C limiter model.
      enum class Scl1cSignalInputs : size_t
      {
        ir, ///< Required machine terminal current, real component signal ID
        ii, ///< Required machine terminal current, imaginary component signal ID
      };

      /// Signal outputs for the SCL1C limiter model.
      enum class Scl1cSignalOutputs : size_t
      {
        vscl, ///< Required stator current limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Scl1cMonitorableVariables : size_t
      {
        vscl, ///< Limiter output
        voex, ///< Overexcited PI controller output
        vuex, ///< Underexcited PI controller output
        it,   ///< Filtered stator current (component base)
      };

      /// Initial values for the SCL1C limiter model.
      enum class Scl1cInitialValues : size_t
      {
        vscl, ///< Stator current limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
      };

      /**
       * @brief Model data for SCL1C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Scl1c
       */
      template <typename real_type, typename index_type>
      using Scl1cData =
          ComponentData<real_type,
                        index_type,
                        Scl1cParameters,
                        Scl1cBuses,
                        Scl1cSignalInputs,
                        Scl1cSignalOutputs,
                        Scl1cMonitorableVariables,
                        Scl1cInitialValues>;

      /// Type of the manifest of the SCL1C data
      using Scl1cManifest = ComponentManifest<Scl1cParameters,
                                              Scl1cBuses,
                                              Scl1cSignalInputs,
                                              Scl1cSignalOutputs,
                                              Scl1cMonitorableVariables,
                                              Scl1cInitialValues>;

      /// Units, symbols and descriptions of the SCL1C data
      inline constexpr Scl1cManifest SCL1C_MANIFEST{
          .class_name     = "Scl1c",
          .description    = "IEEE SCL1C stator current limiter model",
          .parameters     = {{
              {Scl1cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Scl1cParameters::ISCLim, "p.u.", "I_\\mathrm{SCL}^{\\lim}", "Stator current limit"},
              {Scl1cParameters::TIT, "s", "T_\\mathrm{IT}", "Stator-current time constant"},
              {Scl1cParameters::K, "exponent", "K", "Exponent of the currents"},
              {Scl1cParameters::TQSL, "s", "T_\\mathrm{QSCL}", "Reactive-current time constant"},
              {Scl1cParameters::IQmin, "p.u.", "I_\\mathrm{Qmin}", "Dead band of the reactive current"},
              {Scl1cParameters::VSCLdb, "p.u.", "V_\\mathrm{db}", "Dead band of the reactive power"},
              {Scl1cParameters::TINV, "s", "T_\\mathrm{INV}", "Inverse-time constant"},
              {Scl1cParameters::TDSCL, "s", "T_\\mathrm{DSCL}", "Fixed delay"},
              {Scl1cParameters::SW1, "integer", "I_\\mathrm{SW1}", "Reactive signal selector"},
              {Scl1cParameters::SW2, "integer", "I_\\mathrm{SW2}", "Delay selector"},
              {Scl1cParameters::KPoex, "p.u.", "K_\\mathrm{POEX}", "Overexcited proportional gain"},
              {Scl1cParameters::KIoex, "p.u./s", "K_\\mathrm{IOEX}", "Overexcited integral gain"},
              {Scl1cParameters::KPuex, "p.u.", "K_\\mathrm{PUEX}", "Underexcited proportional gain"},
              {Scl1cParameters::KIuex, "p.u./s", "K_\\mathrm{IUEX}", "Underexcited integral gain"},
              {Scl1cParameters::VSCLmax, "p.u.", "V_\\mathrm{SCL}^{\\max}", "Maximum PI controller output"},
              {Scl1cParameters::VSCLmin, "p.u.", "V_\\mathrm{SCL}^{\\min}", "Minimum PI controller output"},
          }},
          .buses          = {{
              {Scl1cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Scl1cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Scl1cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
          }},
          .outputs        = {{
              {Scl1cSignalOutputs::vscl, "Stator current limiter output"},
          }},
          .monitors       = {{
              {Scl1cMonitorableVariables::vscl, "p.u.", "Limiter output"},
              {Scl1cMonitorableVariables::voex, "p.u.", "Overexcited PI controller output"},
              {Scl1cMonitorableVariables::vuex, "p.u.", "Underexcited PI controller output"},
              {Scl1cMonitorableVariables::it, "p.u.", "Filtered stator current, component base"},
          }},
          .initial_values = {{
              {Scl1cInitialValues::vscl, "p.u.", "Stator current limiter output"},
              {Scl1cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Scl1cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
          }},
      };

      static_assert(SCL1C_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
