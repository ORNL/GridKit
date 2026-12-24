/**
 * @file Csvgn6Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CSVGN6 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CSVGN6 converter model.
      enum class Csvgn6Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Ts1,    ///< \f$T_{s1}\f$ Voltage transducer lag time constant
        Vemax,  ///< \f$V_e^{\max}\f$ Maximum second regulator output
        Ts2,    ///< \f$T_{s2}\f$ First regulator lead time constant
        Ts3,    ///< \f$T_{s3}\f$ First regulator lag time constant
        Ts4,    ///< \f$T_{s4}\f$ Second regulator lead time constant
        Ts5,    ///< \f$T_{s5}\f$ Second regulator lag time constant
        Ksvs,   ///< \f$K_\mathrm{SVS}\f$ Regulator gain
        Ksd,    ///< \f$K_\mathrm{SD}\f$ Discontinuous control gain
        Bmax,   ///< \f$B^{\max}\f$ Maximum susceptance
        Bpmax,  ///< \f$B_p^{\max}\f$ Maximum controlled susceptance
        Bpmin,  ///< \f$B_p^{\min}\f$ Minimum controlled susceptance
        Bmin,   ///< \f$B^{\min}\f$ Minimum susceptance
        Ts6,    ///< \f$T_{s6}\f$ Firing control time constant
        DV,     ///< \f$D_V\f$ Fast override threshold
        Vemin,  ///< \f$V_e^{\min}\f$ Minimum second regulator output
        Vmax,   ///< \f$V^{\max}\f$ Maximum first regulator output
        Vmin,   ///< \f$V^{\min}\f$ Minimum first regulator output
        Bias,   ///< \f$B_\mathrm{bias}\f$ Constant shunt susceptance
        Bshunt, ///< \f$B_\mathrm{sh}\f$ Switched shunt susceptance
      };

      /// Buses for the CSVGN6 converter model.
      enum class Csvgn6Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CSVGN6 converter model.
      enum class Csvgn6SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the CSVGN6 converter model.
      enum class Csvgn6SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Csvgn6MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Controlled susceptance (component base)
      };

      /// Initial values for the CSVGN6 converter model.
      enum class Csvgn6InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for CSVGN6: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Csvgn6
       */
      template <typename real_type, typename index_type>
      using Csvgn6Data =
          ComponentData<real_type,
                        index_type,
                        Csvgn6Parameters,
                        Csvgn6Buses,
                        Csvgn6SignalInputs,
                        Csvgn6SignalOutputs,
                        Csvgn6MonitorableVariables,
                        Csvgn6InitialValues>;

      /// Type of the manifest of the CSVGN6 data
      using Csvgn6Manifest = ComponentManifest<Csvgn6Parameters,
                                               Csvgn6Buses,
                                               Csvgn6SignalInputs,
                                               Csvgn6SignalOutputs,
                                               Csvgn6MonitorableVariables,
                                               Csvgn6InitialValues>;

      /// Units, symbols and descriptions of the CSVGN6 data
      inline constexpr Csvgn6Manifest CSVGN6_MANIFEST{
          .class_name     = "Csvgn6",
          .description    = "Static var compensator model with limited regulator stages and fast override",
          .parameters     = {{
              {Csvgn6Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Csvgn6Parameters::Ts1, "s", "T_{s1}", "Voltage transducer lag time constant"},
              {Csvgn6Parameters::Vemax, "p.u.", "V_e^{\\max}", "Maximum second regulator output"},
              {Csvgn6Parameters::Ts2, "s", "T_{s2}", "First regulator lead time constant"},
              {Csvgn6Parameters::Ts3, "s", "T_{s3}", "First regulator lag time constant"},
              {Csvgn6Parameters::Ts4, "s", "T_{s4}", "Second regulator lead time constant"},
              {Csvgn6Parameters::Ts5, "s", "T_{s5}", "Second regulator lag time constant"},
              {Csvgn6Parameters::Ksvs, "p.u.", "K_\\mathrm{SVS}", "Regulator gain"},
              {Csvgn6Parameters::Ksd, "p.u.", "K_\\mathrm{SD}", "Discontinuous control gain"},
              {Csvgn6Parameters::Bmax, "p.u.", "B^{\\max}", "Maximum susceptance"},
              {Csvgn6Parameters::Bpmax, "p.u.", "B_p^{\\max}", "Maximum controlled susceptance"},
              {Csvgn6Parameters::Bpmin, "p.u.", "B_p^{\\min}", "Minimum controlled susceptance"},
              {Csvgn6Parameters::Bmin, "p.u.", "B^{\\min}", "Minimum susceptance"},
              {Csvgn6Parameters::Ts6, "s", "T_{s6}", "Firing control time constant"},
              {Csvgn6Parameters::DV, "p.u.", "D_V", "Fast override threshold"},
              {Csvgn6Parameters::Vemin, "p.u.", "V_e^{\\min}", "Minimum second regulator output"},
              {Csvgn6Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum first regulator output"},
              {Csvgn6Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum first regulator output"},
              {Csvgn6Parameters::Bias, "p.u.", "B_\\mathrm{bias}", "Constant shunt susceptance"},
              {Csvgn6Parameters::Bshunt, "p.u.", "B_\\mathrm{sh}", "Switched shunt susceptance"},
          }},
          .buses          = {{
              {Csvgn6Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Csvgn6SignalInputs::vref, "Voltage-control reference"},
              {Csvgn6SignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {Csvgn6SignalOutputs::ir, "Terminal current, real component"},
              {Csvgn6SignalOutputs::ii, "Terminal current, imaginary component"},
              {Csvgn6SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Csvgn6MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Csvgn6MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Csvgn6MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Csvgn6MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Csvgn6MonitorableVariables::b, "p.u.", "Controlled susceptance, component base"},
          }},
          .initial_values = {{
              {Csvgn6InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Csvgn6InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Csvgn6InitialValues::in_service, "boolean", "Initial service status"},
              {Csvgn6InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Csvgn6InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Csvgn6InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CSVGN6_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
