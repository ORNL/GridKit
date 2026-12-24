/**
 * @file Csvgn5Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CSVGN5 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CSVGN5 converter model.
      enum class Csvgn5Parameters : size_t
      {
        mva,   ///< \f$S^\mathrm{base}\f$ Component power base
        Ts1,   ///< \f$T_{s1}\f$ Voltage transducer lag time constant
        Vemax, ///< \f$V_e^{\max}\f$ Maximum error signal
        Ts2,   ///< \f$T_{s2}\f$ First regulator lead time constant
        Ts3,   ///< \f$T_{s3}\f$ First regulator lag time constant
        Ts4,   ///< \f$T_{s4}\f$ Second regulator lead time constant
        Ts5,   ///< \f$T_{s5}\f$ Second regulator lag time constant
        Ksvs,  ///< \f$K_\mathrm{SVS}\f$ Regulator gain
        Ksd,   ///< \f$K_\mathrm{SD}\f$ Discontinuous control gain
        Bmax,  ///< \f$B^{\max}\f$ Maximum susceptance
        Bpmax, ///< \f$B_p^{\max}\f$ Maximum controlled susceptance
        Bpmin, ///< \f$B_p^{\min}\f$ Minimum controlled susceptance
        Bmin,  ///< \f$B^{\min}\f$ Minimum susceptance
        Ts6,   ///< \f$T_{s6}\f$ Firing control time constant
        DV,    ///< \f$D_V\f$ Fast override threshold
      };

      /// Buses for the CSVGN5 converter model.
      enum class Csvgn5Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CSVGN5 converter model.
      enum class Csvgn5SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the CSVGN5 converter model.
      enum class Csvgn5SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Csvgn5MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Controlled susceptance (component base)
      };

      /// Initial values for the CSVGN5 converter model.
      enum class Csvgn5InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for CSVGN5: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Csvgn5
       */
      template <typename real_type, typename index_type>
      using Csvgn5Data =
          ComponentData<real_type,
                        index_type,
                        Csvgn5Parameters,
                        Csvgn5Buses,
                        Csvgn5SignalInputs,
                        Csvgn5SignalOutputs,
                        Csvgn5MonitorableVariables,
                        Csvgn5InitialValues>;

      /// Type of the manifest of the CSVGN5 data
      using Csvgn5Manifest = ComponentManifest<Csvgn5Parameters,
                                               Csvgn5Buses,
                                               Csvgn5SignalInputs,
                                               Csvgn5SignalOutputs,
                                               Csvgn5MonitorableVariables,
                                               Csvgn5InitialValues>;

      /// Units, symbols and descriptions of the CSVGN5 data
      inline constexpr Csvgn5Manifest CSVGN5_MANIFEST{
          .class_name     = "Csvgn5",
          .description    = "Static var compensator model with fast override",
          .parameters     = {{
              {Csvgn5Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Csvgn5Parameters::Ts1, "s", "T_{s1}", "Voltage transducer lag time constant"},
              {Csvgn5Parameters::Vemax, "p.u.", "V_e^{\\max}", "Maximum error signal"},
              {Csvgn5Parameters::Ts2, "s", "T_{s2}", "First regulator lead time constant"},
              {Csvgn5Parameters::Ts3, "s", "T_{s3}", "First regulator lag time constant"},
              {Csvgn5Parameters::Ts4, "s", "T_{s4}", "Second regulator lead time constant"},
              {Csvgn5Parameters::Ts5, "s", "T_{s5}", "Second regulator lag time constant"},
              {Csvgn5Parameters::Ksvs, "p.u.", "K_\\mathrm{SVS}", "Regulator gain"},
              {Csvgn5Parameters::Ksd, "p.u.", "K_\\mathrm{SD}", "Discontinuous control gain"},
              {Csvgn5Parameters::Bmax, "p.u.", "B^{\\max}", "Maximum susceptance"},
              {Csvgn5Parameters::Bpmax, "p.u.", "B_p^{\\max}", "Maximum controlled susceptance"},
              {Csvgn5Parameters::Bpmin, "p.u.", "B_p^{\\min}", "Minimum controlled susceptance"},
              {Csvgn5Parameters::Bmin, "p.u.", "B^{\\min}", "Minimum susceptance"},
              {Csvgn5Parameters::Ts6, "s", "T_{s6}", "Firing control time constant"},
              {Csvgn5Parameters::DV, "p.u.", "D_V", "Fast override threshold"},
          }},
          .buses          = {{
              {Csvgn5Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Csvgn5SignalInputs::vref, "Voltage-control reference"},
              {Csvgn5SignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {Csvgn5SignalOutputs::ir, "Terminal current, real component"},
              {Csvgn5SignalOutputs::ii, "Terminal current, imaginary component"},
              {Csvgn5SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Csvgn5MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Csvgn5MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Csvgn5MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Csvgn5MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Csvgn5MonitorableVariables::b, "p.u.", "Controlled susceptance, component base"},
          }},
          .initial_values = {{
              {Csvgn5InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Csvgn5InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Csvgn5InitialValues::in_service, "boolean", "Initial service status"},
              {Csvgn5InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Csvgn5InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Csvgn5InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CSVGN5_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
