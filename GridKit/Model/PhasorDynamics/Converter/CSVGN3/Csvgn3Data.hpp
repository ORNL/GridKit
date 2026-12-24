/**
 * @file Csvgn3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CSVGN3 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CSVGN3 converter model.
      enum class Csvgn3Parameters : size_t
      {
        mva,   ///< \f$S^\mathrm{base}\f$ Component power base
        K,     ///< \f$K\f$ Regulator gain
        T1,    ///< \f$T_1\f$ First lead time constant
        T2,    ///< \f$T_2\f$ Second lead time constant
        T3,    ///< \f$T_3\f$ First lag time constant
        T4,    ///< \f$T_4\f$ Second lag time constant
        T5,    ///< \f$T_5\f$ Thyristor lag time constant
        Rmin,  ///< \f$R^{\min}\f$ Minimum reactor output
        Vmax,  ///< \f$V^{\max}\f$ Maximum regulator output
        Vmin,  ///< \f$V^{\min}\f$ Minimum regulator output
        CBase, ///< \f$C^\mathrm{base}\f$ Capacitor size
        Vov,   ///< \f$V_\mathrm{ov}\f$ Override voltage
      };

      /// Buses for the CSVGN3 converter model.
      enum class Csvgn3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CSVGN3 converter model.
      enum class Csvgn3SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the CSVGN3 converter model.
      enum class Csvgn3SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Csvgn3MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Susceptance (component base)
      };

      /// Initial values for the CSVGN3 converter model.
      enum class Csvgn3InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for CSVGN3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Csvgn3
       */
      template <typename real_type, typename index_type>
      using Csvgn3Data =
          ComponentData<real_type,
                        index_type,
                        Csvgn3Parameters,
                        Csvgn3Buses,
                        Csvgn3SignalInputs,
                        Csvgn3SignalOutputs,
                        Csvgn3MonitorableVariables,
                        Csvgn3InitialValues>;

      /// Type of the manifest of the CSVGN3 data
      using Csvgn3Manifest = ComponentManifest<Csvgn3Parameters,
                                               Csvgn3Buses,
                                               Csvgn3SignalInputs,
                                               Csvgn3SignalOutputs,
                                               Csvgn3MonitorableVariables,
                                               Csvgn3InitialValues>;

      /// Units, symbols and descriptions of the CSVGN3 data
      inline constexpr Csvgn3Manifest CSVGN3_MANIFEST{
          .class_name     = "Csvgn3",
          .description    = "Static shunt compensator model with voltage override",
          .parameters     = {{
              {Csvgn3Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Csvgn3Parameters::K, "p.u.", "K", "Regulator gain"},
              {Csvgn3Parameters::T1, "s", "T_1", "First lead time constant"},
              {Csvgn3Parameters::T2, "s", "T_2", "Second lead time constant"},
              {Csvgn3Parameters::T3, "s", "T_3", "First lag time constant"},
              {Csvgn3Parameters::T4, "s", "T_4", "Second lag time constant"},
              {Csvgn3Parameters::T5, "s", "T_5", "Thyristor lag time constant"},
              {Csvgn3Parameters::Rmin, "Mvar", "R^{\\min}", "Minimum reactor output"},
              {Csvgn3Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum regulator output"},
              {Csvgn3Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum regulator output"},
              {Csvgn3Parameters::CBase, "Mvar", "C^\\mathrm{base}", "Capacitor size"},
              {Csvgn3Parameters::Vov, "p.u.", "V_\\mathrm{ov}", "Override voltage"},
          }},
          .buses          = {{
              {Csvgn3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Csvgn3SignalInputs::vref, "Voltage-control reference"},
              {Csvgn3SignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {Csvgn3SignalOutputs::ir, "Terminal current, real component"},
              {Csvgn3SignalOutputs::ii, "Terminal current, imaginary component"},
              {Csvgn3SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Csvgn3MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Csvgn3MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Csvgn3MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Csvgn3MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Csvgn3MonitorableVariables::b, "p.u.", "Susceptance, component base"},
          }},
          .initial_values = {{
              {Csvgn3InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Csvgn3InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Csvgn3InitialValues::in_service, "boolean", "Initial service status"},
              {Csvgn3InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Csvgn3InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Csvgn3InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CSVGN3_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
