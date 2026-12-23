/**
 * @file Csvgn1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CSVGN1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CSVGN1 converter model.
      enum class Csvgn1Parameters : size_t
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
      };

      /// Buses for the CSVGN1 converter model.
      enum class Csvgn1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CSVGN1 converter model.
      enum class Csvgn1SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional auxiliary voltage signal signal ID
      };

      /// Signal outputs for the CSVGN1 converter model.
      enum class Csvgn1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Csvgn1MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
        b,  ///< Susceptance
      };

      /// Initial values for the CSVGN1 converter model.
      enum class Csvgn1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        qbranch,    ///< Reactive power into the bus
        vs,         ///< Auxiliary voltage signal
        vref,       ///< Voltage-control reference
      };

      /**
       * @brief Model data for CSVGN1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Csvgn1
       */
      template <typename real_type, typename index_type>
      using Csvgn1Data =
          ComponentData<real_type,
                        index_type,
                        Csvgn1Parameters,
                        Csvgn1Buses,
                        Csvgn1SignalInputs,
                        Csvgn1SignalOutputs,
                        Csvgn1MonitorableVariables,
                        Csvgn1InitialValues>;

      /// Type of the manifest of the CSVGN1 data
      using Csvgn1Manifest = ComponentManifest<Csvgn1Parameters,
                                               Csvgn1Buses,
                                               Csvgn1SignalInputs,
                                               Csvgn1SignalOutputs,
                                               Csvgn1MonitorableVariables,
                                               Csvgn1InitialValues>;

      /// Units, symbols and descriptions of the CSVGN1 data
      inline constexpr Csvgn1Manifest CSVGN1_MANIFEST{
          .class_name     = "Csvgn1",
          .description    = "Static shunt compensator model",
          .parameters     = {{
              {Csvgn1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Csvgn1Parameters::K, "p.u.", "K", "Regulator gain"},
              {Csvgn1Parameters::T1, "s", "T_1", "First lead time constant"},
              {Csvgn1Parameters::T2, "s", "T_2", "Second lead time constant"},
              {Csvgn1Parameters::T3, "s", "T_3", "First lag time constant"},
              {Csvgn1Parameters::T4, "s", "T_4", "Second lag time constant"},
              {Csvgn1Parameters::T5, "s", "T_5", "Thyristor lag time constant"},
              {Csvgn1Parameters::Rmin, "Mvar", "R^{\\min}", "Minimum reactor output"},
              {Csvgn1Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum regulator output"},
              {Csvgn1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum regulator output"},
              {Csvgn1Parameters::CBase, "Mvar", "C^\\mathrm{base}", "Capacitor size"},
          }},
          .buses          = {{
              {Csvgn1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Csvgn1SignalInputs::vref, "Voltage-control reference"},
              {Csvgn1SignalInputs::vs, "Auxiliary voltage signal"},
          }},
          .outputs        = {{
              {Csvgn1SignalOutputs::ir, "Terminal current, real component"},
              {Csvgn1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Csvgn1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Csvgn1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Csvgn1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Csvgn1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Csvgn1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Csvgn1MonitorableVariables::b, "p.u.", "Susceptance"},
          }},
          .initial_values = {{
              {Csvgn1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Csvgn1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Csvgn1InitialValues::in_service, "boolean", "Initial service status"},
              {Csvgn1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Csvgn1InitialValues::vs, "p.u.", "Auxiliary voltage signal"},
              {Csvgn1InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CSVGN1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
