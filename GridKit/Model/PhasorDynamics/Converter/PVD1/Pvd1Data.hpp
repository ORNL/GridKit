/**
 * @file Pvd1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PVD1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the PVD1 converter model.
      enum class Pvd1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Pqflag, ///< \f$s_\mathrm{PQ}\f$ Current priority flag
        Xc,     ///< \f$X_c\f$ Line drop compensation reactance
        Qmx,    ///< \f$Q^{\max}\f$ Maximum reactive power of the voltage droop
        Qmn,    ///< \f$Q^{\min}\f$ Minimum reactive power of the voltage droop
        V0,     ///< \f$V_0\f$ Lower limit of the voltage droop deadband
        V1,     ///< \f$V_1\f$ Upper limit of the voltage droop deadband
        Dqdv,   ///< \f$D_\mathrm{qv}\f$ Voltage droop slope
        fdbd,   ///< \f$f_\mathrm{db}\f$ Overfrequency droop deadband
        Ddn,    ///< \f$D_\mathrm{dn}\f$ Down-regulation droop gain
        Imax,   ///< \f$I^{\max}\f$ Apparent current limit
        Vt0,    ///< \f$V_{t0}\f$ Voltage below which all generation is cut out
        Vt1,    ///< \f$V_{t1}\f$ Voltage below which cut-out starts
        Vt2,    ///< \f$V_{t2}\f$ Voltage above which cut-out starts
        Vt3,    ///< \f$V_{t3}\f$ Voltage above which all generation is cut out
        Vrflag, ///< \f$r_V\f$ Fraction that reconnects after a voltage cut-out
        Ft0,    ///< \f$f_{t0}\f$ Frequency below which all generation is cut out
        Ft1,    ///< \f$f_{t1}\f$ Frequency below which cut-out starts
        Ft2,    ///< \f$f_{t2}\f$ Frequency above which cut-out starts
        Ft3,    ///< \f$f_{t3}\f$ Frequency above which all generation is cut out
        Frflag, ///< \f$r_f\f$ Fraction that reconnects after a frequency cut-out
        Tg,     ///< \f$T_g\f$ Inverter current lag time constant
        Tf,     ///< \f$T_f\f$ Frequency measurement lag time constant
        Vtmax,  ///< \f$V_T^{\max}\f$ Voltage limit of the reactive-current management
        Lvpnt1, ///< \f$V_{A1}\f$ Voltage of full active current
        lvpnt0, ///< \f$V_{A0}\f$ Voltage of zero active current
      };

      /// Buses for the PVD1 converter model.
      enum class Pvd1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PVD1 converter model.
      enum class Pvd1SignalInputs : size_t
      {
        freq,    ///< Optional bus frequency, absolute per unit signal ID
        freqref, ///< Optional frequency reference, absolute per unit signal ID
        paux,    ///< Optional auxiliary power input signal ID
        pref,    ///< Optional active-power reference signal ID
        qref,    ///< Optional reactive-power reference signal ID
      };

      /// Signal outputs for the PVD1 converter model.
      enum class Pvd1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pvd1MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the PVD1 converter model.
      enum class Pvd1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        freq,       ///< Bus frequency, absolute per unit
        freqref,    ///< Frequency reference, absolute per unit
        paux,       ///< Auxiliary power input
        pref,       ///< Active-power reference
        qref,       ///< Reactive-power reference
      };

      /**
       * @brief Model data for PVD1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pvd1
       */
      template <typename real_type, typename index_type>
      using Pvd1Data =
          ComponentData<real_type,
                        index_type,
                        Pvd1Parameters,
                        Pvd1Buses,
                        Pvd1SignalInputs,
                        Pvd1SignalOutputs,
                        Pvd1MonitorableVariables,
                        Pvd1InitialValues>;

      /// Type of the manifest of the PVD1 data
      using Pvd1Manifest = ComponentManifest<Pvd1Parameters,
                                             Pvd1Buses,
                                             Pvd1SignalInputs,
                                             Pvd1SignalOutputs,
                                             Pvd1MonitorableVariables,
                                             Pvd1InitialValues>;

      /// Units, symbols and descriptions of the PVD1 data
      inline constexpr Pvd1Manifest PVD1_MANIFEST{
          .class_name     = "Pvd1",
          .description    = "Distributed photovoltaic system model",
          .parameters     = {{
              {Pvd1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Pvd1Parameters::Pqflag, "boolean", "s_\\mathrm{PQ}", "Current priority flag"},
              {Pvd1Parameters::Xc, "p.u.", "X_c", "Line drop compensation reactance"},
              {Pvd1Parameters::Qmx, "p.u.", "Q^{\\max}", "Maximum reactive power of the voltage droop"},
              {Pvd1Parameters::Qmn, "p.u.", "Q^{\\min}", "Minimum reactive power of the voltage droop"},
              {Pvd1Parameters::V0, "p.u.", "V_0", "Lower limit of the voltage droop deadband"},
              {Pvd1Parameters::V1, "p.u.", "V_1", "Upper limit of the voltage droop deadband"},
              {Pvd1Parameters::Dqdv, "p.u.", "D_\\mathrm{qv}", "Voltage droop slope"},
              {Pvd1Parameters::fdbd, "p.u.", "f_\\mathrm{db}", "Overfrequency droop deadband"},
              {Pvd1Parameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Down-regulation droop gain"},
              {Pvd1Parameters::Imax, "p.u.", "I^{\\max}", "Apparent current limit"},
              {Pvd1Parameters::Vt0, "p.u.", "V_{t0}", "Voltage below which all generation is cut out"},
              {Pvd1Parameters::Vt1, "p.u.", "V_{t1}", "Voltage below which cut-out starts"},
              {Pvd1Parameters::Vt2, "p.u.", "V_{t2}", "Voltage above which cut-out starts"},
              {Pvd1Parameters::Vt3, "p.u.", "V_{t3}", "Voltage above which all generation is cut out"},
              {Pvd1Parameters::Vrflag, "-", "r_V", "Fraction that reconnects after a voltage cut-out"},
              {Pvd1Parameters::Ft0, "p.u.", "f_{t0}", "Frequency below which all generation is cut out"},
              {Pvd1Parameters::Ft1, "p.u.", "f_{t1}", "Frequency below which cut-out starts"},
              {Pvd1Parameters::Ft2, "p.u.", "f_{t2}", "Frequency above which cut-out starts"},
              {Pvd1Parameters::Ft3, "p.u.", "f_{t3}", "Frequency above which all generation is cut out"},
              {Pvd1Parameters::Frflag, "-", "r_f", "Fraction that reconnects after a frequency cut-out"},
              {Pvd1Parameters::Tg, "s", "T_g", "Inverter current lag time constant"},
              {Pvd1Parameters::Tf, "s", "T_f", "Frequency measurement lag time constant"},
              {Pvd1Parameters::Vtmax, "p.u.", "V_T^{\\max}", "Voltage limit of the reactive-current management"},
              {Pvd1Parameters::Lvpnt1, "p.u.", "V_{A1}", "Voltage of full active current"},
              {Pvd1Parameters::lvpnt0, "p.u.", "V_{A0}", "Voltage of zero active current"},
          }},
          .buses          = {{
              {Pvd1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Pvd1SignalInputs::freq, "Bus frequency, absolute per unit"},
              {Pvd1SignalInputs::freqref, "Frequency reference, absolute per unit"},
              {Pvd1SignalInputs::paux, "Auxiliary power input, system base"},
              {Pvd1SignalInputs::pref, "Active-power reference, system base"},
              {Pvd1SignalInputs::qref, "Reactive-power reference, system base"},
          }},
          .outputs        = {{
              {Pvd1SignalOutputs::ir, "Terminal current, real component"},
              {Pvd1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Pvd1SignalOutputs::pbranch, "Active power into the bus"},
              {Pvd1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Pvd1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Pvd1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Pvd1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Pvd1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Pvd1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Pvd1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Pvd1InitialValues::in_service, "boolean", "Initial service status"},
              {Pvd1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Pvd1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Pvd1InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {Pvd1InitialValues::freqref, "p.u.", "Frequency reference, absolute per unit"},
              {Pvd1InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Pvd1InitialValues::pref, "p.u.", "Active-power reference"},
              {Pvd1InitialValues::qref, "p.u.", "Reactive-power reference"},
          }},
      };

      static_assert(PVD1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
