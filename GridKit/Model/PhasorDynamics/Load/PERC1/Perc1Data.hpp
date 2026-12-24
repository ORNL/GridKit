/**
 * @file Perc1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PERC1 load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the PERC1 load model.
    enum class Perc1Parameters : size_t
    {
      Lfm,    ///< \f$L_\mathrm{fm}\f$ Ratio of initial active power to power base
      Dbfl,   ///< \f$d_l\f$ Lower frequency deadband
      Dbfh,   ///< \f$d_h\f$ Upper frequency deadband
      Kdroop, ///< \f$K_\mathrm{droop}\f$ Frequency droop gain
      Kvp,    ///< \f$K_{vp}\f$ Active-power washout gain
      Tvp,    ///< \f$T_{vp}\f$ Active-power washout time constant
      Kvq,    ///< \f$K_{vq}\f$ Reactive-power washout gain
      Tvq,    ///< \f$T_{vq}\f$ Reactive-power washout time constant
      Tap,    ///< \f$T_{ap}\f$ Active-power lead time constant
      Tbp,    ///< \f$T_{bp}\f$ Active-power lag time constant
      Taq,    ///< \f$T_{aq}\f$ Reactive-power lead time constant
      Tbq,    ///< \f$T_{bq}\f$ Reactive-power lag time constant
      nP,     ///< \f$n_P\f$ Active-power voltage exponent
      nQ,     ///< \f$n_Q\f$ Reactive-power voltage exponent
      Ipmax,  ///< \f$I_p^{\max}\f$ Maximum active current
      Ipmin,  ///< \f$I_p^{\min}\f$ Minimum active current
      Iqmax,  ///< \f$I_q^{\max}\f$ Maximum reactive current
      Iqmin,  ///< \f$I_q^{\min}\f$ Minimum reactive current
      Fcease, ///< \f$F_\mathrm{cease}\f$ Fraction that ceases
      Tt,     ///< \f$T_t\f$ Output current time constant
      Tv,     ///< \f$T_v\f$ Voltage measurement time constant
      Tf,     ///< \f$T_f\f$ Frequency measurement time constant
    };

    /// Buses for the PERC1 load model.
    enum class Perc1Buses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the PERC1 load model.
    enum class Perc1SignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the PERC1 load model.
    enum class Perc1SignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Perc1MonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      vfilt, ///< Filtered terminal voltage
    };

    /// Initial values for the PERC1 load model.
    enum class Perc1InitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for PERC1: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Perc1
     */
    template <typename real_type, typename index_type>
    using Perc1Data =
        ComponentData<real_type,
                      index_type,
                      Perc1Parameters,
                      Perc1Buses,
                      Perc1SignalInputs,
                      Perc1SignalOutputs,
                      Perc1MonitorableVariables,
                      Perc1InitialValues>;

    /// Type of the manifest of the PERC1 data
    using Perc1Manifest = ComponentManifest<Perc1Parameters,
                                            Perc1Buses,
                                            Perc1SignalInputs,
                                            Perc1SignalOutputs,
                                            Perc1MonitorableVariables,
                                            Perc1InitialValues>;

    /// Units, symbols and descriptions of the PERC1 data
    inline constexpr Perc1Manifest PERC1_MANIFEST{
        .class_name     = "Perc1",
        .description    = "Aggregate power electronic load model with voltage and frequency dependence",
        .parameters     = {{
            {Perc1Parameters::Lfm, "-", "L_\\mathrm{fm}", "Ratio of initial active power to power base"},
            {Perc1Parameters::Dbfl, "p.u.", "d_l", "Lower frequency deadband"},
            {Perc1Parameters::Dbfh, "p.u.", "d_h", "Upper frequency deadband"},
            {Perc1Parameters::Kdroop, "p.u.", "K_\\mathrm{droop}", "Frequency droop gain"},
            {Perc1Parameters::Kvp, "s", "K_{vp}", "Active-power washout gain"},
            {Perc1Parameters::Tvp, "s", "T_{vp}", "Active-power washout time constant"},
            {Perc1Parameters::Kvq, "s", "K_{vq}", "Reactive-power washout gain"},
            {Perc1Parameters::Tvq, "s", "T_{vq}", "Reactive-power washout time constant"},
            {Perc1Parameters::Tap, "s", "T_{ap}", "Active-power lead time constant"},
            {Perc1Parameters::Tbp, "s", "T_{bp}", "Active-power lag time constant"},
            {Perc1Parameters::Taq, "s", "T_{aq}", "Reactive-power lead time constant"},
            {Perc1Parameters::Tbq, "s", "T_{bq}", "Reactive-power lag time constant"},
            {Perc1Parameters::nP, "-", "n_P", "Active-power voltage exponent"},
            {Perc1Parameters::nQ, "-", "n_Q", "Reactive-power voltage exponent"},
            {Perc1Parameters::Ipmax, "p.u.", "I_p^{\\max}", "Maximum active current"},
            {Perc1Parameters::Ipmin, "p.u.", "I_p^{\\min}", "Minimum active current"},
            {Perc1Parameters::Iqmax, "p.u.", "I_q^{\\max}", "Maximum reactive current"},
            {Perc1Parameters::Iqmin, "p.u.", "I_q^{\\min}", "Minimum reactive current"},
            {Perc1Parameters::Fcease, "-", "F_\\mathrm{cease}", "Fraction that ceases"},
            {Perc1Parameters::Tt, "s", "T_t", "Output current time constant"},
            {Perc1Parameters::Tv, "s", "T_v", "Voltage measurement time constant"},
            {Perc1Parameters::Tf, "s", "T_f", "Frequency measurement time constant"},
        }},
        .buses          = {{
            {Perc1Buses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Perc1SignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Perc1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Perc1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Perc1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Perc1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Perc1MonitorableVariables::vfilt, "p.u.", "Filtered terminal voltage"},
        }},
        .initial_values = {{
            {Perc1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Perc1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Perc1InitialValues::in_service, "boolean", "Initial service status"},
            {Perc1InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(PERC1_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
