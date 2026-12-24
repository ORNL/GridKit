/**
 * @file Perc2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PERC2 load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the PERC2 load model.
    enum class Perc2Parameters : size_t
    {
      Lfm,    ///< \f$L_\mathrm{fm}\f$ Ratio of initial active power to power base
      Tt,     ///< \f$T_t\f$ Output current time constant
      Tv,     ///< \f$T_v\f$ Voltage measurement time constant
      Tf,     ///< \f$T_f\f$ Frequency measurement time constant
      Dbdl,   ///< \f$d_l\f$ Lower frequency deadband
      Dbdh,   ///< \f$d_h\f$ Upper frequency deadband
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
      Imax,   ///< \f$I^{\max}\f$ Maximum total current
      Fcease, ///< \f$F_\mathrm{cease}\f$ Fraction that ceases
    };

    /// Buses for the PERC2 load model.
    enum class Perc2Buses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the PERC2 load model.
    enum class Perc2SignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the PERC2 load model.
    enum class Perc2SignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Perc2MonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      vfilt, ///< Filtered terminal voltage
    };

    /// Initial values for the PERC2 load model.
    enum class Perc2InitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for PERC2: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Perc2
     */
    template <typename real_type, typename index_type>
    using Perc2Data =
        ComponentData<real_type,
                      index_type,
                      Perc2Parameters,
                      Perc2Buses,
                      Perc2SignalInputs,
                      Perc2SignalOutputs,
                      Perc2MonitorableVariables,
                      Perc2InitialValues>;

    /// Type of the manifest of the PERC2 data
    using Perc2Manifest = ComponentManifest<Perc2Parameters,
                                            Perc2Buses,
                                            Perc2SignalInputs,
                                            Perc2SignalOutputs,
                                            Perc2MonitorableVariables,
                                            Perc2InitialValues>;

    /// Units, symbols and descriptions of the PERC2 data
    inline constexpr Perc2Manifest PERC2_MANIFEST{
        .class_name     = "Perc2",
        .description    = "Aggregate power electronic load model with a total current limit",
        .parameters     = {{
            {Perc2Parameters::Lfm, "-", "L_\\mathrm{fm}", "Ratio of initial active power to power base"},
            {Perc2Parameters::Tt, "s", "T_t", "Output current time constant"},
            {Perc2Parameters::Tv, "s", "T_v", "Voltage measurement time constant"},
            {Perc2Parameters::Tf, "s", "T_f", "Frequency measurement time constant"},
            {Perc2Parameters::Dbdl, "p.u.", "d_l", "Lower frequency deadband"},
            {Perc2Parameters::Dbdh, "p.u.", "d_h", "Upper frequency deadband"},
            {Perc2Parameters::Kdroop, "p.u.", "K_\\mathrm{droop}", "Frequency droop gain"},
            {Perc2Parameters::Kvp, "s", "K_{vp}", "Active-power washout gain"},
            {Perc2Parameters::Tvp, "s", "T_{vp}", "Active-power washout time constant"},
            {Perc2Parameters::Kvq, "s", "K_{vq}", "Reactive-power washout gain"},
            {Perc2Parameters::Tvq, "s", "T_{vq}", "Reactive-power washout time constant"},
            {Perc2Parameters::Tap, "s", "T_{ap}", "Active-power lead time constant"},
            {Perc2Parameters::Tbp, "s", "T_{bp}", "Active-power lag time constant"},
            {Perc2Parameters::Taq, "s", "T_{aq}", "Reactive-power lead time constant"},
            {Perc2Parameters::Tbq, "s", "T_{bq}", "Reactive-power lag time constant"},
            {Perc2Parameters::nP, "-", "n_P", "Active-power voltage exponent"},
            {Perc2Parameters::nQ, "-", "n_Q", "Reactive-power voltage exponent"},
            {Perc2Parameters::Ipmax, "p.u.", "I_p^{\\max}", "Maximum active current"},
            {Perc2Parameters::Ipmin, "p.u.", "I_p^{\\min}", "Minimum active current"},
            {Perc2Parameters::Iqmax, "p.u.", "I_q^{\\max}", "Maximum reactive current"},
            {Perc2Parameters::Iqmin, "p.u.", "I_q^{\\min}", "Minimum reactive current"},
            {Perc2Parameters::Imax, "p.u.", "I^{\\max}", "Maximum total current"},
            {Perc2Parameters::Fcease, "-", "F_\\mathrm{cease}", "Fraction that ceases"},
        }},
        .buses          = {{
            {Perc2Buses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Perc2SignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Perc2MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Perc2MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Perc2MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Perc2MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Perc2MonitorableVariables::vfilt, "p.u.", "Filtered terminal voltage"},
        }},
        .initial_values = {{
            {Perc2InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Perc2InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Perc2InitialValues::in_service, "boolean", "Initial service status"},
            {Perc2InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(PERC2_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
