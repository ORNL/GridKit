/**
 * @file Ldev1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LDEV1 load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the LDEV1 load model.
    enum class Ldev1Parameters : size_t
    {
      Lfm,    ///< \f$L_\mathrm{fm}\f$ Ratio of initial active power to power base
      Tfltr,  ///< \f$T_\mathrm{fltr}\f$ Voltage and frequency measurement time constant
      Dbd,    ///< \f$d_\mathrm{bd}\f$ Frequency deadband half-width
      Kdroop, ///< \f$K_\mathrm{droop}\f$ Frequency droop gain
      Kvp,    ///< \f$K_{vp}\f$ Active-power washout gain
      Tvp,    ///< \f$T_{vp}\f$ Active-power washout time constant
      Kvq,    ///< \f$K_{vq}\f$ Reactive-power washout gain
      Tvq,    ///< \f$T_{vq}\f$ Reactive-power washout time constant
      Ta,     ///< \f$T_a\f$ Lead time constant
      Tb,     ///< \f$T_b\f$ Lag time constant
      FrA,    ///< \f$F_{rA}\f$ Fraction of path A
      FrB,    ///< \f$F_{rB}\f$ Fraction of path B
      FrC,    ///< \f$F_{rC}\f$ Fraction of path C
      nPA,    ///< \f$n_{PA}\f$ Active-power voltage exponent of path A
      nQA,    ///< \f$n_{QA}\f$ Reactive-power voltage exponent of path A
      nPB,    ///< \f$n_{PB}\f$ Active-power voltage exponent of path B
      nQB,    ///< \f$n_{QB}\f$ Reactive-power voltage exponent of path B
      nPC,    ///< \f$n_{PC}\f$ Active-power voltage exponent of path C
      nQC,    ///< \f$n_{QC}\f$ Reactive-power voltage exponent of path C
      nPD,    ///< \f$n_{PD}\f$ Active-power voltage exponent of path D
      nQD,    ///< \f$n_{QD}\f$ Reactive-power voltage exponent of path D
      FcA,    ///< \f$F_{cA}\f$ Fraction of path A that ceases
      FcB,    ///< \f$F_{cB}\f$ Fraction of path B that ceases
      FcC,    ///< \f$F_{cC}\f$ Fraction of path C that ceases
      Ipmax,  ///< \f$I_p^{\max}\f$ Maximum active current
      Ipmin,  ///< \f$I_p^{\min}\f$ Minimum active current
      Iqmax,  ///< \f$I_q^{\max}\f$ Maximum reactive current
      Iqmin,  ///< \f$I_q^{\min}\f$ Minimum reactive current
      Tnum,   ///< \f$T_\mathrm{num}\f$ Output current time constant
    };

    /// Buses for the LDEV1 load model.
    enum class Ldev1Buses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the LDEV1 load model.
    enum class Ldev1SignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the LDEV1 load model.
    enum class Ldev1SignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Ldev1MonitorableVariables : size_t
    {
      ir,    ///< Terminal current, real component (system base)
      ii,    ///< Terminal current, imaginary component (system base)
      p,     ///< Active power into the bus (system base)
      q,     ///< Reactive power into the bus (system base)
      vfilt, ///< Filtered terminal voltage
    };

    /// Initial values for the LDEV1 load model.
    enum class Ldev1InitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for LDEV1: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Ldev1
     */
    template <typename real_type, typename index_type>
    using Ldev1Data =
        ComponentData<real_type,
                      index_type,
                      Ldev1Parameters,
                      Ldev1Buses,
                      Ldev1SignalInputs,
                      Ldev1SignalOutputs,
                      Ldev1MonitorableVariables,
                      Ldev1InitialValues>;

    /// Type of the manifest of the LDEV1 data
    using Ldev1Manifest = ComponentManifest<Ldev1Parameters,
                                            Ldev1Buses,
                                            Ldev1SignalInputs,
                                            Ldev1SignalOutputs,
                                            Ldev1MonitorableVariables,
                                            Ldev1InitialValues>;

    /// Units, symbols and descriptions of the LDEV1 data
    inline constexpr Ldev1Manifest LDEV1_MANIFEST{
        .class_name     = "Ldev1",
        .description    = "Aggregate power electronic load model with four voltage exponents",
        .parameters     = {{
            {Ldev1Parameters::Lfm, "-", "L_\\mathrm{fm}", "Ratio of initial active power to power base"},
            {Ldev1Parameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage and frequency measurement time constant"},
            {Ldev1Parameters::Dbd, "p.u.", "d_\\mathrm{bd}", "Frequency deadband half-width"},
            {Ldev1Parameters::Kdroop, "p.u.", "K_\\mathrm{droop}", "Frequency droop gain"},
            {Ldev1Parameters::Kvp, "s", "K_{vp}", "Active-power washout gain"},
            {Ldev1Parameters::Tvp, "s", "T_{vp}", "Active-power washout time constant"},
            {Ldev1Parameters::Kvq, "s", "K_{vq}", "Reactive-power washout gain"},
            {Ldev1Parameters::Tvq, "s", "T_{vq}", "Reactive-power washout time constant"},
            {Ldev1Parameters::Ta, "s", "T_a", "Lead time constant"},
            {Ldev1Parameters::Tb, "s", "T_b", "Lag time constant"},
            {Ldev1Parameters::FrA, "-", "F_{rA}", "Fraction of path A"},
            {Ldev1Parameters::FrB, "-", "F_{rB}", "Fraction of path B"},
            {Ldev1Parameters::FrC, "-", "F_{rC}", "Fraction of path C"},
            {Ldev1Parameters::nPA, "-", "n_{PA}", "Active-power voltage exponent of path A"},
            {Ldev1Parameters::nQA, "-", "n_{QA}", "Reactive-power voltage exponent of path A"},
            {Ldev1Parameters::nPB, "-", "n_{PB}", "Active-power voltage exponent of path B"},
            {Ldev1Parameters::nQB, "-", "n_{QB}", "Reactive-power voltage exponent of path B"},
            {Ldev1Parameters::nPC, "-", "n_{PC}", "Active-power voltage exponent of path C"},
            {Ldev1Parameters::nQC, "-", "n_{QC}", "Reactive-power voltage exponent of path C"},
            {Ldev1Parameters::nPD, "-", "n_{PD}", "Active-power voltage exponent of path D"},
            {Ldev1Parameters::nQD, "-", "n_{QD}", "Reactive-power voltage exponent of path D"},
            {Ldev1Parameters::FcA, "-", "F_{cA}", "Fraction of path A that ceases"},
            {Ldev1Parameters::FcB, "-", "F_{cB}", "Fraction of path B that ceases"},
            {Ldev1Parameters::FcC, "-", "F_{cC}", "Fraction of path C that ceases"},
            {Ldev1Parameters::Ipmax, "p.u.", "I_p^{\\max}", "Maximum active current"},
            {Ldev1Parameters::Ipmin, "p.u.", "I_p^{\\min}", "Minimum active current"},
            {Ldev1Parameters::Iqmax, "p.u.", "I_q^{\\max}", "Maximum reactive current"},
            {Ldev1Parameters::Iqmin, "p.u.", "I_q^{\\min}", "Minimum reactive current"},
            {Ldev1Parameters::Tnum, "s", "T_\\mathrm{num}", "Output current time constant"},
        }},
        .buses          = {{
            {Ldev1Buses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Ldev1SignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Ldev1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Ldev1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Ldev1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Ldev1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Ldev1MonitorableVariables::vfilt, "p.u.", "Filtered terminal voltage"},
        }},
        .initial_values = {{
            {Ldev1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Ldev1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Ldev1InitialValues::in_service, "boolean", "Initial service status"},
            {Ldev1InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(LDEV1_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
