/**
 * @file Ld1pacData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LD1PAC load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the LD1PAC load model.
    enum class Ld1pacParameters : size_t
    {
      TV,     ///< \f$T_V\f$ Voltage measurement time constant
      Tf,     ///< \f$T_f\f$ Frequency measurement time constant
      CompPF, ///< \f$p_\mathrm{f}\f$ Power factor at a voltage of 1 p.u.
      Rstall, ///< \f$R_\mathrm{stall}\f$ Stall resistance
      Xstall, ///< \f$X_\mathrm{stall}\f$ Stall reactance
      Tstall, ///< \f$T_\mathrm{stall}\f$ Stall time delay
      LFadj,  ///< \f$L_\mathrm{fadj}\f$ Adjustment of the breakdown voltage to the loading factor
      KP1,    ///< \f$K_{P1}\f$ Active-power coefficient above breakdown
      KP2,    ///< \f$K_{P2}\f$ Active-power coefficient below breakdown
      NP1,    ///< \f$N_{P1}\f$ Active-power exponent above breakdown
      NP2,    ///< \f$N_{P2}\f$ Active-power exponent below breakdown
      KQ1,    ///< \f$K_{Q1}\f$ Reactive-power coefficient above breakdown
      KQ2,    ///< \f$K_{Q2}\f$ Reactive-power coefficient below breakdown
      NQ1,    ///< \f$N_{Q1}\f$ Reactive-power exponent above breakdown
      NQ2,    ///< \f$N_{Q2}\f$ Reactive-power exponent below breakdown
      Vbrk,   ///< \f$V_\mathrm{brk}\f$ Breakdown voltage
      CmpKpf, ///< \f$K_\mathrm{pf}\f$ Active-power frequency sensitivity
      CmpKqf, ///< \f$K_\mathrm{qf}\f$ Reactive-power frequency sensitivity
      Vc1off, ///< \f$V_\mathrm{c1off}\f$ Voltage at which contactors start to open
      Vc2off, ///< \f$V_\mathrm{c2off}\f$ Voltage at which all contactors are open
      Vc1on,  ///< \f$V_\mathrm{c1on}\f$ Voltage at which all contactors are closed
      Vc2on,  ///< \f$V_\mathrm{c2on}\f$ Voltage at which contactors start to close
      Tth,    ///< \f$T_\mathrm{th}\f$ Heating time constant
      Th1t,   ///< \f$\theta_1\f$ Temperature at which relays start to trip
      Th2t,   ///< \f$\theta_2\f$ Temperature at which all relays have tripped
      fuvr,   ///< \f$f_\mathrm{uvr}\f$ Fraction with undervoltage relays
      MBase,  ///< \f$S^\mathrm{base}\f$ Motor power base
    };

    /// Buses for the LD1PAC load model.
    enum class Ld1pacBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the LD1PAC load model.
    enum class Ld1pacSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the LD1PAC load model.
    enum class Ld1pacSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class Ld1pacMonitorableVariables : size_t
    {
      ir,   ///< Terminal current, real component (system base)
      ii,   ///< Terminal current, imaginary component (system base)
      p,    ///< Active power into the bus (system base)
      q,    ///< Reactive power into the bus (system base)
      temp, ///< Motor temperature
    };

    /// Initial values for the LD1PAC load model.
    enum class Ld1pacInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for LD1PAC: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Ld1pac
     */
    template <typename real_type, typename index_type>
    using Ld1pacData =
        ComponentData<real_type,
                      index_type,
                      Ld1pacParameters,
                      Ld1pacBuses,
                      Ld1pacSignalInputs,
                      Ld1pacSignalOutputs,
                      Ld1pacMonitorableVariables,
                      Ld1pacInitialValues>;

    /// Type of the manifest of the LD1PAC data
    using Ld1pacManifest = ComponentManifest<Ld1pacParameters,
                                             Ld1pacBuses,
                                             Ld1pacSignalInputs,
                                             Ld1pacSignalOutputs,
                                             Ld1pacMonitorableVariables,
                                             Ld1pacInitialValues>;

    /// Units, symbols and descriptions of the LD1PAC data
    inline constexpr Ld1pacManifest LD1PAC_MANIFEST{
        .class_name     = "Ld1pac",
        .description    = "Performance model of aggregate single-phase air conditioners without stalling",
        .parameters     = {{
            {Ld1pacParameters::TV, "s", "T_V", "Voltage measurement time constant"},
            {Ld1pacParameters::Tf, "s", "T_f", "Frequency measurement time constant"},
            {Ld1pacParameters::CompPF, "-", "p_\\mathrm{f}", "Power factor at a voltage of 1 p.u."},
            {Ld1pacParameters::Rstall, "p.u.", "R_\\mathrm{stall}", "Stall resistance"},
            {Ld1pacParameters::Xstall, "p.u.", "X_\\mathrm{stall}", "Stall reactance"},
            {Ld1pacParameters::Tstall, "s", "T_\\mathrm{stall}", "Stall time delay"},
            {Ld1pacParameters::LFadj, "-", "L_\\mathrm{fadj}", "Adjustment of the breakdown voltage to the loading factor"},
            {Ld1pacParameters::KP1, "p.u.", "K_{P1}", "Active-power coefficient above breakdown"},
            {Ld1pacParameters::KP2, "p.u.", "K_{P2}", "Active-power coefficient below breakdown"},
            {Ld1pacParameters::NP1, "-", "N_{P1}", "Active-power exponent above breakdown"},
            {Ld1pacParameters::NP2, "-", "N_{P2}", "Active-power exponent below breakdown"},
            {Ld1pacParameters::KQ1, "p.u.", "K_{Q1}", "Reactive-power coefficient above breakdown"},
            {Ld1pacParameters::KQ2, "p.u.", "K_{Q2}", "Reactive-power coefficient below breakdown"},
            {Ld1pacParameters::NQ1, "-", "N_{Q1}", "Reactive-power exponent above breakdown"},
            {Ld1pacParameters::NQ2, "-", "N_{Q2}", "Reactive-power exponent below breakdown"},
            {Ld1pacParameters::Vbrk, "p.u.", "V_\\mathrm{brk}", "Breakdown voltage"},
            {Ld1pacParameters::CmpKpf, "p.u.", "K_\\mathrm{pf}", "Active-power frequency sensitivity"},
            {Ld1pacParameters::CmpKqf, "p.u.", "K_\\mathrm{qf}", "Reactive-power frequency sensitivity"},
            {Ld1pacParameters::Vc1off, "p.u.", "V_\\mathrm{c1off}", "Voltage at which contactors start to open"},
            {Ld1pacParameters::Vc2off, "p.u.", "V_\\mathrm{c2off}", "Voltage at which all contactors are open"},
            {Ld1pacParameters::Vc1on, "p.u.", "V_\\mathrm{c1on}", "Voltage at which all contactors are closed"},
            {Ld1pacParameters::Vc2on, "p.u.", "V_\\mathrm{c2on}", "Voltage at which contactors start to close"},
            {Ld1pacParameters::Tth, "s", "T_\\mathrm{th}", "Heating time constant"},
            {Ld1pacParameters::Th1t, "p.u.", "\\theta_1", "Temperature at which relays start to trip"},
            {Ld1pacParameters::Th2t, "p.u.", "\\theta_2", "Temperature at which all relays have tripped"},
            {Ld1pacParameters::fuvr, "-", "f_\\mathrm{uvr}", "Fraction with undervoltage relays"},
            {Ld1pacParameters::MBase, "MVA", "S^\\mathrm{base}", "Motor power base"},
        }},
        .buses          = {{
            {Ld1pacBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Ld1pacSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {Ld1pacMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {Ld1pacMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {Ld1pacMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {Ld1pacMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {Ld1pacMonitorableVariables::temp, "p.u.", "Motor temperature"},
        }},
        .initial_values = {{
            {Ld1pacInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {Ld1pacInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {Ld1pacInitialValues::in_service, "boolean", "Initial service status"},
            {Ld1pacInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(LD1PAC_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
