#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class Perc1Parameters : size_t
    {
      Lfm,
      QPratio,
      Dbfl,
      Dbfh,
      Kdroop,
      Kvp,
      Tvp,
      Kvq,
      Tvq,
      Tap,
      Tbp,
      Taq,
      Tbq,
      nP,
      nQ,
      Ipmax,
      Ipmin,
      Iqmax,
      Iqmin,
      Fcease,
      Vcease,
      Tcease,
      Tdelay,
      Vrecon,
      Trecon,
      Tramp,
      Frecon,
      Tt,
      Tv,
      Tf,
    };

    enum class Perc1Buses : size_t
    {
      bus,
    };

    enum class Perc1SignalInputs : size_t
    {
      freq,
    };

    enum class Perc1SignalOutputs : size_t
    {
    };

    enum class Perc1MonitorableVariables : size_t
    {
      ir,
      ii,
      im,
      p,
      q,
      ip,
      iq,
      fracon,
    };

    enum class Perc1InitialValues : size_t
    {
      ir,
      ii,
      in_service,
    };

    template <typename real_type, typename index_type>
    using Perc1Data = ComponentData<real_type,
                                    index_type,
                                    Perc1Parameters,
                                    Perc1Buses,
                                    Perc1SignalInputs,
                                    Perc1SignalOutputs,
                                    Perc1MonitorableVariables,
                                    Perc1InitialValues>;

    using Perc1Manifest = ComponentManifest<Perc1Parameters,
                                            Perc1Buses,
                                            Perc1SignalInputs,
                                            Perc1SignalOutputs,
                                            Perc1MonitorableVariables,
                                            Perc1InitialValues>;

    inline constexpr Perc1Manifest PERC1_MANIFEST{
        .class_name     = "Perc1",
        .description    = "Power-electronic load with cessation and reconnection",
        .parameters     = {{
            {Perc1Parameters::Lfm, "-", "L_\\mathrm{fm}", "Loading factor defining component base"},
            {Perc1Parameters::QPratio, "-", "K_\\mathrm{qp}", "Controlled reactive-to-active power ratio"},
            {Perc1Parameters::Dbfl, "p.u.", "D_f^{\\min}", "Lower frequency deadband threshold"},
            {Perc1Parameters::Dbfh, "p.u.", "D_f^{\\max}", "Upper frequency deadband threshold"},
            {Perc1Parameters::Kdroop, "p.u./p.u.", "K_\\mathrm{droop}", "Active-power gain on frequency deviation"},
            {Perc1Parameters::Kvp, "s", "K_\\mathrm{vp}", "Active-power voltage-washout coefficient"},
            {Perc1Parameters::Tvp, "s", "T_\\mathrm{vp}", "Active-power washout time constant"},
            {Perc1Parameters::Kvq, "s", "K_\\mathrm{vq}", "Reactive-power voltage-washout coefficient"},
            {Perc1Parameters::Tvq, "s", "T_\\mathrm{vq}", "Reactive-power washout time constant"},
            {Perc1Parameters::Tap, "s", "T_\\mathrm{ap}", "Active-power lead time constant"},
            {Perc1Parameters::Tbp, "s", "T_\\mathrm{bp}", "Active-power lag time constant"},
            {Perc1Parameters::Taq, "s", "T_\\mathrm{aq}", "Reactive-power lead time constant"},
            {Perc1Parameters::Tbq, "s", "T_\\mathrm{bq}", "Reactive-power lag time constant"},
            {Perc1Parameters::nP, "-", "n_P", "Active-power voltage exponent"},
            {Perc1Parameters::nQ, "-", "n_Q", "Reactive-power voltage exponent"},
            {Perc1Parameters::Ipmax, "p.u.", "I_p^{\\max}", "Upper active-current limit"},
            {Perc1Parameters::Ipmin, "p.u.", "I_p^{\\min}", "Lower active-current limit"},
            {Perc1Parameters::Iqmax, "p.u.", "I_q^{\\max}", "Upper controlled reactive-current limit"},
            {Perc1Parameters::Iqmin, "p.u.", "I_q^{\\min}", "Lower controlled reactive-current limit"},
            {Perc1Parameters::Fcease, "-", "F_\\mathrm{cease}", "Fraction subject to cessation"},
            {Perc1Parameters::Vcease, "p.u.", "V_\\mathrm{cease}", "Undervoltage detection threshold"},
            {Perc1Parameters::Tcease, "s", "T_\\mathrm{cease}", "Required undervoltage duration"},
            {Perc1Parameters::Tdelay, "s", "T_\\mathrm{delay}", "Delay after cessation is committed"},
            {Perc1Parameters::Vrecon, "p.u.", "V_\\mathrm{recon}", "Voltage recovery threshold"},
            {Perc1Parameters::Trecon, "s", "T_\\mathrm{recon}", "Required recovery duration"},
            {Perc1Parameters::Tramp, "s", "T_\\mathrm{ramp}", "Duration of the reconnection ramp"},
            {Perc1Parameters::Frecon, "-", "F_\\mathrm{recon}", "Reconnected amount relative to the ceased fraction"},
            {Perc1Parameters::Tt, "s", "T_\\mathrm{t}", "Output-current lag time constant"},
            {Perc1Parameters::Tv, "s", "T_\\mathrm{v}", "Voltage measurement time constant"},
            {Perc1Parameters::Tf, "s", "T_\\mathrm{f}", "Frequency measurement time constant"},
        }},
        .buses          = {{
            {Perc1Buses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {Perc1SignalInputs::freq, "Optional absolute frequency, defaults to 1.0 p.u."},
        }},
        .outputs        = {},
        .monitors       = {{
            {Perc1MonitorableVariables::ir, "p.u.", "Terminal current, real component on system base"},
            {Perc1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component on system base"},
            {Perc1MonitorableVariables::im, "p.u.", "Terminal current magnitude on system base"},
            {Perc1MonitorableVariables::p, "p.u.", "Active power injected into the connected bus"},
            {Perc1MonitorableVariables::q, "p.u.", "Reactive power injected into the connected bus"},
            {Perc1MonitorableVariables::ip, "p.u.", "Active current on component base"},
            {Perc1MonitorableVariables::iq, "p.u.", "Reactive current on component base"},
            {Perc1MonitorableVariables::fracon, "-", "Connected-load multiplier"},
        }},
        .initial_values = {{
            {Perc1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base, defaults to zero"},
            {Perc1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base, defaults to zero"},
            {Perc1InitialValues::in_service, "binary", "Initial service status, defaults to true"},
        }},
    };

    static_assert(PERC1_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
