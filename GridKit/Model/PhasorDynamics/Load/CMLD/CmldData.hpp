/**
 * @file CmldData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CMLD load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the CMLD load model.
    enum class CmldParameters : size_t
    {
      Mbase,  ///< \f$S^\mathrm{base}\f$ Load power base
      Bss,    ///< \f$B_\mathrm{ss}\f$ Substation shunt susceptance
      Rfdr,   ///< \f$R_\mathrm{fdr}\f$ Feeder resistance
      Xfdr,   ///< \f$X_\mathrm{fdr}\f$ Feeder reactance
      Fb,     ///< \f$F_\mathrm{b}\f$ Fraction of the feeder shunt compensation at the substation end
      Xxf,    ///< \f$X_\mathrm{xf}\f$ Transformer reactance
      Tfixhs, ///< \f$T_\mathrm{fixhs}\f$ Transformer high-side fixed tap
      Tfixls, ///< \f$T_\mathrm{fixls}\f$ Transformer low-side fixed tap
      LTC,    ///< \f$M_\mathrm{LTC}\f$ Automatic tap adjustment
      Tmin,   ///< \f$T^{\min}\f$ Minimum variable tap
      Tmax,   ///< \f$T^{\max}\f$ Maximum variable tap
      Step,   ///< \f$T^\mathrm{step}\f$ Variable tap step
      Vmin,   ///< \f$V^{\min}\f$ Minimum low-side bus voltage
      Vmax,   ///< \f$V^{\max}\f$ Maximum low-side bus voltage
      FmA,    ///< \f$F_\mathrm{mA}\f$ Motor A fraction of the active power
      FmB,    ///< \f$F_\mathrm{mB}\f$ Motor B fraction of the active power
      FmC,    ///< \f$F_\mathrm{mC}\f$ Motor C fraction of the active power
      FmD,    ///< \f$F_\mathrm{mD}\f$ Motor D fraction of the active power
      Fel,    ///< \f$F_\mathrm{el}\f$ Electronic fraction of the active power
      PFel,   ///< \f$p_\mathrm{fel}\f$ Electronic load power factor
      Vd1,    ///< \f$V_{d1}\f$ Voltage below which the electronic load decreases
      Vd2,    ///< \f$V_{d2}\f$ Voltage below which the electronic load is zero
      PFs,    ///< \f$p_\mathrm{fs}\f$ Static load power factor
      P1e,    ///< \f$P_\mathrm{1e}\f$ Static load exponent of active-power term 1
      P1c,    ///< \f$P_\mathrm{1c}\f$ Static load coefficient of active-power term 1
      P2e,    ///< \f$P_\mathrm{2e}\f$ Static load exponent of active-power term 2
      P2c,    ///< \f$P_\mathrm{2c}\f$ Static load coefficient of active-power term 2
      Pfrq,   ///< \f$P_\mathrm{frq}\f$ Static load frequency sensitivity of active power
      Q1e,    ///< \f$Q_\mathrm{1e}\f$ Static load exponent of reactive-power term 1
      Q1c,    ///< \f$Q_\mathrm{1c}\f$ Static load coefficient of reactive-power term 1
      Q2e,    ///< \f$Q_\mathrm{2e}\f$ Static load exponent of reactive-power term 2
      Q2c,    ///< \f$Q_\mathrm{2c}\f$ Static load coefficient of reactive-power term 2
      Qfrq,   ///< \f$Q_\mathrm{frq}\f$ Static load frequency sensitivity of reactive power
      MtypA,  ///< \f$M_\mathrm{typA}\f$ Motor A type
      LFmA,   ///< \f$L_\mathrm{FA}\f$ Motor A loading factor
      RaA,    ///< \f$R_\mathrm{aA}\f$ Motor A stator resistance
      LsA,    ///< \f$L_\mathrm{sA}\f$ Motor A synchronous reactance
      LpA,    ///< \f$L'_\mathrm{A}\f$ Motor A transient reactance
      LppA,   ///< \f$L''_\mathrm{A}\f$ Motor A sub-transient reactance
      TpoA,   ///< \f$T'_\mathrm{poA}\f$ Motor A transient rotor time constant
      TppoA,  ///< \f$T''_\mathrm{poA}\f$ Motor A sub-transient rotor time constant
      HA,     ///< \f$H_\mathrm{A}\f$ Motor A inertia constant
      etrqA,  ///< \f$e_\mathrm{trqA}\f$ Motor A torque speed exponent
      Ftr1A,  ///< \f$F_\mathrm{tr1A}\f$ Motor A first undervoltage trip fraction
      Ftrt2A, ///< \f$F_\mathrm{tr2A}\f$ Motor A second undervoltage trip fraction
      MtypB,  ///< \f$M_\mathrm{typB}\f$ Motor B type
      LFmB,   ///< \f$L_\mathrm{FB}\f$ Motor B loading factor
      RaB,    ///< \f$R_\mathrm{aB}\f$ Motor B stator resistance
      LsB,    ///< \f$L_\mathrm{sB}\f$ Motor B synchronous reactance
      LpB,    ///< \f$L'_\mathrm{B}\f$ Motor B transient reactance
      LppB,   ///< \f$L''_\mathrm{B}\f$ Motor B sub-transient reactance
      TpoB,   ///< \f$T'_\mathrm{poB}\f$ Motor B transient rotor time constant
      TppoB,  ///< \f$T''_\mathrm{poB}\f$ Motor B sub-transient rotor time constant
      HB,     ///< \f$H_\mathrm{B}\f$ Motor B inertia constant
      etrqB,  ///< \f$e_\mathrm{trqB}\f$ Motor B torque speed exponent
      Ftr1B,  ///< \f$F_\mathrm{tr1B}\f$ Motor B first undervoltage trip fraction
      Ftrt2B, ///< \f$F_\mathrm{tr2B}\f$ Motor B second undervoltage trip fraction
      MtypC,  ///< \f$M_\mathrm{typC}\f$ Motor C type
      LFmC,   ///< \f$L_\mathrm{FC}\f$ Motor C loading factor
      RaC,    ///< \f$R_\mathrm{aC}\f$ Motor C stator resistance
      LsC,    ///< \f$L_\mathrm{sC}\f$ Motor C synchronous reactance
      LpC,    ///< \f$L'_\mathrm{C}\f$ Motor C transient reactance
      LppC,   ///< \f$L''_\mathrm{C}\f$ Motor C sub-transient reactance
      TpoC,   ///< \f$T'_\mathrm{poC}\f$ Motor C transient rotor time constant
      TppoC,  ///< \f$T''_\mathrm{poC}\f$ Motor C sub-transient rotor time constant
      HC,     ///< \f$H_\mathrm{C}\f$ Motor C inertia constant
      etrqC,  ///< \f$e_\mathrm{trqC}\f$ Motor C torque speed exponent
      Ftr1C,  ///< \f$F_\mathrm{tr1C}\f$ Motor C first undervoltage trip fraction
      Ftrt2C, ///< \f$F_\mathrm{tr2C}\f$ Motor C second undervoltage trip fraction
      Tstall, ///< \f$T_\mathrm{stallD}\f$ Motor D stall time delay
      Tv,     ///< \f$T_\mathrm{vD}\f$ Motor D voltage measurement time constant
      Tf,     ///< \f$T_\mathrm{f}\f$ Motor D frequency measurement time constant
      CompLF, ///< \f$L_\mathrm{FD}\f$ Motor D loading factor
      CompPF, ///< \f$p_\mathrm{fD}\f$ Motor D power factor at a voltage of 1 p.u.
      Rstall, ///< \f$R_\mathrm{stallD}\f$ Motor D stall resistance
      Xstall, ///< \f$X_\mathrm{stallD}\f$ Motor D stall reactance
      LFadj,  ///< \f$L_\mathrm{fadj}\f$ Motor D adjustment of the breakdown voltage to the loading factor
      Kp1,    ///< \f$K_{P1}\f$ Motor D active-power coefficient above breakdown
      Np1,    ///< \f$N_{P1}\f$ Motor D active-power exponent above breakdown
      Kq1,    ///< \f$K_{Q1}\f$ Motor D reactive-power coefficient above breakdown
      Nq1,    ///< \f$N_{Q1}\f$ Motor D reactive-power exponent above breakdown
      Kp2,    ///< \f$K_{P2}\f$ Motor D active-power coefficient below breakdown
      Np2,    ///< \f$N_{P2}\f$ Motor D active-power exponent below breakdown
      Kq2,    ///< \f$K_{Q2}\f$ Motor D reactive-power coefficient below breakdown
      Nq2,    ///< \f$N_{Q2}\f$ Motor D reactive-power exponent below breakdown
      Vbrk,   ///< \f$V_\mathrm{brk}\f$ Motor D breakdown voltage
      CmpKpf, ///< \f$K_\mathrm{pf}\f$ Motor D active-power frequency sensitivity
      CmpKqf, ///< \f$K_\mathrm{qf}\f$ Motor D reactive-power frequency sensitivity
      Vc1off, ///< \f$V_\mathrm{c1offD}\f$ Motor D voltage at which contactors start to open
      Vc2off, ///< \f$V_\mathrm{c2offD}\f$ Motor D voltage at which all contactors are open
      Vc1on,  ///< \f$V_\mathrm{c1onD}\f$ Motor D voltage at which all contactors are closed
      Vc2on,  ///< \f$V_\mathrm{c2onD}\f$ Motor D voltage at which contactors start to close
      Tth,    ///< \f$T_\mathrm{thD}\f$ Motor D heating time constant
      Th1t,   ///< \f$\theta_{1,\mathrm{D}}\f$ Motor D temperature at which relays start to trip
      Th2t,   ///< \f$\theta_{2,\mathrm{D}}\f$ Motor D temperature at which all relays have tripped
      Fuvr,   ///< \f$F_\mathrm{uvrD}\f$ Motor D fraction with undervoltage relays
      Frcel,  ///< \f$F_\mathrm{rcel}\f$ Fraction of the electronic load that recovers from low voltage
    };

    /// Buses for the CMLD load model.
    enum class CmldBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the CMLD load model.
    enum class CmldSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the CMLD load model.
    enum class CmldSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class CmldMonitorableVariables : size_t
    {
      ir,      ///< Terminal current, real component (system base)
      ii,      ///< Terminal current, imaginary component (system base)
      p,       ///< Active power into the bus (system base)
      q,       ///< Reactive power into the bus (system base)
      vload,   ///< Load bus voltage magnitude
      omega_a, ///< Motor A speed deviation
      omega_b, ///< Motor B speed deviation
      omega_c, ///< Motor C speed deviation
    };

    /// Initial values for the CMLD load model.
    enum class CmldInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
      speed_a,    ///< Motor A speed deviation
      speed_b,    ///< Motor B speed deviation
      speed_c,    ///< Motor C speed deviation
      bf,         ///< Total feeder shunt compensation
    };

    /**
     * @brief Model data for CMLD: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Cmld
     */
    template <typename real_type, typename index_type>
    using CmldData =
        ComponentData<real_type,
                      index_type,
                      CmldParameters,
                      CmldBuses,
                      CmldSignalInputs,
                      CmldSignalOutputs,
                      CmldMonitorableVariables,
                      CmldInitialValues>;

    /// Type of the manifest of the CMLD data
    using CmldManifest = ComponentManifest<CmldParameters,
                                           CmldBuses,
                                           CmldSignalInputs,
                                           CmldSignalOutputs,
                                           CmldMonitorableVariables,
                                           CmldInitialValues>;

    /// Units, symbols and descriptions of the CMLD data
    inline constexpr CmldManifest CMLD_MANIFEST{
        .class_name     = "Cmld",
        .description    = "Composite load model of three three-phase motors, one single-phase motor, electronic load, and static load behind a transformer and feeder",
        .parameters     = {{
            {CmldParameters::Mbase, "MVA", "S^\\mathrm{base}", "Load power base"},
            {CmldParameters::Bss, "p.u.", "B_\\mathrm{ss}", "Substation shunt susceptance"},
            {CmldParameters::Rfdr, "p.u.", "R_\\mathrm{fdr}", "Feeder resistance"},
            {CmldParameters::Xfdr, "p.u.", "X_\\mathrm{fdr}", "Feeder reactance"},
            {CmldParameters::Fb, "-", "F_\\mathrm{b}", "Fraction of the feeder shunt compensation at the substation end"},
            {CmldParameters::Xxf, "p.u.", "X_\\mathrm{xf}", "Transformer reactance"},
            {CmldParameters::Tfixhs, "p.u.", "T_\\mathrm{fixhs}", "Transformer high-side fixed tap"},
            {CmldParameters::Tfixls, "p.u.", "T_\\mathrm{fixls}", "Transformer low-side fixed tap"},
            {CmldParameters::LTC, "-", "M_\\mathrm{LTC}", "Automatic tap adjustment"},
            {CmldParameters::Tmin, "p.u.", "T^{\\min}", "Minimum variable tap"},
            {CmldParameters::Tmax, "p.u.", "T^{\\max}", "Maximum variable tap"},
            {CmldParameters::Step, "p.u.", "T^\\mathrm{step}", "Variable tap step"},
            {CmldParameters::Vmin, "p.u.", "V^{\\min}", "Minimum low-side bus voltage"},
            {CmldParameters::Vmax, "p.u.", "V^{\\max}", "Maximum low-side bus voltage"},
            {CmldParameters::FmA, "-", "F_\\mathrm{mA}", "Motor A fraction of the active power"},
            {CmldParameters::FmB, "-", "F_\\mathrm{mB}", "Motor B fraction of the active power"},
            {CmldParameters::FmC, "-", "F_\\mathrm{mC}", "Motor C fraction of the active power"},
            {CmldParameters::FmD, "-", "F_\\mathrm{mD}", "Motor D fraction of the active power"},
            {CmldParameters::Fel, "-", "F_\\mathrm{el}", "Electronic fraction of the active power"},
            {CmldParameters::PFel, "-", "p_\\mathrm{fel}", "Electronic load power factor"},
            {CmldParameters::Vd1, "p.u.", "V_{d1}", "Voltage below which the electronic load decreases"},
            {CmldParameters::Vd2, "p.u.", "V_{d2}", "Voltage below which the electronic load is zero"},
            {CmldParameters::PFs, "-", "p_\\mathrm{fs}", "Static load power factor"},
            {CmldParameters::P1e, "-", "P_\\mathrm{1e}", "Static load exponent of active-power term 1"},
            {CmldParameters::P1c, "-", "P_\\mathrm{1c}", "Static load coefficient of active-power term 1"},
            {CmldParameters::P2e, "-", "P_\\mathrm{2e}", "Static load exponent of active-power term 2"},
            {CmldParameters::P2c, "-", "P_\\mathrm{2c}", "Static load coefficient of active-power term 2"},
            {CmldParameters::Pfrq, "p.u.", "P_\\mathrm{frq}", "Static load frequency sensitivity of active power"},
            {CmldParameters::Q1e, "-", "Q_\\mathrm{1e}", "Static load exponent of reactive-power term 1"},
            {CmldParameters::Q1c, "-", "Q_\\mathrm{1c}", "Static load coefficient of reactive-power term 1"},
            {CmldParameters::Q2e, "-", "Q_\\mathrm{2e}", "Static load exponent of reactive-power term 2"},
            {CmldParameters::Q2c, "-", "Q_\\mathrm{2c}", "Static load coefficient of reactive-power term 2"},
            {CmldParameters::Qfrq, "p.u.", "Q_\\mathrm{frq}", "Static load frequency sensitivity of reactive power"},
            {CmldParameters::MtypA, "-", "M_\\mathrm{typA}", "Motor A type"},
            {CmldParameters::LFmA, "-", "L_\\mathrm{FA}", "Motor A loading factor"},
            {CmldParameters::RaA, "p.u.", "R_\\mathrm{aA}", "Motor A stator resistance"},
            {CmldParameters::LsA, "p.u.", "L_\\mathrm{sA}", "Motor A synchronous reactance"},
            {CmldParameters::LpA, "p.u.", "L'_\\mathrm{A}", "Motor A transient reactance"},
            {CmldParameters::LppA, "p.u.", "L''_\\mathrm{A}", "Motor A sub-transient reactance"},
            {CmldParameters::TpoA, "s", "T'_\\mathrm{poA}", "Motor A transient rotor time constant"},
            {CmldParameters::TppoA, "s", "T''_\\mathrm{poA}", "Motor A sub-transient rotor time constant"},
            {CmldParameters::HA, "s", "H_\\mathrm{A}", "Motor A inertia constant"},
            {CmldParameters::etrqA, "-", "e_\\mathrm{trqA}", "Motor A torque speed exponent"},
            {CmldParameters::Ftr1A, "-", "F_\\mathrm{tr1A}", "Motor A first undervoltage trip fraction"},
            {CmldParameters::Ftrt2A, "-", "F_\\mathrm{tr2A}", "Motor A second undervoltage trip fraction"},
            {CmldParameters::MtypB, "-", "M_\\mathrm{typB}", "Motor B type"},
            {CmldParameters::LFmB, "-", "L_\\mathrm{FB}", "Motor B loading factor"},
            {CmldParameters::RaB, "p.u.", "R_\\mathrm{aB}", "Motor B stator resistance"},
            {CmldParameters::LsB, "p.u.", "L_\\mathrm{sB}", "Motor B synchronous reactance"},
            {CmldParameters::LpB, "p.u.", "L'_\\mathrm{B}", "Motor B transient reactance"},
            {CmldParameters::LppB, "p.u.", "L''_\\mathrm{B}", "Motor B sub-transient reactance"},
            {CmldParameters::TpoB, "s", "T'_\\mathrm{poB}", "Motor B transient rotor time constant"},
            {CmldParameters::TppoB, "s", "T''_\\mathrm{poB}", "Motor B sub-transient rotor time constant"},
            {CmldParameters::HB, "s", "H_\\mathrm{B}", "Motor B inertia constant"},
            {CmldParameters::etrqB, "-", "e_\\mathrm{trqB}", "Motor B torque speed exponent"},
            {CmldParameters::Ftr1B, "-", "F_\\mathrm{tr1B}", "Motor B first undervoltage trip fraction"},
            {CmldParameters::Ftrt2B, "-", "F_\\mathrm{tr2B}", "Motor B second undervoltage trip fraction"},
            {CmldParameters::MtypC, "-", "M_\\mathrm{typC}", "Motor C type"},
            {CmldParameters::LFmC, "-", "L_\\mathrm{FC}", "Motor C loading factor"},
            {CmldParameters::RaC, "p.u.", "R_\\mathrm{aC}", "Motor C stator resistance"},
            {CmldParameters::LsC, "p.u.", "L_\\mathrm{sC}", "Motor C synchronous reactance"},
            {CmldParameters::LpC, "p.u.", "L'_\\mathrm{C}", "Motor C transient reactance"},
            {CmldParameters::LppC, "p.u.", "L''_\\mathrm{C}", "Motor C sub-transient reactance"},
            {CmldParameters::TpoC, "s", "T'_\\mathrm{poC}", "Motor C transient rotor time constant"},
            {CmldParameters::TppoC, "s", "T''_\\mathrm{poC}", "Motor C sub-transient rotor time constant"},
            {CmldParameters::HC, "s", "H_\\mathrm{C}", "Motor C inertia constant"},
            {CmldParameters::etrqC, "-", "e_\\mathrm{trqC}", "Motor C torque speed exponent"},
            {CmldParameters::Ftr1C, "-", "F_\\mathrm{tr1C}", "Motor C first undervoltage trip fraction"},
            {CmldParameters::Ftrt2C, "-", "F_\\mathrm{tr2C}", "Motor C second undervoltage trip fraction"},
            {CmldParameters::Tstall, "s", "T_\\mathrm{stallD}", "Motor D stall time delay"},
            {CmldParameters::Tv, "s", "T_\\mathrm{vD}", "Motor D voltage measurement time constant"},
            {CmldParameters::Tf, "s", "T_\\mathrm{f}", "Motor D frequency measurement time constant"},
            {CmldParameters::CompLF, "-", "L_\\mathrm{FD}", "Motor D loading factor"},
            {CmldParameters::CompPF, "-", "p_\\mathrm{fD}", "Motor D power factor at a voltage of 1 p.u."},
            {CmldParameters::Rstall, "p.u.", "R_\\mathrm{stallD}", "Motor D stall resistance"},
            {CmldParameters::Xstall, "p.u.", "X_\\mathrm{stallD}", "Motor D stall reactance"},
            {CmldParameters::LFadj, "-", "L_\\mathrm{fadj}", "Motor D adjustment of the breakdown voltage to the loading factor"},
            {CmldParameters::Kp1, "p.u.", "K_{P1}", "Motor D active-power coefficient above breakdown"},
            {CmldParameters::Np1, "-", "N_{P1}", "Motor D active-power exponent above breakdown"},
            {CmldParameters::Kq1, "p.u.", "K_{Q1}", "Motor D reactive-power coefficient above breakdown"},
            {CmldParameters::Nq1, "-", "N_{Q1}", "Motor D reactive-power exponent above breakdown"},
            {CmldParameters::Kp2, "p.u.", "K_{P2}", "Motor D active-power coefficient below breakdown"},
            {CmldParameters::Np2, "-", "N_{P2}", "Motor D active-power exponent below breakdown"},
            {CmldParameters::Kq2, "p.u.", "K_{Q2}", "Motor D reactive-power coefficient below breakdown"},
            {CmldParameters::Nq2, "-", "N_{Q2}", "Motor D reactive-power exponent below breakdown"},
            {CmldParameters::Vbrk, "p.u.", "V_\\mathrm{brk}", "Motor D breakdown voltage"},
            {CmldParameters::CmpKpf, "p.u.", "K_\\mathrm{pf}", "Motor D active-power frequency sensitivity"},
            {CmldParameters::CmpKqf, "p.u.", "K_\\mathrm{qf}", "Motor D reactive-power frequency sensitivity"},
            {CmldParameters::Vc1off, "p.u.", "V_\\mathrm{c1offD}", "Motor D voltage at which contactors start to open"},
            {CmldParameters::Vc2off, "p.u.", "V_\\mathrm{c2offD}", "Motor D voltage at which all contactors are open"},
            {CmldParameters::Vc1on, "p.u.", "V_\\mathrm{c1onD}", "Motor D voltage at which all contactors are closed"},
            {CmldParameters::Vc2on, "p.u.", "V_\\mathrm{c2onD}", "Motor D voltage at which contactors start to close"},
            {CmldParameters::Tth, "s", "T_\\mathrm{thD}", "Motor D heating time constant"},
            {CmldParameters::Th1t, "p.u.", "\\theta_{1,\\mathrm{D}}", "Motor D temperature at which relays start to trip"},
            {CmldParameters::Th2t, "p.u.", "\\theta_{2,\\mathrm{D}}", "Motor D temperature at which all relays have tripped"},
            {CmldParameters::Fuvr, "-", "F_\\mathrm{uvrD}", "Motor D fraction with undervoltage relays"},
            {CmldParameters::Frcel, "-", "F_\\mathrm{rcel}", "Fraction of the electronic load that recovers from low voltage"},
        }},
        .buses          = {{
            {CmldBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {CmldSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {CmldMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {CmldMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {CmldMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {CmldMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
            {CmldMonitorableVariables::vload, "p.u.", "Load bus voltage magnitude"},
            {CmldMonitorableVariables::omega_a, "p.u.", "Motor A speed deviation"},
            {CmldMonitorableVariables::omega_b, "p.u.", "Motor B speed deviation"},
            {CmldMonitorableVariables::omega_c, "p.u.", "Motor C speed deviation"},
        }},
        .initial_values = {{
            {CmldInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {CmldInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {CmldInitialValues::in_service, "boolean", "Initial service status"},
            {CmldInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
            {CmldInitialValues::speed_a, "p.u.", "Motor A speed deviation"},
            {CmldInitialValues::speed_b, "p.u.", "Motor B speed deviation"},
            {CmldInitialValues::speed_c, "p.u.", "Motor C speed deviation"},
            {CmldInitialValues::bf, "p.u.", "Total feeder shunt compensation"},
        }},
    };

    static_assert(CMLD_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit
