/**
 * @file Repcgfmc1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REPCGFMC1 plant control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the REPCGFMC1 plant control model.
      enum class Repcgfmc1Parameters : size_t
      {
        VFlag,    ///< \f$s_\mathrm{V}\f$ Site voltage control flag
        VrefFlag, ///< \f$s_\mathrm{Vref}\f$ Source of the grid-forming voltage reference
        FFRFlag,  ///< \f$s_\mathrm{FFR}\f$ Fast frequency response flag
        FRmax,    ///< \f$R_f^{\max}\f$ Maximum rate of the measured frequency
        FRmin,    ///< \f$R_f^{\min}\f$ Minimum rate of the measured frequency
        Tfrq,     ///< \f$T_\mathrm{frq}\f$ Frequency filter time constant
        Vfth,     ///< \f$V_\mathrm{fth}\f$ Voltage below which the frequency error is zero
        Frefmax,  ///< \f$F_\mathrm{ref}^{\max}\f$ Maximum frequency reference
        Frefmin,  ///< \f$F_\mathrm{ref}^{\min}\f$ Minimum frequency reference
        Tfref,    ///< \f$T_\mathrm{fref}\f$ Frequency-reference lag time constant
        TVmeas,   ///< \f$T_\mathrm{Vmeas}\f$ Voltage filter time constant
        TVlag,    ///< \f$T_\mathrm{Vlag}\f$ Inverter-voltage communication lag time constant
        Rloss,    ///< \f$R_\mathrm{loss}\f$ Resistance of the active-power losses
        Xloss,    ///< \f$X_\mathrm{loss}\f$ Reactance of the reactive-power losses
        Vrefmax,  ///< \f$V_\mathrm{ref}^{\max}\f$ Maximum voltage reference
        Vrefmin,  ///< \f$V_\mathrm{ref}^{\min}\f$ Minimum voltage reference
        TVref,    ///< \f$T_\mathrm{Vref}\f$ Voltage-reference lag time constant
        dbfL1,    ///< \f$D_{f\mathrm{L}}\f$ Lower frequency deadband threshold
        dbfH1,    ///< \f$D_{f\mathrm{H}}\f$ Upper frequency deadband threshold
        Ddn,      ///< \f$D_\mathrm{dn}\f$ Droop gain above the reference frequency
        Dup,      ///< \f$D_\mathrm{up}\f$ Droop gain below the reference frequency
        Pfreqmax, ///< \f$P_\mathrm{freq}^{\max}\f$ Maximum active power of the frequency droop
        Pfreqmin, ///< \f$P_\mathrm{freq}^{\min}\f$ Minimum active power of the frequency droop
        Prefmax,  ///< \f$P_\mathrm{ref}^{\max}\f$ Maximum active-power target
        Prefmin,  ///< \f$P_\mathrm{ref}^{\min}\f$ Minimum active-power target
        TPmeas,   ///< \f$T_\mathrm{Pmeas}\f$ Active-power filter time constant
        Kip,      ///< \f$K_\mathrm{ip}\f$ Active-power integral gain
        PerrRmax, ///< \f$\Delta P^{\max}\f$ Maximum active-power error
        PerrRmin, ///< \f$\Delta P^{\min}\f$ Minimum active-power error
        Perrmax,  ///< \f$P_\mathrm{err}^{\max}\f$ Maximum active-power correction
        Perrmin,  ///< \f$P_\mathrm{err}^{\min}\f$ Minimum active-power correction
        TPlag,    ///< \f$T_\mathrm{Plag}\f$ Active-power command lag time constant
        Qrefmax,  ///< \f$Q_\mathrm{ref}^{\max}\f$ Maximum reactive-power target
        Qrefmin,  ///< \f$Q_\mathrm{ref}^{\min}\f$ Minimum reactive-power target
        TQmeas,   ///< \f$T_\mathrm{Qmeas}\f$ Reactive-power filter time constant
        Kiq,      ///< \f$K_\mathrm{iq}\f$ Reactive-power integral gain
        QerrRmax, ///< \f$\Delta Q^{\max}\f$ Maximum reactive-power error
        QerrRmin, ///< \f$\Delta Q^{\min}\f$ Minimum reactive-power error
        Qerrmax,  ///< \f$Q_\mathrm{err}^{\max}\f$ Maximum reactive-power correction
        Qerrmin,  ///< \f$Q_\mathrm{err}^{\min}\f$ Minimum reactive-power correction
        TQlag,    ///< \f$T_\mathrm{Qlag}\f$ Reactive-power command lag time constant
        Verrmax,  ///< \f$V_\mathrm{err}^{\max}\f$ Maximum site voltage error
        Verrmin,  ///< \f$V_\mathrm{err}^{\min}\f$ Minimum site voltage error
        dbVSL1,   ///< \f$D_{V\mathrm{L}}\f$ Lower site voltage deadband threshold
        dbVSH1,   ///< \f$D_{V\mathrm{H}}\f$ Upper site voltage deadband threshold
        Kpvc,     ///< \f$K_\mathrm{pvc}\f$ Site voltage control proportional gain
        Kivc,     ///< \f$K_\mathrm{ivc}\f$ Site voltage control integral gain
        Qvcmax,   ///< \f$Q_\mathrm{vc}^{\max}\f$ Maximum output of the site voltage control
        Qvcmin,   ///< \f$Q_\mathrm{vc}^{\min}\f$ Minimum output of the site voltage control
        Tvc,      ///< \f$T_\mathrm{vc}\f$ Site voltage control time constant
        MVABase,  ///< \f$S^\mathrm{base}\f$ Component power base
      };

      /// Buses for the REPCGFMC1 plant control model.
      enum class Repcgfmc1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REPCGFMC1 plant control model.
      enum class Repcgfmc1SignalInputs : size_t
      {
        p,       ///< Required branch active power signal ID
        q,       ///< Required branch reactive power signal ID
        freq,    ///< Optional bus frequency signal ID
        vinv,    ///< Optional terminal voltage magnitude of the inverter signal ID
        paux,    ///< Optional auxiliary active-power signal signal ID
        qaux,    ///< Optional auxiliary reactive-power signal signal ID
        vref,    ///< Optional site voltage reference signal ID
        qref,    ///< Optional site reactive-power reference signal ID
        pref,    ///< Optional site active-power reference signal ID
        freqref, ///< Optional site frequency reference signal ID
      };

      /// Signal outputs for the REPCGFMC1 plant control model.
      enum class Repcgfmc1SignalOutputs : size_t
      {
        vrefgfm, ///< Required voltage reference of the grid-forming branch signal ID
        wrefgfm, ///< Required frequency reference of the grid-forming branch, absolute per unit signal ID
        pcmdgfl, ///< Required active-power command of the grid-following branch signal ID
        qcmdgfl, ///< Required reactive-power command of the grid-following branch signal ID
      };

      /// Variables available through the monitor interface.
      enum class Repcgfmc1MonitorableVariables : size_t
      {
        vrefgfm, ///< Voltage reference of the grid-forming branch
        wrefgfm, ///< Frequency reference of the grid-forming branch
        pcmdgfl, ///< Active-power command of the grid-following branch (system base)
        qcmdgfl, ///< Reactive-power command of the grid-following branch (system base)
        ptarget, ///< Site active-power target (component base)
        qtarget, ///< Site reactive-power target (component base)
        vsite,   ///< Filtered site voltage
        fmeas,   ///< Filtered frequency
      };

      /// Initial values for the REPCGFMC1 plant control model.
      enum class Repcgfmc1InitialValues : size_t
      {
        vrefgfm, ///< Voltage reference of the grid-forming branch
        wrefgfm, ///< Frequency reference of the grid-forming branch, absolute per unit
        pcmdgfl, ///< Active-power command of the grid-following branch
        qcmdgfl, ///< Reactive-power command of the grid-following branch
        p,       ///< Branch active power
        q,       ///< Branch reactive power
        freq,    ///< Bus frequency
        vinv,    ///< Terminal voltage magnitude of the inverter
        paux,    ///< Auxiliary active-power signal
        qaux,    ///< Auxiliary reactive-power signal
        vref,    ///< Site voltage reference
        qref,    ///< Site reactive-power reference
        pref,    ///< Site active-power reference
        freqref, ///< Site frequency reference
      };

      /**
       * @brief Model data for REPCGFMC1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Repcgfmc1
       */
      template <typename real_type, typename index_type>
      using Repcgfmc1Data =
          ComponentData<real_type,
                        index_type,
                        Repcgfmc1Parameters,
                        Repcgfmc1Buses,
                        Repcgfmc1SignalInputs,
                        Repcgfmc1SignalOutputs,
                        Repcgfmc1MonitorableVariables,
                        Repcgfmc1InitialValues>;

      /// Type of the manifest of the REPCGFMC1 data
      using Repcgfmc1Manifest = ComponentManifest<Repcgfmc1Parameters,
                                                  Repcgfmc1Buses,
                                                  Repcgfmc1SignalInputs,
                                                  Repcgfmc1SignalOutputs,
                                                  Repcgfmc1MonitorableVariables,
                                                  Repcgfmc1InitialValues>;

      /// Units, symbols and descriptions of the REPCGFMC1 data
      inline constexpr Repcgfmc1Manifest REPCGFMC1_MANIFEST{
          .class_name     = "Repcgfmc1",
          .description    = "Plant control model for hybrid grid-forming and grid-following inverters",
          .parameters     = {{
              {Repcgfmc1Parameters::VFlag, "boolean", "s_\\mathrm{V}", "Site voltage control flag"},
              {Repcgfmc1Parameters::VrefFlag, "boolean", "s_\\mathrm{Vref}", "Source of the grid-forming voltage reference"},
              {Repcgfmc1Parameters::FFRFlag, "boolean", "s_\\mathrm{FFR}", "Fast frequency response flag"},
              {Repcgfmc1Parameters::FRmax, "p.u./s", "R_f^{\\max}", "Maximum rate of the measured frequency"},
              {Repcgfmc1Parameters::FRmin, "p.u./s", "R_f^{\\min}", "Minimum rate of the measured frequency"},
              {Repcgfmc1Parameters::Tfrq, "s", "T_\\mathrm{frq}", "Frequency filter time constant"},
              {Repcgfmc1Parameters::Vfth, "p.u.", "V_\\mathrm{fth}", "Voltage below which the frequency error is zero"},
              {Repcgfmc1Parameters::Frefmax, "p.u.", "F_\\mathrm{ref}^{\\max}", "Maximum frequency reference"},
              {Repcgfmc1Parameters::Frefmin, "p.u.", "F_\\mathrm{ref}^{\\min}", "Minimum frequency reference"},
              {Repcgfmc1Parameters::Tfref, "s", "T_\\mathrm{fref}", "Frequency-reference lag time constant"},
              {Repcgfmc1Parameters::TVmeas, "s", "T_\\mathrm{Vmeas}", "Voltage filter time constant"},
              {Repcgfmc1Parameters::TVlag, "s", "T_\\mathrm{Vlag}", "Inverter-voltage communication lag time constant"},
              {Repcgfmc1Parameters::Rloss, "p.u.", "R_\\mathrm{loss}", "Resistance of the active-power losses"},
              {Repcgfmc1Parameters::Xloss, "p.u.", "X_\\mathrm{loss}", "Reactance of the reactive-power losses"},
              {Repcgfmc1Parameters::Vrefmax, "p.u.", "V_\\mathrm{ref}^{\\max}", "Maximum voltage reference"},
              {Repcgfmc1Parameters::Vrefmin, "p.u.", "V_\\mathrm{ref}^{\\min}", "Minimum voltage reference"},
              {Repcgfmc1Parameters::TVref, "s", "T_\\mathrm{Vref}", "Voltage-reference lag time constant"},
              {Repcgfmc1Parameters::dbfL1, "p.u.", "D_{f\\mathrm{L}}", "Lower frequency deadband threshold"},
              {Repcgfmc1Parameters::dbfH1, "p.u.", "D_{f\\mathrm{H}}", "Upper frequency deadband threshold"},
              {Repcgfmc1Parameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Droop gain above the reference frequency"},
              {Repcgfmc1Parameters::Dup, "p.u.", "D_\\mathrm{up}", "Droop gain below the reference frequency"},
              {Repcgfmc1Parameters::Pfreqmax, "p.u.", "P_\\mathrm{freq}^{\\max}", "Maximum active power of the frequency droop"},
              {Repcgfmc1Parameters::Pfreqmin, "p.u.", "P_\\mathrm{freq}^{\\min}", "Minimum active power of the frequency droop"},
              {Repcgfmc1Parameters::Prefmax, "p.u.", "P_\\mathrm{ref}^{\\max}", "Maximum active-power target"},
              {Repcgfmc1Parameters::Prefmin, "p.u.", "P_\\mathrm{ref}^{\\min}", "Minimum active-power target"},
              {Repcgfmc1Parameters::TPmeas, "s", "T_\\mathrm{Pmeas}", "Active-power filter time constant"},
              {Repcgfmc1Parameters::Kip, "p.u./s", "K_\\mathrm{ip}", "Active-power integral gain"},
              {Repcgfmc1Parameters::PerrRmax, "p.u.", "\\Delta P^{\\max}", "Maximum active-power error"},
              {Repcgfmc1Parameters::PerrRmin, "p.u.", "\\Delta P^{\\min}", "Minimum active-power error"},
              {Repcgfmc1Parameters::Perrmax, "p.u.", "P_\\mathrm{err}^{\\max}", "Maximum active-power correction"},
              {Repcgfmc1Parameters::Perrmin, "p.u.", "P_\\mathrm{err}^{\\min}", "Minimum active-power correction"},
              {Repcgfmc1Parameters::TPlag, "s", "T_\\mathrm{Plag}", "Active-power command lag time constant"},
              {Repcgfmc1Parameters::Qrefmax, "p.u.", "Q_\\mathrm{ref}^{\\max}", "Maximum reactive-power target"},
              {Repcgfmc1Parameters::Qrefmin, "p.u.", "Q_\\mathrm{ref}^{\\min}", "Minimum reactive-power target"},
              {Repcgfmc1Parameters::TQmeas, "s", "T_\\mathrm{Qmeas}", "Reactive-power filter time constant"},
              {Repcgfmc1Parameters::Kiq, "p.u./s", "K_\\mathrm{iq}", "Reactive-power integral gain"},
              {Repcgfmc1Parameters::QerrRmax, "p.u.", "\\Delta Q^{\\max}", "Maximum reactive-power error"},
              {Repcgfmc1Parameters::QerrRmin, "p.u.", "\\Delta Q^{\\min}", "Minimum reactive-power error"},
              {Repcgfmc1Parameters::Qerrmax, "p.u.", "Q_\\mathrm{err}^{\\max}", "Maximum reactive-power correction"},
              {Repcgfmc1Parameters::Qerrmin, "p.u.", "Q_\\mathrm{err}^{\\min}", "Minimum reactive-power correction"},
              {Repcgfmc1Parameters::TQlag, "s", "T_\\mathrm{Qlag}", "Reactive-power command lag time constant"},
              {Repcgfmc1Parameters::Verrmax, "p.u.", "V_\\mathrm{err}^{\\max}", "Maximum site voltage error"},
              {Repcgfmc1Parameters::Verrmin, "p.u.", "V_\\mathrm{err}^{\\min}", "Minimum site voltage error"},
              {Repcgfmc1Parameters::dbVSL1, "p.u.", "D_{V\\mathrm{L}}", "Lower site voltage deadband threshold"},
              {Repcgfmc1Parameters::dbVSH1, "p.u.", "D_{V\\mathrm{H}}", "Upper site voltage deadband threshold"},
              {Repcgfmc1Parameters::Kpvc, "p.u.", "K_\\mathrm{pvc}", "Site voltage control proportional gain"},
              {Repcgfmc1Parameters::Kivc, "p.u./s", "K_\\mathrm{ivc}", "Site voltage control integral gain"},
              {Repcgfmc1Parameters::Qvcmax, "p.u.", "Q_\\mathrm{vc}^{\\max}", "Maximum output of the site voltage control"},
              {Repcgfmc1Parameters::Qvcmin, "p.u.", "Q_\\mathrm{vc}^{\\min}", "Minimum output of the site voltage control"},
              {Repcgfmc1Parameters::Tvc, "s", "T_\\mathrm{vc}", "Site voltage control time constant"},
              {Repcgfmc1Parameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
          }},
          .buses          = {{
              {Repcgfmc1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Repcgfmc1SignalInputs::p, "Branch active power, system base"},
              {Repcgfmc1SignalInputs::q, "Branch reactive power, system base"},
              {Repcgfmc1SignalInputs::freq, "Bus frequency"},
              {Repcgfmc1SignalInputs::vinv, "Terminal voltage magnitude of the inverter"},
              {Repcgfmc1SignalInputs::paux, "Auxiliary active-power signal, system base"},
              {Repcgfmc1SignalInputs::qaux, "Auxiliary reactive-power signal, system base"},
              {Repcgfmc1SignalInputs::vref, "Site voltage reference"},
              {Repcgfmc1SignalInputs::qref, "Site reactive-power reference, system base"},
              {Repcgfmc1SignalInputs::pref, "Site active-power reference, system base"},
              {Repcgfmc1SignalInputs::freqref, "Site frequency reference"},
          }},
          .outputs        = {{
              {Repcgfmc1SignalOutputs::vrefgfm, "Voltage reference of the grid-forming branch"},
              {Repcgfmc1SignalOutputs::wrefgfm, "Frequency reference of the grid-forming branch, absolute per unit"},
              {Repcgfmc1SignalOutputs::pcmdgfl, "Active-power command of the grid-following branch"},
              {Repcgfmc1SignalOutputs::qcmdgfl, "Reactive-power command of the grid-following branch"},
          }},
          .monitors       = {{
              {Repcgfmc1MonitorableVariables::vrefgfm, "p.u.", "Voltage reference of the grid-forming branch"},
              {Repcgfmc1MonitorableVariables::wrefgfm, "p.u.", "Frequency reference of the grid-forming branch"},
              {Repcgfmc1MonitorableVariables::pcmdgfl, "p.u.", "Active-power command of the grid-following branch, system base"},
              {Repcgfmc1MonitorableVariables::qcmdgfl, "p.u.", "Reactive-power command of the grid-following branch, system base"},
              {Repcgfmc1MonitorableVariables::ptarget, "p.u.", "Site active-power target, component base"},
              {Repcgfmc1MonitorableVariables::qtarget, "p.u.", "Site reactive-power target, component base"},
              {Repcgfmc1MonitorableVariables::vsite, "p.u.", "Filtered site voltage"},
              {Repcgfmc1MonitorableVariables::fmeas, "p.u.", "Filtered frequency"},
          }},
          .initial_values = {{
              {Repcgfmc1InitialValues::vrefgfm, "p.u.", "Voltage reference of the grid-forming branch"},
              {Repcgfmc1InitialValues::wrefgfm, "p.u.", "Frequency reference of the grid-forming branch, absolute per unit"},
              {Repcgfmc1InitialValues::pcmdgfl, "p.u.", "Active-power command of the grid-following branch"},
              {Repcgfmc1InitialValues::qcmdgfl, "p.u.", "Reactive-power command of the grid-following branch"},
              {Repcgfmc1InitialValues::p, "p.u.", "Branch active power"},
              {Repcgfmc1InitialValues::q, "p.u.", "Branch reactive power"},
              {Repcgfmc1InitialValues::freq, "p.u.", "Bus frequency"},
              {Repcgfmc1InitialValues::vinv, "p.u.", "Terminal voltage magnitude of the inverter"},
              {Repcgfmc1InitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {Repcgfmc1InitialValues::qaux, "p.u.", "Auxiliary reactive-power signal"},
              {Repcgfmc1InitialValues::vref, "p.u.", "Site voltage reference"},
              {Repcgfmc1InitialValues::qref, "p.u.", "Site reactive-power reference"},
              {Repcgfmc1InitialValues::pref, "p.u.", "Site active-power reference"},
              {Repcgfmc1InitialValues::freqref, "p.u.", "Site frequency reference"},
          }},
      };

      static_assert(REPCGFMC1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
