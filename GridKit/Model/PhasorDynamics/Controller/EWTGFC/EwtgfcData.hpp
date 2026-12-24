/**
 * @file EwtgfcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EWTGFC electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the EWTGFC electrical control model.
      enum class EwtgfcParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        varflg, ///< \f$M_\mathrm{var}\f$ Reactive control selector
        Kqi,    ///< \f$K_\mathrm{QI}\f$ Reactive-power control gain
        Kvi,    ///< \f$K_\mathrm{VI}\f$ Terminal voltage control gain
        Vmax,   ///< \f$V^{\max}\f$ Maximum terminal voltage reference
        Vmin,   ///< \f$V^{\min}\f$ Minimum terminal voltage reference
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive power
        Tr,     ///< \f$T_R\f$ Voltage sensor time constant
        Tc,     ///< \f$T_C\f$ Lag between the plant controller and the turbine
        Kpv,    ///< \f$K_\mathrm{PV}\f$ Plant regulator proportional gain
        Kiv,    ///< \f$K_\mathrm{IV}\f$ Plant regulator integral gain
        pfaflg, ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        Fn,     ///< \f$f_N\f$ Fraction of turbines on line
        Tv,     ///< \f$T_V\f$ Proportional path time constant
        Tp,     ///< \f$T_P\f$ Power filter time constant of the power-factor control
        Iphl,   ///< \f$I_p^\mathrm{hl}\f$ Hard active-current limit
        Iqhl,   ///< \f$I_q^\mathrm{hl}\f$ Hard reactive-current limit
        Pqflag, ///< \f$s_\mathrm{pq}\f$ Current priority flag
        Kdbr,   ///< \f$K_\mathrm{dbr}\f$ Dynamic braking resistor gain
        Ebst,   ///< \f$E_\mathrm{BST}\f$ Dynamic braking resistor energy threshold
        Kqd,    ///< \f$K_\mathrm{QD}\f$ Reactive droop gain
        Tlpqd,  ///< \f$T_\mathrm{QD}\f$ Reactive droop time constant
        VerMn,  ///< \f$e_V^{\min}\f$ Minimum plant voltage error
        VerMx,  ///< \f$e_V^{\max}\f$ Maximum plant voltage error
        Vfrz,   ///< \f$V_\mathrm{frz}\f$ Terminal voltage below which the plant integrator is frozen
      };

      /// Buses for the EWTGFC electrical control model.
      enum class EwtgfcBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EWTGFC electrical control model.
      enum class EwtgfcSignalInputs : size_t
      {
        pelec,  ///< Required electrical power signal ID
        qelec,  ///< Required reactive power of the generator signal ID
        vref,   ///< Optional plant voltage reference signal ID
        qref,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        qext,   ///< Optional reactive-power order of a separate plant controller signal ID
        pord,   ///< Optional active-power order signal ID
      };

      /// Signal outputs for the EWTGFC electrical control model.
      enum class EwtgfcSignalOutputs : size_t
      {
        iqcmd, ///< Required reactive-current command output signal ID
        ipcmd, ///< Required active-current command output signal ID
        pdbr,  ///< Optional power of the dynamic braking resistor signal ID
      };

      /// Variables available through the monitor interface.
      enum class EwtgfcMonitorableVariables : size_t
      {
        iqcmd, ///< Reactive-current command output (system base)
        ipcmd, ///< Active-current command output (system base)
        qcmd,  ///< Limited reactive-power command (component base)
        vqref, ///< Terminal voltage reference
        pdbr,  ///< Power of the dynamic braking resistor (system base)
        edbr,  ///< Energy of the dynamic braking resistor (component base)
      };

      /// Initial values for the EWTGFC electrical control model.
      enum class EwtgfcInitialValues : size_t
      {
        iqcmd,  ///< Reactive-current command output
        ipcmd,  ///< Active-current command output
        pdbr,   ///< Power of the dynamic braking resistor
        pelec,  ///< Electrical power
        qelec,  ///< Reactive power of the generator
        vref,   ///< Plant voltage reference
        qref,   ///< Reactive-power reference
        pfaref, ///< Power-factor angle reference
        qext,   ///< Reactive-power order of a separate plant controller
        pord,   ///< Active-power order
      };

      /**
       * @brief Model data for EWTGFC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ewtgfc
       */
      template <typename real_type, typename index_type>
      using EwtgfcData =
          ComponentData<real_type,
                        index_type,
                        EwtgfcParameters,
                        EwtgfcBuses,
                        EwtgfcSignalInputs,
                        EwtgfcSignalOutputs,
                        EwtgfcMonitorableVariables,
                        EwtgfcInitialValues>;

      /// Type of the manifest of the EWTGFC data
      using EwtgfcManifest = ComponentManifest<EwtgfcParameters,
                                               EwtgfcBuses,
                                               EwtgfcSignalInputs,
                                               EwtgfcSignalOutputs,
                                               EwtgfcMonitorableVariables,
                                               EwtgfcInitialValues>;

      /// Units, symbols and descriptions of the EWTGFC data
      inline constexpr EwtgfcManifest EWTGFC_MANIFEST{
          .class_name     = "Ewtgfc",
          .description    = "Electrical control model of GE full-converter wind turbines",
          .parameters     = {{
              {EwtgfcParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {EwtgfcParameters::varflg, "integer", "M_\\mathrm{var}", "Reactive control selector"},
              {EwtgfcParameters::Kqi, "1/s", "K_\\mathrm{QI}", "Reactive-power control gain"},
              {EwtgfcParameters::Kvi, "1/s", "K_\\mathrm{VI}", "Terminal voltage control gain"},
              {EwtgfcParameters::Vmax, "p.u.", "V^{\\max}", "Maximum terminal voltage reference"},
              {EwtgfcParameters::Vmin, "p.u.", "V^{\\min}", "Minimum terminal voltage reference"},
              {EwtgfcParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {EwtgfcParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {EwtgfcParameters::Tr, "s", "T_R", "Voltage sensor time constant"},
              {EwtgfcParameters::Tc, "s", "T_C", "Lag between the plant controller and the turbine"},
              {EwtgfcParameters::Kpv, "p.u.", "K_\\mathrm{PV}", "Plant regulator proportional gain"},
              {EwtgfcParameters::Kiv, "p.u./s", "K_\\mathrm{IV}", "Plant regulator integral gain"},
              {EwtgfcParameters::pfaflg, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {EwtgfcParameters::Fn, "p.u.", "f_N", "Fraction of turbines on line"},
              {EwtgfcParameters::Tv, "s", "T_V", "Proportional path time constant"},
              {EwtgfcParameters::Tp, "s", "T_P", "Power filter time constant of the power-factor control"},
              {EwtgfcParameters::Iphl, "p.u.", "I_p^\\mathrm{hl}", "Hard active-current limit"},
              {EwtgfcParameters::Iqhl, "p.u.", "I_q^\\mathrm{hl}", "Hard reactive-current limit"},
              {EwtgfcParameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Current priority flag"},
              {EwtgfcParameters::Kdbr, "1/s", "K_\\mathrm{dbr}", "Dynamic braking resistor gain"},
              {EwtgfcParameters::Ebst, "p.u. s", "E_\\mathrm{BST}", "Dynamic braking resistor energy threshold"},
              {EwtgfcParameters::Kqd, "p.u.", "K_\\mathrm{QD}", "Reactive droop gain"},
              {EwtgfcParameters::Tlpqd, "s", "T_\\mathrm{QD}", "Reactive droop time constant"},
              {EwtgfcParameters::VerMn, "p.u.", "e_V^{\\min}", "Minimum plant voltage error"},
              {EwtgfcParameters::VerMx, "p.u.", "e_V^{\\max}", "Maximum plant voltage error"},
              {EwtgfcParameters::Vfrz, "p.u.", "V_\\mathrm{frz}", "Terminal voltage below which the plant integrator is frozen"},
          }},
          .buses          = {{
              {EwtgfcBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {EwtgfcSignalInputs::pelec, "Electrical power, system base"},
              {EwtgfcSignalInputs::qelec, "Reactive power of the generator, system base"},
              {EwtgfcSignalInputs::vref, "Plant voltage reference"},
              {EwtgfcSignalInputs::qref, "Reactive-power reference, system base"},
              {EwtgfcSignalInputs::pfaref, "Power-factor angle reference"},
              {EwtgfcSignalInputs::qext, "Reactive-power order of a separate plant controller, system base"},
              {EwtgfcSignalInputs::pord, "Active-power order, system base"},
          }},
          .outputs        = {{
              {EwtgfcSignalOutputs::iqcmd, "Reactive-current command output"},
              {EwtgfcSignalOutputs::ipcmd, "Active-current command output"},
              {EwtgfcSignalOutputs::pdbr, "Power of the dynamic braking resistor"},
          }},
          .monitors       = {{
              {EwtgfcMonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {EwtgfcMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {EwtgfcMonitorableVariables::qcmd, "p.u.", "Limited reactive-power command, component base"},
              {EwtgfcMonitorableVariables::vqref, "p.u.", "Terminal voltage reference"},
              {EwtgfcMonitorableVariables::pdbr, "p.u.", "Power of the dynamic braking resistor, system base"},
              {EwtgfcMonitorableVariables::edbr, "p.u. s", "Energy of the dynamic braking resistor, component base"},
          }},
          .initial_values = {{
              {EwtgfcInitialValues::iqcmd, "p.u.", "Reactive-current command output"},
              {EwtgfcInitialValues::ipcmd, "p.u.", "Active-current command output"},
              {EwtgfcInitialValues::pdbr, "p.u.", "Power of the dynamic braking resistor"},
              {EwtgfcInitialValues::pelec, "p.u.", "Electrical power"},
              {EwtgfcInitialValues::qelec, "p.u.", "Reactive power of the generator"},
              {EwtgfcInitialValues::vref, "p.u.", "Plant voltage reference"},
              {EwtgfcInitialValues::qref, "p.u.", "Reactive-power reference"},
              {EwtgfcInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {EwtgfcInitialValues::qext, "p.u.", "Reactive-power order of a separate plant controller"},
              {EwtgfcInitialValues::pord, "p.u.", "Active-power order"},
          }},
      };

      static_assert(EWTGFC_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
