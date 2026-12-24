/**
 * @file VscdctData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VSCDCT VSC DC line model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the VSCDCT VSC DC line model.
      enum class VscdctParameters : size_t
      {
        SMAXFROM,    ///< \f$S^\mathrm{base}\f$ Rating of the From converter
        SMAXTO,      ///< \f$S_2^{\max}\f$ Rating of the To converter
        PWFFROM,     ///< \f$w_1\f$ Power weighting factor of the From converter
        PWFTO,       ///< \f$w_2\f$ Power weighting factor of the To converter
        ACMODEFROM,  ///< \f$s_{A1}\f$ AC control mode of the From converter
        ACMODETO,    ///< \f$s_{A2}\f$ AC control mode of the To converter
        DCMODEFROM,  ///< \f$s_F\f$ DC control mode of the From converter
        DCMODETO,    ///< \f$s_T\f$ DC control mode of the To converter
        RDC,         ///< \f$R_\mathrm{dc}\f$ Resistance of the DC line
        FromVDCSet,  ///< \f$U_1^\mathrm{set}\f$ DC voltage setpoint of the From converter
        ToVDCSet,    ///< \f$U_2^\mathrm{set}\f$ DC voltage setpoint of the To converter
        FromMinLoss, ///< \f$L_1^{\min}\f$ Minimum loss of the From converter
        FromALoss,   ///< \f$A_1\f$ Constant loss of the From converter
        FromBLoss,   ///< \f$B_1\f$ Loss per DC current of the From converter
        ToMinLoss,   ///< \f$L_2^{\min}\f$ Minimum loss of the To converter
        ToALoss,     ///< \f$A_2\f$ Constant loss of the To converter
        ToBLoss,     ///< \f$B_2\f$ Loss per DC current of the To converter
        Tpo1,        ///< \f$T_{po1}\f$ Active power lag of the From converter
        Tacm1,       ///< \f$T_{acm1}\f$ Voltage measurement lag of the From converter
        Kp1,         ///< \f$K_{p1}\f$ Reactive control gain of the From converter
        Tac1,        ///< \f$T_{ac1}\f$ Reactive control integral time constant of the From converter
        Droop1,      ///< \f$D_1\f$ Reactive droop gain of the From converter
        Kt1,         ///< \f$K_{t1}\f$ Reactive power limit feedback gain of the From converter
        Ktp1,        ///< \f$K_{tp1}\f$ Reactive current limit feedback gain of the From converter
        VCLimit1,    ///< \f$L_{VC1}\f$ Symmetric reactive control limit of the From converter
        Qmax1,       ///< \f$Q_1^{\max}\f$ Maximum reactive power of the From converter
        Qmin1,       ///< \f$Q_1^{\min}\f$ Minimum reactive power of the From converter
        Iacmax1,     ///< \f$I_1^{\max}\f$ Maximum AC current of the From converter
        Xreact1,     ///< \f$X_{r1}\f$ Reactance of the reactive current source of the From converter
        Vcmx1,       ///< \f$V_1^{\max}\f$ High-voltage limit of the From terminal
        Tpo2,        ///< \f$T_{po2}\f$ Active power lag of the To converter
        Tacm2,       ///< \f$T_{acm2}\f$ Voltage measurement lag of the To converter
        Kp2,         ///< \f$K_{p2}\f$ Reactive control gain of the To converter
        Tac2,        ///< \f$T_{ac2}\f$ Reactive control integral time constant of the To converter
        Droop2,      ///< \f$D_2\f$ Reactive droop gain of the To converter
        Kt2,         ///< \f$K_{t2}\f$ Reactive power limit feedback gain of the To converter
        Ktp2,        ///< \f$K_{tp2}\f$ Reactive current limit feedback gain of the To converter
        VCLimit2,    ///< \f$L_{VC2}\f$ Symmetric reactive control limit of the To converter
        Qmax2,       ///< \f$Q_2^{\max}\f$ Maximum reactive power of the To converter
        Qmin2,       ///< \f$Q_2^{\min}\f$ Minimum reactive power of the To converter
        Iacmax2,     ///< \f$I_2^{\max}\f$ Maximum AC current of the To converter
        Xreact2,     ///< \f$X_{r2}\f$ Reactance of the reactive current source of the To converter
        Vcmx2,       ///< \f$V_2^{\max}\f$ High-voltage limit of the To terminal
        TpoDCL,      ///< \f$T_\mathrm{DCL}\f$ DC power order lag
        Tpolim,      ///< \f$T_\mathrm{lim}\f$ Power limit lag
      };

      /// Buses for the VSCDCT VSC DC line model.
      enum class VscdctBuses : size_t
      {
        bus1, ///< Required bus-1 terminal ID
        bus2, ///< Required bus-2 terminal ID
      };

      /// Signal inputs for the VSCDCT VSC DC line model.
      enum class VscdctSignalInputs : size_t
      {
        pref,   ///< Optional active power reference of the power-controlling end signal ID
        vqref1, ///< Optional reactive control reference of bus 1 signal ID
        vqref2, ///< Optional reactive control reference of bus 2 signal ID
      };

      /// Signal outputs for the VSCDCT VSC DC line model.
      enum class VscdctSignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class VscdctMonitorableVariables : size_t
      {
        p1,      ///< Active power into bus 1 (system base)
        q1,      ///< Reactive power into bus 1 (system base)
        p2,      ///< Active power into bus 2 (system base)
        q2,      ///< Reactive power into bus 2 (system base)
        idc,     ///< DC current from bus 1 to bus 2
        vdcfrom, ///< DC voltage of the From converter
        vdcto,   ///< DC voltage of the To converter
      };

      /// Initial values for the VSCDCT VSC DC line model.
      enum class VscdctInitialValues : size_t
      {
        ir1,        ///< Initial real current into bus 1 on system base
        ii1,        ///< Initial imaginary current into bus 1 on system base
        ir2,        ///< Initial real current into bus 2 on system base
        ii2,        ///< Initial imaginary current into bus 2 on system base
        in_service, ///< Initial service status
        pref,       ///< Active power reference of the power-controlling end
        vqref1,     ///< Reactive control reference of bus 1
        vqref2,     ///< Reactive control reference of bus 2
        idc,        ///< DC current from bus 1 to bus 2
      };

      /**
       * @brief Model data for VSCDCT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Vscdct
       */
      template <typename real_type, typename index_type>
      using VscdctData =
          ComponentData<real_type,
                        index_type,
                        VscdctParameters,
                        VscdctBuses,
                        VscdctSignalInputs,
                        VscdctSignalOutputs,
                        VscdctMonitorableVariables,
                        VscdctInitialValues>;

      /// Type of the manifest of the VSCDCT data
      using VscdctManifest = ComponentManifest<VscdctParameters,
                                               VscdctBuses,
                                               VscdctSignalInputs,
                                               VscdctSignalOutputs,
                                               VscdctMonitorableVariables,
                                               VscdctInitialValues>;

      /// Units, symbols and descriptions of the VSCDCT data
      inline constexpr VscdctManifest VSCDCT_MANIFEST{
          .class_name     = "Vscdct",
          .description    = "Voltage-source-converter DC line model with an algebraic DC line",
          .parameters     = {{
              {VscdctParameters::SMAXFROM, "MVA", "S^\\mathrm{base}", "Rating of the From converter"},
              {VscdctParameters::SMAXTO, "MVA", "S_2^{\\max}", "Rating of the To converter"},
              {VscdctParameters::PWFFROM, "fraction", "w_1", "Power weighting factor of the From converter"},
              {VscdctParameters::PWFTO, "fraction", "w_2", "Power weighting factor of the To converter"},
              {VscdctParameters::ACMODEFROM, "boolean", "s_{A1}", "AC control mode of the From converter"},
              {VscdctParameters::ACMODETO, "boolean", "s_{A2}", "AC control mode of the To converter"},
              {VscdctParameters::DCMODEFROM, "boolean", "s_F", "DC control mode of the From converter"},
              {VscdctParameters::DCMODETO, "boolean", "s_T", "DC control mode of the To converter"},
              {VscdctParameters::RDC, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {VscdctParameters::FromVDCSet, "kV", "U_1^\\mathrm{set}", "DC voltage setpoint of the From converter"},
              {VscdctParameters::ToVDCSet, "kV", "U_2^\\mathrm{set}", "DC voltage setpoint of the To converter"},
              {VscdctParameters::FromMinLoss, "kW", "L_1^{\\min}", "Minimum loss of the From converter"},
              {VscdctParameters::FromALoss, "kW", "A_1", "Constant loss of the From converter"},
              {VscdctParameters::FromBLoss, "kW/A", "B_1", "Loss per DC current of the From converter"},
              {VscdctParameters::ToMinLoss, "kW", "L_2^{\\min}", "Minimum loss of the To converter"},
              {VscdctParameters::ToALoss, "kW", "A_2", "Constant loss of the To converter"},
              {VscdctParameters::ToBLoss, "kW/A", "B_2", "Loss per DC current of the To converter"},
              {VscdctParameters::Tpo1, "s", "T_{po1}", "Active power lag of the From converter"},
              {VscdctParameters::Tacm1, "s", "T_{acm1}", "Voltage measurement lag of the From converter"},
              {VscdctParameters::Kp1, "p.u.", "K_{p1}", "Reactive control gain of the From converter"},
              {VscdctParameters::Tac1, "s", "T_{ac1}", "Reactive control integral time constant of the From converter"},
              {VscdctParameters::Droop1, "p.u.", "D_1", "Reactive droop gain of the From converter"},
              {VscdctParameters::Kt1, "p.u.", "K_{t1}", "Reactive power limit feedback gain of the From converter"},
              {VscdctParameters::Ktp1, "p.u.", "K_{tp1}", "Reactive current limit feedback gain of the From converter"},
              {VscdctParameters::VCLimit1, "p.u.", "L_{VC1}", "Symmetric reactive control limit of the From converter"},
              {VscdctParameters::Qmax1, "Mvar", "Q_1^{\\max}", "Maximum reactive power of the From converter"},
              {VscdctParameters::Qmin1, "Mvar", "Q_1^{\\min}", "Minimum reactive power of the From converter"},
              {VscdctParameters::Iacmax1, "p.u.", "I_1^{\\max}", "Maximum AC current of the From converter"},
              {VscdctParameters::Xreact1, "p.u.", "X_{r1}", "Reactance of the reactive current source of the From converter"},
              {VscdctParameters::Vcmx1, "p.u.", "V_1^{\\max}", "High-voltage limit of the From terminal"},
              {VscdctParameters::Tpo2, "s", "T_{po2}", "Active power lag of the To converter"},
              {VscdctParameters::Tacm2, "s", "T_{acm2}", "Voltage measurement lag of the To converter"},
              {VscdctParameters::Kp2, "p.u.", "K_{p2}", "Reactive control gain of the To converter"},
              {VscdctParameters::Tac2, "s", "T_{ac2}", "Reactive control integral time constant of the To converter"},
              {VscdctParameters::Droop2, "p.u.", "D_2", "Reactive droop gain of the To converter"},
              {VscdctParameters::Kt2, "p.u.", "K_{t2}", "Reactive power limit feedback gain of the To converter"},
              {VscdctParameters::Ktp2, "p.u.", "K_{tp2}", "Reactive current limit feedback gain of the To converter"},
              {VscdctParameters::VCLimit2, "p.u.", "L_{VC2}", "Symmetric reactive control limit of the To converter"},
              {VscdctParameters::Qmax2, "Mvar", "Q_2^{\\max}", "Maximum reactive power of the To converter"},
              {VscdctParameters::Qmin2, "Mvar", "Q_2^{\\min}", "Minimum reactive power of the To converter"},
              {VscdctParameters::Iacmax2, "p.u.", "I_2^{\\max}", "Maximum AC current of the To converter"},
              {VscdctParameters::Xreact2, "p.u.", "X_{r2}", "Reactance of the reactive current source of the To converter"},
              {VscdctParameters::Vcmx2, "p.u.", "V_2^{\\max}", "High-voltage limit of the To terminal"},
              {VscdctParameters::TpoDCL, "s", "T_\\mathrm{DCL}", "DC power order lag"},
              {VscdctParameters::Tpolim, "s", "T_\\mathrm{lim}", "Power limit lag"},
          }},
          .buses          = {{
              {VscdctBuses::bus1, "Required bus-1 terminal"},
              {VscdctBuses::bus2, "Required bus-2 terminal"},
          }},
          .inputs         = {{
              {VscdctSignalInputs::pref, "Active power reference of the power-controlling end, system base"},
              {VscdctSignalInputs::vqref1, "Reactive control reference of bus 1"},
              {VscdctSignalInputs::vqref2, "Reactive control reference of bus 2"},
          }},
          .outputs        = {},
          .monitors       = {{
              {VscdctMonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {VscdctMonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {VscdctMonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {VscdctMonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {VscdctMonitorableVariables::idc, "kA", "DC current from bus 1 to bus 2"},
              {VscdctMonitorableVariables::vdcfrom, "kV", "DC voltage of the From converter"},
              {VscdctMonitorableVariables::vdcto, "kV", "DC voltage of the To converter"},
          }},
          .initial_values = {{
              {VscdctInitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {VscdctInitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {VscdctInitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {VscdctInitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {VscdctInitialValues::in_service, "boolean", "Initial service status"},
              {VscdctInitialValues::pref, "p.u.", "Active power reference of the power-controlling end"},
              {VscdctInitialValues::vqref1, "p.u.", "Reactive control reference of bus 1"},
              {VscdctInitialValues::vqref2, "p.u.", "Reactive control reference of bus 2"},
              {VscdctInitialValues::idc, "kA", "DC current from bus 1 to bus 2"},
          }},
      };

      static_assert(VSCDCT_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
