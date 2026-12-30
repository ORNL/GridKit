/**
 * @file Vhvdca1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the VHVDCA1 converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the VHVDCA1 converter model.
      enum class Vhvdca1Parameters : size_t
      {
        Rdc,             ///< \f$R_\mathrm{dc}\f$ Resistance of the DC line
        ACMVABase1,      ///< \f$S_1^\mathrm{base}\f$ Component power base of side 1
        Aloss1,          ///< \f$A_1\f$ Constant loss of converter 1
        Bloss1,          ///< \f$B_1\f$ Linear loss coefficient of converter 1
        Pminloss1,       ///< \f$C_1^{\min}\f$ Minimum loss of converter 1
        ACMVABase2,      ///< \f$S_2^\mathrm{base}\f$ Component power base of side 2
        Aloss2,          ///< \f$A_2\f$ Constant loss of converter 2
        Bloss2,          ///< \f$B_2\f$ Linear loss coefficient of converter 2
        Pminloss2,       ///< \f$C_2^{\min}\f$ Minimum loss of converter 2
        OpMode,          ///< \f$s_I\f$ Operating mode
        Qmode1Flag,      ///< \f$M_1\f$ Reactive power control mode of side 1
        Qmode2Flag,      ///< \f$M_2\f$ Reactive power control mode of side 2
        TPLLsync,        ///< \f$T_\mathrm{PLL}\f$ PLL time constant
        R1a,             ///< \f$R_a\f$ Arm resistance of side 1
        X1a,             ///< \f$X_a\f$ Arm reactance of side 1
        Vdcrated,        ///< \f$U_\mathrm{rated}\f$ Rated DC voltage
        Ldc,             ///< \f$L_\mathrm{dc}\f$ Inductance of the DC line
        Cdc,             ///< \f$C_\mathrm{dc}\f$ Capacitance of the DC line
        C1,              ///< \f$C_1\f$ Equivalent capacitance of converter 1
        C2,              ///< \f$C_2\f$ Equivalent capacitance of converter 2
        Tvac1f2,         ///< \f$T_{S1}\f$ Second voltage filter time constant of side 1
        TId1f,           ///< \f$T_{F1}\f$ Active current filter time constant of side 1
        Tvf1long,        ///< \f$T_{L1}\f$ Slow voltage filter time constant of side 1
        Tuq1,            ///< \f$T_{Q1}\f$ Reactive current integrator time constant of side 1
        DIq1ctrlmax,     ///< \f$\Delta I_{q1}^{\max}\f$ Limit of the reactive current integrator of side 1
        Iq1ctrlmax,      ///< \f$I_{c1}^{\max}\f$ Limit of the reactive current control of side 1
        Iq1max,          ///< \f$I_{q1}^{\max}\f$ Maximum reactive current of side 1
        Kvac1dyn,        ///< \f$K_{S1}\f$ Voltage support gain of side 1
        dbVac1dyn,       ///< \f$D_{S1}\f$ Voltage support deadband of side 1
        dVac1th1,        ///< \f$\Delta V_{A1}\f$ First voltage error threshold of side 1
        Tdrop11,         ///< \f$T_{A1}\f$ First recovery delay of side 1
        dbVdc1,          ///< \f$D_{U1}\f$ DC voltage deadband of side 1
        KVdc1dyn,        ///< \f$K_{U1}\f$ DC voltage gain beyond the deadband of side 1
        KpVdc1,          ///< \f$K_{PU1}\f$ DC voltage control proportional gain of side 1
        KiVdc1,          ///< \f$K_{IU1}\f$ DC voltage control integral gain of side 1
        DId1ctrlmax,     ///< \f$\Delta I_{d1}^{\max}\f$ Limit of the active current controls of side 1
        Id1refrateup,    ///< \f$R_{I1}^{\max}\f$ Rate of the active current limit of side 1 away from zero
        Id1refratedown,  ///< \f$R_{I1}^{\min}\f$ Rate of the active current limit of side 1 towards zero
        TVac1,           ///< \f$T_{V1}\f$ Voltage filter time constant of side 1
        TP1,             ///< \f$T_{P1}\f$ Active power filter time constant of side 1
        Tpf1order,       ///< \f$T_{O1}\f$ Power-factor order time constant of side 1
        dbVac1,          ///< \f$D_{V1}\f$ Voltage control deadband of side 1
        DVac1max,        ///< \f$\Delta V_1^{\max}\f$ Maximum voltage error of side 1
        Kiu1,            ///< \f$K_{V1}\f$ Voltage control integral gain of side 1
        Kdroop1,         ///< \f$K_{R1}\f$ Reactive droop of side 1
        dVac1th2,        ///< \f$\Delta V_{B1}\f$ Second voltage error threshold of side 1
        Tdrop12,         ///< \f$T_{B1}\f$ Second recovery delay of side 1
        pf1min,          ///< \f$\varphi_1^{\min}\f$ Power factor of the lower ratio limit of side 1
        pf1max,          ///< \f$\varphi_1^{\max}\f$ Power factor of the upper ratio limit of side 1
        Qac1max,         ///< \f$Q_1^{\max}\f$ Maximum reactive power of side 1
        Qac1min,         ///< \f$Q_1^{\min}\f$ Minimum reactive power of side 1
        Qac1refrateup,   ///< \f$R_{Q1}^{\max}\f$ Maximum ramp rate of the reactive power reference of side 1
        Qac1refratedown, ///< \f$R_{Q1}^{\min}\f$ Minimum ramp rate of the reactive power reference of side 1
        Ic1max,          ///< \f$I_1^{\max}\f$ Maximum total current of side 1
        Tvac1f1,         ///< \f$T_{T1}\f$ First voltage filter time constant of side 1
        Vac1X1,          ///< \f$X_{1,1}\f$ Voltage 1 of the current limit table of side 1
        Id1maxY1AC,      ///< \f$Y_{1,1}\f$ Current 1 of the current limit table of side 1
        Vac1X2,          ///< \f$X_{1,2}\f$ Voltage 2 of the current limit table of side 1
        Id1maxY2AC,      ///< \f$Y_{1,2}\f$ Current 2 of the current limit table of side 1
        Vac1X3,          ///< \f$X_{1,3}\f$ Voltage 3 of the current limit table of side 1
        Id1maxY3AC,      ///< \f$Y_{1,3}\f$ Current 3 of the current limit table of side 1
        Vac1X4,          ///< \f$X_{1,4}\f$ Voltage 4 of the current limit table of side 1
        Id1maxY4AC,      ///< \f$Y_{1,4}\f$ Current 4 of the current limit table of side 1
        Vac1X5,          ///< \f$X_{1,5}\f$ Voltage 5 of the current limit table of side 1
        Id1maxY5AC,      ///< \f$Y_{1,5}\f$ Current 5 of the current limit table of side 1
        Vac1X6,          ///< \f$X_{1,6}\f$ Voltage 6 of the current limit table of side 1
        Id1maxY6AC,      ///< \f$Y_{1,6}\f$ Current 6 of the current limit table of side 1
        TVac1f3,         ///< \f$T_W\f$ Third voltage filter time constant of side 1
        KpVac1w,         ///< \f$K_{PW}\f$ Island voltage control proportional gain
        KiVac1w,         ///< \f$K_{IW}\f$ Island voltage control integral gain
        Iq1ctrlmaxw,     ///< \f$I_{cW}^{\max}\f$ Limit of the island voltage control
        KVac1fw,         ///< \f$K_W\f$ Island voltage feedforward gain
        Iq1maxw,         ///< \f$I_W^{\max}\f$ Maximum island reactive current reference
        TIq1fw,          ///< \f$T_X\f$ Island current error filter time constant
        KpIac1w,         ///< \f$K_{PX}\f$ Island current control proportional gain
        KiIac1w,         ///< \f$K_{IX}\f$ Island current control integral gain
        Vc1minw,         ///< \f$E_c^{\min}\f$ Minimum converter voltage
        Vc1maxw,         ///< \f$E_c^{\max}\f$ Maximum converter voltage
        Vdc2CHon,        ///< \f$U_\mathrm{on}\f$ Chopper activation voltage
        KVdc2CH,         ///< \f$K_\mathrm{CH}\f$ Chopper proportional gain
        TVdc2CH,         ///< \f$T_\mathrm{CH}\f$ Chopper integrator time constant
        Idc2CHmax,       ///< \f$I_\mathrm{CH}^{\max}\f$ Maximum chopper current
        KIdc2CH,         ///< \f$K_\mathrm{fb}\f$ Chopper current feedback gain
        TIdc2CH,         ///< \f$T_\mathrm{fb}\f$ Chopper current feedback time constant
        InomCH,          ///< \f$I_\mathrm{nom}\f$ Nominal chopper current
        ECHmax,          ///< \f$E_\mathrm{CH}^{\max}\f$ Maximum chopper energy
        Tvac2f2,         ///< \f$T_{S2}\f$ Second voltage filter time constant of side 2
        TId2f,           ///< \f$T_{F2}\f$ Active current filter time constant of side 2
        Tvf2long,        ///< \f$T_{L2}\f$ Slow voltage filter time constant of side 2
        Tuq2,            ///< \f$T_{Q2}\f$ Reactive current integrator time constant of side 2
        DIq2ctrlmax,     ///< \f$\Delta I_{q2}^{\max}\f$ Limit of the reactive current integrator of side 2
        Iq2ctrlmax,      ///< \f$I_{c2}^{\max}\f$ Limit of the reactive current control of side 2
        Iq2max,          ///< \f$I_{q2}^{\max}\f$ Maximum reactive current of side 2
        Kvac2dyn,        ///< \f$K_{S2}\f$ Voltage support gain of side 2
        dbVac2dyn,       ///< \f$D_{S2}\f$ Voltage support deadband of side 2
        dVac2th1,        ///< \f$\Delta V_{A2}\f$ First voltage error threshold of side 2
        Tdrop21,         ///< \f$T_{A2}\f$ First recovery delay of side 2
        dbVdc2,          ///< \f$D_{U2}\f$ DC voltage deadband of side 2
        KVdc2dyn,        ///< \f$K_{U2}\f$ DC voltage gain beyond the deadband of side 2
        KpVdc2,          ///< \f$K_{PU2}\f$ DC voltage control proportional gain of side 2
        KiVdc2,          ///< \f$K_{IU2}\f$ DC voltage control integral gain of side 2
        DId2ctrlmax,     ///< \f$\Delta I_{d2}^{\max}\f$ Limit of the active current controls of side 2
        Id2refrateup,    ///< \f$R_{I2}^{\max}\f$ Rate of the active current limit of side 2 away from zero
        Id2refratedown,  ///< \f$R_{I2}^{\min}\f$ Rate of the active current limit of side 2 towards zero
        Tpac2,           ///< \f$T_R\f$ Active power integrator time constant
        Pac2refrateup,   ///< \f$R_P^{\max}\f$ Maximum ramp rate of the active power reference
        Pac2refratedown, ///< \f$R_P^{\min}\f$ Minimum ramp rate of the active power reference
        TVac2,           ///< \f$T_{V2}\f$ Voltage filter time constant of side 2
        TP2,             ///< \f$T_{P2}\f$ Active power filter time constant of side 2
        Tpf2order,       ///< \f$T_{O2}\f$ Power-factor order time constant of side 2
        dbVac2,          ///< \f$D_{V2}\f$ Voltage control deadband of side 2
        DVac2max,        ///< \f$\Delta V_2^{\max}\f$ Maximum voltage error of side 2
        Kiu2,            ///< \f$K_{V2}\f$ Voltage control integral gain of side 2
        Kdroop2,         ///< \f$K_{R2}\f$ Reactive droop of side 2
        dVac2th2,        ///< \f$\Delta V_{B2}\f$ Second voltage error threshold of side 2
        Tdrop22,         ///< \f$T_{B2}\f$ Second recovery delay of side 2
        pf2min,          ///< \f$\varphi_2^{\min}\f$ Power factor of the lower ratio limit of side 2
        pf2max,          ///< \f$\varphi_2^{\max}\f$ Power factor of the upper ratio limit of side 2
        Qac2max,         ///< \f$Q_2^{\max}\f$ Maximum reactive power of side 2
        Qac2min,         ///< \f$Q_2^{\min}\f$ Minimum reactive power of side 2
        Qac2refrateup,   ///< \f$R_{Q2}^{\max}\f$ Maximum ramp rate of the reactive power reference of side 2
        Qac2refratedown, ///< \f$R_{Q2}^{\min}\f$ Minimum ramp rate of the reactive power reference of side 2
        Ic2max,          ///< \f$I_2^{\max}\f$ Maximum total current of side 2
        Tvac2f1,         ///< \f$T_{T2}\f$ First voltage filter time constant of side 2
        Vac2X1,          ///< \f$X_{2,1}\f$ Voltage 1 of the current limit table of side 2
        Id2maxY1AC,      ///< \f$Y_{2,1}\f$ Current 1 of the current limit table of side 2
        Vac2X2,          ///< \f$X_{2,2}\f$ Voltage 2 of the current limit table of side 2
        Id2maxY2AC,      ///< \f$Y_{2,2}\f$ Current 2 of the current limit table of side 2
        Vac2X3,          ///< \f$X_{2,3}\f$ Voltage 3 of the current limit table of side 2
        Id2maxY3AC,      ///< \f$Y_{2,3}\f$ Current 3 of the current limit table of side 2
        Vac2X4,          ///< \f$X_{2,4}\f$ Voltage 4 of the current limit table of side 2
        Id2maxY4AC,      ///< \f$Y_{2,4}\f$ Current 4 of the current limit table of side 2
        Vac2X5,          ///< \f$X_{2,5}\f$ Voltage 5 of the current limit table of side 2
        Id2maxY5AC,      ///< \f$Y_{2,5}\f$ Current 5 of the current limit table of side 2
        Vac2X6,          ///< \f$X_{2,6}\f$ Voltage 6 of the current limit table of side 2
        Id2maxY6AC,      ///< \f$Y_{2,6}\f$ Current 6 of the current limit table of side 2
        Vdc2X1min,       ///< \f$X_1^{\min}\f$ DC voltage 1 of the minimum current table
        Id2minY1DC,      ///< \f$Y_1^{\min}\f$ Current 1 of the minimum current table
        Vdc2X2min,       ///< \f$X_2^{\min}\f$ DC voltage 2 of the minimum current table
        Id2minY2DC,      ///< \f$Y_2^{\min}\f$ Current 2 of the minimum current table
        Vdc2X1max,       ///< \f$X_1^{\max}\f$ DC voltage 1 of the maximum current table
        Id2maxY1DC,      ///< \f$Y_1^{\max}\f$ Current 1 of the maximum current table
        Vdc2X2max,       ///< \f$X_2^{\max}\f$ DC voltage 2 of the maximum current table
        Id2maxY2DC,      ///< \f$Y_2^{\max}\f$ Current 2 of the maximum current table
      };

      /// Range of `Vhvdca1Parameters`, which exceeds the default range of the enumeration names.
      struct Vhvdca1ParameterRange
      {
        static constexpr int min = 0;
        static constexpr int max = 160;
      };

      Vhvdca1ParameterRange adl_magic_enum_define_range(Vhvdca1Parameters);

      /// Buses for the VHVDCA1 converter model.
      enum class Vhvdca1Buses : size_t
      {
        bus1, ///< Bus-1 terminal ID
        bus2, ///< Bus-2 terminal ID
      };

      /// Signal inputs for the VHVDCA1 converter model.
      enum class Vhvdca1SignalInputs : size_t
      {
        pref,   ///< Optional active power reference of side 2 signal ID
        udcref, ///< Optional DC voltage reference signal ID
        vref1,  ///< Optional voltage reference of bus 1 signal ID
        vref2,  ///< Optional voltage reference of bus 2 signal ID
        qref1,  ///< Optional reactive power reference of side 1 signal ID
        qref2,  ///< Optional reactive power reference of side 2 signal ID
        qpref1, ///< Optional reference of Q over the magnitude of P, side 1 signal ID
        qpref2, ///< Optional reference of Q over the magnitude of P, side 2 signal ID
      };

      /// Signal outputs for the VHVDCA1 converter model.
      enum class Vhvdca1SignalOutputs : size_t
      {
      };

      /// Variables available through the monitor interface.
      enum class Vhvdca1MonitorableVariables : size_t
      {
        p1,   ///< Active power into bus 1 (system base)
        q1,   ///< Reactive power into bus 1 (system base)
        p2,   ///< Active power into bus 2 (system base)
        q2,   ///< Reactive power into bus 2 (system base)
        udc1, ///< DC voltage of converter 1
        udc2, ///< DC voltage of converter 2
        idc1, ///< DC current of converter 1 into the line
        idc2, ///< DC current of converter 2 into the line
        ich,  ///< Chopper current
        ech,  ///< Chopper energy
        trip, ///< Trip command
      };

      /// Initial values for the VHVDCA1 converter model.
      enum class Vhvdca1InitialValues : size_t
      {
        ir1,        ///< Initial real current into bus 1 on system base
        ii1,        ///< Initial imaginary current into bus 1 on system base
        ir2,        ///< Initial real current into bus 2 on system base
        ii2,        ///< Initial imaginary current into bus 2 on system base
        in_service, ///< Initial service status
        pref,       ///< Active power reference of side 2
        udcref,     ///< DC voltage reference
        vref1,      ///< Voltage reference of bus 1
        vref2,      ///< Voltage reference of bus 2
        qref1,      ///< Reactive power reference of side 1
        qref2,      ///< Reactive power reference of side 2
        qpref1,     ///< Reference of Q over the magnitude of P, side 1
        qpref2,     ///< Reference of Q over the magnitude of P, side 2
      };

      /**
       * @brief Model data for VHVDCA1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Vhvdca1
       */
      template <typename real_type, typename index_type>
      using Vhvdca1Data =
          ComponentData<real_type,
                        index_type,
                        Vhvdca1Parameters,
                        Vhvdca1Buses,
                        Vhvdca1SignalInputs,
                        Vhvdca1SignalOutputs,
                        Vhvdca1MonitorableVariables,
                        Vhvdca1InitialValues>;

      /// Type of the manifest of the VHVDCA1 data
      using Vhvdca1Manifest = ComponentManifest<Vhvdca1Parameters,
                                                Vhvdca1Buses,
                                                Vhvdca1SignalInputs,
                                                Vhvdca1SignalOutputs,
                                                Vhvdca1MonitorableVariables,
                                                Vhvdca1InitialValues>;

      /// Units, symbols and descriptions of the VHVDCA1 data
      inline constexpr Vhvdca1Manifest VHVDCA1_MANIFEST{
          .class_name     = "Vhvdca1",
          .description    = "Generic VSC DC line with interconnection and islanded operation",
          .parameters     = {{
              {Vhvdca1Parameters::Rdc, "Ohm", "R_\\mathrm{dc}", "Resistance of the DC line"},
              {Vhvdca1Parameters::ACMVABase1, "MVA", "S_1^\\mathrm{base}", "Component power base of side 1"},
              {Vhvdca1Parameters::Aloss1, "kW", "A_1", "Constant loss of converter 1"},
              {Vhvdca1Parameters::Bloss1, "MW/kA", "B_1", "Linear loss coefficient of converter 1"},
              {Vhvdca1Parameters::Pminloss1, "kW", "C_1^{\\min}", "Minimum loss of converter 1"},
              {Vhvdca1Parameters::ACMVABase2, "MVA", "S_2^\\mathrm{base}", "Component power base of side 2"},
              {Vhvdca1Parameters::Aloss2, "kW", "A_2", "Constant loss of converter 2"},
              {Vhvdca1Parameters::Bloss2, "MW/kA", "B_2", "Linear loss coefficient of converter 2"},
              {Vhvdca1Parameters::Pminloss2, "kW", "C_2^{\\min}", "Minimum loss of converter 2"},
              {Vhvdca1Parameters::OpMode, "boolean", "s_I", "Operating mode"},
              {Vhvdca1Parameters::Qmode1Flag, "integer", "M_1", "Reactive power control mode of side 1"},
              {Vhvdca1Parameters::Qmode2Flag, "integer", "M_2", "Reactive power control mode of side 2"},
              {Vhvdca1Parameters::TPLLsync, "s", "T_\\mathrm{PLL}", "PLL time constant"},
              {Vhvdca1Parameters::R1a, "p.u.", "R_a", "Arm resistance of side 1"},
              {Vhvdca1Parameters::X1a, "p.u.", "X_a", "Arm reactance of side 1"},
              {Vhvdca1Parameters::Vdcrated, "kV", "U_\\mathrm{rated}", "Rated DC voltage"},
              {Vhvdca1Parameters::Ldc, "mH", "L_\\mathrm{dc}", "Inductance of the DC line"},
              {Vhvdca1Parameters::Cdc, "uF", "C_\\mathrm{dc}", "Capacitance of the DC line"},
              {Vhvdca1Parameters::C1, "uF", "C_1", "Equivalent capacitance of converter 1"},
              {Vhvdca1Parameters::C2, "uF", "C_2", "Equivalent capacitance of converter 2"},
              {Vhvdca1Parameters::Tvac1f2, "s", "T_{S1}", "Second voltage filter time constant of side 1"},
              {Vhvdca1Parameters::TId1f, "s", "T_{F1}", "Active current filter time constant of side 1"},
              {Vhvdca1Parameters::Tvf1long, "s", "T_{L1}", "Slow voltage filter time constant of side 1"},
              {Vhvdca1Parameters::Tuq1, "s", "T_{Q1}", "Reactive current integrator time constant of side 1"},
              {Vhvdca1Parameters::DIq1ctrlmax, "p.u.", "\\Delta I_{q1}^{\\max}", "Limit of the reactive current integrator of side 1"},
              {Vhvdca1Parameters::Iq1ctrlmax, "p.u.", "I_{c1}^{\\max}", "Limit of the reactive current control of side 1"},
              {Vhvdca1Parameters::Iq1max, "p.u.", "I_{q1}^{\\max}", "Maximum reactive current of side 1"},
              {Vhvdca1Parameters::Kvac1dyn, "p.u.", "K_{S1}", "Voltage support gain of side 1"},
              {Vhvdca1Parameters::dbVac1dyn, "p.u.", "D_{S1}", "Voltage support deadband of side 1"},
              {Vhvdca1Parameters::dVac1th1, "p.u.", "\\Delta V_{A1}", "First voltage error threshold of side 1"},
              {Vhvdca1Parameters::Tdrop11, "s", "T_{A1}", "First recovery delay of side 1"},
              {Vhvdca1Parameters::dbVdc1, "p.u.", "D_{U1}", "DC voltage deadband of side 1"},
              {Vhvdca1Parameters::KVdc1dyn, "p.u.", "K_{U1}", "DC voltage gain beyond the deadband of side 1"},
              {Vhvdca1Parameters::KpVdc1, "p.u.", "K_{PU1}", "DC voltage control proportional gain of side 1"},
              {Vhvdca1Parameters::KiVdc1, "p.u./s", "K_{IU1}", "DC voltage control integral gain of side 1"},
              {Vhvdca1Parameters::DId1ctrlmax, "p.u.", "\\Delta I_{d1}^{\\max}", "Limit of the active current controls of side 1"},
              {Vhvdca1Parameters::Id1refrateup, "p.u./s", "R_{I1}^{\\max}", "Rate of the active current limit of side 1 away from zero"},
              {Vhvdca1Parameters::Id1refratedown, "p.u./s", "R_{I1}^{\\min}", "Rate of the active current limit of side 1 towards zero"},
              {Vhvdca1Parameters::TVac1, "s", "T_{V1}", "Voltage filter time constant of side 1"},
              {Vhvdca1Parameters::TP1, "s", "T_{P1}", "Active power filter time constant of side 1"},
              {Vhvdca1Parameters::Tpf1order, "s", "T_{O1}", "Power-factor order time constant of side 1"},
              {Vhvdca1Parameters::dbVac1, "p.u.", "D_{V1}", "Voltage control deadband of side 1"},
              {Vhvdca1Parameters::DVac1max, "p.u.", "\\Delta V_1^{\\max}", "Maximum voltage error of side 1"},
              {Vhvdca1Parameters::Kiu1, "p.u./s", "K_{V1}", "Voltage control integral gain of side 1"},
              {Vhvdca1Parameters::Kdroop1, "p.u.", "K_{R1}", "Reactive droop of side 1"},
              {Vhvdca1Parameters::dVac1th2, "p.u.", "\\Delta V_{B1}", "Second voltage error threshold of side 1"},
              {Vhvdca1Parameters::Tdrop12, "s", "T_{B1}", "Second recovery delay of side 1"},
              {Vhvdca1Parameters::pf1min, "-", "\\varphi_1^{\\min}", "Power factor of the lower ratio limit of side 1"},
              {Vhvdca1Parameters::pf1max, "-", "\\varphi_1^{\\max}", "Power factor of the upper ratio limit of side 1"},
              {Vhvdca1Parameters::Qac1max, "p.u.", "Q_1^{\\max}", "Maximum reactive power of side 1"},
              {Vhvdca1Parameters::Qac1min, "p.u.", "Q_1^{\\min}", "Minimum reactive power of side 1"},
              {Vhvdca1Parameters::Qac1refrateup, "p.u./s", "R_{Q1}^{\\max}", "Maximum ramp rate of the reactive power reference of side 1"},
              {Vhvdca1Parameters::Qac1refratedown, "p.u./s", "R_{Q1}^{\\min}", "Minimum ramp rate of the reactive power reference of side 1"},
              {Vhvdca1Parameters::Ic1max, "p.u.", "I_1^{\\max}", "Maximum total current of side 1"},
              {Vhvdca1Parameters::Tvac1f1, "s", "T_{T1}", "First voltage filter time constant of side 1"},
              {Vhvdca1Parameters::Vac1X1, "p.u.", "X_{1,1}", "Voltage 1 of the current limit table of side 1"},
              {Vhvdca1Parameters::Id1maxY1AC, "p.u.", "Y_{1,1}", "Current 1 of the current limit table of side 1"},
              {Vhvdca1Parameters::Vac1X2, "p.u.", "X_{1,2}", "Voltage 2 of the current limit table of side 1"},
              {Vhvdca1Parameters::Id1maxY2AC, "p.u.", "Y_{1,2}", "Current 2 of the current limit table of side 1"},
              {Vhvdca1Parameters::Vac1X3, "p.u.", "X_{1,3}", "Voltage 3 of the current limit table of side 1"},
              {Vhvdca1Parameters::Id1maxY3AC, "p.u.", "Y_{1,3}", "Current 3 of the current limit table of side 1"},
              {Vhvdca1Parameters::Vac1X4, "p.u.", "X_{1,4}", "Voltage 4 of the current limit table of side 1"},
              {Vhvdca1Parameters::Id1maxY4AC, "p.u.", "Y_{1,4}", "Current 4 of the current limit table of side 1"},
              {Vhvdca1Parameters::Vac1X5, "p.u.", "X_{1,5}", "Voltage 5 of the current limit table of side 1"},
              {Vhvdca1Parameters::Id1maxY5AC, "p.u.", "Y_{1,5}", "Current 5 of the current limit table of side 1"},
              {Vhvdca1Parameters::Vac1X6, "p.u.", "X_{1,6}", "Voltage 6 of the current limit table of side 1"},
              {Vhvdca1Parameters::Id1maxY6AC, "p.u.", "Y_{1,6}", "Current 6 of the current limit table of side 1"},
              {Vhvdca1Parameters::TVac1f3, "s", "T_W", "Third voltage filter time constant of side 1"},
              {Vhvdca1Parameters::KpVac1w, "p.u.", "K_{PW}", "Island voltage control proportional gain"},
              {Vhvdca1Parameters::KiVac1w, "p.u./s", "K_{IW}", "Island voltage control integral gain"},
              {Vhvdca1Parameters::Iq1ctrlmaxw, "p.u.", "I_{cW}^{\\max}", "Limit of the island voltage control"},
              {Vhvdca1Parameters::KVac1fw, "p.u.", "K_W", "Island voltage feedforward gain"},
              {Vhvdca1Parameters::Iq1maxw, "p.u.", "I_W^{\\max}", "Maximum island reactive current reference"},
              {Vhvdca1Parameters::TIq1fw, "s", "T_X", "Island current error filter time constant"},
              {Vhvdca1Parameters::KpIac1w, "p.u.", "K_{PX}", "Island current control proportional gain"},
              {Vhvdca1Parameters::KiIac1w, "p.u./s", "K_{IX}", "Island current control integral gain"},
              {Vhvdca1Parameters::Vc1minw, "p.u.", "E_c^{\\min}", "Minimum converter voltage"},
              {Vhvdca1Parameters::Vc1maxw, "p.u.", "E_c^{\\max}", "Maximum converter voltage"},
              {Vhvdca1Parameters::Vdc2CHon, "p.u.", "U_\\mathrm{on}", "Chopper activation voltage"},
              {Vhvdca1Parameters::KVdc2CH, "p.u.", "K_\\mathrm{CH}", "Chopper proportional gain"},
              {Vhvdca1Parameters::TVdc2CH, "s", "T_\\mathrm{CH}", "Chopper integrator time constant"},
              {Vhvdca1Parameters::Idc2CHmax, "p.u.", "I_\\mathrm{CH}^{\\max}", "Maximum chopper current"},
              {Vhvdca1Parameters::KIdc2CH, "p.u.", "K_\\mathrm{fb}", "Chopper current feedback gain"},
              {Vhvdca1Parameters::TIdc2CH, "s", "T_\\mathrm{fb}", "Chopper current feedback time constant"},
              {Vhvdca1Parameters::InomCH, "kA", "I_\\mathrm{nom}", "Nominal chopper current"},
              {Vhvdca1Parameters::ECHmax, "MJ", "E_\\mathrm{CH}^{\\max}", "Maximum chopper energy"},
              {Vhvdca1Parameters::Tvac2f2, "s", "T_{S2}", "Second voltage filter time constant of side 2"},
              {Vhvdca1Parameters::TId2f, "s", "T_{F2}", "Active current filter time constant of side 2"},
              {Vhvdca1Parameters::Tvf2long, "s", "T_{L2}", "Slow voltage filter time constant of side 2"},
              {Vhvdca1Parameters::Tuq2, "s", "T_{Q2}", "Reactive current integrator time constant of side 2"},
              {Vhvdca1Parameters::DIq2ctrlmax, "p.u.", "\\Delta I_{q2}^{\\max}", "Limit of the reactive current integrator of side 2"},
              {Vhvdca1Parameters::Iq2ctrlmax, "p.u.", "I_{c2}^{\\max}", "Limit of the reactive current control of side 2"},
              {Vhvdca1Parameters::Iq2max, "p.u.", "I_{q2}^{\\max}", "Maximum reactive current of side 2"},
              {Vhvdca1Parameters::Kvac2dyn, "p.u.", "K_{S2}", "Voltage support gain of side 2"},
              {Vhvdca1Parameters::dbVac2dyn, "p.u.", "D_{S2}", "Voltage support deadband of side 2"},
              {Vhvdca1Parameters::dVac2th1, "p.u.", "\\Delta V_{A2}", "First voltage error threshold of side 2"},
              {Vhvdca1Parameters::Tdrop21, "s", "T_{A2}", "First recovery delay of side 2"},
              {Vhvdca1Parameters::dbVdc2, "p.u.", "D_{U2}", "DC voltage deadband of side 2"},
              {Vhvdca1Parameters::KVdc2dyn, "p.u.", "K_{U2}", "DC voltage gain beyond the deadband of side 2"},
              {Vhvdca1Parameters::KpVdc2, "p.u.", "K_{PU2}", "DC voltage control proportional gain of side 2"},
              {Vhvdca1Parameters::KiVdc2, "p.u./s", "K_{IU2}", "DC voltage control integral gain of side 2"},
              {Vhvdca1Parameters::DId2ctrlmax, "p.u.", "\\Delta I_{d2}^{\\max}", "Limit of the active current controls of side 2"},
              {Vhvdca1Parameters::Id2refrateup, "p.u./s", "R_{I2}^{\\max}", "Rate of the active current limit of side 2 away from zero"},
              {Vhvdca1Parameters::Id2refratedown, "p.u./s", "R_{I2}^{\\min}", "Rate of the active current limit of side 2 towards zero"},
              {Vhvdca1Parameters::Tpac2, "s", "T_R", "Active power integrator time constant"},
              {Vhvdca1Parameters::Pac2refrateup, "p.u./s", "R_P^{\\max}", "Maximum ramp rate of the active power reference"},
              {Vhvdca1Parameters::Pac2refratedown, "p.u./s", "R_P^{\\min}", "Minimum ramp rate of the active power reference"},
              {Vhvdca1Parameters::TVac2, "s", "T_{V2}", "Voltage filter time constant of side 2"},
              {Vhvdca1Parameters::TP2, "s", "T_{P2}", "Active power filter time constant of side 2"},
              {Vhvdca1Parameters::Tpf2order, "s", "T_{O2}", "Power-factor order time constant of side 2"},
              {Vhvdca1Parameters::dbVac2, "p.u.", "D_{V2}", "Voltage control deadband of side 2"},
              {Vhvdca1Parameters::DVac2max, "p.u.", "\\Delta V_2^{\\max}", "Maximum voltage error of side 2"},
              {Vhvdca1Parameters::Kiu2, "p.u./s", "K_{V2}", "Voltage control integral gain of side 2"},
              {Vhvdca1Parameters::Kdroop2, "p.u.", "K_{R2}", "Reactive droop of side 2"},
              {Vhvdca1Parameters::dVac2th2, "p.u.", "\\Delta V_{B2}", "Second voltage error threshold of side 2"},
              {Vhvdca1Parameters::Tdrop22, "s", "T_{B2}", "Second recovery delay of side 2"},
              {Vhvdca1Parameters::pf2min, "-", "\\varphi_2^{\\min}", "Power factor of the lower ratio limit of side 2"},
              {Vhvdca1Parameters::pf2max, "-", "\\varphi_2^{\\max}", "Power factor of the upper ratio limit of side 2"},
              {Vhvdca1Parameters::Qac2max, "p.u.", "Q_2^{\\max}", "Maximum reactive power of side 2"},
              {Vhvdca1Parameters::Qac2min, "p.u.", "Q_2^{\\min}", "Minimum reactive power of side 2"},
              {Vhvdca1Parameters::Qac2refrateup, "p.u./s", "R_{Q2}^{\\max}", "Maximum ramp rate of the reactive power reference of side 2"},
              {Vhvdca1Parameters::Qac2refratedown, "p.u./s", "R_{Q2}^{\\min}", "Minimum ramp rate of the reactive power reference of side 2"},
              {Vhvdca1Parameters::Ic2max, "p.u.", "I_2^{\\max}", "Maximum total current of side 2"},
              {Vhvdca1Parameters::Tvac2f1, "s", "T_{T2}", "First voltage filter time constant of side 2"},
              {Vhvdca1Parameters::Vac2X1, "p.u.", "X_{2,1}", "Voltage 1 of the current limit table of side 2"},
              {Vhvdca1Parameters::Id2maxY1AC, "p.u.", "Y_{2,1}", "Current 1 of the current limit table of side 2"},
              {Vhvdca1Parameters::Vac2X2, "p.u.", "X_{2,2}", "Voltage 2 of the current limit table of side 2"},
              {Vhvdca1Parameters::Id2maxY2AC, "p.u.", "Y_{2,2}", "Current 2 of the current limit table of side 2"},
              {Vhvdca1Parameters::Vac2X3, "p.u.", "X_{2,3}", "Voltage 3 of the current limit table of side 2"},
              {Vhvdca1Parameters::Id2maxY3AC, "p.u.", "Y_{2,3}", "Current 3 of the current limit table of side 2"},
              {Vhvdca1Parameters::Vac2X4, "p.u.", "X_{2,4}", "Voltage 4 of the current limit table of side 2"},
              {Vhvdca1Parameters::Id2maxY4AC, "p.u.", "Y_{2,4}", "Current 4 of the current limit table of side 2"},
              {Vhvdca1Parameters::Vac2X5, "p.u.", "X_{2,5}", "Voltage 5 of the current limit table of side 2"},
              {Vhvdca1Parameters::Id2maxY5AC, "p.u.", "Y_{2,5}", "Current 5 of the current limit table of side 2"},
              {Vhvdca1Parameters::Vac2X6, "p.u.", "X_{2,6}", "Voltage 6 of the current limit table of side 2"},
              {Vhvdca1Parameters::Id2maxY6AC, "p.u.", "Y_{2,6}", "Current 6 of the current limit table of side 2"},
              {Vhvdca1Parameters::Vdc2X1min, "p.u.", "X_1^{\\min}", "DC voltage 1 of the minimum current table"},
              {Vhvdca1Parameters::Id2minY1DC, "p.u.", "Y_1^{\\min}", "Current 1 of the minimum current table"},
              {Vhvdca1Parameters::Vdc2X2min, "p.u.", "X_2^{\\min}", "DC voltage 2 of the minimum current table"},
              {Vhvdca1Parameters::Id2minY2DC, "p.u.", "Y_2^{\\min}", "Current 2 of the minimum current table"},
              {Vhvdca1Parameters::Vdc2X1max, "p.u.", "X_1^{\\max}", "DC voltage 1 of the maximum current table"},
              {Vhvdca1Parameters::Id2maxY1DC, "p.u.", "Y_1^{\\max}", "Current 1 of the maximum current table"},
              {Vhvdca1Parameters::Vdc2X2max, "p.u.", "X_2^{\\max}", "DC voltage 2 of the maximum current table"},
              {Vhvdca1Parameters::Id2maxY2DC, "p.u.", "Y_2^{\\max}", "Current 2 of the maximum current table"},
          }},
          .buses          = {{
              {Vhvdca1Buses::bus1, "Bus-1 terminal"},
              {Vhvdca1Buses::bus2, "Bus-2 terminal"},
          }},
          .inputs         = {{
              {Vhvdca1SignalInputs::pref, "Active power reference of side 2, system base"},
              {Vhvdca1SignalInputs::udcref, "DC voltage reference"},
              {Vhvdca1SignalInputs::vref1, "Voltage reference of bus 1"},
              {Vhvdca1SignalInputs::vref2, "Voltage reference of bus 2"},
              {Vhvdca1SignalInputs::qref1, "Reactive power reference of side 1, system base"},
              {Vhvdca1SignalInputs::qref2, "Reactive power reference of side 2, system base"},
              {Vhvdca1SignalInputs::qpref1, "Reference of Q over the magnitude of P, side 1"},
              {Vhvdca1SignalInputs::qpref2, "Reference of Q over the magnitude of P, side 2"},
          }},
          .outputs        = {},
          .monitors       = {{
              {Vhvdca1MonitorableVariables::p1, "p.u.", "Active power into bus 1, system base"},
              {Vhvdca1MonitorableVariables::q1, "p.u.", "Reactive power into bus 1, system base"},
              {Vhvdca1MonitorableVariables::p2, "p.u.", "Active power into bus 2, system base"},
              {Vhvdca1MonitorableVariables::q2, "p.u.", "Reactive power into bus 2, system base"},
              {Vhvdca1MonitorableVariables::udc1, "kV", "DC voltage of converter 1"},
              {Vhvdca1MonitorableVariables::udc2, "kV", "DC voltage of converter 2"},
              {Vhvdca1MonitorableVariables::idc1, "kA", "DC current of converter 1 into the line"},
              {Vhvdca1MonitorableVariables::idc2, "kA", "DC current of converter 2 into the line"},
              {Vhvdca1MonitorableVariables::ich, "kA", "Chopper current"},
              {Vhvdca1MonitorableVariables::ech, "MJ", "Chopper energy"},
              {Vhvdca1MonitorableVariables::trip, "-", "Trip command"},
          }},
          .initial_values = {{
              {Vhvdca1InitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
              {Vhvdca1InitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
              {Vhvdca1InitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
              {Vhvdca1InitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
              {Vhvdca1InitialValues::in_service, "boolean", "Initial service status"},
              {Vhvdca1InitialValues::pref, "p.u.", "Active power reference of side 2"},
              {Vhvdca1InitialValues::udcref, "kV", "DC voltage reference"},
              {Vhvdca1InitialValues::vref1, "p.u.", "Voltage reference of bus 1"},
              {Vhvdca1InitialValues::vref2, "p.u.", "Voltage reference of bus 2"},
              {Vhvdca1InitialValues::qref1, "p.u.", "Reactive power reference of side 1"},
              {Vhvdca1InitialValues::qref2, "p.u.", "Reactive power reference of side 2"},
              {Vhvdca1InitialValues::qpref1, "-", "Reference of Q over the magnitude of P, side 1"},
              {Vhvdca1InitialValues::qpref2, "-", "Reference of Q over the magnitude of P, side 2"},
          }},
      };

      static_assert(VHVDCA1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
