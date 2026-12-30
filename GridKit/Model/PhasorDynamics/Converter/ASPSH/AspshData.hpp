/**
 * @file AspshData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ASPSH converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the ASPSH converter model.
      enum class AspshParameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Component power base
        IMODE,    ///< \f$s_\mathrm{T}\f$ Operating mode
        Tbf,      ///< \f$T_\mathrm{bf}\f$ Bus frequency filter time constant
        DB,       ///< \f$D_B\f$ Frequency deadband
        Tn,       ///< \f$T_\mathrm{n}\f$ Shaping numerator time constant
        Tnp,      ///< \f$T_\mathrm{np}\f$ Shaping denominator time constant
        Tff,      ///< \f$T_\mathrm{ff}\f$ Frequency error filter time constant
        rr,       ///< \f$r_\mathrm{r}\f$ Inverse proportional gain of the frequency governor
        Tr,       ///< \f$T_\mathrm{r}\f$ Integrator time constant of the frequency governor
        R,        ///< \f$R\f$ Permanent droop
        Hv,       ///< \f$H_v\f$ Virtual inertia constant
        Dv,       ///< \f$D_v\f$ Droop gain of the fast frequency response
        TD,       ///< \f$T_D\f$ Time constant of the fast frequency response
        dPsetmin, ///< \f$R_\mathrm{set}^{\min}\f$ Minimum power setpoint derivative
        dPsetmax, ///< \f$R_\mathrm{set}^{\max}\f$ Maximum power setpoint derivative
        H,        ///< \f$H\f$ Rotor inertia constant
        wPBmin,   ///< \f$\omega_\mathrm{PB}^{\min}\f$ Minimum speed deviation without pull-back
        wPBmax,   ///< \f$\omega_\mathrm{PB}^{\max}\f$ Maximum speed deviation without pull-back
        Klim,     ///< \f$K_\mathrm{lim}\f$ Pull-back gain
        Kg1,      ///< \f$K_\mathrm{g1}\f$ Gate reference gain
        Tg1,      ///< \f$T_\mathrm{g1}\f$ Gate reference time constant
        Kp1,      ///< \f$K_\mathrm{p1}\f$ Gate servo gain
        Tp1,      ///< \f$T_\mathrm{p1}\f$ Gate servo time constant
        Kpgov,    ///< \f$K_\mathrm{pgov}\f$ Turbine governor proportional gain
        Kigov,    ///< \f$K_\mathrm{igov}\f$ Turbine governor integral gain
        Kdgov,    ///< \f$K_\mathrm{dgov}\f$ Turbine governor derivative gain
        Tdgov,    ///< \f$T_\mathrm{dgov}\f$ Turbine governor derivative time constant
        Gmin1,    ///< \f$G_1^{\min}\f$ Minimum gate opening
        Gmax1,    ///< \f$G_1^{\max}\f$ Maximum gate opening
        Gmin2,    ///< \f$G_2^{\min}\f$ Minimum turbine governor integrator output
        Gmax2,    ///< \f$G_2^{\max}\f$ Maximum turbine governor integrator output
        rgate,    ///< \f$r_\mathrm{gate}\f$ Gate feedback gain
        Dturb,    ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        At,       ///< \f$A_\mathrm{t}\f$ Turbine gain
        Trate,    ///< \f$T^\mathrm{rate}\f$ Turbine rating
        H0,       ///< \f$H_\mathrm{dam}\f$ Head available at the dam
        Kpsp,     ///< \f$K_\mathrm{psp}\f$ Pump speed control proportional gain
        Kisp,     ///< \f$K_\mathrm{isp}\f$ Pump speed control integral gain
        qnl,      ///< \f$q_\mathrm{NL}\f$ No-load flow at nominal head
        VOP1,     ///< \f$V_\mathrm{OP}\f$ Maximum gate opening velocity
        VCL1,     ///< \f$V_\mathrm{CL}\f$ Maximum gate closing velocity, negative
        Tw,       ///< \f$T_w\f$ Water inertia time constant
        A0,       ///< \f$A_0\f$ Constant coefficient of the pump head
        B0,       ///< \f$B_0\f$ Linear coefficient of the pump head
        C0,       ///< \f$C_0\f$ Quadratic coefficient of the pump head
        Tw11,     ///< \f$T_{w11}\f$ Water time constant of the whole penstock of unit 1
        Tw12,     ///< \f$T_{w12}\f$ Water time constant of the penstock shared by units 1 and 2
        Tw13,     ///< \f$T_{w13}\f$ Water time constant of the penstock shared by units 1 and 3
        Tw14,     ///< \f$T_{w14}\f$ Water time constant of the penstock shared by units 1 and 4
        Tw21,     ///< \f$T_{w21}\f$ Water time constant of the penstock shared by units 2 and 1
        Tw22,     ///< \f$T_{w22}\f$ Water time constant of the whole penstock of unit 2
        Tw23,     ///< \f$T_{w23}\f$ Water time constant of the penstock shared by units 2 and 3
        Tw24,     ///< \f$T_{w24}\f$ Water time constant of the penstock shared by units 2 and 4
        Tw31,     ///< \f$T_{w31}\f$ Water time constant of the penstock shared by units 3 and 1
        Tw32,     ///< \f$T_{w32}\f$ Water time constant of the penstock shared by units 3 and 2
        Tw33,     ///< \f$T_{w33}\f$ Water time constant of the whole penstock of unit 3
        Tw34,     ///< \f$T_{w34}\f$ Water time constant of the penstock shared by units 3 and 4
        Tw41,     ///< \f$T_{w41}\f$ Water time constant of the penstock shared by units 4 and 1
        Tw42,     ///< \f$T_{w42}\f$ Water time constant of the penstock shared by units 4 and 2
        Tw43,     ///< \f$T_{w43}\f$ Water time constant of the penstock shared by units 4 and 3
        Tw44,     ///< \f$T_{w44}\f$ Water time constant of the whole penstock of unit 4
        Tv,       ///< \f$T_v\f$ Voltage filter time constant
        Kpv,      ///< \f$K_\mathrm{pv}\f$ Voltage regulator proportional gain
        Kiv,      ///< \f$K_\mathrm{iv}\f$ Voltage regulator integral gain
        Te,       ///< \f$T_e\f$ Internal voltage command time constant
        Eqmin,    ///< \f$E_q^{\min}\f$ Minimum internal voltage command
        Eqmax,    ///< \f$E_q^{\max}\f$ Maximum internal voltage command
        Tp,       ///< \f$T_p\f$ Electrical power filter time constant
        Kptrq,    ///< \f$K_\mathrm{ptrq}\f$ Active-power regulator proportional gain
        Kitrq,    ///< \f$K_\mathrm{itrq}\f$ Active-power regulator integral gain
        Tpo,      ///< \f$T_\mathrm{po}\f$ Active-power order time constant
        Pmin,     ///< \f$P^{\min}\f$ Minimum power order
        Pmax,     ///< \f$P^{\max}\f$ Maximum power order
        dPmin,    ///< \f$R_P^{\min}\f$ Minimum power order derivative
        dPmax,    ///< \f$R_P^{\max}\f$ Maximum power order derivative
        IPmin,    ///< \f$I_p^{\min}\f$ Minimum active-current command
        IPmax,    ///< \f$I_p^{\max}\f$ Maximum active-current command
        Tiqcmd,   ///< \f$T_\mathrm{iqcmd}\f$ Reactive command time constant
        Tipcmd,   ///< \f$T_\mathrm{ipcmd}\f$ Active command time constant
        VLVPL1,   ///< \f$V_\mathrm{LVPL1}\f$ LVPL zero-crossing voltage
        VLVPL2,   ///< \f$V_\mathrm{LVPL2}\f$ LVPL upper breakpoint voltage
        GLVPL,    ///< \f$G_\mathrm{LVPL}\f$ LVPL current at the upper breakpoint
        VHVRCR,   ///< \f$V_\mathrm{HVRCR}\f$ High-voltage reactive-current logic threshold
        CurHVRCR, ///< \f$I_\mathrm{HVRCR}\f$ Maximum high-voltage reactive current
        RIP_LVPL, ///< \f$R_{I_p}\f$ Active-current magnitude rate limit
        T_LVPL,   ///< \f$T_\mathrm{LVPL}\f$ Voltage sensor time constant
        Xeq,      ///< \f$X_\mathrm{eq}\f$ Generator effective reactance
      };

      /// Buses for the ASPSH converter model.
      enum class AspshBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ASPSH converter model.
      enum class AspshSignalInputs : size_t
      {
        freq,    ///< Optional bus frequency, absolute per unit signal ID
        freqref, ///< Optional frequency reference, absolute per unit signal ID
        pref,    ///< Optional active-power reference signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vreg,    ///< Optional regulated voltage magnitude signal ID
        head2,   ///< Optional head of unit 2 on the shared penstock signal ID
        head3,   ///< Optional head of unit 3 on the shared penstock signal ID
        head4,   ///< Optional head of unit 4 on the shared penstock signal ID
      };

      /// Signal outputs for the ASPSH converter model.
      enum class AspshSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
        speed,   ///< Optional machine speed deviation signal ID
        head,    ///< Optional pump-turbine head signal ID
      };

      /// Variables available through the monitor interface.
      enum class AspshMonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        speed, ///< Machine speed deviation
        pmech, ///< Mechanical power (component base)
        pset,  ///< Power setpoint (component base)
        gate,  ///< Gate position
        flow,  ///< Pump-turbine flow
        head,  ///< Pump-turbine head
        eqcmd, ///< Internal voltage command
        ipcmd, ///< Active-current command (component base)
      };

      /// Initial values for the ASPSH converter model.
      enum class AspshInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        speed,      ///< Machine speed deviation
        head,       ///< Pump-turbine head
        freq,       ///< Bus frequency, absolute per unit
        freqref,    ///< Frequency reference, absolute per unit
        pref,       ///< Active-power reference
        vref,       ///< Voltage-control reference
        vreg,       ///< Regulated voltage magnitude
        head2,      ///< Head of unit 2 on the shared penstock
        head3,      ///< Head of unit 3 on the shared penstock
        head4,      ///< Head of unit 4 on the shared penstock
        gate,       ///< Gate position
      };

      /**
       * @brief Model data for ASPSH: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Aspsh
       */
      template <typename real_type, typename index_type>
      using AspshData =
          ComponentData<real_type,
                        index_type,
                        AspshParameters,
                        AspshBuses,
                        AspshSignalInputs,
                        AspshSignalOutputs,
                        AspshMonitorableVariables,
                        AspshInitialValues>;

      /// Type of the manifest of the ASPSH data
      using AspshManifest = ComponentManifest<AspshParameters,
                                              AspshBuses,
                                              AspshSignalInputs,
                                              AspshSignalOutputs,
                                              AspshMonitorableVariables,
                                              AspshInitialValues>;

      /// Units, symbols and descriptions of the ASPSH data
      inline constexpr AspshManifest ASPSH_MANIFEST{
          .class_name     = "Aspsh",
          .description    = "ASPSH is an adjustable-speed pumped storage hydro unit with a doubly fed induction machine (type 3): a pump-turbine with gate and speed control, a frequency governor, the converter control, and the generator and converter",
          .parameters     = {{
              {AspshParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {AspshParameters::IMODE, "integer", "s_\\mathrm{T}", "Operating mode"},
              {AspshParameters::Tbf, "s", "T_\\mathrm{bf}", "Bus frequency filter time constant"},
              {AspshParameters::DB, "p.u.", "D_B", "Frequency deadband"},
              {AspshParameters::Tn, "s", "T_\\mathrm{n}", "Shaping numerator time constant"},
              {AspshParameters::Tnp, "s", "T_\\mathrm{np}", "Shaping denominator time constant"},
              {AspshParameters::Tff, "s", "T_\\mathrm{ff}", "Frequency error filter time constant"},
              {AspshParameters::rr, "p.u.", "r_\\mathrm{r}", "Inverse proportional gain of the frequency governor"},
              {AspshParameters::Tr, "s", "T_\\mathrm{r}", "Integrator time constant of the frequency governor"},
              {AspshParameters::R, "p.u.", "R", "Permanent droop"},
              {AspshParameters::Hv, "s", "H_v", "Virtual inertia constant"},
              {AspshParameters::Dv, "p.u.", "D_v", "Droop gain of the fast frequency response"},
              {AspshParameters::TD, "s", "T_D", "Time constant of the fast frequency response"},
              {AspshParameters::dPsetmin, "p.u./s", "R_\\mathrm{set}^{\\min}", "Minimum power setpoint derivative"},
              {AspshParameters::dPsetmax, "p.u./s", "R_\\mathrm{set}^{\\max}", "Maximum power setpoint derivative"},
              {AspshParameters::H, "s", "H", "Rotor inertia constant"},
              {AspshParameters::wPBmin, "p.u.", "\\omega_\\mathrm{PB}^{\\min}", "Minimum speed deviation without pull-back"},
              {AspshParameters::wPBmax, "p.u.", "\\omega_\\mathrm{PB}^{\\max}", "Maximum speed deviation without pull-back"},
              {AspshParameters::Klim, "p.u.", "K_\\mathrm{lim}", "Pull-back gain"},
              {AspshParameters::Kg1, "p.u.", "K_\\mathrm{g1}", "Gate reference gain"},
              {AspshParameters::Tg1, "s", "T_\\mathrm{g1}", "Gate reference time constant"},
              {AspshParameters::Kp1, "1/s", "K_\\mathrm{p1}", "Gate servo gain"},
              {AspshParameters::Tp1, "s", "T_\\mathrm{p1}", "Gate servo time constant"},
              {AspshParameters::Kpgov, "p.u.", "K_\\mathrm{pgov}", "Turbine governor proportional gain"},
              {AspshParameters::Kigov, "1/s", "K_\\mathrm{igov}", "Turbine governor integral gain"},
              {AspshParameters::Kdgov, "s", "K_\\mathrm{dgov}", "Turbine governor derivative gain"},
              {AspshParameters::Tdgov, "s", "T_\\mathrm{dgov}", "Turbine governor derivative time constant"},
              {AspshParameters::Gmin1, "p.u.", "G_1^{\\min}", "Minimum gate opening"},
              {AspshParameters::Gmax1, "p.u.", "G_1^{\\max}", "Maximum gate opening"},
              {AspshParameters::Gmin2, "p.u.", "G_2^{\\min}", "Minimum turbine governor integrator output"},
              {AspshParameters::Gmax2, "p.u.", "G_2^{\\max}", "Maximum turbine governor integrator output"},
              {AspshParameters::rgate, "p.u.", "r_\\mathrm{gate}", "Gate feedback gain"},
              {AspshParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {AspshParameters::At, "p.u.", "A_\\mathrm{t}", "Turbine gain"},
              {AspshParameters::Trate, "p.u.", "T^\\mathrm{rate}", "Turbine rating"},
              {AspshParameters::H0, "p.u.", "H_\\mathrm{dam}", "Head available at the dam"},
              {AspshParameters::Kpsp, "p.u.", "K_\\mathrm{psp}", "Pump speed control proportional gain"},
              {AspshParameters::Kisp, "1/s", "K_\\mathrm{isp}", "Pump speed control integral gain"},
              {AspshParameters::qnl, "p.u.", "q_\\mathrm{NL}", "No-load flow at nominal head"},
              {AspshParameters::VOP1, "p.u./s", "V_\\mathrm{OP}", "Maximum gate opening velocity"},
              {AspshParameters::VCL1, "p.u./s", "V_\\mathrm{CL}", "Maximum gate closing velocity, negative"},
              {AspshParameters::Tw, "s", "T_w", "Water inertia time constant"},
              {AspshParameters::A0, "p.u.", "A_0", "Constant coefficient of the pump head"},
              {AspshParameters::B0, "p.u.", "B_0", "Linear coefficient of the pump head"},
              {AspshParameters::C0, "p.u.", "C_0", "Quadratic coefficient of the pump head"},
              {AspshParameters::Tw11, "s", "T_{w11}", "Water time constant of the whole penstock of unit 1"},
              {AspshParameters::Tw12, "s", "T_{w12}", "Water time constant of the penstock shared by units 1 and 2"},
              {AspshParameters::Tw13, "s", "T_{w13}", "Water time constant of the penstock shared by units 1 and 3"},
              {AspshParameters::Tw14, "s", "T_{w14}", "Water time constant of the penstock shared by units 1 and 4"},
              {AspshParameters::Tw21, "s", "T_{w21}", "Water time constant of the penstock shared by units 2 and 1"},
              {AspshParameters::Tw22, "s", "T_{w22}", "Water time constant of the whole penstock of unit 2"},
              {AspshParameters::Tw23, "s", "T_{w23}", "Water time constant of the penstock shared by units 2 and 3"},
              {AspshParameters::Tw24, "s", "T_{w24}", "Water time constant of the penstock shared by units 2 and 4"},
              {AspshParameters::Tw31, "s", "T_{w31}", "Water time constant of the penstock shared by units 3 and 1"},
              {AspshParameters::Tw32, "s", "T_{w32}", "Water time constant of the penstock shared by units 3 and 2"},
              {AspshParameters::Tw33, "s", "T_{w33}", "Water time constant of the whole penstock of unit 3"},
              {AspshParameters::Tw34, "s", "T_{w34}", "Water time constant of the penstock shared by units 3 and 4"},
              {AspshParameters::Tw41, "s", "T_{w41}", "Water time constant of the penstock shared by units 4 and 1"},
              {AspshParameters::Tw42, "s", "T_{w42}", "Water time constant of the penstock shared by units 4 and 2"},
              {AspshParameters::Tw43, "s", "T_{w43}", "Water time constant of the penstock shared by units 4 and 3"},
              {AspshParameters::Tw44, "s", "T_{w44}", "Water time constant of the whole penstock of unit 4"},
              {AspshParameters::Tv, "s", "T_v", "Voltage filter time constant"},
              {AspshParameters::Kpv, "p.u.", "K_\\mathrm{pv}", "Voltage regulator proportional gain"},
              {AspshParameters::Kiv, "1/s", "K_\\mathrm{iv}", "Voltage regulator integral gain"},
              {AspshParameters::Te, "s", "T_e", "Internal voltage command time constant"},
              {AspshParameters::Eqmin, "p.u.", "E_q^{\\min}", "Minimum internal voltage command"},
              {AspshParameters::Eqmax, "p.u.", "E_q^{\\max}", "Maximum internal voltage command"},
              {AspshParameters::Tp, "s", "T_p", "Electrical power filter time constant"},
              {AspshParameters::Kptrq, "p.u.", "K_\\mathrm{ptrq}", "Active-power regulator proportional gain"},
              {AspshParameters::Kitrq, "1/s", "K_\\mathrm{itrq}", "Active-power regulator integral gain"},
              {AspshParameters::Tpo, "s", "T_\\mathrm{po}", "Active-power order time constant"},
              {AspshParameters::Pmin, "p.u.", "P^{\\min}", "Minimum power order"},
              {AspshParameters::Pmax, "p.u.", "P^{\\max}", "Maximum power order"},
              {AspshParameters::dPmin, "p.u./s", "R_P^{\\min}", "Minimum power order derivative"},
              {AspshParameters::dPmax, "p.u./s", "R_P^{\\max}", "Maximum power order derivative"},
              {AspshParameters::IPmin, "p.u.", "I_p^{\\min}", "Minimum active-current command"},
              {AspshParameters::IPmax, "p.u.", "I_p^{\\max}", "Maximum active-current command"},
              {AspshParameters::Tiqcmd, "s", "T_\\mathrm{iqcmd}", "Reactive command time constant"},
              {AspshParameters::Tipcmd, "s", "T_\\mathrm{ipcmd}", "Active command time constant"},
              {AspshParameters::VLVPL1, "p.u.", "V_\\mathrm{LVPL1}", "LVPL zero-crossing voltage"},
              {AspshParameters::VLVPL2, "p.u.", "V_\\mathrm{LVPL2}", "LVPL upper breakpoint voltage"},
              {AspshParameters::GLVPL, "p.u.", "G_\\mathrm{LVPL}", "LVPL current at the upper breakpoint"},
              {AspshParameters::VHVRCR, "p.u.", "V_\\mathrm{HVRCR}", "High-voltage reactive-current logic threshold"},
              {AspshParameters::CurHVRCR, "p.u.", "I_\\mathrm{HVRCR}", "Maximum high-voltage reactive current"},
              {AspshParameters::RIP_LVPL, "p.u./s", "R_{I_p}", "Active-current magnitude rate limit"},
              {AspshParameters::T_LVPL, "s", "T_\\mathrm{LVPL}", "Voltage sensor time constant"},
              {AspshParameters::Xeq, "p.u.", "X_\\mathrm{eq}", "Generator effective reactance"},
          }},
          .buses          = {{
              {AspshBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {AspshSignalInputs::freq, "Bus frequency, absolute per unit"},
              {AspshSignalInputs::freqref, "Frequency reference, absolute per unit"},
              {AspshSignalInputs::pref, "Active-power reference, system base"},
              {AspshSignalInputs::vref, "Voltage-control reference"},
              {AspshSignalInputs::vreg, "Regulated voltage magnitude"},
              {AspshSignalInputs::head2, "Head of unit 2 on the shared penstock"},
              {AspshSignalInputs::head3, "Head of unit 3 on the shared penstock"},
              {AspshSignalInputs::head4, "Head of unit 4 on the shared penstock"},
          }},
          .outputs        = {{
              {AspshSignalOutputs::ir, "Terminal current, real component"},
              {AspshSignalOutputs::ii, "Terminal current, imaginary component"},
              {AspshSignalOutputs::pbranch, "Active power into the bus"},
              {AspshSignalOutputs::qbranch, "Reactive power into the bus"},
              {AspshSignalOutputs::speed, "Machine speed deviation"},
              {AspshSignalOutputs::head, "Pump-turbine head"},
          }},
          .monitors       = {{
              {AspshMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {AspshMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {AspshMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {AspshMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {AspshMonitorableVariables::speed, "p.u.", "Machine speed deviation"},
              {AspshMonitorableVariables::pmech, "p.u.", "Mechanical power, component base"},
              {AspshMonitorableVariables::pset, "p.u.", "Power setpoint, component base"},
              {AspshMonitorableVariables::gate, "p.u.", "Gate position"},
              {AspshMonitorableVariables::flow, "p.u.", "Pump-turbine flow"},
              {AspshMonitorableVariables::head, "p.u.", "Pump-turbine head"},
              {AspshMonitorableVariables::eqcmd, "p.u.", "Internal voltage command"},
              {AspshMonitorableVariables::ipcmd, "p.u.", "Active-current command, component base"},
          }},
          .initial_values = {{
              {AspshInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {AspshInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {AspshInitialValues::in_service, "boolean", "Initial service status"},
              {AspshInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {AspshInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {AspshInitialValues::speed, "p.u.", "Machine speed deviation"},
              {AspshInitialValues::head, "p.u.", "Pump-turbine head"},
              {AspshInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {AspshInitialValues::freqref, "p.u.", "Frequency reference, absolute per unit"},
              {AspshInitialValues::pref, "p.u.", "Active-power reference"},
              {AspshInitialValues::vref, "p.u.", "Voltage-control reference"},
              {AspshInitialValues::vreg, "p.u.", "Regulated voltage magnitude"},
              {AspshInitialValues::head2, "p.u.", "Head of unit 2 on the shared penstock"},
              {AspshInitialValues::head3, "p.u.", "Head of unit 3 on the shared penstock"},
              {AspshInitialValues::head4, "p.u.", "Head of unit 4 on the shared penstock"},
              {AspshInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(ASPSH_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
