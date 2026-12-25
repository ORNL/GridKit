/**
 * @file Reeca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT renewable energy electrical control with voltage-dependent current limits.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REECA`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Reeca/Reeca.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/Component/Controller/Reecb.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::ReecaInputs;
    using Model::Controller::ReecaInternalVariables;
    using Model::Controller::ReecaParameters;

    /// Ratings of a `Reeca`
    enum class ReecaRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of a `Reeca`
    enum class ReecaSignalOutputs : size_t
    {
      ipcmd, ///< Active-current command on the system base [p.u.]
      iqcmd, ///< Reactive-current command on the system base [p.u.]
    };

    /// Initial values of a `Reeca`
    enum class ReecaInitialValues : size_t
    {
      vt,     ///< Terminal voltage
      p,      ///< Active power into the network
      q,      ///< Reactive power into the network
      qext,   ///< Reactive-power command, or voltage command with QFlag and without VFlag
      pfaref, ///< Power-factor angle reference
      pref,   ///< Active-power command
      omega,  ///< Generator speed
      ipcmd,  ///< Active-current command
      iqcmd,  ///< Reactive-current command
    };

    /// Type of the manifest of a `Reeca`
    using ReecaManifest = ComponentManifest<ReecaParameters, Utilities::EmptyEnum, ReecaInputs, ReecaSignalOutputs, ReecaInternalVariables, ReecaInitialValues, ReecaRatings>;

    /// Units, symbols and descriptions of a `Reeca`
    inline constexpr ReecaManifest REECA_MANIFEST{
        .class_name     = "Reeca",
        .description    = "Renewable energy electrical control with voltage-dependent current limits",
        .parameters     = {{
            {ReecaParameters::PfFlag, "-", "s_\\mathrm{pf}", "Power-factor control selector"},
            {ReecaParameters::VFlag, "-", "s_V", "Voltage-reference selector of the Volt/VAr control"},
            {ReecaParameters::QFlag, "-", "s_Q", "Reactive-path selector"},
            {ReecaParameters::Pflag, "-", "s_P", "Active-power reference multiplied by the speed"},
            {ReecaParameters::Pqflag, "-", "s_\\mathrm{pq}", "Current-priority selector"},
            {ReecaParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage-measurement filter time constant"},
            {ReecaParameters::Tp, "s", "T_\\mathrm{p}", "Electrical-power measurement filter time constant"},
            {ReecaParameters::Vref0, "p.u.", "V^\\mathrm{ref}", "Voltage reference of the reactive-current injection"},
            {ReecaParameters::Vref1, "p.u.", "V^\\mathrm{ref}_1", "Bias of the voltage command"},
            {ReecaParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Low-voltage threshold for the voltage-band gate"},
            {ReecaParameters::Vup, "p.u.", "V_\\mathrm{up}", "High-voltage threshold for the voltage-band gate"},
            {ReecaParameters::dbd1, "p.u.", "D_1^\\mathrm{db}", "Lower deadband threshold for voltage-error response"},
            {ReecaParameters::dbd2, "p.u.", "D_2^\\mathrm{db}", "Upper deadband threshold for voltage-error response"},
            {ReecaParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
            {ReecaParameters::Iql1, "p.u.", "I_{q,\\mathrm{inj}}^{\\min}", "Minimum reactive-current injection"},
            {ReecaParameters::Iqh1, "p.u.", "I_{q,\\mathrm{inj}}^{\\max}", "Maximum reactive-current injection"},
            {ReecaParameters::Iqfrz, "p.u.", "I_q^\\mathrm{frz}", "Reactive-current injection after a dip, unused without Thld"},
            {ReecaParameters::Thld, "s", "T_\\mathrm{hld}", "Delay of the reactive-current injection after a dip (unsupported)"},
            {ReecaParameters::Thld2, "s", "T_\\mathrm{hld2}", "Delay of the active-current limit after a dip (unsupported)"},
            {ReecaParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power control output"},
            {ReecaParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power control output"},
            {ReecaParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power controller proportional gain"},
            {ReecaParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power controller integral gain"},
            {ReecaParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage-control output"},
            {ReecaParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage-control output"},
            {ReecaParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage controller proportional gain"},
            {ReecaParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage controller integral gain"},
            {ReecaParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current command lag time constant"},
            {ReecaParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order filter time constant"},
            {ReecaParameters::dPmax, "p.u./s", "R_P^{\\max}", "Positive active-power order ramp-rate limit"},
            {ReecaParameters::dPmin, "p.u./s", "R_P^{\\min}", "Negative active-power order ramp-rate limit"},
            {ReecaParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
            {ReecaParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
            {ReecaParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
            {ReecaParameters::Vq1, "p.u.", "V_{q,1}", "Voltage point 1 of the reactive-current limit"},
            {ReecaParameters::Iq1, "p.u.", "I_{q,1}", "Reactive-current limit point 1"},
            {ReecaParameters::Vq2, "p.u.", "V_{q,2}", "Voltage point 2 of the reactive-current limit"},
            {ReecaParameters::Iq2, "p.u.", "I_{q,2}", "Reactive-current limit point 2"},
            {ReecaParameters::Vq3, "p.u.", "V_{q,3}", "Voltage point 3 of the reactive-current limit"},
            {ReecaParameters::Iq3, "p.u.", "I_{q,3}", "Reactive-current limit point 3"},
            {ReecaParameters::Vq4, "p.u.", "V_{q,4}", "Voltage point 4 of the reactive-current limit"},
            {ReecaParameters::Iq4, "p.u.", "I_{q,4}", "Reactive-current limit point 4"},
            {ReecaParameters::Vp1, "p.u.", "V_{p,1}", "Voltage point 1 of the active-current limit"},
            {ReecaParameters::Ip1, "p.u.", "I_{p,1}", "Active-current limit point 1"},
            {ReecaParameters::Vp2, "p.u.", "V_{p,2}", "Voltage point 2 of the active-current limit"},
            {ReecaParameters::Ip2, "p.u.", "I_{p,2}", "Active-current limit point 2"},
            {ReecaParameters::Vp3, "p.u.", "V_{p,3}", "Voltage point 3 of the active-current limit"},
            {ReecaParameters::Ip3, "p.u.", "I_{p,3}", "Active-current limit point 3"},
            {ReecaParameters::Vp4, "p.u.", "V_{p,4}", "Voltage point 4 of the active-current limit"},
            {ReecaParameters::Ip4, "p.u.", "I_{p,4}", "Active-current limit point 4"},
            {ReecaParameters::mva, "MVA", "S", "Three-phase device rating"},
        }},
        .ratings        = {{
            {ReecaRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {ReecaInputs::vt, "Terminal voltage [V]"},
            {ReecaInputs::p, "Active power into the network [W]"},
            {ReecaInputs::q, "Reactive power into the network [var]"},
            {ReecaInputs::qext, "Reactive-power command on the system base, or voltage command with QFlag and without VFlag"},
            {ReecaInputs::pfaref, "Power-factor angle reference [rad]"},
            {ReecaInputs::pref, "Active-power command on the system base"},
            {ReecaInputs::omega, "Generator speed on the system frequency base"},
        }},
        .outputs        = {{
            {ReecaSignalOutputs::ipcmd, "Active-current command on the system base"},
            {ReecaSignalOutputs::iqcmd, "Reactive-current command on the system base"},
        }},
        .monitors       = REECB_MANIFEST.monitors,
        .initial_values = {{
            {ReecaInitialValues::vt, "V", "Terminal voltage"},
            {ReecaInitialValues::p, "W", "Active power into the network"},
            {ReecaInitialValues::q, "var", "Reactive power into the network"},
            {ReecaInitialValues::qext, "p.u.", "Reactive-power command on the system base, or voltage command with QFlag and without VFlag"},
            {ReecaInitialValues::pfaref, "rad", "Power-factor angle reference"},
            {ReecaInitialValues::pref, "p.u.", "Active-power command on the system base"},
            {ReecaInitialValues::omega, "p.u.", "Generator speed on the system frequency base"},
            {ReecaInitialValues::ipcmd, "p.u.", "Active-current command on the system base"},
            {ReecaInitialValues::iqcmd, "p.u.", "Reactive-current command on the system base"},
        }},
    };

    static_assert(REECA_MANIFEST.complete());

    /// `Reeca` with the voltage in volts, the powers in watts and vars, the speed in per unit, and the commands on the system base
    template <typename RealT, typename IdxT>
    struct ReecaData : Model::Controller::Reeca<RealT>
    {
      using ControllerT   = Model::Controller::Reeca<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = ReecaInputs;
      using SignalOutputs = ReecaSignalOutputs;
      using InitialValues = ReecaInitialValues;

      static constexpr const auto& MANIFEST = REECA_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{ReecaInternalVariables::ipcmd, ReecaInternalVariables::iqcmd};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{ReecaRatings::V, &ReecaData::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
      }

      /// Recover the control states from the measurements and the current commands
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        const RealT power  = MEGA<RealT> * this->mva;
        const RealT rating = power / va_system_base;
        const RealT vt     = w[ControllerT::VT_IN] / this->V;
        const RealT qext   = (this->q_ref_on / rating + this->v_ref_on) * w[ControllerT::QEXT];
        const RealT iqcmd  = y[ControllerT::IQCMD] / rating;
        const RealT ipcmd  = y[ControllerT::IPCMD] / rating;

        y[ControllerT::VMEAS] = vt;
        y[ControllerT::PMEAS] = w[ControllerT::P_IN] / power;
        y[ControllerT::VSAFE] = Math::max(vt, this->VMEAS_MINIMUM);
        y[ControllerT::SDIP]  = Math::inside(vt, this->Vdip, this->Vup);
        y[ControllerT::PORD]  = (ONE<RealT> + this->p_speed_on * (w[ControllerT::OMEGA] - ONE<RealT>) ) * w[ControllerT::PREF] / rating;
        if (y[ControllerT::PORD] < this->Pmin - INITIAL_STATE_TOLERANCE<RealT> || y[ControllerT::PORD] > this->Pmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }

        const RealT high      = this->pq_on * ipcmd + this->pq_off * iqcmd;
        const RealT capacity  = this->sqrtramp(this->circleSquare(this->Imax, high));
        y[ControllerT::ILCAP] = capacity;
        y[ControllerT::IQMAX] = this->pq_on * capacity + this->pq_off * this->Imax;
        y[ControllerT::IPMAX] = this->pq_on * this->Imax + this->pq_off * capacity;
        if (this->vdl1_on > ZERO<RealT>)
        {
          const RealT vdl1      = this->currentLimit(vt, this->Iq1, this->Vq1, this->Vq2, this->Vq3, this->Vq4, this->vdl1_slope);
          y[ControllerT::IQMAX] = std::max(Math::min(vdl1, y[ControllerT::IQMAX]), ZERO<RealT>);
        }
        if (this->vdl2_on > ZERO<RealT>)
        {
          const RealT vdl2      = this->currentLimit(vt, this->Ip1, this->Vp1, this->Vp2, this->Vp3, this->Vp4, this->vdl2_slope);
          y[ControllerT::IPMAX] = std::max(Math::min(vdl2, y[ControllerT::IPMAX]), ZERO<RealT>);
        }

        const RealT verr     = Math::deadband2(this->Vref0 - vt, this->dbd1, this->dbd2);
        y[ControllerT::IQV]  = Math::clamp(this->kqv * verr, this->Iql1, this->Iqh1);
        y[ControllerT::QREF] = this->q_ref_on * (this->pf_on * y[ControllerT::PMEAS] * std::tan(w[ControllerT::PFAREF]) + this->pf_off * qext);
        y[ControllerT::EQ]   = this->q_pi_on * (Math::clamp(y[ControllerT::QREF], this->Qmin, this->Qmax) - w[ControllerT::Q_IN] / power);
        if (this->q_pi_on > ZERO<RealT>)
        {
          if (!invertClamp(vt, this->Vmin, this->Vmax, y[ControllerT::XPIQ]))
          {
            return 1;
          }
          y[ControllerT::XPIQ] -= this->Kqp * y[ControllerT::EQ];
        }
        y[ControllerT::VPIQ] = Math::clamp(this->Kqp * y[ControllerT::EQ] + y[ControllerT::XPIQ], this->Vmin, this->Vmax);
        y[ControllerT::EPIV] = this->q_pi_on * y[ControllerT::VPIQ] + this->v_ref_on * (Math::clamp(qext, this->Vmin, this->Vmax) + this->Vref1) - this->q_on * vt;

        const RealT iqmax = y[ControllerT::IQMAX];
        if (this->QFlag)
        {
          if (!invertClamp(iqcmd, -iqmax, iqmax, y[ControllerT::IQRAW]))
          {
            return 1;
          }
          y[ControllerT::IQBASE] = y[ControllerT::IQRAW] - y[ControllerT::IQV];
          if (!invertClamp(y[ControllerT::IQBASE], -iqmax, iqmax, y[ControllerT::XPIV]))
          {
            return 1;
          }
          y[ControllerT::XPIV] -= this->Kvp * y[ControllerT::EPIV];
        }
        else
        {
          y[ControllerT::QV]    = y[ControllerT::QREF] / y[ControllerT::VSAFE];
          y[ControllerT::IQRAW] = y[ControllerT::QV] + y[ControllerT::IQV];
        }
        return 0;
      }

      /// Tag the differential states of `Reeca`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VMEAS] = true;
        tag[ControllerT::PMEAS] = true;
        tag[ControllerT::XPIQ]  = true;
        tag[ControllerT::XPIV]  = true;
        tag[ControllerT::QV]    = true;
        tag[ControllerT::PORD]  = true;
      }

      /// Residuals of the controller, with the measurements and the commands in per unit of its rating and the speed as a deviation
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Rating [VA], and in per unit of the system base
        const RealT power  = MEGA<RealT> * this->mva;
        const RealT rating = power / va_system_base;

        std::array<T, Utilities::enum_size<ReecaInternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::IQCMD] = y[ControllerT::IQCMD] / rating;
        x[ControllerT::IPCMD] = y[ControllerT::IPCMD] / rating;

        // A voltage command is in per unit, and a reactive-power command is on the system base
        const T qext = (this->q_ref_on / rating + this->v_ref_on) * w[ControllerT::QEXT];

        const std::array<T, Utilities::enum_size<ReecaInputs>()> u{w[ControllerT::VT_IN] / V, w[ControllerT::P_IN] / power, w[ControllerT::Q_IN] / power, qext, w[ControllerT::PFAREF], w[ControllerT::PREF] / rating, w[ControllerT::OMEGA] - ONE<RealT>};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// Renewable energy electrical control with voltage-dependent current limits
    template <typename scalar_type, typename index_type>
    using Reeca = Controller<ReecaData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
