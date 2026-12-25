/**
 * @file Reecb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT renewable energy electrical control.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REECB`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Reecb/Reecb.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::ReecbInputs;
    using Model::Controller::ReecbInternalVariables;
    using Model::Controller::ReecbParameters;

    /// Ratings of a `Reecb`
    enum class ReecbRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of a `Reecb`
    enum class ReecbSignalOutputs : size_t
    {
      ipcmd, ///< Active-current command on the system base [p.u.]
      iqcmd, ///< Reactive-current command on the system base [p.u.]
    };

    /// Initial values of a `Reecb`
    enum class ReecbInitialValues : size_t
    {
      vt,     ///< Terminal voltage
      p,      ///< Active power into the network
      q,      ///< Reactive power into the network
      qext,   ///< Reactive-power command, or voltage command with QFlag and without VFlag
      pfaref, ///< Power-factor angle reference
      pref,   ///< Active-power command
      ipcmd,  ///< Active-current command
      iqcmd,  ///< Reactive-current command
    };

    /// Type of the manifest of a `Reecb`
    using ReecbManifest = ComponentManifest<ReecbParameters, Utilities::EmptyEnum, ReecbInputs, ReecbSignalOutputs, ReecbInternalVariables, ReecbInitialValues, ReecbRatings>;

    /// Units, symbols and descriptions of a `Reecb`
    inline constexpr ReecbManifest REECB_MANIFEST{
        .class_name     = "Reecb",
        .description    = "Renewable energy electrical control",
        .parameters     = {{
            {ReecbParameters::PfFlag, "-", "s_\\mathrm{pf}", "Power-factor control selector"},
            {ReecbParameters::VFlag, "-", "s_V", "Voltage-reference selector of the Volt/VAr control"},
            {ReecbParameters::QFlag, "-", "s_Q", "Reactive-path selector"},
            {ReecbParameters::Pqflag, "-", "s_\\mathrm{pq}", "Current-priority selector"},
            {ReecbParameters::Trv, "s", "T_\\mathrm{rv}", "Voltage-measurement filter time constant"},
            {ReecbParameters::Tp, "s", "T_\\mathrm{p}", "Electrical-power measurement filter time constant"},
            {ReecbParameters::Vref0, "p.u.", "V^\\mathrm{ref}", "Voltage reference of the reactive-current injection"},
            {ReecbParameters::Vdip, "p.u.", "V_\\mathrm{dip}", "Low-voltage threshold for the voltage-band gate"},
            {ReecbParameters::Vup, "p.u.", "V_\\mathrm{up}", "High-voltage threshold for the voltage-band gate"},
            {ReecbParameters::dbd1, "p.u.", "D_1^\\mathrm{db}", "Lower deadband threshold for voltage-error response"},
            {ReecbParameters::dbd2, "p.u.", "D_2^\\mathrm{db}", "Upper deadband threshold for voltage-error response"},
            {ReecbParameters::kqv, "p.u.", "K_\\mathrm{qv}", "Reactive-current injection gain"},
            {ReecbParameters::Iql1, "p.u.", "I_{q,\\mathrm{inj}}^{\\min}", "Minimum reactive-current injection"},
            {ReecbParameters::Iqh1, "p.u.", "I_{q,\\mathrm{inj}}^{\\max}", "Maximum reactive-current injection"},
            {ReecbParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power control output"},
            {ReecbParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power control output"},
            {ReecbParameters::Kqp, "p.u.", "K_\\mathrm{qp}", "Reactive-power controller proportional gain"},
            {ReecbParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power controller integral gain"},
            {ReecbParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage-control output"},
            {ReecbParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage-control output"},
            {ReecbParameters::Kvp, "p.u.", "K_\\mathrm{vp}", "Voltage controller proportional gain"},
            {ReecbParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage controller integral gain"},
            {ReecbParameters::Tiq, "s", "T_\\mathrm{iq}", "Reactive-current command lag time constant"},
            {ReecbParameters::Tpord, "s", "T_\\mathrm{pord}", "Active-power order filter time constant"},
            {ReecbParameters::dPmax, "p.u./s", "R_P^{\\max}", "Positive active-power order ramp-rate limit"},
            {ReecbParameters::dPmin, "p.u./s", "R_P^{\\min}", "Negative active-power order ramp-rate limit"},
            {ReecbParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power order"},
            {ReecbParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power order"},
            {ReecbParameters::Imax, "p.u.", "I^{\\max}", "Maximum converter current"},
            {ReecbParameters::mva, "MVA", "S", "Three-phase device rating"},
        }},
        .ratings        = {{
            {ReecbRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {ReecbInputs::vt, "Terminal voltage [V]"},
            {ReecbInputs::p, "Active power into the network [W]"},
            {ReecbInputs::q, "Reactive power into the network [var]"},
            {ReecbInputs::qext, "Reactive-power command on the system base, or voltage command with QFlag and without VFlag"},
            {ReecbInputs::pfaref, "Power-factor angle reference [rad]"},
            {ReecbInputs::pref, "Active-power command on the system base"},
        }},
        .outputs        = {{
            {ReecbSignalOutputs::ipcmd, "Active-current command on the system base"},
            {ReecbSignalOutputs::iqcmd, "Reactive-current command on the system base"},
        }},
        .monitors       = {{
            {ReecbInternalVariables::vmeas, "p.u.", "Filtered terminal voltage"},
            {ReecbInternalVariables::pmeas, "p.u.", "Filtered electrical power"},
            {ReecbInternalVariables::xpiq, "p.u.", "Reactive-power PI state"},
            {ReecbInternalVariables::xpiv, "p.u.", "Voltage-control PI state"},
            {ReecbInternalVariables::qv, "p.u.", "Reactive-current command lag state"},
            {ReecbInternalVariables::pord, "p.u.", "Filtered active-power order"},
            {ReecbInternalVariables::vsafe, "p.u.", "Safe measured voltage"},
            {ReecbInternalVariables::sdip, "-", "Voltage-band gate"},
            {ReecbInternalVariables::iqv, "p.u.", "Reactive-current injection"},
            {ReecbInternalVariables::qref, "p.u.", "Reactive-power reference"},
            {ReecbInternalVariables::eq, "p.u.", "Reactive-power error"},
            {ReecbInternalVariables::vpiq, "p.u.", "Reactive-power PI output"},
            {ReecbInternalVariables::epiv, "p.u.", "Voltage-control error"},
            {ReecbInternalVariables::rpord, "p.u./s", "Limited active-power order rate"},
            {ReecbInternalVariables::ilcap, "p.u.", "Off-axis current capacity"},
            {ReecbInternalVariables::iqmax, "p.u.", "Reactive-current limit"},
            {ReecbInternalVariables::ipmax, "p.u.", "Active-current limit"},
            {ReecbInternalVariables::iqbase, "p.u.", "Voltage-controller current"},
            {ReecbInternalVariables::iqraw, "p.u.", "Reactive-current command before the limit"},
            {ReecbInternalVariables::iqcmd, "p.u.", "Reactive-current command on the system base"},
            {ReecbInternalVariables::ipcmd, "p.u.", "Active-current command on the system base"},
        }},
        .initial_values = {{
            {ReecbInitialValues::vt, "V", "Terminal voltage"},
            {ReecbInitialValues::p, "W", "Active power into the network"},
            {ReecbInitialValues::q, "var", "Reactive power into the network"},
            {ReecbInitialValues::qext, "p.u.", "Reactive-power command on the system base, or voltage command with QFlag and without VFlag"},
            {ReecbInitialValues::pfaref, "rad", "Power-factor angle reference"},
            {ReecbInitialValues::pref, "p.u.", "Active-power command on the system base"},
            {ReecbInitialValues::ipcmd, "p.u.", "Active-current command on the system base"},
            {ReecbInitialValues::iqcmd, "p.u.", "Reactive-current command on the system base"},
        }},
    };

    static_assert(REECB_MANIFEST.complete());

    /// `Reecb` with the voltage in volts, the powers in watts and vars, and the commands on the system base
    template <typename RealT, typename IdxT>
    struct ReecbData : Model::Controller::Reecb<RealT>
    {
      using ControllerT   = Model::Controller::Reecb<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = ReecbInputs;
      using SignalOutputs = ReecbSignalOutputs;
      using InitialValues = ReecbInitialValues;

      static constexpr const auto& MANIFEST = REECB_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{ReecbInternalVariables::ipcmd, ReecbInternalVariables::iqcmd};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{ReecbRatings::V, &ReecbData::V}});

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
        y[ControllerT::PORD]  = w[ControllerT::PREF] / rating;
        if (y[ControllerT::PORD] < this->Pmin - INITIAL_STATE_TOLERANCE<RealT> || y[ControllerT::PORD] > this->Pmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }

        const RealT high      = this->pq_on * ipcmd + this->pq_off * iqcmd;
        const RealT capacity  = this->sqrtramp(this->circleSquare(this->Imax, high));
        y[ControllerT::ILCAP] = capacity;
        y[ControllerT::IQMAX] = this->pq_on * capacity + this->pq_off * this->Imax;
        y[ControllerT::IPMAX] = this->pq_on * this->Imax + this->pq_off * capacity;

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
        y[ControllerT::EPIV] = this->q_pi_on * y[ControllerT::VPIQ] + this->v_ref_on * Math::clamp(qext, this->Vmin, this->Vmax) - this->q_on * vt;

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

      /// Tag the differential states of `Reecb`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VMEAS] = true;
        tag[ControllerT::PMEAS] = true;
        tag[ControllerT::XPIQ]  = true;
        tag[ControllerT::XPIV]  = true;
        tag[ControllerT::QV]    = true;
        tag[ControllerT::PORD]  = true;
      }

      /// Residuals of the controller, with the measurements and the commands in per unit of its rating
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Rating [VA], and in per unit of the system base
        const RealT power  = MEGA<RealT> * this->mva;
        const RealT rating = power / va_system_base;

        std::array<T, Utilities::enum_size<ReecbInternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::IQCMD] = y[ControllerT::IQCMD] / rating;
        x[ControllerT::IPCMD] = y[ControllerT::IPCMD] / rating;

        // A voltage command is in per unit, and a reactive-power command is on the system base
        const T qext = (this->q_ref_on / rating + this->v_ref_on) * w[ControllerT::QEXT];

        const std::array<T, Utilities::enum_size<ReecbInputs>()> u{w[ControllerT::VT_IN] / V, w[ControllerT::P_IN] / power, w[ControllerT::Q_IN] / power, qext, w[ControllerT::PFAREF], w[ControllerT::PREF] / rating};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// Renewable energy electrical control
    template <typename scalar_type, typename index_type>
    using Reecb = Controller<ReecbData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
