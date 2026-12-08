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
#include <string_view>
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
      V, ///< \f$V\f$ Rated line-to-line RMS voltage [V]
    };

    /// Type of the manifest of a `Reeca`
    using ReecaManifest = ComponentManifest<ReecaParameters, Utilities::EmptyEnum, ReecaInputs, Utilities::EmptyEnum, ReecaInternalVariables, ReecaRatings>;

    /// Units, symbols and descriptions of a `Reeca`
    inline constexpr ReecaManifest REECA_MANIFEST{
        .class_name  = "Reeca",
        .description = "Renewable energy electrical control with voltage-dependent current limits",
        .parameters  = {{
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
        .ratings     = {{
            {ReecaRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses       = {},
        .inputs      = {{
            {ReecaInputs::vt, "Terminal voltage [V]"},
            {ReecaInputs::p, "Active power into the network [W]"},
            {ReecaInputs::q, "Reactive power into the network [var]"},
            {ReecaInputs::qext, "Reactive-power command on the system base, or voltage command with QFlag and without VFlag"},
            {ReecaInputs::pfaref, "Power-factor angle reference [rad]"},
            {ReecaInputs::pref, "Active-power command on the system base"},
            {ReecaInputs::omega, "Generator speed on the system frequency base"},
        }},
        .outputs     = {},
        .variables   = REECB_MANIFEST.variables,
    };

    static_assert(REECA_MANIFEST.complete());

    /// `Reeca` with the voltage in volts, the powers in watts and vars, the speed in per unit, and the commands on the system base
    template <typename RealT, typename IdxT>
    struct ReecaData : Model::Controller::Reeca<RealT>
    {
      using ControllerT = Model::Controller::Reeca<RealT>;

      static constexpr std::string_view CLASS_NAME = REECA_MANIFEST.class_name;

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{ReecaRatings::V, &ReecaData::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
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
