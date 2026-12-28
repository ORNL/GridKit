/**
 * @file Ggov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GGOV1 turbine-governor model.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Ggov1/Ggov1.hpp>
#include <GridKit/Model/Controller/Initialization.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Ggov1<real_type>::Ggov1(const data_type& data)
      {
        using ParameterT = Ggov1Parameters;

        const ParameterReader reader(data, "Ggov1");

        Trate_   = reader.readReal(ParameterT::Trate).value_or(Trate_);
        Rselect_ = reader.readReal(ParameterT::Rselect).value_or(Rselect_);
        Flag_    = reader.readBool(ParameterT::Flag).value_or(Flag_);
        R_       = reader.readReal(ParameterT::R).value_or(R_);
        Tpelec_  = reader.readNonNegative(ParameterT::Tpelec).value_or(Tpelec_);
        Maxerr_  = reader.readReal(ParameterT::Maxerr).value_or(Maxerr_);
        Minerr_  = reader.readReal(ParameterT::Minerr).value_or(Minerr_);
        Kpgov_   = reader.readReal(ParameterT::Kpgov).value_or(Kpgov_);
        Kigov_   = reader.readReal(ParameterT::Kigov).value_or(Kigov_);
        Kdgov_   = reader.readReal(ParameterT::Kdgov).value_or(Kdgov_);
        Tdgov_   = reader.readNonNegative(ParameterT::Tdgov).value_or(Tdgov_);
        Vmax_    = reader.readReal(ParameterT::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(ParameterT::Vmin).value_or(Vmin_);
        Tact_    = reader.readNonNegative(ParameterT::Tact).value_or(Tact_);
        Kturb_   = reader.readReal(ParameterT::Kturb).value_or(Kturb_);
        Wfnl_    = reader.readReal(ParameterT::Wfnl).value_or(Wfnl_);
        Tb_      = reader.readNonNegative(ParameterT::Tb).value_or(Tb_);
        Tc_      = reader.readReal(ParameterT::Tc).value_or(Tc_);
        Teng_    = reader.readReal(ParameterT::Teng).value_or(Teng_);
        Tfload_  = reader.readNonNegative(ParameterT::Tfload).value_or(Tfload_);
        Kpload_  = reader.readReal(ParameterT::Kpload).value_or(Kpload_);
        Kiload_  = reader.readReal(ParameterT::Kiload).value_or(Kiload_);
        Ldref_   = reader.readReal(ParameterT::Ldref).value_or(Ldref_);
        Dm_      = reader.readReal(ParameterT::Dm).value_or(Dm_);
        Ropen_   = reader.readReal(ParameterT::Ropen).value_or(Ropen_);
        Rclose_  = reader.readReal(ParameterT::Rclose).value_or(Rclose_);
        Kimw_    = reader.readReal(ParameterT::Kimw).value_or(Kimw_);
        Aset_    = reader.readReal(ParameterT::Aset).value_or(Aset_);
        Ka_      = reader.readReal(ParameterT::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(ParameterT::Ta).value_or(Ta_);
        Db_      = reader.readReal(ParameterT::Db).value_or(Db_);
        Tsa_     = reader.readReal(ParameterT::Tsa).value_or(Tsa_);
        Tsb_     = reader.readNonNegative(ParameterT::Tsb).value_or(Tsb_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Ggov1<real_type>::setDerivedParameters()
      {
        if (Tpelec_ < TIME_CONSTANT_MINIMUM<RealT> || Tdgov_ < TIME_CONSTANT_MINIMUM<RealT> || Tact_ < TIME_CONSTANT_MINIMUM<RealT> || Tb_ < TIME_CONSTANT_MINIMUM<RealT> || Tfload_ < TIME_CONSTANT_MINIMUM<RealT> || Ta_ < TIME_CONSTANT_MINIMUM<RealT> || Tsb_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Ggov1: Tpelec, Tdgov, Tact, Tb, Tfload, Ta and Tsb below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tpelec_ = std::max(Tpelec_, TIME_CONSTANT_MINIMUM<RealT>);
        Tdgov_  = std::max(Tdgov_, TIME_CONSTANT_MINIMUM<RealT>);
        Tact_   = std::max(Tact_, TIME_CONSTANT_MINIMUM<RealT>);
        Tb_     = std::max(Tb_, TIME_CONSTANT_MINIMUM<RealT>);
        Tfload_ = std::max(Tfload_, TIME_CONSTANT_MINIMUM<RealT>);
        Ta_     = std::max(Ta_, TIME_CONSTANT_MINIMUM<RealT>);
        Tsb_    = std::max(Tsb_, TIME_CONSTANT_MINIMUM<RealT>);

        pe_on_    = ZERO<RealT>;
        valve_on_ = ZERO<RealT>;
        fuel_on_  = ZERO<RealT>;
        pmeas_on_ = ZERO<RealT>;
        speed_on_ = ZERO<RealT>;
        acc_on_   = ZERO<RealT>;
        if (Rselect_ == ELECTRICAL_DROOP)
        {
          pe_on_ = ONE<RealT>;
        }
        if (Rselect_ == VALVE_DROOP)
        {
          valve_on_ = ONE<RealT>;
        }
        if (Rselect_ == FUEL_DROOP)
        {
          fuel_on_ = ONE<RealT>;
        }
        if (Rselect_ == ELECTRICAL_DROOP || Kimw_ != ZERO<RealT>)
        {
          pmeas_on_ = ONE<RealT>;
        }
        if (Flag_)
        {
          speed_on_ = ONE<RealT>;
        }
        if (Ka_ > ZERO<RealT>)
        {
          acc_on_ = ONE<RealT>;
        }

        gov_int_on_  = ONE<RealT>;
        gov_track_   = ZERO<RealT>;
        load_int_on_ = ONE<RealT>;
        load_track_  = ZERO<RealT>;
        if (Kpgov_ > ZERO<RealT>)
        {
          gov_int_on_ = ZERO<RealT>;
          gov_track_  = Kigov_ / Kpgov_;
        }
        if (Kpload_ > ZERO<RealT>)
        {
          load_int_on_ = ZERO<RealT>;
          load_track_  = Kiload_ / Kpload_;
        }

        dm_exhaust_ = std::min(Dm_, ZERO<RealT>);
        dm_turbine_ = std::max(Dm_, ZERO<RealT>);
      }

      template <typename real_type>
      ConfigurationChecks Ggov1<real_type>::verify() const
      {
        ConfigurationChecks checks("Ggov1");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Rselect_ == ELECTRICAL_DROOP || Rselect_ == ZERO<RealT> || Rselect_ == VALVE_DROOP || Rselect_ == FUEL_DROOP, "Rselect must be 1, 0, -1 or -2");
        checks.check(R_ >= ZERO<RealT>, "R must be non-negative");
        checks.check(Minerr_ <= Maxerr_, "Minerr must be less than or equal to Maxerr");
        checks.check(Kpgov_ >= ZERO<RealT> && Kigov_ >= ZERO<RealT>, "Kpgov and Kigov must be non-negative");
        checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        checks.check(Kturb_ > ZERO<RealT>, "Kturb must be positive");
        checks.check(Tc_ >= ZERO<RealT> && Tsa_ >= ZERO<RealT>, "Tc and Tsa must be non-negative");
        checks.check(Teng_ == ZERO<RealT>, "Teng must be zero, since a transport delay is not supported");
        checks.check(Kpload_ >= ZERO<RealT> && Kiload_ >= ZERO<RealT>, "Kpload and Kiload must be non-negative");
        checks.check(Kpload_ > ZERO<RealT> || Kiload_ > ZERO<RealT>, "Kpload and Kiload must not both be zero");
        checks.check(Rclose_ < ZERO<RealT> && ZERO<RealT> < Ropen_, "Rclose must be negative and Ropen positive");
        checks.check(Ka_ >= ZERO<RealT>, "Ka must be non-negative");
        checks.check(Db_ >= ZERO<RealT>, "Db must be non-negative");
        return checks;
      }

      /**
       * @brief Initialize Ggov1 from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] pmech Mechanical power on the system base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Ggov1<real_type>::initialize(RealT* y, const RealT* w, RealT pmech, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const RealT pmeas   = scale * w[PELEC];
        const RealT fuel    = (scale * pmech + dm_turbine_ * w[OMEGA]) / Kturb_ + Wfnl_;
        const RealT valve   = fuel / (ONE<RealT> + speed_on_ * w[OMEGA]);
        const RealT exhaust = fuel * std::pow(Math::max(ONE<RealT> + w[OMEGA], SPEED_FACTOR_MINIMUM), dm_exhaust_);

        // The limited rate of the valve is zero
        const RealT fsr = valve + Tact_ * inverseClamp(ZERO<RealT>, Rclose_, Ropen_);

        const RealT droop    = R_ * (pe_on_ * pmeas + valve_on_ * valve + fuel_on_ * fsr);
        const RealT error    = scale * (w[PREF] + w[PAUX]) - w[OMEGA] - droop;
        const RealT eg       = Math::clamp(Math::deadband2(error, -Db_, Db_), Minerr_, Maxerr_);
        const RealT ld_error = (Ldref_ + scale * w[PAUX]) / Kturb_ + Wfnl_ - exhaust;
        const RealT fsrn     = Kpgov_ * eg + fsr;
        const RealT fsrt     = Kpload_ * ld_error + fsr;
        const RealT fsrd     = Math::clamp(Math::min(fsrn, fsrt), Vmin_, Vmax_);

        y[PMEAS]  = pmeas;
        y[XD]     = eg;
        y[XI]     = fsr;
        y[XACT]   = valve;
        y[XTURB]  = fuel;
        y[XTEMP]  = exhaust;
        y[XLOAD]  = exhaust;
        y[XLDINT] = fsr;
        y[XMW]    = ZERO<RealT>;
        y[XACC]   = w[OMEGA];
        y[XFSR]   = fsrd;
        y[EG]     = eg;
        y[FSRN]   = fsrn;
        y[FSRT]   = fsrt;
        y[FSRD]   = fsrd;
        y[FSR]    = fsr;
        y[PMECH]  = pmech;

        return 0;
      }

      /**
       * @brief Evaluate the Ggov1 equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @param[in] va_system_base System power base in VA.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Ggov1<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const value_type pmeas  = y[PMEAS];
        const value_type xd     = y[XD];
        const value_type xi     = y[XI];
        const value_type xact   = y[XACT];
        const value_type xturb  = y[XTURB];
        const value_type xtemp  = y[XTEMP];
        const value_type xload  = y[XLOAD];
        const value_type xldint = y[XLDINT];
        const value_type xmw    = y[XMW];
        const value_type xacc   = y[XACC];
        const value_type xfsr   = y[XFSR];
        const value_type eg     = y[EG];
        const value_type fsrn   = y[FSRN];
        const value_type fsrt   = y[FSRT];
        const value_type fsrd   = y[FSRD];
        const value_type fsr    = y[FSR];
        const value_type omega  = w[OMEGA];
        const value_type pelec  = scale * w[PELEC];
        const value_type pref   = scale * w[PREF];
        const value_type paux   = scale * w[PAUX];
        const value_type pmwset = scale * w[PMWSET];

        const value_type droop     = R_ * (pe_on_ * pmeas + valve_on_ * xact + fuel_on_ * fsr);
        const value_type fuel      = xact * (ONE<RealT> + speed_on_ * omega);
        const value_type exhaust   = fuel * std::pow(Math::max(ONE<RealT> + omega, SPEED_FACTOR_MINIMUM), dm_exhaust_);
        const value_type ld_error  = (Ldref_ + paux) / Kturb_ + Wfnl_ - xload;
        // The acceleration limiter bounds the rate of the fuel command
        const value_type fuel_rate = Ka_ * Aset_ - Ka_ / Ta_ * (omega - xacc);

        f[PMEAS]  = -yp[PMEAS] + pmeas_on_ * (pelec - pmeas) / Tpelec_;
        f[XD]     = -yp[XD] + (eg - xd) / Tdgov_;
        f[XI]     = -yp[XI] + gov_track_ * (fsr - xi) + gov_int_on_ * Kigov_ * eg;
        f[XACT]   = -yp[XACT] + Math::clamp((fsr - xact) / Tact_, Rclose_, Ropen_);
        f[XTURB]  = -yp[XTURB] + (fuel - xturb) / Tb_;
        f[XTEMP]  = -yp[XTEMP] + (exhaust - xtemp) / Tsb_;
        f[XLOAD]  = -yp[XLOAD] + (Math::leadlag(exhaust, xtemp, Tsa_, Tsb_) - xload) / Tfload_;
        f[XLDINT] = -yp[XLDINT] + load_track_ * (fsr - xldint) + load_int_on_ * Kiload_ * ld_error;
        f[XMW]    = -yp[XMW] + Math::antiwindup(xmw, Kimw_ * (pmwset - pmeas), -SUPERVISORY_LIMIT * R_, SUPERVISORY_LIMIT * R_);
        f[XACC]   = -yp[XACC] + acc_on_ * (omega - xacc) / Ta_;
        f[XFSR]   = -yp[XFSR] + acc_on_ * Math::min((fsrd - xfsr) / TIME_CONSTANT_MINIMUM<RealT>, fuel_rate);
        f[EG]     = -eg + Math::clamp(Math::deadband2(pref + paux + xmw - omega - droop, -Db_, Db_), Minerr_, Maxerr_);
        f[FSRN]   = -fsrn + Kpgov_ * eg + xi + Kdgov_ / Tdgov_ * (eg - xd);
        f[FSRT]   = -fsrt + Kpload_ * ld_error + xldint;
        f[FSRD]   = -fsrd + Math::clamp(Math::min(fsrn, fsrt), Vmin_, Vmax_);
        f[FSR]    = -fsr + Math::clamp(acc_on_ * xfsr + (ONE<RealT> - acc_on_) * fsrd, Vmin_, Vmax_);
        f[PMECH]  = -y[PMECH] + (Kturb_ * (Math::leadlag(fuel, xturb, Tc_, Tb_) - Wfnl_) - dm_turbine_ * omega) / scale;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
