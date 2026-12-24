/**
 * @file WndtgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WNDTGE governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTGE/Wndtge.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTGE/WndtgeData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WNDTGE governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wndtge<scalar_type, index_type>::Wndtge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WndtgeInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wndtge<scalar_type, index_type>::~Wndtge()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::allocate()
      {
        const auto OMEGAT = static_cast<size_t>(WndtgeInternalVariables::OMEGAT);
        const auto OMEGAG = static_cast<size_t>(WndtgeInternalVariables::OMEGAG);
        const auto PORD   = static_cast<size_t>(WndtgeInternalVariables::PORD);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WndtgeExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WndtgeSignalOutputs::pord>())
        {
          port.link(&y[PORD], &(this->getVariableIndex(static_cast<IdxT>(PORD))));
        }
        if (auto port = ports_.out.template get<WndtgeSignalOutputs::speedt>())
        {
          port.link(&y[OMEGAT], &(this->getVariableIndex(static_cast<IdxT>(OMEGAT))));
        }
        if (auto port = ports_.out.template get<WndtgeSignalOutputs::speedg>())
        {
          port.link(&y[OMEGAG], &(this->getVariableIndex(static_cast<IdxT>(OMEGAG))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WNDTGE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wndtge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wndtge");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Usize_ == static_cast<RealT>(1.5) || Usize_ == static_cast<RealT>(3.6), "Usize must be 1.5 or 3.6");
        checks.check(Nmass_ == 1 || Nmass_ == 2, "Nmass must be 1 or 2");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Nmass_ == 1 || (Hg_ > ZERO<RealT> && Ktg_ > ZERO<RealT>), "Hg and Ktg must be positive with two masses");
        checks.check(Wbase_ > ZERO<RealT>, "Wbase must be positive");
        checks.check(PIMin_ < PIMax_ && PIMax_ > ZERO<RealT>, "PIMax must be positive and exceed PIMin");
        checks.check(PIRat_ > ZERO<RealT>, "PIRat must be positive");
        checks.check(PWmin_ < PWmax_, "PWmin must be less than PWmax");
        checks.check(PWrat_ > ZERO<RealT>, "PWrat must be positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(Apcflg_ == 0, "active power control is not modeled; Apcflg must be 0");
        checks.check(Kwi_ == ZERO<RealT>, "WindINERTIA is not modeled; Kwi must be 0");
        checks.check(wfflg_ == 0, "WindFREE is not modeled; wfflg must be 0");
        checks.check(ports_.out.template get<WndtgeSignalOutputs::pord>().connected(), "pord output signal must be assigned");
        checks.check(ports_.in.template get<WndtgeSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<WndtgeSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WndtgeSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<WndtgeSignalInputs::pdbr>("pdbr");
        check_attached_signal.template operator()<WndtgeSignalInputs::vwind>("vwind");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::initialize()
      {
        const auto THETA    = static_cast<size_t>(WndtgeInternalVariables::THETA);
        const auto XP       = static_cast<size_t>(WndtgeInternalVariables::XP);
        const auto XT       = static_cast<size_t>(WndtgeInternalVariables::XT);
        const auto XC       = static_cast<size_t>(WndtgeInternalVariables::XC);
        const auto PO       = static_cast<size_t>(WndtgeInternalVariables::PO);
        const auto WREF     = static_cast<size_t>(WndtgeInternalVariables::WREF);
        const auto OMEGAT   = static_cast<size_t>(WndtgeInternalVariables::OMEGAT);
        const auto TWIST    = static_cast<size_t>(WndtgeInternalVariables::TWIST);
        const auto OMEGAG   = static_cast<size_t>(WndtgeInternalVariables::OMEGAG);
        const auto XW       = static_cast<size_t>(WndtgeInternalVariables::XW);
        const auto RATIO    = static_cast<size_t>(WndtgeInternalVariables::RATIO);
        const auto PMECH    = static_cast<size_t>(WndtgeInternalVariables::PMECH);
        const auto THETAREF = static_cast<size_t>(WndtgeInternalVariables::THETAREF);
        const auto PORD     = static_cast<size_t>(WndtgeInternalVariables::PORD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wndtge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pord = static_cast<RealT>(y[PORD]);

        if (auto port = ports_.in.template get<WndtgeSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<WndtgeSignalInputs::pdbr>())
        {
          pdbr_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT pdbr  = this->toComponentBase(static_cast<RealT>(pdbr_set_));

        ret = std::isfinite(pord) && std::isfinite(pelec) && std::isfinite(pdbr);
        if (!ret)
        {
          Log::error() << "Wndtge: initial values must be finite\n";
          return 1;
        }

        const RealT wref = static_cast<RealT>(0.51) + pelec * (static_cast<RealT>(1.42) - static_cast<RealT>(0.67) * pelec);

        ret = wref > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wndtge: initial speed reference must be positive\n";
          return 1;
        }

        const RealT omegat = wref;
        const RealT omegag = wref;
        const RealT pload  = pelec + pdbr;
        const RealT pmech  = this->toSystemBase(pload);
        RealT       twist  = ZERO<RealT>;
        if (Nmass_ == 2)
        {
          twist = pload / (omegag * Ktg_);
        }
        const RealT theta  = PIMin_;
        auto        excess = [&](RealT speed) -> RealT
        {
          const ScalarT ratio = static_cast<ScalarT>(Kb_ * omegat / speed);
          return rotor_ * speed * speed * speed * static_cast<RealT>(powerCoefficient(ratio, static_cast<ScalarT>(theta))) - pload;
        };

        // Wind speeds of the tip speed ratios 13 and 4, between which the wind power rises
        const RealT slowest = Kb_ * omegat / static_cast<RealT>(13.0);
        const RealT fastest = Kb_ * omegat / static_cast<RealT>(4.0);

        ret = excess(slowest) < ZERO<RealT> && excess(fastest) > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wndtge: no wind speed gives the initial power\n";
          return 1;
        }

        const RealT wind  = bisect(slowest, fastest, excess);
        const RealT ratio = Kb_ * omegat / wind;
        const RealT order = this->toComponentBase(pord);

        ret = order < pstl_;
        if (!ret)
        {
          Log::error() << "Wndtge: initial power order must be below the power setpoint\n";
          return 1;
        }

        const RealT po = inverseMin(order, pstl_, ONE<RealT>);

        ret = po <= pstl_;
        if (!ret)
        {
          Log::error() << "Wndtge: initial power order must be below the power setpoint\n";
          return 1;
        }

        ret = po >= PWmin_ && po <= PWmax_;
        if (!ret)
        {
          Log::error() << "Wndtge: initial power order is outside PWmin and PWmax\n";
          return 1;
        }

        const RealT xw       = Math::ramp(po - pstl_);
        const RealT xt       = po / omegag;
        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const RealT closed   = static_cast<RealT>(36.0) / Math::MU<RealT>;
        const RealT xc       = -closed;
        const RealT thetaref = theta;
        const RealT xp       = limiterInput(theta, PIMin_, PIMax_);

        y[THETA]    = theta;
        y[XP]       = xp;
        y[XT]       = xt;
        y[XC]       = xc;
        y[PO]       = po;
        y[WREF]     = wref;
        y[OMEGAT]   = omegat;
        y[TWIST]    = twist;
        y[OMEGAG]   = omegag;
        y[XW]       = xw;
        y[RATIO]    = ratio;
        y[PMECH]    = pmech;
        y[THETAREF] = thetaref;

        vwind_set_ = wind;
        if (auto port = ports_.in.template get<WndtgeSignalInputs::vwind>())
        {
          port.writeValue(vwind_set_);
        }

        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::tagDifferentiable()
      {
        const auto THETA  = static_cast<size_t>(WndtgeInternalVariables::THETA);
        const auto XP     = static_cast<size_t>(WndtgeInternalVariables::XP);
        const auto XT     = static_cast<size_t>(WndtgeInternalVariables::XT);
        const auto XC     = static_cast<size_t>(WndtgeInternalVariables::XC);
        const auto PO     = static_cast<size_t>(WndtgeInternalVariables::PO);
        const auto WREF   = static_cast<size_t>(WndtgeInternalVariables::WREF);
        const auto OMEGAT = static_cast<size_t>(WndtgeInternalVariables::OMEGAT);
        const auto TWIST  = static_cast<size_t>(WndtgeInternalVariables::TWIST);
        const auto OMEGAG = static_cast<size_t>(WndtgeInternalVariables::OMEGAG);
        const auto XW     = static_cast<size_t>(WndtgeInternalVariables::XW);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[THETA]  = true;
        tag_[XP]     = true;
        tag_[XT]     = true;
        tag_[XC]     = true;
        tag_[PO]     = true;
        tag_[WREF]   = true;
        tag_[OMEGAT] = true;
        tag_[TWIST]  = true;
        tag_[OMEGAG] = true;
        tag_[XW]     = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC = static_cast<size_t>(WndtgeExternalVariables::PELEC);
        const auto PDBR  = static_cast<size_t>(WndtgeExternalVariables::PDBR);
        const auto VWIND = static_cast<size_t>(WndtgeExternalVariables::VWIND);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WndtgeSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WndtgeSignalInputs::pdbr>())
        {
          ws_indices_[PDBR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WndtgeSignalInputs::vwind>())
        {
          ws_indices_[VWIND] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC = static_cast<size_t>(WndtgeExternalVariables::PELEC);
        const auto PDBR  = static_cast<size_t>(WndtgeExternalVariables::PDBR);
        const auto VWIND = static_cast<size_t>(WndtgeExternalVariables::VWIND);

        auto* ws = ws_.getData();

        ws[PELEC] = pelec_set_;
        ws[PDBR]  = pdbr_set_;
        ws[VWIND] = vwind_set_;

        if (auto port = ports_.in.template get<WndtgeSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WndtgeSignalInputs::pdbr>())
        {
          ws[PDBR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WndtgeSignalInputs::vwind>())
        {
          ws[VWIND] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wndtge<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wndtge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto THETA    = static_cast<size_t>(WndtgeInternalVariables::THETA);
        const auto XP       = static_cast<size_t>(WndtgeInternalVariables::XP);
        const auto XT       = static_cast<size_t>(WndtgeInternalVariables::XT);
        const auto XC       = static_cast<size_t>(WndtgeInternalVariables::XC);
        const auto PO       = static_cast<size_t>(WndtgeInternalVariables::PO);
        const auto WREF     = static_cast<size_t>(WndtgeInternalVariables::WREF);
        const auto OMEGAT   = static_cast<size_t>(WndtgeInternalVariables::OMEGAT);
        const auto TWIST    = static_cast<size_t>(WndtgeInternalVariables::TWIST);
        const auto OMEGAG   = static_cast<size_t>(WndtgeInternalVariables::OMEGAG);
        const auto XW       = static_cast<size_t>(WndtgeInternalVariables::XW);
        const auto RATIO    = static_cast<size_t>(WndtgeInternalVariables::RATIO);
        const auto PMECH    = static_cast<size_t>(WndtgeInternalVariables::PMECH);
        const auto THETAREF = static_cast<size_t>(WndtgeInternalVariables::THETAREF);
        const auto PORD     = static_cast<size_t>(WndtgeInternalVariables::PORD);

        const auto PELEC = static_cast<size_t>(WndtgeExternalVariables::PELEC);
        const auto PDBR  = static_cast<size_t>(WndtgeExternalVariables::PDBR);
        const auto VWIND = static_cast<size_t>(WndtgeExternalVariables::VWIND);

        const ScalarT theta    = y[THETA];
        const ScalarT xp       = y[XP];
        const ScalarT xt       = y[XT];
        const ScalarT xc       = y[XC];
        const ScalarT po       = y[PO];
        const ScalarT wref     = y[WREF];
        const ScalarT omegat   = y[OMEGAT];
        const ScalarT twist    = y[TWIST];
        const ScalarT omegag   = y[OMEGAG];
        const ScalarT xw       = y[XW];
        const ScalarT ratio    = y[RATIO];
        const ScalarT pmech    = y[PMECH];
        const ScalarT thetaref = y[THETAREF];
        const ScalarT pord     = y[PORD];

        const ScalarT theta_dot  = yp[THETA];
        const ScalarT xp_dot     = yp[XP];
        const ScalarT xt_dot     = yp[XT];
        const ScalarT xc_dot     = yp[XC];
        const ScalarT po_dot     = yp[PO];
        const ScalarT wref_dot   = yp[WREF];
        const ScalarT omegat_dot = yp[OMEGAT];
        const ScalarT twist_dot  = yp[TWIST];
        const ScalarT omegag_dot = yp[OMEGAG];
        const ScalarT xw_dot     = yp[XW];

        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pdbr  = this->toComponentBase(ws[PDBR]);
        const ScalarT vwind = ws[VWIND];

        const ScalarT ew     = omegag - wref;
        const ScalarT ep     = po - pstl_;
        const ScalarT tmech  = this->toComponentBase(pmech) / omegat;
        const ScalarT tload  = (pelec + pdbr) / omegag;
        const ScalarT tshaft = Ktg_ * twist + Dtg_ * (omegat - omegag);
        const ScalarT accel  = (tmech - two_mass_ * tshaft - (ONE<RealT> - two_mass_) * tload) / (TWO<RealT> * H_);
        const ScalarT porate = ((Kptrq_ * ew + xt) * omegag - po) / Tpc_;

        f[THETA]    = -theta_dot + Math::antiwindup(theta, Math::slew((thetaref - theta) / Tp_, PIRat_), PIMin_, PIMax_);
        f[XP]       = -xp_dot + Math::antiwindup(xp, Kip_ * ew, PIMin_, PIMax_);
        f[XT]       = -xt_dot + Math::antiwindup(po, Kitrq_ * ew, PWmin_, PWmax_);
        f[XC]       = -xc_dot + Math::antiwindup(xc, Kic_ * ep, ZERO<RealT>, PIMax_);
        f[PO]       = -po_dot + Math::antiwindup(po, Math::slew(porate, PWrat_), PWmin_, PWmax_);
        f[WREF]     = -wref_dot + (static_cast<RealT>(0.51) + pelec * (static_cast<RealT>(1.42) - static_cast<RealT>(0.67) * pelec) - wref) / static_cast<RealT>(5.0);
        f[OMEGAT]   = -omegat_dot + accel;
        f[TWIST]    = -twist_dot + Wbase_ * (omegat - omegag);
        f[OMEGAG]   = -omegag_dot + gain_gen_ * (tshaft - tload) + (ONE<RealT> - two_mass_) * accel;
        f[XW]       = -xw_dot + (Math::ramp(ep) - xw) / Tw_;
        f[RATIO]    = -ratio + Kb_ * omegat / vwind;
        f[PMECH]    = -this->toComponentBase(pmech) + rotor_ * vwind * vwind * vwind * powerCoefficient(ratio, theta);
        f[THETAREF] = -thetaref + Math::clamp(xp + Kpp_ * ew, PIMin_, PIMax_) + Math::clamp(xc + Kpc_ * ep, ZERO<RealT>, PIMax_);
        f[PORD]     = -this->toComponentBase(pord) + po - xw;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Wndtge<scalar_type, index_type>::RealT Wndtge<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Wndtge<scalar_type, index_type>::RealT Wndtge<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Wndtge<scalar_type, index_type>::RealT Wndtge<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Evaluate the wind power coefficient
       *
       * @param[in] ratio Tip speed ratio.
       * @param[in] theta Blade pitch angle in degrees.
       * @return Power coefficient.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wndtge<scalar_type, index_type>::powerCoefficient(ScalarT ratio, ScalarT theta) const
      {
        const ScalarT c0 = static_cast<RealT>(-4.1909e-1) + ratio * (static_cast<RealT>(2.1808e-1) + ratio * (static_cast<RealT>(-1.2406e-2) + ratio * (static_cast<RealT>(-1.3365e-4) + ratio * (static_cast<RealT>(1.1524e-5)))));
        const ScalarT c1 = static_cast<RealT>(-6.7606e-2) + ratio * (static_cast<RealT>(6.0405e-2) + ratio * (static_cast<RealT>(-1.3934e-2) + ratio * (static_cast<RealT>(1.0683e-3) + ratio * (static_cast<RealT>(-2.3895e-5)))));
        const ScalarT c2 = static_cast<RealT>(1.5727e-2) + ratio * (static_cast<RealT>(-1.0996e-2) + ratio * (static_cast<RealT>(2.1495e-3) + ratio * (static_cast<RealT>(-1.4855e-4) + ratio * (static_cast<RealT>(2.7937e-6)))));
        const ScalarT c3 = static_cast<RealT>(-8.6018e-4) + ratio * (static_cast<RealT>(5.7051e-4) + ratio * (static_cast<RealT>(-1.0479e-4) + ratio * (static_cast<RealT>(5.9924e-6) + ratio * (static_cast<RealT>(-8.9194e-8)))));
        const ScalarT c4 = static_cast<RealT>(1.4787e-5) + ratio * (static_cast<RealT>(-9.4839e-6) + ratio * (static_cast<RealT>(1.6167e-6) + ratio * (static_cast<RealT>(-7.1535e-8) + ratio * (static_cast<RealT>(4.9686e-10)))));
        return c0 + theta * (c1 + theta * (c2 + theta * (c3 + theta * (c4))));
      }

      /**
       * @brief Invert the smooth clamp on its closed range
       *
       * Used only by initialize(). A value at a limit is inverted a margin inside it.
       *
       * @param[in] value Smooth-clamp output on or between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value within the margin.
       */
      template <typename scalar_type, typename index_type>
      typename Wndtge<scalar_type, index_type>::RealT Wndtge<scalar_type, index_type>::limiterInput(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu     = Math::MU<RealT>;
        const RealT margin = static_cast<RealT>(1.0e-12);
        const RealT above  = std::max(value - lower, margin);
        const RealT below  = std::max(upper - value, margin);
        return value + (std::log(-std::expm1(-mu * above)) - std::log(-std::expm1(-mu * below))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wndtge");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Usize_  = reader.readReal(Params::Usize).value_or(Usize_);
        Spdwl_  = reader.readReal(Params::Spdwl).value_or(Spdwl_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tpc_    = reader.readNonNegative(Params::Tpc).value_or(Tpc_);
        Kpp_    = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_    = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kptrq_  = reader.readNonNegative(Params::Kptrq).value_or(Kptrq_);
        Kitrq_  = reader.readNonNegative(Params::Kitrq).value_or(Kitrq_);
        Kpc_    = reader.readNonNegative(Params::Kpc).value_or(Kpc_);
        Kic_    = reader.readNonNegative(Params::Kic).value_or(Kic_);
        PIMax_  = reader.readReal(Params::PIMax).value_or(PIMax_);
        PIMin_  = reader.readReal(Params::PIMin).value_or(PIMin_);
        PIRat_  = reader.readReal(Params::PIRat).value_or(PIRat_);
        PWmax_  = reader.readReal(Params::PWmax).value_or(PWmax_);
        PWmin_  = reader.readReal(Params::PWmin).value_or(PWmin_);
        PWrat_  = reader.readReal(Params::PWrat).value_or(PWrat_);
        H_      = reader.readReal(Params::H).value_or(H_);
        Nmass_  = reader.readInteger(Params::Nmass).value_or(Nmass_);
        Hg_     = reader.readNonNegative(Params::Hg).value_or(Hg_);
        Ktg_    = reader.readNonNegative(Params::Ktg).value_or(Ktg_);
        Dtg_    = reader.readNonNegative(Params::Dtg).value_or(Dtg_);
        Wbase_  = reader.readReal(Params::Wbase).value_or(Wbase_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Apcflg_ = reader.readInteger(Params::Apcflg).value_or(Apcflg_);
        Tpav_   = reader.readNonNegative(Params::Tpav).value_or(Tpav_);
        Pa_     = reader.readReal(Params::Pa).value_or(Pa_);
        Pbc_    = reader.readReal(Params::Pbc).value_or(Pbc_);
        Pd_     = reader.readReal(Params::Pd).value_or(Pd_);
        Fa_     = reader.readReal(Params::Fa).value_or(Fa_);
        Fb_     = reader.readReal(Params::Fb).value_or(Fb_);
        Fc_     = reader.readReal(Params::Fc).value_or(Fc_);
        Fd_     = reader.readReal(Params::Fd).value_or(Fd_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Kwi_    = reader.readReal(Params::Kwi).value_or(Kwi_);
        dbwi_   = reader.readNonNegative(Params::dbwi).value_or(dbwi_);
        Tlpwi_  = reader.readNonNegative(Params::Tlpwi).value_or(Tlpwi_);
        Twowi_  = reader.readNonNegative(Params::Twowi).value_or(Twowi_);
        urlwi_  = reader.readReal(Params::urlwi).value_or(urlwi_);
        drlwi_  = reader.readReal(Params::drlwi).value_or(drlwi_);
        Pmxwi_  = reader.readReal(Params::Pmxwi).value_or(Pmxwi_);
        Pmnwi_  = reader.readReal(Params::Pmnwi).value_or(Pmnwi_);
        wfflg_  = reader.readInteger(Params::wfflg).value_or(wfflg_);
        Td1_    = reader.readNonNegative(Params::Td1).value_or(Td1_);
        Tpset_  = reader.readNonNegative(Params::Tpset).value_or(Tpset_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[static_cast<size_t>(WndtgeInternalVariables::PORD)]; });
        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(WndtgeInternalVariables::PMECH)]; });
        monitor_->set(Variable::theta, [this]
                      { return y_.getData()[static_cast<size_t>(WndtgeInternalVariables::THETA)]; });
        monitor_->set(Variable::speedt, [this]
                      { return y_.getData()[static_cast<size_t>(WndtgeInternalVariables::OMEGAT)]; });
        monitor_->set(Variable::speedg, [this]
                      { return y_.getData()[static_cast<size_t>(WndtgeInternalVariables::OMEGAG)]; });
        monitor_->set(Variable::wref, [this]
                      { return y_.getData()[static_cast<size_t>(WndtgeInternalVariables::WREF)]; });
        monitor_->set(Variable::twist, [this]
                      { return y_.getData()[static_cast<size_t>(WndtgeInternalVariables::TWIST)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wndtge: Tp, Tpc, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM || Tpc_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_  = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tpc_ = std::max(Tpc_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        if (Nmass_ == 2)
        {
          two_mass_ = ONE<RealT>;
        }
        if (Nmass_ == 2 && Hg_ > ZERO<RealT>)
        {
          gain_gen_ = HALF<RealT> / Hg_;
        }
        rotor_ = static_cast<RealT>(0.00159);
        if (Usize_ > TWO<RealT>)
        {
          rotor_ = static_cast<RealT>(0.00145);
        }
        Kb_ = static_cast<RealT>(56.6);
        if (Usize_ > TWO<RealT>)
        {
          Kb_ = static_cast<RealT>(69.5);
        }
        pstl_ = std::min(std::max(ONE<RealT>, Pmin_), Pmax_);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
