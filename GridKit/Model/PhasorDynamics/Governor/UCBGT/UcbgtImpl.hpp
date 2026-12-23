/**
 * @file UcbgtImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the UCBGT governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCBGT/Ucbgt.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCBGT/UcbgtData.hpp>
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
       * @brief Construct a UCBGT governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ucbgt<scalar_type, index_type>::Ucbgt(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<UcbgtInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ucbgt<scalar_type, index_type>::~Ucbgt()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(UcbgtInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<UcbgtExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<UcbgtSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the UCBGT configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ucbgt<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ucbgt");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check((Rp_ == ZERO<RealT> && Kmwp_ == ZERO<RealT> && Kmwi_ == ZERO<RealT>) || ports_.in.template get<UcbgtSignalInputs::pelec>().connected(), "pelec signal is required when Rp, Kmwp or Kmwi is nonzero");
        checks.check(rfmin_ < ZERO<RealT> && ZERO<RealT> < rfmax_, "rfmin must be negative and rfmax positive");
        checks.check(errmax_ > ZERO<RealT>, "Err must be nonzero");
        checks.check(Kpg_ > ZERO<RealT> && Kpa_ > ZERO<RealT> && Kpt_ > ZERO<RealT>, "Kpg, Kpa and Kpt must be positive");
        checks.check(FMin_ < Fmax_, "FMin must be less than Fmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Fm_ > ZERO<RealT> && Kt_ > ZERO<RealT>, "Fm and Kt must be positive");
        checks.check(Ttn2_ == ZERO<RealT> || Ttd2_ > ZERO<RealT>, "Ttd2 must be positive when Ttn2 is nonzero");
        checks.check(x1_ < x2_ && x2_ < x3_, "x points must be strictly increasing");
        checks.check(curve_on_ == ZERO<RealT> || (Fx1_ > ZERO<RealT> && Fx2_ > ZERO<RealT> && Fx3_ > ZERO<RealT>), "Fx points must be positive");
        checks.check(ports_.out.template get<UcbgtSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<UcbgtSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<UcbgtSignalInputs::speed>("speed");
        check_attached_signal.template operator()<UcbgtSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<UcbgtSignalInputs::pref>("pref");
        check_attached_signal.template operator()<UcbgtSignalInputs::pmwset>("pmwset");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::initialize()
      {
        const auto Z1    = static_cast<size_t>(UcbgtInternalVariables::Z1);
        const auto Z2    = static_cast<size_t>(UcbgtInternalVariables::Z2);
        const auto VALVE = static_cast<size_t>(UcbgtInternalVariables::VALVE);
        const auto XD    = static_cast<size_t>(UcbgtInternalVariables::XD);
        const auto TEX   = static_cast<size_t>(UcbgtInternalVariables::TEX);
        const auto XW    = static_cast<size_t>(UcbgtInternalVariables::XW);
        const auto XE    = static_cast<size_t>(UcbgtInternalVariables::XE);
        const auto XG    = static_cast<size_t>(UcbgtInternalVariables::XG);
        const auto XA    = static_cast<size_t>(UcbgtInternalVariables::XA);
        const auto XT    = static_cast<size_t>(UcbgtInternalVariables::XT);
        const auto XH    = static_cast<size_t>(UcbgtInternalVariables::XH);
        const auto XMW   = static_cast<size_t>(UcbgtInternalVariables::XMW);
        const auto EG    = static_cast<size_t>(UcbgtInternalVariables::EG);
        const auto FV    = static_cast<size_t>(UcbgtInternalVariables::FV);
        const auto PMECH = static_cast<size_t>(UcbgtInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ucbgt: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<UcbgtSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<UcbgtSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Ucbgt: initial values must be finite\n";
          return 1;
        }

        const RealT z1    = this->toComponentBase(pmech);
        const RealT z2    = ZERO<RealT>;
        const RealT heat  = z1 / Kt_ + Wfo_;
        const RealT valve = heat / Fm_;
        const RealT fv    = valve;

        ret = valve >= Vmin_ && valve <= Vmax_ && fv > FMin_ && fv < Fmax_;
        if (!ret)
        {
          Log::error() << "Ucbgt: initial fuel flow is outside the limits\n";
          return 1;
        }

        const RealT xh  = heat / static_cast<RealT>(speedCurve(static_cast<ScalarT>(omega)));
        const RealT tex = xh;
        const RealT xw  = omega;
        RealT       xg  = ZERO<RealT>;
        RealT       xa  = ZERO<RealT>;
        RealT       xt  = ZERO<RealT>;
        if (Kig_ > ZERO<RealT>)
        {
          xg = fv;
        }
        if (Kia_ > ZERO<RealT>)
        {
          xa = fv;
        }
        if (Kit_ > ZERO<RealT>)
        {
          xt = fv;
        }
        const RealT demand = inverseClamp(fv, FMin_, Fmax_);
        const RealT uat    = Math::min(xa + Kpa_ * aset_, xt + Kpt_ * (Tlimit_ - tex));

        ret = demand < uat;
        if (!ret)
        {
          Log::error() << "Ucbgt: acceleration or temperature control is active at initialization\n";
          return 1;
        }

        const RealT eg = (inverseMin(demand, uat, ONE<RealT>) - xg) / Kpg_;

        ret = std::abs(eg) < errmax_;
        if (!ret)
        {
          Log::error() << "Ucbgt: initial speed error is outside the limit\n";
          return 1;
        }

        const RealT xd  = eg;
        const RealT xe  = pelec;
        const RealT xmw = inverseClamp(ZERO<RealT>, freq_system_base_ * rfmin_, freq_system_base_ * rfmax_) / freq_system_base_;

        y[Z1]    = z1;
        y[Z2]    = z2;
        y[VALVE] = valve;
        y[XD]    = xd;
        y[TEX]   = tex;
        y[XW]    = xw;
        y[XE]    = xe;
        y[XG]    = xg;
        y[XA]    = xa;
        y[XT]    = xt;
        y[XH]    = xh;
        y[XMW]   = xmw;
        y[EG]    = eg;
        y[FV]    = fv;

        pref_set_ = this->toSystemBase(inverseError(eg) + Rp_ * xe + Rv_ * fv + omega);
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        pmwset_set_ = this->toSystemBase(xe);
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pmwset>())
        {
          port.writeValue(pmwset_set_);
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
      int Ucbgt<scalar_type, index_type>::tagDifferentiable()
      {
        const auto Z1    = static_cast<size_t>(UcbgtInternalVariables::Z1);
        const auto Z2    = static_cast<size_t>(UcbgtInternalVariables::Z2);
        const auto VALVE = static_cast<size_t>(UcbgtInternalVariables::VALVE);
        const auto XD    = static_cast<size_t>(UcbgtInternalVariables::XD);
        const auto TEX   = static_cast<size_t>(UcbgtInternalVariables::TEX);
        const auto XW    = static_cast<size_t>(UcbgtInternalVariables::XW);
        const auto XE    = static_cast<size_t>(UcbgtInternalVariables::XE);
        const auto XG    = static_cast<size_t>(UcbgtInternalVariables::XG);
        const auto XA    = static_cast<size_t>(UcbgtInternalVariables::XA);
        const auto XT    = static_cast<size_t>(UcbgtInternalVariables::XT);
        const auto XH    = static_cast<size_t>(UcbgtInternalVariables::XH);
        const auto XMW   = static_cast<size_t>(UcbgtInternalVariables::XMW);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[Z1]    = true;
        tag_[Z2]    = true;
        tag_[VALVE] = true;
        tag_[XD]    = true;
        tag_[TEX]   = true;
        tag_[XW]    = true;
        tag_[XE]    = true;
        tag_[XG]    = true;
        tag_[XA]    = true;
        tag_[XT]    = true;
        tag_[XH]    = true;
        tag_[XMW]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA  = static_cast<size_t>(UcbgtExternalVariables::OMEGA);
        const auto PELEC  = static_cast<size_t>(UcbgtExternalVariables::PELEC);
        const auto PREF   = static_cast<size_t>(UcbgtExternalVariables::PREF);
        const auto PMWSET = static_cast<size_t>(UcbgtExternalVariables::PMWSET);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<UcbgtSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pmwset>())
        {
          ws_indices_[PMWSET] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA  = static_cast<size_t>(UcbgtExternalVariables::OMEGA);
        const auto PELEC  = static_cast<size_t>(UcbgtExternalVariables::PELEC);
        const auto PREF   = static_cast<size_t>(UcbgtExternalVariables::PREF);
        const auto PMWSET = static_cast<size_t>(UcbgtExternalVariables::PMWSET);

        auto* ws = ws_.getData();

        ws[OMEGA]  = omega_set_;
        ws[PELEC]  = pelec_set_;
        ws[PREF]   = pref_set_;
        ws[PMWSET] = pmwset_set_;

        if (auto port = ports_.in.template get<UcbgtSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UcbgtSignalInputs::pmwset>())
        {
          ws[PMWSET] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ucbgt<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ucbgt<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto Z1    = static_cast<size_t>(UcbgtInternalVariables::Z1);
        const auto Z2    = static_cast<size_t>(UcbgtInternalVariables::Z2);
        const auto VALVE = static_cast<size_t>(UcbgtInternalVariables::VALVE);
        const auto XD    = static_cast<size_t>(UcbgtInternalVariables::XD);
        const auto TEX   = static_cast<size_t>(UcbgtInternalVariables::TEX);
        const auto XW    = static_cast<size_t>(UcbgtInternalVariables::XW);
        const auto XE    = static_cast<size_t>(UcbgtInternalVariables::XE);
        const auto XG    = static_cast<size_t>(UcbgtInternalVariables::XG);
        const auto XA    = static_cast<size_t>(UcbgtInternalVariables::XA);
        const auto XT    = static_cast<size_t>(UcbgtInternalVariables::XT);
        const auto XH    = static_cast<size_t>(UcbgtInternalVariables::XH);
        const auto XMW   = static_cast<size_t>(UcbgtInternalVariables::XMW);
        const auto EG    = static_cast<size_t>(UcbgtInternalVariables::EG);
        const auto FV    = static_cast<size_t>(UcbgtInternalVariables::FV);
        const auto PMECH = static_cast<size_t>(UcbgtInternalVariables::PMECH);

        const auto OMEGA  = static_cast<size_t>(UcbgtExternalVariables::OMEGA);
        const auto PELEC  = static_cast<size_t>(UcbgtExternalVariables::PELEC);
        const auto PREF   = static_cast<size_t>(UcbgtExternalVariables::PREF);
        const auto PMWSET = static_cast<size_t>(UcbgtExternalVariables::PMWSET);

        const ScalarT z1    = y[Z1];
        const ScalarT z2    = y[Z2];
        const ScalarT valve = y[VALVE];
        const ScalarT xd    = y[XD];
        const ScalarT tex   = y[TEX];
        const ScalarT xw    = y[XW];
        const ScalarT xe    = y[XE];
        const ScalarT xg    = y[XG];
        const ScalarT xa    = y[XA];
        const ScalarT xt    = y[XT];
        const ScalarT xh    = y[XH];
        const ScalarT xmw   = y[XMW];
        const ScalarT eg    = y[EG];
        const ScalarT fv    = y[FV];
        const ScalarT pmech = y[PMECH];

        const ScalarT z1_dot    = yp[Z1];
        const ScalarT z2_dot    = yp[Z2];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT tex_dot   = yp[TEX];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xe_dot    = yp[XE];
        const ScalarT xg_dot    = yp[XG];
        const ScalarT xa_dot    = yp[XA];
        const ScalarT xt_dot    = yp[XT];
        const ScalarT xh_dot    = yp[XH];
        const ScalarT xmw_dot   = yp[XMW];

        const ScalarT omega  = ws[OMEGA];
        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT pref   = this->toComponentBase(ws[PREF]);
        const ScalarT pmwset = this->toComponentBase(ws[PMWSET]);

        const ScalarT umw   = Kmwp_ * (pmwset - xe) + xmw;
        const ScalarT rf    = Math::clamp(freq_system_base_ * umw, freq_system_base_ * rfmin_, freq_system_base_ * rfmax_) / freq_system_base_;
        const ScalarT dg    = Kdg_ / Tdg_ * (eg - xd);
        const ScalarT ug    = xg + Kpg_ * eg + dg;
        const ScalarT accel = (omega - xw) / Ta_;
        const ScalarT ua    = xa + Kpa_ * (aset_ - accel);
        const ScalarT ut    = xt + Kpt_ * (Tlimit_ - tex);
        const ScalarT heat  = Fm_ * valve;
        const ScalarT hn    = heat / speedCurve(omega);
        const ScalarT z2d   = (Kt_ * (heat - Wfo_) - z1 - Ttd1_ * z2) / tden2_;

        f[Z1]    = -z1_dot + z2;
        f[Z2]    = -z2_dot + z2d;
        f[VALVE] = -valve_dot + Math::antiwindup(valve, (fv - valve) / Tv_, Vmin_, Vmax_);
        f[XD]    = -xd_dot + (eg - xd) / Tdg_;
        f[TEX]   = -tex_dot + (Math::leadlag(hn, xh, Tn_, Td_) - tex) / Tthcp_;
        f[XW]    = -xw_dot + accel;
        f[XE]    = -xe_dot + (pelec - xe) / Tp_;
        f[XG]    = -xg_dot + Kig_ / Kpg_ * (fv - dg - xg);
        f[XA]    = -xa_dot + Kia_ / Kpa_ * (fv - xa);
        f[XT]    = -xt_dot + Kit_ / Kpt_ * (fv - xt);
        f[XH]    = -xh_dot + (hn - xh) / Td_;
        f[XMW]   = -xmw_dot + Math::antiwindup(freq_system_base_ * umw, freq_system_base_ * Kmwi_ * (pmwset - xe), freq_system_base_ * rfmin_, freq_system_base_ * rfmax_) / freq_system_base_;
        f[EG]    = -eg + limitError(pref + rf - Rp_ * xe - Rv_ * fv - omega);
        f[FV]    = -fv + Math::clamp(Math::min(ug, Math::min(ua, ut)), FMin_, Fmax_);
        f[PMECH] = -this->toComponentBase(pmech) + z1 + Ttn1_ * z2 + Ttn2_ * z2d;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Ucbgt<scalar_type, index_type>::RealT Ucbgt<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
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
      typename Ucbgt<scalar_type, index_type>::RealT Ucbgt<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Ucbgt<scalar_type, index_type>::RealT Ucbgt<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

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
      typename Ucbgt<scalar_type, index_type>::RealT Ucbgt<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Evaluate the temperature curve of speed
       *
       * Sum of two linear segments, or one when no curve is supplied.
       *
       * @param[in] omega Machine speed deviation.
       * @return Divisor of the fuel flow.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ucbgt<scalar_type, index_type>::speedCurve(ScalarT omega) const
      {
        const ScalarT speed = omega + ONE<RealT>;
        const ScalarT curve = Fx1_ + Math::linseg(speed, x1_, x2_, Fx2_ - Fx1_) + Math::linseg(speed, x2_, x3_, Fx3_ - Fx2_);
        return ONE<RealT> + curve_on_ * (curve - ONE<RealT>);
      }

      /**
       * @brief Apply the deadband and the limit to the speed error
       *
       * Evaluated on the system frequency base.
       *
       * @param[in] error Speed error.
       * @return Limited speed error.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ucbgt<scalar_type, index_type>::limitError(ScalarT error) const
      {
        const RealT band  = freq_system_base_ * dband_;
        const RealT limit = freq_system_base_ * errmax_;
        return Math::clamp(Math::deadband2(freq_system_base_ * error, -band, band), -limit, limit) / freq_system_base_;
      }

      /**
       * @brief Invert the deadband and limit of the speed error
       *
       * Used only by initialize(). A value at rounding maps to the center of the deadband.
       *
       * @param[in] value Limited speed error within the limit.
       * @return Speed error whose limited value equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Ucbgt<scalar_type, index_type>::RealT Ucbgt<scalar_type, index_type>::inverseError(RealT value) const
      {
        const RealT rounding = static_cast<RealT>(1.0e3) * std::numeric_limits<RealT>::epsilon();
        if (std::abs(value) <= rounding)
        {
          return ZERO<RealT>;
        }
        const RealT reach = dband_ + errmax_ + ONE<RealT>;
        return bisect(-reach, reach, [this, value](RealT error)
                      { return static_cast<RealT>(limitError(static_cast<ScalarT>(error))) - value; });
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ucbgt");

        Rp_     = reader.readReal(Params::Rp).value_or(Rp_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Rv_     = reader.readReal(Params::Rv).value_or(Rv_);
        Kmwp_   = reader.readReal(Params::Kmwp).value_or(Kmwp_);
        Kmwi_   = reader.readReal(Params::Kmwi).value_or(Kmwi_);
        rfmax_  = reader.readReal(Params::rfmax).value_or(rfmax_);
        rfmin_  = reader.readReal(Params::rfmin).value_or(rfmin_);
        Dbd_    = reader.readReal(Params::Dbd).value_or(Dbd_);
        Err_    = reader.readReal(Params::Err).value_or(Err_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        aset_   = reader.readReal(Params::aset).value_or(aset_);
        Kpg_    = reader.readReal(Params::Kpg).value_or(Kpg_);
        Kig_    = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Kdg_    = reader.readReal(Params::Kdg).value_or(Kdg_);
        Tdg_    = reader.readNonNegative(Params::Tdg).value_or(Tdg_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_    = reader.readNonNegative(Params::Kia).value_or(Kia_);
        Kpt_    = reader.readReal(Params::Kpt).value_or(Kpt_);
        Kit_    = reader.readNonNegative(Params::Kit).value_or(Kit_);
        Fmax_   = reader.readReal(Params::Fmax).value_or(Fmax_);
        FMin_   = reader.readReal(Params::FMin).value_or(FMin_);
        Tlimit_ = reader.readReal(Params::Tlimit).value_or(Tlimit_);
        Tthcp_  = reader.readNonNegative(Params::Tthcp).value_or(Tthcp_);
        Tn_     = reader.readNonNegative(Params::Tn).value_or(Tn_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Fm_     = reader.readReal(Params::Fm).value_or(Fm_);
        Wfo_    = reader.readReal(Params::Wfo).value_or(Wfo_);
        Kt_     = reader.readReal(Params::Kt).value_or(Kt_);
        Ttn1_   = reader.readReal(Params::Ttn1).value_or(Ttn1_);
        Ttn2_   = reader.readReal(Params::Ttn2).value_or(Ttn2_);
        Ttd1_   = reader.readNonNegative(Params::Ttd1).value_or(Ttd1_);
        Ttd2_   = reader.readNonNegative(Params::Ttd2).value_or(Ttd2_);
        x1_     = reader.readReal(Params::x1).value_or(x1_);
        Fx1_    = reader.readReal(Params::Fx1).value_or(Fx1_);
        x2_     = reader.readReal(Params::x2).value_or(x2_);
        Fx2_    = reader.readReal(Params::Fx2).value_or(Fx2_);
        x3_     = reader.readReal(Params::x3).value_or(x3_);
        Fx3_    = reader.readReal(Params::Fx3).value_or(Fx3_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(UcbgtInternalVariables::PMECH)]; });
        monitor_->set(Variable::fueldemand, [this]
                      { return y_.getData()[static_cast<size_t>(UcbgtInternalVariables::FV)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(UcbgtInternalVariables::VALVE)]; });
        monitor_->set(Variable::temperature, [this]
                      { return y_.getData()[static_cast<size_t>(UcbgtInternalVariables::TEX)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ucbgt: Tp, Ta, Tdg, Tthcp, Td, Tv, and Ttd1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tdg_ < TIME_CONSTANT_MINIMUM || Tthcp_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Ttd1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Ta_    = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tdg_   = std::max(Tdg_, TIME_CONSTANT_MINIMUM);
        Tthcp_ = std::max(Tthcp_, TIME_CONSTANT_MINIMUM);
        Td_    = std::max(Td_, TIME_CONSTANT_MINIMUM);
        Tv_    = std::max(Tv_, TIME_CONSTANT_MINIMUM);
        Ttd1_  = std::max(Ttd1_, TIME_CONSTANT_MINIMUM);

        dband_                    = std::abs(Dbd_);
        errmax_                   = std::abs(Err_);
        tden2_                    = std::max(Ttd2_, TIME_CONSTANT_MINIMUM * Ttd1_);
        const bool curve_supplied = x1_ != ZERO<RealT> || x2_ != ZERO<RealT> || x3_ != ZERO<RealT> || Fx1_ != ZERO<RealT> || Fx2_ != ZERO<RealT> || Fx3_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          x2_ = HALF<RealT>;
          x3_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
