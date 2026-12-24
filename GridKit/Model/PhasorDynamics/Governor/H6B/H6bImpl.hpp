/**
 * @file H6bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the H6B governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6B/H6b.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6B/H6bData.hpp>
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
       * @brief Construct a H6B governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      H6b<scalar_type, index_type>::H6b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<H6bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      H6b<scalar_type, index_type>::~H6b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(H6bInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<H6bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<H6bSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the H6B configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks H6b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("H6b");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Fd_ == 0 || Fd_ == 1, "Fd must be 0 or 1");
        checks.check(freq_on_ == ZERO<RealT> || ports_.in.template get<H6bSignalInputs::freq>().connected(), "freq signal is required when Tsp is negative");
        checks.check(Re_ == ZERO<RealT> || ports_.in.template get<H6bSignalInputs::pelec>().connected(), "pelec signal is required when Re is nonzero");
        checks.check(Ttp_ == ZERO<RealT>, "the transient boost is not modeled; Ttp must be zero");
        checks.check(Gatebl_ == ZERO<RealT>, "gate backlash is not modeled; Gatebl must be zero");
        checks.check(Ki_ > ZERO<RealT> && Kg_ > ZERO<RealT>, "Ki and Kg must be positive");
        checks.check(ONE<RealT> + error_on_ * Rg_ * (Kp_ - Kd_ / Td_) > ZERO<RealT>, "the gate command loop must have positive net gain when Fd is 1");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(Velm_ > ZERO<RealT>, "Velm must be positive");
        checks.check(Hdam_ > ZERO<RealT>, "Hdam must be positive");
        checks.check(ZERO<RealT> <= Pnl_ && Pnl_ < ONE<RealT>, "Pnl must be at least zero and below one");
        checks.check(Gv0_ < Gv1_ && Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_ && Gv6_ < Gv7_ && Gv7_ < Gv8_ && Gv8_ < Gv9_, "Gv points must be strictly increasing");
        checks.check(ZERO<RealT> <= Agv0_ && Agv0_ <= Agv1_ && Agv1_ <= Agv2_ && Agv2_ <= Agv3_ && Agv3_ <= Agv4_ && Agv4_ <= Agv5_ && Agv5_ <= Agv6_ && Agv6_ <= Agv7_ && Agv7_ <= Agv8_ && Agv8_ <= Agv9_, "Agv points must be non-negative and non-decreasing");
        checks.check(ZERO<RealT> < Bgv0_ && Bgv0_ <= Bgv1_ && Bgv1_ <= Bgv2_ && Bgv2_ <= Bgv3_ && Bgv3_ <= Bgv4_ && Bgv4_ <= Bgv5_ && Bgv5_ <= Bgv6_ && Bgv6_ <= Bgv7_ && Bgv7_ <= Bgv8_ && Bgv8_ <= Bgv9_, "Bgv points must be positive and non-decreasing");
        checks.check(ports_.out.template get<H6bSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<H6bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<H6bSignalInputs::speed>("speed");
        check_attached_signal.template operator()<H6bSignalInputs::freq>("freq");
        check_attached_signal.template operator()<H6bSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<H6bSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::initialize()
      {
        const auto XE    = static_cast<size_t>(H6bInternalVariables::XE);
        const auto XW    = static_cast<size_t>(H6bInternalVariables::XW);
        const auto XI    = static_cast<size_t>(H6bInternalVariables::XI);
        const auto XD    = static_cast<size_t>(H6bInternalVariables::XD);
        const auto V     = static_cast<size_t>(H6bInternalVariables::V);
        const auto G     = static_cast<size_t>(H6bInternalVariables::G);
        const auto XC    = static_cast<size_t>(H6bInternalVariables::XC);
        const auto AB    = static_cast<size_t>(H6bInternalVariables::AB);
        const auto Q     = static_cast<size_t>(H6bInternalVariables::Q);
        const auto XF    = static_cast<size_t>(H6bInternalVariables::XF);
        const auto UPI   = static_cast<size_t>(H6bInternalVariables::UPI);
        const auto GC    = static_cast<size_t>(H6bInternalVariables::GC);
        const auto BC    = static_cast<size_t>(H6bInternalVariables::BC);
        const auto AF    = static_cast<size_t>(H6bInternalVariables::AF);
        const auto HEAD  = static_cast<size_t>(H6bInternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(H6bInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "H6b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<H6bSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<H6bSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<H6bSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT freq  = static_cast<RealT>(freq_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(freq) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "H6b: initial values must be finite\n";
          return 1;
        }

        const RealT head = Hdam_;
        auto        area = [this](RealT gate)
        {
          return static_cast<RealT>(gateArea(static_cast<ScalarT>(gate))) * static_cast<RealT>(bladeFactor(static_cast<ScalarT>(gate)));
        };
        auto power_error = [&](RealT gate)
        {
          return Hdam_ * std::sqrt(Hdam_) * area(gate) - Dturb_ * omega * gate - Pnl_ - (ONE<RealT> - Pnl_) * this->toComponentBase(pmech);
        };

        ret = power_error(Gmin_) <= ZERO<RealT> && power_error(Gmax_) >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "H6b: no gate position within the limits gives the initial mechanical power\n";
          return 1;
        }

        const RealT g  = bisect(Gmin_, Gmax_, power_error);
        const RealT v  = ZERO<RealT>;
        const RealT xf = ZERO<RealT>;
        const RealT gc = g;
        const RealT xc = g;
        const RealT bc = static_cast<RealT>(bladeFactor(static_cast<ScalarT>(g)));
        const RealT ab = bc;
        const RealT af = area(g);
        const RealT q  = std::sqrt(Hdam_) * af;

        ret = gc > Gmin_ && gc < Gmax_;
        if (!ret)
        {
          Log::error() << "H6b: initial gate command is outside the limits\n";
          return 1;
        }

        const RealT upi = inverseClamp(gc, Gmin_, Gmax_);

        ret = upi > Gmin_ && upi < Gmax_;
        if (!ret)
        {
          Log::error() << "H6b: initial controller output is outside the limits\n";
          return 1;
        }

        const RealT xe = pelec;
        const RealT xw = omega + freq_on_ * (freq - ONE<RealT> - omega);
        const RealT ew = Re_ * xe + Rg_ * gc;
        const RealT xd = (ONE<RealT> - error_on_) * xw;
        const RealT xi = inverseClamp(upi, Gmin_, Gmax_) - (ONE<RealT> - error_on_) * Kp_ * ew;
        pref_          = xw + ew;

        y[XE]   = xe;
        y[XW]   = xw;
        y[XI]   = xi;
        y[XD]   = xd;
        y[V]    = v;
        y[G]    = g;
        y[XC]   = xc;
        y[AB]   = ab;
        y[Q]    = q;
        y[XF]   = xf;
        y[UPI]  = upi;
        y[GC]   = gc;
        y[BC]   = bc;
        y[AF]   = af;
        y[HEAD] = head;

        pref_set_ = this->toSystemBase(pref_);
        if (auto port = ports_.in.template get<H6bSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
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
      int H6b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XE = static_cast<size_t>(H6bInternalVariables::XE);
        const auto XW = static_cast<size_t>(H6bInternalVariables::XW);
        const auto XI = static_cast<size_t>(H6bInternalVariables::XI);
        const auto XD = static_cast<size_t>(H6bInternalVariables::XD);
        const auto V  = static_cast<size_t>(H6bInternalVariables::V);
        const auto G  = static_cast<size_t>(H6bInternalVariables::G);
        const auto XC = static_cast<size_t>(H6bInternalVariables::XC);
        const auto AB = static_cast<size_t>(H6bInternalVariables::AB);
        const auto Q  = static_cast<size_t>(H6bInternalVariables::Q);
        const auto XF = static_cast<size_t>(H6bInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE] = true;
        tag_[XW] = true;
        tag_[XI] = true;
        tag_[XD] = true;
        tag_[V]  = true;
        tag_[G]  = true;
        tag_[XC] = true;
        tag_[AB] = true;
        tag_[Q]  = true;
        tag_[XF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(H6bExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(H6bExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(H6bExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(H6bExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<H6bSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<H6bSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<H6bSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<H6bSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int H6b<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(H6bExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(H6bExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(H6bExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(H6bExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[FREQ]  = freq_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;

        if (auto port = ports_.in.template get<H6bSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<H6bSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<H6bSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<H6bSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* H6b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int H6b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XE    = static_cast<size_t>(H6bInternalVariables::XE);
        const auto XW    = static_cast<size_t>(H6bInternalVariables::XW);
        const auto XI    = static_cast<size_t>(H6bInternalVariables::XI);
        const auto XD    = static_cast<size_t>(H6bInternalVariables::XD);
        const auto V     = static_cast<size_t>(H6bInternalVariables::V);
        const auto G     = static_cast<size_t>(H6bInternalVariables::G);
        const auto XC    = static_cast<size_t>(H6bInternalVariables::XC);
        const auto AB    = static_cast<size_t>(H6bInternalVariables::AB);
        const auto Q     = static_cast<size_t>(H6bInternalVariables::Q);
        const auto XF    = static_cast<size_t>(H6bInternalVariables::XF);
        const auto UPI   = static_cast<size_t>(H6bInternalVariables::UPI);
        const auto GC    = static_cast<size_t>(H6bInternalVariables::GC);
        const auto BC    = static_cast<size_t>(H6bInternalVariables::BC);
        const auto AF    = static_cast<size_t>(H6bInternalVariables::AF);
        const auto HEAD  = static_cast<size_t>(H6bInternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(H6bInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(H6bExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(H6bExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(H6bExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(H6bExternalVariables::PREF);

        const ScalarT xe    = y[XE];
        const ScalarT xw    = y[XW];
        const ScalarT xi    = y[XI];
        const ScalarT xd    = y[XD];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT xc    = y[XC];
        const ScalarT ab    = y[AB];
        const ScalarT q     = y[Q];
        const ScalarT xf    = y[XF];
        const ScalarT upi   = y[UPI];
        const ScalarT gc    = y[GC];
        const ScalarT bc    = y[BC];
        const ScalarT af    = y[AF];
        const ScalarT head  = y[HEAD];
        const ScalarT pmech = y[PMECH];

        const ScalarT xe_dot = yp[XE];
        const ScalarT xw_dot = yp[XW];
        const ScalarT xi_dot = yp[XI];
        const ScalarT xd_dot = yp[XD];
        const ScalarT v_dot  = yp[V];
        const ScalarT g_dot  = yp[G];
        const ScalarT xc_dot = yp[XC];
        const ScalarT ab_dot = yp[AB];
        const ScalarT q_dot  = yp[Q];
        const ScalarT xf_dot = yp[XF];

        const ScalarT omega = ws[OMEGA];
        const ScalarT freq  = ws[FREQ];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);

        const ScalarT ew  = pref - xw;
        const ScalarT err = ew - Re_ * xe - Rg_ * gc;
        const ScalarT ep  = ew + error_on_ * (err - ew);
        const ScalarT ed  = xw + error_on_ * (err - xw);
        const ScalarT ui  = Kp_ * ep + xi;

        f[XE]    = -xe_dot + (pelec - xe) / Tpe_;
        f[XW]    = -xw_dot + (omega + freq_on_ * (freq - ONE<RealT> - omega) - xw) / Tsp_;
        f[XI]    = -xi_dot + Math::antiwindup(ui, Ki_ * err, Gmin_, Gmax_);
        f[XD]    = -xd_dot + (ed - xd) / Td_;
        f[V]     = -v_dot + Math::antiwindup(v, (Kg_ * (gc - g) - v) / Tg_, -Velm_, Velm_);
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, -Velm_, Velm_), Gmin_, Gmax_);
        f[XC]    = -xc_dot + strokeDeadband(gc - xc, Dbbld_) / Tbf_;
        f[AB]    = -ab_dot + strokeDeadband(bc - ab, Blbld_) / Tbs_;
        f[Q]     = -q_dot + (Hdam_ - head) / Tw_;
        f[XF]    = -xf_dot + Math::clamp((Kfp_ * (pref - pref_) - xf) / Tff_, -Vtp_, Vtp_);
        f[UPI]   = -upi + Math::clamp(ui, Gmin_, Gmax_);
        f[GC]    = -gc + Math::clamp(upi - Kd_ / Td_ * (ed - xd) + xf, Gmin_, Gmax_);
        f[BC]    = -bc + bladeFactor(xc);
        f[AF]    = -af + gateArea(g) * ab;
        f[HEAD]  = -q * q + head * af * af;
        f[PMECH] = -this->toComponentBase(pmech) + (head * q - Dturb_ * omega * g - Pnl_ - Deff_ * (bc - ab) * (bc - ab)) / (ONE<RealT> - Pnl_);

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
      typename H6b<scalar_type, index_type>::RealT H6b<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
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
      typename H6b<scalar_type, index_type>::RealT H6b<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Apply the blade servo deadband in percent of stroke
       *
       * @param[in] error Stroke error.
       * @param[in] width Deadband half-width.
       * @return Offset deadband output.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type H6b<scalar_type, index_type>::strokeDeadband(ScalarT error, RealT width)
      {
        const RealT percent = static_cast<RealT>(100.0);
        return Math::deadband2(percent * error, -percent * width, percent * width) / percent;
      }

      /**
       * @brief Evaluate the gate flow area curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] gate Gate position.
       * @return Gate flow area on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type H6b<scalar_type, index_type>::gateArea(ScalarT gate) const
      {
        return Agv0_
               + Math::linseg(gate, Gv0_, Gv1_, Agv1_ - Agv0_)
               + Math::linseg(gate, Gv1_, Gv2_, Agv2_ - Agv1_)
               + Math::linseg(gate, Gv2_, Gv3_, Agv3_ - Agv2_)
               + Math::linseg(gate, Gv3_, Gv4_, Agv4_ - Agv3_)
               + Math::linseg(gate, Gv4_, Gv5_, Agv5_ - Agv4_)
               + Math::linseg(gate, Gv5_, Gv6_, Agv6_ - Agv5_)
               + Math::linseg(gate, Gv6_, Gv7_, Agv7_ - Agv6_)
               + Math::linseg(gate, Gv7_, Gv8_, Agv8_ - Agv7_)
               + Math::linseg(gate, Gv8_, Gv9_, Agv9_ - Agv8_);
      }

      /**
       * @brief Evaluate the blade cam curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] gate Gate position.
       * @return Blade flow factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type H6b<scalar_type, index_type>::bladeFactor(ScalarT gate) const
      {
        return Bgv0_
               + Math::linseg(gate, Gv0_, Gv1_, Bgv1_ - Bgv0_)
               + Math::linseg(gate, Gv1_, Gv2_, Bgv2_ - Bgv1_)
               + Math::linseg(gate, Gv2_, Gv3_, Bgv3_ - Bgv2_)
               + Math::linseg(gate, Gv3_, Gv4_, Bgv4_ - Bgv3_)
               + Math::linseg(gate, Gv4_, Gv5_, Bgv5_ - Bgv4_)
               + Math::linseg(gate, Gv5_, Gv6_, Bgv6_ - Bgv5_)
               + Math::linseg(gate, Gv6_, Gv7_, Bgv7_ - Bgv6_)
               + Math::linseg(gate, Gv7_, Gv8_, Bgv8_ - Bgv7_)
               + Math::linseg(gate, Gv8_, Gv9_, Bgv9_ - Bgv8_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void H6b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "H6b");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Fd_     = reader.readInteger(Params::Fd).value_or(Fd_);
        Tsp_    = reader.readReal(Params::Tsp).value_or(Tsp_);
        Tpe_    = reader.readNonNegative(Params::Tpe).value_or(Tpe_);
        Re_     = reader.readReal(Params::Re).value_or(Re_);
        Rg_     = reader.readReal(Params::Rg).value_or(Rg_);
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_     = reader.readReal(Params::Ki).value_or(Ki_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        Ttp_    = reader.readReal(Params::Ttp).value_or(Ttp_);
        Kfp_    = reader.readReal(Params::Kfp).value_or(Kfp_);
        Tff_    = reader.readNonNegative(Params::Tff).value_or(Tff_);
        Vtp_    = reader.readNonNegative(Params::Vtp).value_or(Vtp_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        Kg_     = reader.readReal(Params::Kg).value_or(Kg_);
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Velm_   = reader.readReal(Params::Velm).value_or(Velm_);
        Gatebl_ = reader.readReal(Params::Gatebl).value_or(Gatebl_);
        Dturb_  = reader.readReal(Params::Dturb).value_or(Dturb_);
        Dbbld_  = reader.readNonNegative(Params::Dbbld).value_or(Dbbld_);
        Tbf_    = reader.readNonNegative(Params::Tbf).value_or(Tbf_);
        Blbld_  = reader.readNonNegative(Params::Blbld).value_or(Blbld_);
        Tbs_    = reader.readNonNegative(Params::Tbs).value_or(Tbs_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Hdam_   = reader.readReal(Params::Hdam).value_or(Hdam_);
        Deff_   = reader.readReal(Params::Deff).value_or(Deff_);
        Pnl_    = reader.readReal(Params::Pnl).value_or(Pnl_);
        Gv0_    = reader.readReal(Params::Gv0).value_or(Gv0_);
        Gv1_    = reader.readReal(Params::Gv1).value_or(Gv1_);
        Gv2_    = reader.readReal(Params::Gv2).value_or(Gv2_);
        Gv3_    = reader.readReal(Params::Gv3).value_or(Gv3_);
        Gv4_    = reader.readReal(Params::Gv4).value_or(Gv4_);
        Gv5_    = reader.readReal(Params::Gv5).value_or(Gv5_);
        Gv6_    = reader.readReal(Params::Gv6).value_or(Gv6_);
        Gv7_    = reader.readReal(Params::Gv7).value_or(Gv7_);
        Gv8_    = reader.readReal(Params::Gv8).value_or(Gv8_);
        Gv9_    = reader.readReal(Params::Gv9).value_or(Gv9_);
        Agv0_   = reader.readReal(Params::Agv0).value_or(Agv0_);
        Agv1_   = reader.readReal(Params::Agv1).value_or(Agv1_);
        Agv2_   = reader.readReal(Params::Agv2).value_or(Agv2_);
        Agv3_   = reader.readReal(Params::Agv3).value_or(Agv3_);
        Agv4_   = reader.readReal(Params::Agv4).value_or(Agv4_);
        Agv5_   = reader.readReal(Params::Agv5).value_or(Agv5_);
        Agv6_   = reader.readReal(Params::Agv6).value_or(Agv6_);
        Agv7_   = reader.readReal(Params::Agv7).value_or(Agv7_);
        Agv8_   = reader.readReal(Params::Agv8).value_or(Agv8_);
        Agv9_   = reader.readReal(Params::Agv9).value_or(Agv9_);
        Bgv0_   = reader.readReal(Params::Bgv0).value_or(Bgv0_);
        Bgv1_   = reader.readReal(Params::Bgv1).value_or(Bgv1_);
        Bgv2_   = reader.readReal(Params::Bgv2).value_or(Bgv2_);
        Bgv3_   = reader.readReal(Params::Bgv3).value_or(Bgv3_);
        Bgv4_   = reader.readReal(Params::Bgv4).value_or(Bgv4_);
        Bgv5_   = reader.readReal(Params::Bgv5).value_or(Bgv5_);
        Bgv6_   = reader.readReal(Params::Bgv6).value_or(Bgv6_);
        Bgv7_   = reader.readReal(Params::Bgv7).value_or(Bgv7_);
        Bgv8_   = reader.readReal(Params::Bgv8).value_or(Bgv8_);
        Bgv9_   = reader.readReal(Params::Bgv9).value_or(Bgv9_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void H6b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(H6bInternalVariables::PMECH)]; });
        monitor_->set(Variable::gatecommand, [this]
                      { return y_.getData()[static_cast<size_t>(H6bInternalVariables::GC)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(H6bInternalVariables::G)]; });
        monitor_->set(Variable::blade, [this]
                      { return y_.getData()[static_cast<size_t>(H6bInternalVariables::AB)]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[static_cast<size_t>(H6bInternalVariables::Q)]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[static_cast<size_t>(H6bInternalVariables::HEAD)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void H6b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "H6b: Tpe, Td, Tff, Tg, Tbf, Tbs, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void H6b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tpe_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || Tff_ < TIME_CONSTANT_MINIMUM || Tg_ < TIME_CONSTANT_MINIMUM || Tbf_ < TIME_CONSTANT_MINIMUM || Tbs_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tpe_ = std::max(Tpe_, TIME_CONSTANT_MINIMUM);
        Td_  = std::max(Td_, TIME_CONSTANT_MINIMUM);
        Tff_ = std::max(Tff_, TIME_CONSTANT_MINIMUM);
        Tg_  = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tbf_ = std::max(Tbf_, TIME_CONSTANT_MINIMUM);
        Tbs_ = std::max(Tbs_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        if (Tsp_ < ZERO<RealT>)
        {
          freq_on_ = ONE<RealT>;
        }
        Tsp_ = std::max(std::abs(Tsp_), TIME_CONSTANT_MINIMUM);
        if (Fd_ == 1)
        {
          error_on_ = ONE<RealT>;
        }
        const bool gate_supplied = Gv0_ != ZERO<RealT> || Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Gv6_ != ZERO<RealT> || Gv7_ != ZERO<RealT> || Gv8_ != ZERO<RealT> || Gv9_ != ZERO<RealT> || Agv0_ != ZERO<RealT> || Agv1_ != ZERO<RealT> || Agv2_ != ZERO<RealT> || Agv3_ != ZERO<RealT> || Agv4_ != ZERO<RealT> || Agv5_ != ZERO<RealT> || Agv6_ != ZERO<RealT> || Agv7_ != ZERO<RealT> || Agv8_ != ZERO<RealT> || Agv9_ != ZERO<RealT>;
        if (!gate_supplied)
        {
          Gv0_  = static_cast<RealT>(0.0) / static_cast<RealT>(9.0);
          Agv0_ = static_cast<RealT>(0.0) / static_cast<RealT>(9.0);
          Gv1_  = static_cast<RealT>(1.0) / static_cast<RealT>(9.0);
          Agv1_ = static_cast<RealT>(1.0) / static_cast<RealT>(9.0);
          Gv2_  = static_cast<RealT>(2.0) / static_cast<RealT>(9.0);
          Agv2_ = static_cast<RealT>(2.0) / static_cast<RealT>(9.0);
          Gv3_  = static_cast<RealT>(3.0) / static_cast<RealT>(9.0);
          Agv3_ = static_cast<RealT>(3.0) / static_cast<RealT>(9.0);
          Gv4_  = static_cast<RealT>(4.0) / static_cast<RealT>(9.0);
          Agv4_ = static_cast<RealT>(4.0) / static_cast<RealT>(9.0);
          Gv5_  = static_cast<RealT>(5.0) / static_cast<RealT>(9.0);
          Agv5_ = static_cast<RealT>(5.0) / static_cast<RealT>(9.0);
          Gv6_  = static_cast<RealT>(6.0) / static_cast<RealT>(9.0);
          Agv6_ = static_cast<RealT>(6.0) / static_cast<RealT>(9.0);
          Gv7_  = static_cast<RealT>(7.0) / static_cast<RealT>(9.0);
          Agv7_ = static_cast<RealT>(7.0) / static_cast<RealT>(9.0);
          Gv8_  = static_cast<RealT>(8.0) / static_cast<RealT>(9.0);
          Agv8_ = static_cast<RealT>(8.0) / static_cast<RealT>(9.0);
          Gv9_  = static_cast<RealT>(9.0) / static_cast<RealT>(9.0);
          Agv9_ = static_cast<RealT>(9.0) / static_cast<RealT>(9.0);
        }
        const bool blade_supplied = Bgv0_ != ZERO<RealT> || Bgv1_ != ZERO<RealT> || Bgv2_ != ZERO<RealT> || Bgv3_ != ZERO<RealT> || Bgv4_ != ZERO<RealT> || Bgv5_ != ZERO<RealT> || Bgv6_ != ZERO<RealT> || Bgv7_ != ZERO<RealT> || Bgv8_ != ZERO<RealT> || Bgv9_ != ZERO<RealT>;
        if (!blade_supplied)
        {
          Bgv0_ = ONE<RealT>;
          Bgv1_ = ONE<RealT>;
          Bgv2_ = ONE<RealT>;
          Bgv3_ = ONE<RealT>;
          Bgv4_ = ONE<RealT>;
          Bgv5_ = ONE<RealT>;
          Bgv6_ = ONE<RealT>;
          Bgv7_ = ONE<RealT>;
          Bgv8_ = ONE<RealT>;
          Bgv9_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
