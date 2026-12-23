/**
 * @file WehgovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WEHGOV governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WEHGOV/Wehgov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WEHGOV/WehgovData.hpp>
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
       * @brief Construct a WEHGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wehgov<scalar_type, index_type>::Wehgov(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WehgovInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wehgov<scalar_type, index_type>::~Wehgov()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(WehgovInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WehgovExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WehgovSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WEHGOV configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wehgov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wehgov");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Feedback_ == 0 || Feedback_ == 1, "Feedback must be 0 or 1");
        checks.check(Feedback_ != 0 || RpermPE_ == ZERO<RealT> || ports_.in.template get<WehgovSignalInputs::pelec>().connected(), "pelec signal is required when Feedback is 0 and RpermPE is nonzero");
        checks.check(GTMXCL_ < ZERO<RealT> && ZERO<RealT> < GTMXOP_, "GTMXCL must be negative and GTMXOP positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(Gate1_ < Gate2_ && Gate2_ < Gate3_ && Gate3_ < Gate4_ && Gate4_ < Gate5_, "Gate points must be strictly increasing");
        checks.check(ZERO<RealT> <= FlowG1_ && FlowG1_ <= FlowG2_ && FlowG2_ <= FlowG3_ && FlowG3_ <= FlowG4_ && FlowG4_ <= FlowG5_, "FlowG points must be non-negative and non-decreasing");
        checks.check(Gate1_ <= Gmin_ && Gmax_ <= Gate5_, "Gmin and Gmax must be within the Gate points");
        checks.check(FlowP1_ < FlowP2_ && FlowP2_ < FlowP3_ && FlowP3_ < FlowP4_ && FlowP4_ < FlowP5_ && FlowP5_ < FlowP6_ && FlowP6_ < FlowP7_ && FlowP7_ < FlowP8_ && FlowP8_ < FlowP9_ && FlowP9_ < FlowP10_, "FlowP points must be strictly increasing");
        checks.check(PMECH1_ <= PMECH2_ && PMECH2_ <= PMECH3_ && PMECH3_ <= PMECH4_ && PMECH4_ <= PMECH5_ && PMECH5_ <= PMECH6_ && PMECH6_ <= PMECH7_ && PMECH7_ <= PMECH8_ && PMECH8_ <= PMECH9_ && PMECH9_ <= PMECH10_, "PMECH points must be non-decreasing");
        checks.check(ports_.out.template get<WehgovSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<WehgovSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WehgovSignalInputs::speed>("speed");
        check_attached_signal.template operator()<WehgovSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<WehgovSignalInputs::pref>("pref");
        check_attached_signal.template operator()<WehgovSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::initialize()
      {
        const auto XPV   = static_cast<size_t>(WehgovInternalVariables::XPV);
        const auto V     = static_cast<size_t>(WehgovInternalVariables::V);
        const auto G     = static_cast<size_t>(WehgovInternalVariables::G);
        const auto Q     = static_cast<size_t>(WehgovInternalVariables::Q);
        const auto XD    = static_cast<size_t>(WehgovInternalVariables::XD);
        const auto XI    = static_cast<size_t>(WehgovInternalVariables::XI);
        const auto XE    = static_cast<size_t>(WehgovInternalVariables::XE);
        const auto U     = static_cast<size_t>(WehgovInternalVariables::U);
        const auto QSS   = static_cast<size_t>(WehgovInternalVariables::QSS);
        const auto HEAD  = static_cast<size_t>(WehgovInternalVariables::HEAD);
        const auto PMSS  = static_cast<size_t>(WehgovInternalVariables::PMSS);
        const auto PMECH = static_cast<size_t>(WehgovInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wehgov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<WehgovSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<WehgovSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<WehgovSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(pelec) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Wehgov: initial values must be finite\n";
          return 1;
        }

        const RealT head        = ONE<RealT>;
        auto        power_error = [&](RealT gate)
        {
          const ScalarT flow = gateFlow(static_cast<ScalarT>(gate));
          return static_cast<RealT>(flowPower(flow)) - Dturb_ * omega * gate - this->toComponentBase(pmech);
        };

        ret = power_error(Gmin_) <= ZERO<RealT> && power_error(Gmax_) >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wehgov: no gate position within the limits gives the initial mechanical power\n";
          return 1;
        }

        const RealT g    = bisect(Gmin_, Gmax_, power_error);
        const RealT qss  = static_cast<RealT>(gateFlow(static_cast<ScalarT>(g)));
        const RealT q    = qss;
        const RealT pmss = static_cast<RealT>(flowPower(static_cast<ScalarT>(q)));
        const RealT v    = inverseClamp(ZERO<RealT>, GTMXCL_, GTMXOP_);
        const RealT xpv  = g + Tg_ * v;

        ret = xpv >= Gmin_ - DPV_ && xpv <= Gmax_ + DPV_;
        if (!ret)
        {
          Log::error() << "Wehgov: initial pilot valve position is outside the limits\n";
          return 1;
        }

        const RealT u  = xpv;
        const RealT xi = u;

        ret = xi >= Gmin_ - DICN_ && xi <= Gmax_ + DICN_;
        if (!ret)
        {
          Log::error() << "Wehgov: initial integral controller state is outside the limits\n";
          return 1;
        }

        const RealT xd    = ZERO<RealT>;
        const RealT xe    = pelec;
        const RealT droop = RpermGate_ * (g + output_on_ * (u - g)) + (ONE<RealT> - output_on_) * RpermPE_ * xe;

        y[XPV]  = xpv;
        y[V]    = v;
        y[G]    = g;
        y[Q]    = q;
        y[XD]   = xd;
        y[XI]   = xi;
        y[XE]   = xe;
        y[U]    = u;
        y[QSS]  = qss;
        y[HEAD] = head;
        y[PMSS] = pmss;

        pref_set_ = this->toSystemBase(omega + droop - paux);
        if (auto port = ports_.in.template get<WehgovSignalInputs::pref>())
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
      int Wehgov<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XPV = static_cast<size_t>(WehgovInternalVariables::XPV);
        const auto V   = static_cast<size_t>(WehgovInternalVariables::V);
        const auto G   = static_cast<size_t>(WehgovInternalVariables::G);
        const auto Q   = static_cast<size_t>(WehgovInternalVariables::Q);
        const auto XD  = static_cast<size_t>(WehgovInternalVariables::XD);
        const auto XI  = static_cast<size_t>(WehgovInternalVariables::XI);
        const auto XE  = static_cast<size_t>(WehgovInternalVariables::XE);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XPV] = true;
        tag_[V]   = true;
        tag_[G]   = true;
        tag_[Q]   = true;
        tag_[XD]  = true;
        tag_[XI]  = true;
        tag_[XE]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(WehgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WehgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WehgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WehgovExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WehgovSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WehgovSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WehgovSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WehgovSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(WehgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WehgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WehgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WehgovExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<WehgovSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WehgovSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WehgovSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WehgovSignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wehgov<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wehgov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XPV   = static_cast<size_t>(WehgovInternalVariables::XPV);
        const auto V     = static_cast<size_t>(WehgovInternalVariables::V);
        const auto G     = static_cast<size_t>(WehgovInternalVariables::G);
        const auto Q     = static_cast<size_t>(WehgovInternalVariables::Q);
        const auto XD    = static_cast<size_t>(WehgovInternalVariables::XD);
        const auto XI    = static_cast<size_t>(WehgovInternalVariables::XI);
        const auto XE    = static_cast<size_t>(WehgovInternalVariables::XE);
        const auto U     = static_cast<size_t>(WehgovInternalVariables::U);
        const auto QSS   = static_cast<size_t>(WehgovInternalVariables::QSS);
        const auto HEAD  = static_cast<size_t>(WehgovInternalVariables::HEAD);
        const auto PMSS  = static_cast<size_t>(WehgovInternalVariables::PMSS);
        const auto PMECH = static_cast<size_t>(WehgovInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(WehgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WehgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WehgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WehgovExternalVariables::PAUX);

        const ScalarT xpv   = y[XPV];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT q     = y[Q];
        const ScalarT xd    = y[XD];
        const ScalarT xi    = y[XI];
        const ScalarT xe    = y[XE];
        const ScalarT u     = y[U];
        const ScalarT qss   = y[QSS];
        const ScalarT head  = y[HEAD];
        const ScalarT pmss  = y[PMSS];
        const ScalarT pmech = y[PMECH];

        const ScalarT xpv_dot = yp[XPV];
        const ScalarT v_dot   = yp[V];
        const ScalarT g_dot   = yp[G];
        const ScalarT q_dot   = yp[Q];
        const ScalarT xd_dot  = yp[XD];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xe_dot  = yp[XE];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT droop = RpermGate_ * (g + output_on_ * (u - g)) + (ONE<RealT> - output_on_) * RpermPE_ * xe;
        const ScalarT err   = pref + paux - omega - droop;
        const ScalarT ed    = Math::deadband2(freq_system_base_ * err, -freq_system_base_ * SpeedDeadband_, freq_system_base_ * SpeedDeadband_) / freq_system_base_;

        f[XPV]   = -xpv_dot + Math::antiwindup(xpv, (u - xpv) / Tp_, Gmin_ - DPV_, Gmax_ + DPV_);
        f[V]     = -v_dot + Math::antiwindup(v, ((xpv - g) / Tg_ - v) / Tdv_, GTMXCL_, GTMXOP_);
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, GTMXCL_, GTMXOP_), Gmin_, Gmax_);
        f[Q]     = -q_dot + (ONE<RealT> - head) / Tw_;
        f[XD]    = -xd_dot + (ed - xd) / Td_;
        f[XI]    = -xi_dot + Math::antiwindup(xi, Ki_ * ed, Gmin_ - DICN_, Gmax_ + DICN_);
        f[XE]    = -xe_dot + (pelec - xe) / Tpe_;
        f[U]     = -u + xi + Kp_ * ed + Kd_ / Td_ * (ed - xd);
        f[QSS]   = -qss + gateFlow(g);
        f[HEAD]  = -q * q + head * qss * qss;
        f[PMSS]  = -pmss + flowPower(q);
        f[PMECH] = -this->toComponentBase(pmech) + head * pmss - Dturb_ * omega * g;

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
      typename Wehgov<scalar_type, index_type>::RealT Wehgov<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Wehgov<scalar_type, index_type>::RealT Wehgov<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Evaluate the gate-to-flow curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] gate Gate position.
       * @return Steady-state flow at rated head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wehgov<scalar_type, index_type>::gateFlow(ScalarT gate) const
      {
        return FlowG1_
               + Math::linseg(gate, Gate1_, Gate2_, FlowG2_ - FlowG1_)
               + Math::linseg(gate, Gate2_, Gate3_, FlowG3_ - FlowG2_)
               + Math::linseg(gate, Gate3_, Gate4_, FlowG4_ - FlowG3_)
               + Math::linseg(gate, Gate4_, Gate5_, FlowG5_ - FlowG4_);
      }

      /**
       * @brief Evaluate the flow-to-power curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] flow Turbine flow.
       * @return Steady-state power at rated head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wehgov<scalar_type, index_type>::flowPower(ScalarT flow) const
      {
        return PMECH1_
               + Math::linseg(flow, FlowP1_, FlowP2_, PMECH2_ - PMECH1_)
               + Math::linseg(flow, FlowP2_, FlowP3_, PMECH3_ - PMECH2_)
               + Math::linseg(flow, FlowP3_, FlowP4_, PMECH4_ - PMECH3_)
               + Math::linseg(flow, FlowP4_, FlowP5_, PMECH5_ - PMECH4_)
               + Math::linseg(flow, FlowP5_, FlowP6_, PMECH6_ - PMECH5_)
               + Math::linseg(flow, FlowP6_, FlowP7_, PMECH7_ - PMECH6_)
               + Math::linseg(flow, FlowP7_, FlowP8_, PMECH8_ - PMECH7_)
               + Math::linseg(flow, FlowP8_, FlowP9_, PMECH9_ - PMECH8_)
               + Math::linseg(flow, FlowP9_, FlowP10_, PMECH10_ - PMECH9_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wehgov");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Feedback_      = reader.readInteger(Params::Feedback).value_or(Feedback_);
        RpermGate_     = reader.readReal(Params::RpermGate).value_or(RpermGate_);
        RpermPE_       = reader.readReal(Params::RpermPE).value_or(RpermPE_);
        Tpe_           = reader.readNonNegative(Params::Tpe).value_or(Tpe_);
        Kp_            = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_            = reader.readReal(Params::Ki).value_or(Ki_);
        Kd_            = reader.readReal(Params::Kd).value_or(Kd_);
        Td_            = reader.readNonNegative(Params::Td).value_or(Td_);
        Tp_            = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tdv_           = reader.readNonNegative(Params::Tdv).value_or(Tdv_);
        Tg_            = reader.readNonNegative(Params::Tg).value_or(Tg_);
        GTMXOP_        = reader.readReal(Params::GTMXOP).value_or(GTMXOP_);
        GTMXCL_        = reader.readReal(Params::GTMXCL).value_or(GTMXCL_);
        Gmax_          = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_          = reader.readReal(Params::Gmin).value_or(Gmin_);
        Dturb_         = reader.readReal(Params::Dturb).value_or(Dturb_);
        Tw_            = reader.readNonNegative(Params::Tw).value_or(Tw_);
        SpeedDeadband_ = reader.readNonNegative(Params::SpeedDeadband).value_or(SpeedDeadband_);
        DPV_           = reader.readNonNegative(Params::DPV).value_or(DPV_);
        DICN_          = reader.readNonNegative(Params::DICN).value_or(DICN_);
        Gate1_         = reader.readReal(Params::Gate1).value_or(Gate1_);
        Gate2_         = reader.readReal(Params::Gate2).value_or(Gate2_);
        Gate3_         = reader.readReal(Params::Gate3).value_or(Gate3_);
        Gate4_         = reader.readReal(Params::Gate4).value_or(Gate4_);
        Gate5_         = reader.readReal(Params::Gate5).value_or(Gate5_);
        FlowG1_        = reader.readReal(Params::FlowG1).value_or(FlowG1_);
        FlowG2_        = reader.readReal(Params::FlowG2).value_or(FlowG2_);
        FlowG3_        = reader.readReal(Params::FlowG3).value_or(FlowG3_);
        FlowG4_        = reader.readReal(Params::FlowG4).value_or(FlowG4_);
        FlowG5_        = reader.readReal(Params::FlowG5).value_or(FlowG5_);
        FlowP1_        = reader.readReal(Params::FlowP1).value_or(FlowP1_);
        FlowP2_        = reader.readReal(Params::FlowP2).value_or(FlowP2_);
        FlowP3_        = reader.readReal(Params::FlowP3).value_or(FlowP3_);
        FlowP4_        = reader.readReal(Params::FlowP4).value_or(FlowP4_);
        FlowP5_        = reader.readReal(Params::FlowP5).value_or(FlowP5_);
        FlowP6_        = reader.readReal(Params::FlowP6).value_or(FlowP6_);
        FlowP7_        = reader.readReal(Params::FlowP7).value_or(FlowP7_);
        FlowP8_        = reader.readReal(Params::FlowP8).value_or(FlowP8_);
        FlowP9_        = reader.readReal(Params::FlowP9).value_or(FlowP9_);
        FlowP10_       = reader.readReal(Params::FlowP10).value_or(FlowP10_);
        PMECH1_        = reader.readReal(Params::PMECH1).value_or(PMECH1_);
        PMECH2_        = reader.readReal(Params::PMECH2).value_or(PMECH2_);
        PMECH3_        = reader.readReal(Params::PMECH3).value_or(PMECH3_);
        PMECH4_        = reader.readReal(Params::PMECH4).value_or(PMECH4_);
        PMECH5_        = reader.readReal(Params::PMECH5).value_or(PMECH5_);
        PMECH6_        = reader.readReal(Params::PMECH6).value_or(PMECH6_);
        PMECH7_        = reader.readReal(Params::PMECH7).value_or(PMECH7_);
        PMECH8_        = reader.readReal(Params::PMECH8).value_or(PMECH8_);
        PMECH9_        = reader.readReal(Params::PMECH9).value_or(PMECH9_);
        PMECH10_       = reader.readReal(Params::PMECH10).value_or(PMECH10_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(WehgovInternalVariables::PMECH)]; });
        monitor_->set(Variable::governoroutput, [this]
                      { return y_.getData()[static_cast<size_t>(WehgovInternalVariables::U)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(WehgovInternalVariables::G)]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[static_cast<size_t>(WehgovInternalVariables::Q)]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[static_cast<size_t>(WehgovInternalVariables::HEAD)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wehgov: Tpe, Td, Tp, Tdv, Tg, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tpe_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tdv_ < TIME_CONSTANT_MINIMUM || Tg_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tpe_ = std::max(Tpe_, TIME_CONSTANT_MINIMUM);
        Td_  = std::max(Td_, TIME_CONSTANT_MINIMUM);
        Tp_  = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tdv_ = std::max(Tdv_, TIME_CONSTANT_MINIMUM);
        Tg_  = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        if (Feedback_ == 1)
        {
          output_on_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
