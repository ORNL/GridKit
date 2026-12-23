/**
 * @file GastgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GASTGE governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTGE/Gastge.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTGE/GastgeData.hpp>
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
       * @brief Construct a GASTGE governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Gastge<scalar_type, index_type>::Gastge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<GastgeInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Gastge<scalar_type, index_type>::~Gastge()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(GastgeInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<GastgeExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<GastgeSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the GASTGE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gastge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gastge");

        checks.check(va_component_base_ > ZERO<RealT>, "MWCap must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(B_ > ZERO<RealT>, "B must be positive");
        checks.check(Rmax_ > ZERO<RealT> && Ltrat_ > ZERO<RealT>, "Rmax and Ltrat must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be nondecreasing");
        checks.check(curve_on_ == ZERO<RealT> || Pgv1_ < Pgv6_, "Pgv6 must exceed Pgv1");
        checks.check(Err_ == ZERO<RealT>, "deadband hysteresis Err is not supported");
        checks.check(db2pu_ == ZERO<RealT>, "backlash db2pu is not supported");
        checks.check(ports_.out.template get<GastgeSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<GastgeSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<GastgeSignalInputs::speed>("speed");
        check_attached_signal.template operator()<GastgeSignalInputs::pref>("pref");
        check_attached_signal.template operator()<GastgeSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::initialize()
      {
        const auto XLL   = static_cast<size_t>(GastgeInternalVariables::XLL);
        const auto VALVE = static_cast<size_t>(GastgeInternalVariables::VALVE);
        const auto XT    = static_cast<size_t>(GastgeInternalVariables::XT);
        const auto TEX   = static_cast<size_t>(GastgeInternalVariables::TEX);
        const auto VAVG  = static_cast<size_t>(GastgeInternalVariables::VAVG);
        const auto PMECH = static_cast<size_t>(GastgeInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Gastge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<GastgeSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<GastgeSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Gastge: initial values must be finite\n";
          return 1;
        }

        const RealT pgv = this->toComponentBase(pmech) + Dturb_ * omega;

        ret = curve_on_ == ZERO<RealT> || (pgv >= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv1_))) && pgv <= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv6_))));
        if (!ret)
        {
          Log::error() << "Gastge: initial turbine power is outside the gain curve\n";
          return 1;
        }

        const RealT xt    = solveGate(pgv);
        const RealT tex   = xt;
        const RealT valve = xt + Fidle_;

        ret = valve >= Vmin_ && valve <= Vmax_;
        if (!ret)
        {
          Log::error() << "Gastge: initial valve position is outside the limits\n";
          return 1;
        }

        const RealT vavg  = valve;
        const RealT rlim  = Rmax_ + (Ltrat_ - Rmax_) * Math::above(ZERO<RealT>, Linc_);
        const RealT vlv   = valve + T1_ * inverseMin(ZERO<RealT>, rlim, ONE<RealT>);
        const RealT vtemp = Fidle_ + Lmax_ - Kt_ * (tex - Lmax_);

        ret = vlv < vtemp;
        if (!ret)
        {
          Log::error() << "Gastge: temperature load limit is active at initialization\n";
          return 1;
        }

        const RealT xll = inverseMin(vlv, vtemp, ONE<RealT>) / Ka_;
        const RealT wdb = Math::deadband1(freq_system_base_ * omega, -freq_system_base_ * db1pu_, freq_system_base_ * db1pu_) / freq_system_base_;

        y[XLL]   = xll;
        y[VALVE] = valve;
        y[XT]    = xt;
        y[TEX]   = tex;
        y[VAVG]  = vavg;

        pref_set_ = this->toSystemBase(xll + wdb / R_ - paux);
        if (auto port = ports_.in.template get<GastgeSignalInputs::pref>())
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
      int Gastge<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XLL   = static_cast<size_t>(GastgeInternalVariables::XLL);
        const auto VALVE = static_cast<size_t>(GastgeInternalVariables::VALVE);
        const auto XT    = static_cast<size_t>(GastgeInternalVariables::XT);
        const auto TEX   = static_cast<size_t>(GastgeInternalVariables::TEX);
        const auto VAVG  = static_cast<size_t>(GastgeInternalVariables::VAVG);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XLL]   = true;
        tag_[VALVE] = true;
        tag_[XT]    = true;
        tag_[TEX]   = true;
        tag_[VAVG]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(GastgeExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastgeExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(GastgeExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<GastgeSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<GastgeSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<GastgeSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(GastgeExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastgeExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(GastgeExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<GastgeSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<GastgeSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<GastgeSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Gastge<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Gastge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XLL   = static_cast<size_t>(GastgeInternalVariables::XLL);
        const auto VALVE = static_cast<size_t>(GastgeInternalVariables::VALVE);
        const auto XT    = static_cast<size_t>(GastgeInternalVariables::XT);
        const auto TEX   = static_cast<size_t>(GastgeInternalVariables::TEX);
        const auto VAVG  = static_cast<size_t>(GastgeInternalVariables::VAVG);
        const auto PMECH = static_cast<size_t>(GastgeInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(GastgeExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastgeExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(GastgeExternalVariables::PAUX);

        const ScalarT xll   = y[XLL];
        const ScalarT valve = y[VALVE];
        const ScalarT xt    = y[XT];
        const ScalarT tex   = y[TEX];
        const ScalarT vavg  = y[VAVG];
        const ScalarT pmech = y[PMECH];

        const ScalarT xll_dot   = yp[XLL];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xt_dot    = yp[XT];
        const ScalarT tex_dot   = yp[TEX];
        const ScalarT vavg_dot  = yp[VAVG];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb   = Math::deadband1(freq_system_base_ * omega, -freq_system_base_ * db1pu_, freq_system_base_ * db1pu_) / freq_system_base_;
        const ScalarT ep    = pref + paux - wdb / R_;
        const ScalarT vgov  = Ka_ * Math::leadlag(ep, xll, T4_, T5_);
        const ScalarT vtemp = Fidle_ + Lmax_ - Kt_ * (tex - Lmax_);
        const ScalarT rlim  = Rmax_ + (Ltrat_ - Rmax_) * Math::above(valve - vavg, Linc_);
        const ScalarT pturb = Math::leadlag(valve - Fidle_, xt, A_ * T2_, B_ * T2_);

        f[XLL]   = -xll_dot + (ep - xll) / T5_;
        f[VALVE] = -valve_dot + Math::antiwindup(valve, Math::min((Math::min(vgov, vtemp) - valve) / T1_, rlim), Vmin_, Vmax_);
        f[XT]    = -xt_dot + (valve - Fidle_ - xt) / (B_ * T2_);
        f[TEX]   = -tex_dot + (pturb - tex) / T3_;
        f[VAVG]  = -vavg_dot + (valve - vavg) / Tltr_;
        f[PMECH] = -this->toComponentBase(pmech) + gatePower(pturb) - Dturb_ * omega;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the nonlinear gain curve
       *
       * Sum of five linear segments, or the identity when no curve is supplied.
       *
       * @param[in] gate Fuel flow above idle.
       * @return Turbine power.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gastge<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        const ScalarT curve = Pgv1_
                              + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
                              + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
                              + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
                              + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_)
                              + Math::linseg(gate, Gv5_, Gv6_, Pgv6_ - Pgv5_);
        return gate + curve_on_ * (curve - gate);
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
      typename Gastge<scalar_type, index_type>::RealT Gastge<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Invert the nonlinear gain curve
       *
       * Used only by initialize().
       *
       * @param[in] power Turbine power within the range of the curve.
       * @return Fuel flow whose curve value equals @p power.
       */
      template <typename scalar_type, typename index_type>
      typename Gastge<scalar_type, index_type>::RealT Gastge<scalar_type, index_type>::solveGate(RealT power) const
      {
        if (curve_on_ == ZERO<RealT>)
        {
          return power;
        }
        return bisect(Gv1_, Gv6_, [this, power](RealT gate)
                      { return static_cast<RealT>(gatePower(static_cast<ScalarT>(gate))) - power; });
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
      typename Gastge<scalar_type, index_type>::RealT Gastge<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Gastge<scalar_type, index_type>::RealT Gastge<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Gastge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Gastge");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::MWCap))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        R_     = reader.readReal(Params::R).value_or(R_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Lmax_  = reader.readReal(Params::Lmax).value_or(Lmax_);
        Kt_    = reader.readNonNegative(Params::Kt).value_or(Kt_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        Dturb_ = reader.readReal(Params::Dturb).value_or(Dturb_);
        Fidle_ = reader.readReal(Params::Fidle).value_or(Fidle_);
        Rmax_  = reader.readReal(Params::Rmax).value_or(Rmax_);
        Linc_  = reader.readNonNegative(Params::Linc).value_or(Linc_);
        Tltr_  = reader.readNonNegative(Params::Tltr).value_or(Tltr_);
        Ltrat_ = reader.readReal(Params::Ltrat).value_or(Ltrat_);
        A_     = reader.readReal(Params::A).value_or(A_);
        B_     = reader.readReal(Params::B).value_or(B_);
        db1pu_ = reader.readNonNegative(Params::db1pu).value_or(db1pu_);
        Err_   = reader.readReal(Params::Err).value_or(Err_);
        db2pu_ = reader.readReal(Params::db2pu).value_or(db2pu_);
        Gv1_   = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_  = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_   = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_  = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_   = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_  = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_   = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_  = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_   = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_  = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Gv6_   = reader.readReal(Params::Gv6).value_or(Gv6_);
        Pgv6_  = reader.readReal(Params::Pgv6).value_or(Pgv6_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Gastge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(GastgeInternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(GastgeInternalVariables::VALVE)]; });
        monitor_->set(Variable::temperature, [this]
                      { return y_.getData()[static_cast<size_t>(GastgeInternalVariables::TEX)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Gastge<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Gastge: T1, T2, T3, Tltr, and T5 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Gastge<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || Tltr_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_   = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T2_   = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T3_   = std::max(T3_, TIME_CONSTANT_MINIMUM);
        Tltr_ = std::max(Tltr_, TIME_CONSTANT_MINIMUM);
        T5_   = std::max(T5_, TIME_CONSTANT_MINIMUM);

        const bool curve_supplied = Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Gv6_ != ZERO<RealT>
                                    || Pgv1_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Pgv5_ != ZERO<RealT> || Pgv6_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          Gv2_ = static_cast<RealT>(0.2);
          Gv3_ = static_cast<RealT>(0.4);
          Gv4_ = static_cast<RealT>(0.6);
          Gv5_ = static_cast<RealT>(0.8);
          Gv6_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
