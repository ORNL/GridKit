/**
 * @file Ieeeg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG1 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1/Ieeeg1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1/Ieeeg1Data.hpp>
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
       * @brief Construct a IEEEG1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeeg1<scalar_type, index_type>::Ieeeg1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieeeg1<scalar_type, index_type>::~Ieeeg1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1<scalar_type, index_type>::allocate()
      {
        const auto PMECHHP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHHP);
        const auto PMECHLP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHLP);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Ieeeg1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieeeg1SignalOutputs::pmech_hp>())
        {
          port.link(&y[PMECHHP], &(this->getVariableIndex(static_cast<IdxT>(PMECHHP))));
        }
        if (auto port = ports_.out.template get<Ieeeg1SignalOutputs::pmech_lp>())
        {
          port.link(&y[PMECHLP], &(this->getVariableIndex(static_cast<IdxT>(PMECHLP))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEEEG1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeeg1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeeg1");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(T1_ > TIME_CONSTANT_MINIMUM || T2_ == ZERO<RealT>, "T1 must be positive when T2 is nonzero");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(khp_ > ZERO<RealT>, "K1 + K3 + K5 + K7 must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must not be positive and dbH must not be negative");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(ZERO<RealT> <= Pgv1_ && Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be nonnegative and nondecreasing");
        checks.check(curve_on_ == ZERO<RealT> || Pgv1_ < Pgv6_, "Pgv6 must exceed Pgv1");
        checks.check(curve_on_ == ZERO<RealT> || (Gv1_ <= Pmin_ && Pmax_ <= Gv6_), "the gain curve must span Pmin and Pmax");
        checks.check(Eps_ == ZERO<RealT>, "deadband hysteresis Eps is not supported");
        checks.check(db2_ == ZERO<RealT>, "backlash db2 is not supported");
        checks.check(ports_.out.template get<Ieeeg1SignalOutputs::pmech_hp>().connected(), "pmech_hp output signal must be assigned");

        auto check_attached_signal = [&]<Ieeeg1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieeeg1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ieeeg1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Ieeeg1SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1<scalar_type, index_type>::initialize()
      {
        const auto PGV     = static_cast<size_t>(Ieeeg1InternalVariables::PGV);
        const auto XLL     = static_cast<size_t>(Ieeeg1InternalVariables::XLL);
        const auto X4      = static_cast<size_t>(Ieeeg1InternalVariables::X4);
        const auto X5      = static_cast<size_t>(Ieeeg1InternalVariables::X5);
        const auto X6      = static_cast<size_t>(Ieeeg1InternalVariables::X6);
        const auto X7      = static_cast<size_t>(Ieeeg1InternalVariables::X7);
        const auto PMECHHP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHHP);
        const auto PMECHLP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHLP);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ieeeg1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmechhp = static_cast<RealT>(y[PMECHHP]);

        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmechhp) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Ieeeg1: initial values must be finite\n";
          return 1;
        }

        const RealT x4 = this->toComponentBase(pmechhp) / khp_;

        ret = curve_on_ == ZERO<RealT> || (x4 >= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv1_))) && x4 <= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv6_))));
        if (!ret)
        {
          Log::error() << "Ieeeg1: initial turbine power is outside the gain curve\n";
          return 1;
        }

        const RealT pgv = solveGate(x4);

        ret = pgv >= Pmin_ && pgv <= Pmax_;
        if (!ret)
        {
          Log::error() << "Ieeeg1: initial governor output is outside the limits\n";
          return 1;
        }

        const RealT x5      = x4;
        const RealT x6      = x4;
        const RealT x7      = x4;
        const RealT pmechlp = this->toSystemBase(klp_ * x4);
        const RealT wh      = Math::deadband2(K_ * omega, K_ * dbL_, K_ * dbH_);
        const RealT xll     = Math::deadband1(wh, -K_ * db1_, K_ * db1_);

        y[PGV]     = pgv;
        y[XLL]     = xll;
        y[X4]      = x4;
        y[X5]      = x5;
        y[X6]      = x6;
        y[X7]      = x7;
        y[PMECHLP] = pmechlp;

        pref_set_ = this->toSystemBase(pgv + xll + T3_ * inverseClamp(ZERO<RealT>, Uc_, Uo_) - paux);
        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::pref>())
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
      int Ieeeg1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PGV = static_cast<size_t>(Ieeeg1InternalVariables::PGV);
        const auto XLL = static_cast<size_t>(Ieeeg1InternalVariables::XLL);
        const auto X4  = static_cast<size_t>(Ieeeg1InternalVariables::X4);
        const auto X5  = static_cast<size_t>(Ieeeg1InternalVariables::X5);
        const auto X6  = static_cast<size_t>(Ieeeg1InternalVariables::X6);
        const auto X7  = static_cast<size_t>(Ieeeg1InternalVariables::X7);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PGV] = true;
        tag_[XLL] = true;
        tag_[X4]  = true;
        tag_[X5]  = true;
        tag_[X6]  = true;
        tag_[X7]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Ieeeg1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg1ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Ieeeg1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg1ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg1SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Ieeeg1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieeeg1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PGV     = static_cast<size_t>(Ieeeg1InternalVariables::PGV);
        const auto XLL     = static_cast<size_t>(Ieeeg1InternalVariables::XLL);
        const auto X4      = static_cast<size_t>(Ieeeg1InternalVariables::X4);
        const auto X5      = static_cast<size_t>(Ieeeg1InternalVariables::X5);
        const auto X6      = static_cast<size_t>(Ieeeg1InternalVariables::X6);
        const auto X7      = static_cast<size_t>(Ieeeg1InternalVariables::X7);
        const auto PMECHHP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHHP);
        const auto PMECHLP = static_cast<size_t>(Ieeeg1InternalVariables::PMECHLP);

        const auto OMEGA = static_cast<size_t>(Ieeeg1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg1ExternalVariables::PAUX);

        const ScalarT pgv     = y[PGV];
        const ScalarT xll     = y[XLL];
        const ScalarT x4      = y[X4];
        const ScalarT x5      = y[X5];
        const ScalarT x6      = y[X6];
        const ScalarT x7      = y[X7];
        const ScalarT pmechhp = y[PMECHHP];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT pgv_dot = yp[PGV];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT x4_dot  = yp[X4];
        const ScalarT x5_dot  = yp[X5];
        const ScalarT x6_dot  = yp[X6];
        const ScalarT x7_dot  = yp[X7];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wh  = Math::deadband2(K_ * omega, K_ * dbL_, K_ * dbH_);
        const ScalarT wdb = Math::deadband1(wh, -K_ * db1_, K_ * db1_);
        const ScalarT yw  = Math::leadlag(wdb, xll, T2_, T1_);
        const ScalarT eg  = pref + paux - yw - pgv;

        f[PGV]     = -pgv_dot + Math::antiwindup(pgv, Math::clamp(eg / T3_, Uc_, Uo_), Pmin_, Pmax_);
        f[XLL]     = -xll_dot + (wdb - xll) / T1_;
        f[X4]      = -x4_dot + (gatePower(pgv) - x4) / T4_;
        f[X5]      = -x5_dot + (x4 - x5) / T5_;
        f[X6]      = -x6_dot + (x5 - x6) / T6_;
        f[X7]      = -x7_dot + (x6 - x7) / T7_;
        f[PMECHHP] = -this->toComponentBase(pmechhp) + K1_ * x4 + K3_ * x5 + K5_ * x6 + K7_ * x7;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + K2_ * x4 + K4_ * x5 + K6_ * x6 + K8_ * x7;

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
       * @param[in] gate Valve opening.
       * @return Turbine power.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ieeeg1<scalar_type, index_type>::gatePower(ScalarT gate) const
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
      typename Ieeeg1<scalar_type, index_type>::RealT Ieeeg1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @return Valve opening whose curve value equals @p power.
       */
      template <typename scalar_type, typename index_type>
      typename Ieeeg1<scalar_type, index_type>::RealT Ieeeg1<scalar_type, index_type>::solveGate(RealT power) const
      {
        if (curve_on_ == ZERO<RealT>)
        {
          return power;
        }
        return bisect(Gv1_, Gv6_, [this, power](RealT gate)
                      { return static_cast<RealT>(gatePower(static_cast<ScalarT>(gate))) - power; });
      }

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
      typename Ieeeg1<scalar_type, index_type>::RealT Ieeeg1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeeg1");

        K_    = reader.readNonNegative(Params::K).value_or(K_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Uo_   = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_   = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_ = reader.readReal(Params::Pmin).value_or(Pmin_);
        T4_   = reader.readNonNegative(Params::T4).value_or(T4_);
        K1_   = reader.readReal(Params::K1).value_or(K1_);
        K2_   = reader.readReal(Params::K2).value_or(K2_);
        T5_   = reader.readNonNegative(Params::T5).value_or(T5_);
        K3_   = reader.readReal(Params::K3).value_or(K3_);
        K4_   = reader.readReal(Params::K4).value_or(K4_);
        T6_   = reader.readNonNegative(Params::T6).value_or(T6_);
        K5_   = reader.readReal(Params::K5).value_or(K5_);
        K6_   = reader.readReal(Params::K6).value_or(K6_);
        T7_   = reader.readNonNegative(Params::T7).value_or(T7_);
        K7_   = reader.readReal(Params::K7).value_or(K7_);
        K8_   = reader.readReal(Params::K8).value_or(K8_);
        dbH_  = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_  = reader.readReal(Params::dbL).value_or(dbL_);
        db1_  = reader.readNonNegative(Params::db1).value_or(db1_);
        Eps_  = reader.readReal(Params::Eps).value_or(Eps_);
        db2_  = reader.readReal(Params::db2).value_or(db2_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Gv1_  = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_ = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_  = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_ = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_  = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_ = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_  = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_ = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_  = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_ = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Gv6_  = reader.readReal(Params::Gv6).value_or(Gv6_);
        Pgv6_ = reader.readReal(Params::Pgv6).value_or(Pgv6_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech_hp, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::PMECHHP)]; });
        monitor_->set(Variable::pmech_lp, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::PMECHLP)]; });
        monitor_->set(Variable::pgv, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::PGV)]; });
        monitor_->set(Variable::leadlag, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::XLL)]; });
        monitor_->set(Variable::bowl, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::X4)]; });
        monitor_->set(Variable::reheater, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::X5)]; });
        monitor_->set(Variable::crossover, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::X6)]; });
        monitor_->set(Variable::double_reheat, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1InternalVariables::X7)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieeeg1: T1, T3, T4, T5, T6, and T7 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM || T7_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);
        T7_ = std::max(T7_, TIME_CONSTANT_MINIMUM);

        khp_                      = K1_ + K3_ + K5_ + K7_;
        klp_                      = K2_ + K4_ + K6_ + K8_;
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
          Gv6_ = static_cast<RealT>(1.0);
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
