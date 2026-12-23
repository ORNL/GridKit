/**
 * @file Wsieg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WSIEG1 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1Data.hpp>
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
       * @brief Construct a WSIEG1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wsieg1<scalar_type, index_type>::Wsieg1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wsieg1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wsieg1<scalar_type, index_type>::~Wsieg1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::allocate()
      {
        const auto PMECH   = static_cast<size_t>(Wsieg1InternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Wsieg1InternalVariables::PMECHLP);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Wsieg1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wsieg1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }
        if (auto port = ports_.out.template get<Wsieg1SignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &(this->getVariableIndex(static_cast<IdxT>(PMECHLP))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WSIEG1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wsieg1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wsieg1");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(khp_ > ZERO<RealT>, "K1 + K3 + K5 + K7 must be positive");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_, "Gv points must be strictly increasing");
        checks.check(Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_, "Pgv points must be nondecreasing");
        checks.check(curve_on_ == ZERO<RealT> || Pgv1_ < Pgv5_, "Pgv5 must exceed Pgv1");
        checks.check(curve_on_ == ZERO<RealT> || (Gv1_ <= Pmin_ && Pmax_ <= Gv5_), "the gain curve must span Pmin and Pmax");
        checks.check(Err_ == ZERO<RealT>, "deadband hysteresis Err is not supported");
        checks.check(db2pu_ == ZERO<RealT>, "backlash db2pu is not supported");
        checks.check(Iblock_ == static_cast<IdxT>(0) || Iblock_ == static_cast<IdxT>(1) || Iblock_ == static_cast<IdxT>(2) || Iblock_ == static_cast<IdxT>(3), "Iblock must be 0, 1, 2 or 3");
        checks.check(ports_.out.template get<Wsieg1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Wsieg1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wsieg1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Wsieg1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Wsieg1SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::initialize()
      {
        const auto XLL     = static_cast<size_t>(Wsieg1InternalVariables::XLL);
        const auto PV      = static_cast<size_t>(Wsieg1InternalVariables::PV);
        const auto P4      = static_cast<size_t>(Wsieg1InternalVariables::P4);
        const auto P5      = static_cast<size_t>(Wsieg1InternalVariables::P5);
        const auto P6      = static_cast<size_t>(Wsieg1InternalVariables::P6);
        const auto P7      = static_cast<size_t>(Wsieg1InternalVariables::P7);
        const auto PMECH   = static_cast<size_t>(Wsieg1InternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Wsieg1InternalVariables::PMECHLP);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wsieg1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Wsieg1SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Wsieg1SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Wsieg1: initial values must be finite\n";
          return 1;
        }

        const RealT pgv = this->toComponentBase(pmech) / khp_;

        ret = curve_on_ == ZERO<RealT> || (pgv >= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv1_))) && pgv <= static_cast<RealT>(gatePower(static_cast<ScalarT>(Gv5_))));
        if (!ret)
        {
          Log::error() << "Wsieg1: initial turbine power is outside the gain curve\n";
          return 1;
        }

        const RealT pv = solveGate(pgv);
        pvmin_         = Pmin_;
        if (Pmin_ == ZERO<RealT> && (Iblock_ == static_cast<IdxT>(1) || Iblock_ == static_cast<IdxT>(3)))
        {
          pvmin_ = pv;
        }
        pvmax_ = Pmax_;
        if (Pmax_ == ZERO<RealT> && (Iblock_ == static_cast<IdxT>(2) || Iblock_ == static_cast<IdxT>(3)))
        {
          pvmax_ = pv;
        }

        ret = pv >= pvmin_ && pv <= pvmax_;
        if (!ret)
        {
          Log::error() << "Wsieg1: initial valve opening is outside the limits\n";
          return 1;
        }

        const RealT p4      = pgv;
        const RealT p5      = pgv;
        const RealT p6      = pgv;
        const RealT p7      = pgv;
        const RealT pmechlp = this->toSystemBase(klp_ * pgv);
        const RealT xll     = Math::deadband1(K_ * omega, -K_ * db1pu_, K_ * db1pu_);

        y[XLL]     = xll;
        y[PV]      = pv;
        y[P4]      = p4;
        y[P5]      = p5;
        y[P6]      = p6;
        y[P7]      = p7;
        y[PMECHLP] = pmechlp;

        pref_set_ = this->toSystemBase(pv + xll + T3_ * inverseClamp(ZERO<RealT>, Uc_, Uo_) - paux);
        if (auto port = ports_.in.template get<Wsieg1SignalInputs::pref>())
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
      int Wsieg1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XLL = static_cast<size_t>(Wsieg1InternalVariables::XLL);
        const auto PV  = static_cast<size_t>(Wsieg1InternalVariables::PV);
        const auto P4  = static_cast<size_t>(Wsieg1InternalVariables::P4);
        const auto P5  = static_cast<size_t>(Wsieg1InternalVariables::P5);
        const auto P6  = static_cast<size_t>(Wsieg1InternalVariables::P6);
        const auto P7  = static_cast<size_t>(Wsieg1InternalVariables::P7);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XLL] = true;
        tag_[PV]  = true;
        tag_[P4]  = true;
        tag_[P5]  = true;
        tag_[P6]  = true;
        tag_[P7]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Wsieg1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Wsieg1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Wsieg1ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wsieg1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wsieg1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wsieg1SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Wsieg1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Wsieg1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Wsieg1ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Wsieg1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wsieg1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wsieg1SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Wsieg1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wsieg1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XLL     = static_cast<size_t>(Wsieg1InternalVariables::XLL);
        const auto PV      = static_cast<size_t>(Wsieg1InternalVariables::PV);
        const auto P4      = static_cast<size_t>(Wsieg1InternalVariables::P4);
        const auto P5      = static_cast<size_t>(Wsieg1InternalVariables::P5);
        const auto P6      = static_cast<size_t>(Wsieg1InternalVariables::P6);
        const auto P7      = static_cast<size_t>(Wsieg1InternalVariables::P7);
        const auto PMECH   = static_cast<size_t>(Wsieg1InternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Wsieg1InternalVariables::PMECHLP);

        const auto OMEGA = static_cast<size_t>(Wsieg1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Wsieg1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Wsieg1ExternalVariables::PAUX);

        const ScalarT xll     = y[XLL];
        const ScalarT pv      = y[PV];
        const ScalarT p4      = y[P4];
        const ScalarT p5      = y[P5];
        const ScalarT p6      = y[P6];
        const ScalarT p7      = y[P7];
        const ScalarT pmech   = y[PMECH];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT xll_dot = yp[XLL];
        const ScalarT pv_dot  = yp[PV];
        const ScalarT p4_dot  = yp[P4];
        const ScalarT p5_dot  = yp[P5];
        const ScalarT p6_dot  = yp[P6];
        const ScalarT p7_dot  = yp[P7];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband1(K_ * omega, -K_ * db1pu_, K_ * db1pu_);
        const ScalarT cv  = Math::leadlag(wdb, xll, T2_, T1_);

        f[XLL]     = -xll_dot + (wdb - xll) / T1_;
        f[PV]      = -pv_dot + Math::antiwindup(pv, Math::clamp((pref + paux - cv - pv) / T3_, Uc_, Uo_), pvmin_, pvmax_);
        f[P4]      = -p4_dot + (gatePower(pv) - p4) / T4_;
        f[P5]      = -p5_dot + (p4 - p5) / T5_;
        f[P6]      = -p6_dot + (p5 - p6) / T6_;
        f[P7]      = -p7_dot + (p6 - p7) / T7_;
        f[PMECH]   = -this->toComponentBase(pmech) + K1_ * p4 + K3_ * p5 + K5_ * p6 + K7_ * p7;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + K2_ * p4 + K4_ * p5 + K6_ * p6 + K8_ * p7;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the nonlinear gain curve
       *
       * Sum of four linear segments, or the identity when no curve is supplied.
       *
       * @param[in] gate Valve opening.
       * @return Turbine power.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wsieg1<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        const ScalarT curve = Pgv1_
                              + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
                              + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
                              + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
                              + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_);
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
      typename Wsieg1<scalar_type, index_type>::RealT Wsieg1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Wsieg1<scalar_type, index_type>::RealT Wsieg1<scalar_type, index_type>::solveGate(RealT power) const
      {
        if (curve_on_ == ZERO<RealT>)
        {
          return power;
        }
        return bisect(Gv1_, Gv5_, [this, power](RealT gate)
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
      typename Wsieg1<scalar_type, index_type>::RealT Wsieg1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Wsieg1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wsieg1");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        K_      = reader.readNonNegative(Params::K).value_or(K_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_     = reader.readNonNegative(Params::T3).value_or(T3_);
        Uo_     = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_     = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        K1_     = reader.readReal(Params::K1).value_or(K1_);
        K2_     = reader.readReal(Params::K2).value_or(K2_);
        T5_     = reader.readNonNegative(Params::T5).value_or(T5_);
        K3_     = reader.readReal(Params::K3).value_or(K3_);
        K4_     = reader.readReal(Params::K4).value_or(K4_);
        T6_     = reader.readNonNegative(Params::T6).value_or(T6_);
        K5_     = reader.readReal(Params::K5).value_or(K5_);
        K6_     = reader.readReal(Params::K6).value_or(K6_);
        T7_     = reader.readNonNegative(Params::T7).value_or(T7_);
        K7_     = reader.readReal(Params::K7).value_or(K7_);
        K8_     = reader.readReal(Params::K8).value_or(K8_);
        db1pu_  = reader.readNonNegative(Params::db1pu).value_or(db1pu_);
        Err_    = reader.readReal(Params::Err).value_or(Err_);
        db2pu_  = reader.readReal(Params::db2pu).value_or(db2pu_);
        Gv1_    = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_   = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_    = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_   = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_    = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_   = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_    = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_   = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_    = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_   = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Iblock_ = reader.readInteger(Params::Iblock).value_or(Iblock_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wsieg1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Wsieg1InternalVariables::PMECH)]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[static_cast<size_t>(Wsieg1InternalVariables::PMECHLP)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Wsieg1InternalVariables::PV)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wsieg1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wsieg1: T1, T3, T4, T5, T6, and T7 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wsieg1<scalar_type, index_type>::setDerivedParameters()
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
        const bool curve_supplied = Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT>
                                    || Pgv1_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Pgv5_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          Gv2_ = static_cast<RealT>(0.25);
          Gv3_ = HALF<RealT>;
          Gv4_ = static_cast<RealT>(0.75);
          Gv5_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
