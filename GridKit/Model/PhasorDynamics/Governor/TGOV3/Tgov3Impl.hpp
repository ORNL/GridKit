/**
 * @file Tgov3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV3 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV3/Tgov3.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV3/Tgov3Data.hpp>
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
       * @brief Construct a TGOV3 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov3<scalar_type, index_type>::Tgov3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Tgov3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Tgov3<scalar_type, index_type>::~Tgov3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Tgov3InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Tgov3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Tgov3SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the TGOV3 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov3");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(ktotal_ > ZERO<RealT>, "K1 + K2 + K3 must be positive");
        checks.check(Prmax_ > ZERO<RealT>, "Prmax must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must not be positive and dbH must not be negative");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(ZERO<RealT> <= Pgv1_ && Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be nonnegative and nondecreasing");
        checks.check(flow_max_ > ZERO<RealT>, "Pgv6 must be positive");
        checks.check(ports_.out.template get<Tgov3SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Tgov3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Tgov3SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Tgov3SignalInputs::ivalve>("ivalve");
        check_attached_signal.template operator()<Tgov3SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Tgov3SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::initialize()
      {
        const auto XLL   = static_cast<size_t>(Tgov3InternalVariables::XLL);
        const auto PV    = static_cast<size_t>(Tgov3InternalVariables::PV);
        const auto P4    = static_cast<size_t>(Tgov3InternalVariables::P4);
        const auto PR    = static_cast<size_t>(Tgov3InternalVariables::PR);
        const auto P6    = static_cast<size_t>(Tgov3InternalVariables::P6);
        const auto FLOW  = static_cast<size_t>(Tgov3InternalVariables::FLOW);
        const auto PMECH = static_cast<size_t>(Tgov3InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Tgov3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Tgov3SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Tgov3SignalInputs::ivalve>())
        {
          ivalve_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Tgov3SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega  = static_cast<RealT>(omega_set_);
        const RealT ivalve = static_cast<RealT>(ivalve_set_);
        const RealT paux   = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(ivalve) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Tgov3: initial values must be finite\n";
          return 1;
        }

        const RealT pv = this->toComponentBase(pmech) / ktotal_;

        ret = pv >= Pmin_ && pv <= Pmax_;
        if (!ret)
        {
          Log::error() << "Tgov3: initial valve opening is outside the limits\n";
          return 1;
        }

        const RealT p4      = pv;
        const RealT p6      = pv;
        const RealT flow    = pv;
        const RealT opening = static_cast<RealT>(valveFlow(static_cast<ScalarT>(ivalve)));

        ret = opening > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Tgov3: initial intercept valve is closed\n";
          return 1;
        }

        const RealT pr = flow / opening;

        ret = pr >= ZERO<RealT> && pr <= Prmax_;
        if (!ret)
        {
          Log::error() << "Tgov3: initial reheater pressure is outside the limits\n";
          return 1;
        }

        const RealT xll = Math::deadband2(K_ * omega, K_ * dbL_, K_ * dbH_);

        y[XLL]  = xll;
        y[PV]   = pv;
        y[P4]   = p4;
        y[PR]   = pr;
        y[P6]   = p6;
        y[FLOW] = flow;

        pref_set_ = this->toSystemBase(pv + xll + T3_ * inverseClamp(ZERO<RealT>, Uc_, Uo_) - paux);
        if (auto port = ports_.in.template get<Tgov3SignalInputs::pref>())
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
      int Tgov3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XLL = static_cast<size_t>(Tgov3InternalVariables::XLL);
        const auto PV  = static_cast<size_t>(Tgov3InternalVariables::PV);
        const auto P4  = static_cast<size_t>(Tgov3InternalVariables::P4);
        const auto PR  = static_cast<size_t>(Tgov3InternalVariables::PR);
        const auto P6  = static_cast<size_t>(Tgov3InternalVariables::P6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XLL] = true;
        tag_[PV]  = true;
        tag_[P4]  = true;
        tag_[PR]  = true;
        tag_[P6]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA  = static_cast<size_t>(Tgov3ExternalVariables::OMEGA);
        const auto IVALVE = static_cast<size_t>(Tgov3ExternalVariables::IVALVE);
        const auto PREF   = static_cast<size_t>(Tgov3ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Tgov3ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Tgov3SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov3SignalInputs::ivalve>())
        {
          ws_indices_[IVALVE] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov3SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov3SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA  = static_cast<size_t>(Tgov3ExternalVariables::OMEGA);
        const auto IVALVE = static_cast<size_t>(Tgov3ExternalVariables::IVALVE);
        const auto PREF   = static_cast<size_t>(Tgov3ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Tgov3ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA]  = omega_set_;
        ws[IVALVE] = ivalve_set_;
        ws[PREF]   = pref_set_;
        ws[PAUX]   = paux_set_;

        if (auto port = ports_.in.template get<Tgov3SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov3SignalInputs::ivalve>())
        {
          ws[IVALVE] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov3SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov3SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Tgov3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Tgov3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XLL   = static_cast<size_t>(Tgov3InternalVariables::XLL);
        const auto PV    = static_cast<size_t>(Tgov3InternalVariables::PV);
        const auto P4    = static_cast<size_t>(Tgov3InternalVariables::P4);
        const auto PR    = static_cast<size_t>(Tgov3InternalVariables::PR);
        const auto P6    = static_cast<size_t>(Tgov3InternalVariables::P6);
        const auto FLOW  = static_cast<size_t>(Tgov3InternalVariables::FLOW);
        const auto PMECH = static_cast<size_t>(Tgov3InternalVariables::PMECH);

        const auto OMEGA  = static_cast<size_t>(Tgov3ExternalVariables::OMEGA);
        const auto IVALVE = static_cast<size_t>(Tgov3ExternalVariables::IVALVE);
        const auto PREF   = static_cast<size_t>(Tgov3ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Tgov3ExternalVariables::PAUX);

        const ScalarT xll   = y[XLL];
        const ScalarT pv    = y[PV];
        const ScalarT p4    = y[P4];
        const ScalarT pr    = y[PR];
        const ScalarT p6    = y[P6];
        const ScalarT flow  = y[FLOW];
        const ScalarT pmech = y[PMECH];

        const ScalarT xll_dot = yp[XLL];
        const ScalarT pv_dot  = yp[PV];
        const ScalarT p4_dot  = yp[P4];
        const ScalarT pr_dot  = yp[PR];
        const ScalarT p6_dot  = yp[P6];

        const ScalarT omega  = ws[OMEGA];
        const ScalarT ivalve = ws[IVALVE];
        const ScalarT pref   = this->toComponentBase(ws[PREF]);
        const ScalarT paux   = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband2(K_ * omega, K_ * dbL_, K_ * dbH_);
        const ScalarT cv  = Math::leadlag(wdb, xll, T2_, T1_);

        f[XLL]   = -xll_dot + (wdb - xll) / T1_;
        f[PV]    = -pv_dot + Math::antiwindup(pv, Math::clamp((pref + paux - cv - pv) / T3_, Uc_, Uo_), Pmin_, Pmax_);
        f[P4]    = -p4_dot + (pv - p4) / T4_;
        f[PR]    = -pr_dot + Math::antiwindup(pr, p4 - flow, ZERO<RealT>, Prmax_) / T5_;
        f[P6]    = -p6_dot + (flow - p6) / T6_;
        f[FLOW]  = -flow + pr * valveFlow(ivalve);
        f[PMECH] = -this->toComponentBase(pmech) + K1_ * p4 + K2_ * flow + K3_ * p6;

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
      typename Tgov3<scalar_type, index_type>::RealT Tgov3<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Evaluate the intercept valve characteristic
       *
       * Sum of five linear segments.
       *
       * @param[in] position Intercept valve position.
       * @return Flow at unit reheater pressure.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tgov3<scalar_type, index_type>::valveFlow(ScalarT position) const
      {
        return Pgv1_
               + Math::linseg(position, Gv1_, Gv2_, Pgv2_ - Pgv1_)
               + Math::linseg(position, Gv2_, Gv3_, Pgv3_ - Pgv2_)
               + Math::linseg(position, Gv3_, Gv4_, Pgv4_ - Pgv3_)
               + Math::linseg(position, Gv4_, Gv5_, Pgv5_ - Pgv4_)
               + Math::linseg(position, Gv5_, Gv6_, Pgv6_ - Pgv5_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Tgov3");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        K_     = reader.readNonNegative(Params::K).value_or(K_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Uo_    = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_    = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        K1_    = reader.readReal(Params::K1).value_or(K1_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        K2_    = reader.readReal(Params::K2).value_or(K2_);
        T6_    = reader.readNonNegative(Params::T6).value_or(T6_);
        K3_    = reader.readReal(Params::K3).value_or(K3_);
        Prmax_ = reader.readReal(Params::Prmax).value_or(Prmax_);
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
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov3InternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov3InternalVariables::PV)]; });
        monitor_->set(Variable::reheat, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov3InternalVariables::PR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Tgov3: T1, T3, T4, T5, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM)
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

        ktotal_                   = K1_ + K2_ + K3_;
        const bool curve_supplied = Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Gv6_ != ZERO<RealT>
                                    || Pgv1_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Pgv5_ != ZERO<RealT> || Pgv6_ != ZERO<RealT>;
        if (!curve_supplied)
        {
          // Published characteristic: 0.8 flow at 0.3 opening and full flow at full opening
          Gv2_  = static_cast<RealT>(0.3);
          Pgv2_ = static_cast<RealT>(0.8);
          Gv3_  = static_cast<RealT>(0.475);
          Pgv3_ = static_cast<RealT>(0.85);
          Gv4_  = static_cast<RealT>(0.65);
          Pgv4_ = static_cast<RealT>(0.9);
          Gv5_  = static_cast<RealT>(0.825);
          Pgv5_ = static_cast<RealT>(0.95);
          Gv6_  = static_cast<RealT>(1.0);
          Pgv6_ = static_cast<RealT>(1.0);
        }
        flow_max_ = Pgv6_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
