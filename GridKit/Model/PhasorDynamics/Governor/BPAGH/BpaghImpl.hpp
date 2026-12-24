/**
 * @file BpaghImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAGH governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGH/Bpagh.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGH/BpaghData.hpp>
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
       * @brief Construct a BPAGH governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpagh<scalar_type, index_type>::Bpagh(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpaghInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpagh<scalar_type, index_type>::~Bpagh()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(BpaghInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<BpaghExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpaghSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAGH configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpagh<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpagh");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Pdown_ < ZERO<RealT> && ZERO<RealT> < Pup_, "Pdown must be negative and Pup positive");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(ports_.out.template get<BpaghSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<BpaghSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpaghSignalInputs::speed>("speed");
        check_attached_signal.template operator()<BpaghSignalInputs::pref>("pref");
        check_attached_signal.template operator()<BpaghSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(BpaghInternalVariables::XT);
        const auto G     = static_cast<size_t>(BpaghInternalVariables::G);
        const auto V     = static_cast<size_t>(BpaghInternalVariables::V);
        const auto XD    = static_cast<size_t>(BpaghInternalVariables::XD);
        const auto PMECH = static_cast<size_t>(BpaghInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpagh: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<BpaghSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpaghSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Bpagh: initial values must be finite\n";
          return 1;
        }

        const RealT g = this->toComponentBase(pmech);

        ret = g >= ZERO<RealT> && g <= Pmax_;
        if (!ret)
        {
          Log::error() << "Bpagh: initial gate power is outside the limits\n";
          return 1;
        }

        const RealT xt = g;
        const RealT xd = g;
        const RealT v  = inverseClamp(ZERO<RealT>, Pdown_, Pup_);

        y[XT] = xt;
        y[G]  = g;
        y[V]  = v;
        y[XD] = xd;

        pref_set_ = this->toSystemBase(g + (K1_ * omega + Tg_ * v) / R_ - paux);
        if (auto port = ports_.in.template get<BpaghSignalInputs::pref>())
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
      int Bpagh<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT = static_cast<size_t>(BpaghInternalVariables::XT);
        const auto G  = static_cast<size_t>(BpaghInternalVariables::G);
        const auto V  = static_cast<size_t>(BpaghInternalVariables::V);
        const auto XD = static_cast<size_t>(BpaghInternalVariables::XD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[G]  = true;
        tag_[V]  = true;
        tag_[XD] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(BpaghExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpaghExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpaghExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpaghSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpaghSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpaghSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(BpaghExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpaghExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpaghExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<BpaghSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpaghSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpaghSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Bpagh<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpagh<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(BpaghInternalVariables::XT);
        const auto G     = static_cast<size_t>(BpaghInternalVariables::G);
        const auto V     = static_cast<size_t>(BpaghInternalVariables::V);
        const auto XD    = static_cast<size_t>(BpaghInternalVariables::XD);
        const auto PMECH = static_cast<size_t>(BpaghInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(BpaghExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpaghExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpaghExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT g     = y[G];
        const ScalarT v     = y[V];
        const ScalarT xd    = y[XD];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot = yp[XT];
        const ScalarT g_dot  = yp[G];
        const ScalarT v_dot  = yp[V];
        const ScalarT xd_dot = yp[XD];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT err = R_ * (pref + paux - g) - K1_ * omega - Dd_ * (g - xd);

        f[XT]    = -xt_dot + TWO<RealT> * (g - xt) / Tw_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, Pdown_, Pup_), ZERO<RealT>, Pmax_);
        f[V]     = -v_dot + Math::antiwindup(v, (err / Tg_ - v) / Tp_, Pdown_, Pup_);
        f[XD]    = -xd_dot + (g - xd) / Td_;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(g, xt, -Tw_, HALF<RealT> * Tw_);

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
      typename Bpagh<scalar_type, index_type>::RealT Bpagh<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Bpagh<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpagh");

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        K1_    = reader.readReal(Params::K1).value_or(K1_);
        R_     = reader.readReal(Params::R).value_or(R_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Pup_   = reader.readReal(Params::Pup).value_or(Pup_);
        Pdown_ = reader.readReal(Params::Pdown).value_or(Pdown_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Dd_    = reader.readReal(Params::Dd).value_or(Dd_);
        Td_    = reader.readNonNegative(Params::Td).value_or(Td_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpagh<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(BpaghInternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(BpaghInternalVariables::G)]; });
        monitor_->set(Variable::velocity, [this]
                      { return y_.getData()[static_cast<size_t>(BpaghInternalVariables::V)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpagh<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpagh: Tg, Tp, Td, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpagh<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tg_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tg_ = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Td_ = std::max(Td_, TIME_CONSTANT_MINIMUM);
        Tw_ = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
