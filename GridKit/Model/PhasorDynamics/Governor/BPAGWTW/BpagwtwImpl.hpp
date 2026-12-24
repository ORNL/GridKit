/**
 * @file BpagwtwImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAGWTW governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGWTW/Bpagwtw.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGWTW/BpagwtwData.hpp>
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
       * @brief Construct a BPAGWTW governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpagwtw<scalar_type, index_type>::Bpagwtw(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpagwtwInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpagwtw<scalar_type, index_type>::~Bpagwtw()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(BpagwtwInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<BpagwtwExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpagwtwSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAGWTW configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpagwtw<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpagwtw");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(ports_.out.template get<BpagwtwSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<BpagwtwSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpagwtwSignalInputs::speed>("speed");
        check_attached_signal.template operator()<BpagwtwSignalInputs::pref>("pref");
        check_attached_signal.template operator()<BpagwtwSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(BpagwtwInternalVariables::XT);
        const auto X1    = static_cast<size_t>(BpagwtwInternalVariables::X1);
        const auto X2    = static_cast<size_t>(BpagwtwInternalVariables::X2);
        const auto PGV   = static_cast<size_t>(BpagwtwInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(BpagwtwInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpagwtw: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<BpagwtwSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpagwtwSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Bpagwtw: initial values must be finite\n";
          return 1;
        }

        const RealT pgv = this->toComponentBase(pmech);

        ret = pgv > Pmin_ && pgv < Pmax_;
        if (!ret)
        {
          Log::error() << "Bpagwtw: initial gate power is outside the limits\n";
          return 1;
        }

        const RealT xt = pgv;
        const RealT x1 = K_ * omega;
        const RealT x2 = x1;

        y[XT]  = xt;
        y[X1]  = x1;
        y[X2]  = x2;
        y[PGV] = pgv;

        pref_set_ = this->toSystemBase(inverseClamp(pgv, Pmin_, Pmax_) + x2 - paux);
        if (auto port = ports_.in.template get<BpagwtwSignalInputs::pref>())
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
      int Bpagwtw<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT = static_cast<size_t>(BpagwtwInternalVariables::XT);
        const auto X1 = static_cast<size_t>(BpagwtwInternalVariables::X1);
        const auto X2 = static_cast<size_t>(BpagwtwInternalVariables::X2);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[X1] = true;
        tag_[X2] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(BpagwtwExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpagwtwExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpagwtwExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpagwtwSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpagwtwSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpagwtwSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(BpagwtwExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpagwtwExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpagwtwExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<BpagwtwSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpagwtwSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpagwtwSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Bpagwtw<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpagwtw<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(BpagwtwInternalVariables::XT);
        const auto X1    = static_cast<size_t>(BpagwtwInternalVariables::X1);
        const auto X2    = static_cast<size_t>(BpagwtwInternalVariables::X2);
        const auto PGV   = static_cast<size_t>(BpagwtwInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(BpagwtwInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(BpagwtwExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpagwtwExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpagwtwExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT pgv   = y[PGV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot = yp[XT];
        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        f[XT]    = -xt_dot + TWO<RealT> * (pgv - xt) / Tw_;
        f[X1]    = -x1_dot + (K_ * omega - x1) / T1_;
        f[X2]    = -x2_dot + (Math::leadlag(K_ * omega, x1, T2_, T1_) - x2) / T3_;
        f[PGV]   = -pgv + Math::clamp(pref + paux - x2, Pmin_, Pmax_);
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(pgv, xt, -Tw_, HALF<RealT> * Tw_);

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
      typename Bpagwtw<scalar_type, index_type>::RealT Bpagwtw<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Bpagwtw<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpagwtw");

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        K_    = reader.readReal(Params::K).value_or(K_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_ = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tw_   = reader.readNonNegative(Params::Tw).value_or(Tw_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpagwtw<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(BpagwtwInternalVariables::PMECH)]; });
        monitor_->set(Variable::gatepower, [this]
                      { return y_.getData()[static_cast<size_t>(BpagwtwInternalVariables::PGV)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpagwtw<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpagwtw: T1, T3, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpagwtw<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        Tw_ = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
