/**
 * @file Isogov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ISOGOV1 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1Data.hpp>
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
       * @brief Construct a ISOGOV1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Isogov1<scalar_type, index_type>::Isogov1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Isogov1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Isogov1<scalar_type, index_type>::~Isogov1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Isogov1InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Isogov1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Isogov1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ISOGOV1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Isogov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Isogov1");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(ports_.out.template get<Isogov1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Isogov1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Isogov1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Isogov1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Isogov1SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(Isogov1InternalVariables::XT);
        const auto VALVE = static_cast<size_t>(Isogov1InternalVariables::VALVE);
        const auto XI    = static_cast<size_t>(Isogov1InternalVariables::XI);
        const auto PMECH = static_cast<size_t>(Isogov1InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Isogov1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Isogov1SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Isogov1SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Isogov1: initial values must be finite\n";
          return 1;
        }

        const RealT valve = this->toComponentBase(pmech) + Dt_ * omega;

        ret = valve >= Vmin_ && valve <= Vmax_;
        if (!ret)
        {
          Log::error() << "Isogov1: initial valve position is outside the limits\n";
          return 1;
        }

        const RealT xt = valve;
        const RealT xi = valve;

        y[XT]    = xt;
        y[VALVE] = valve;
        y[XI]    = xi;

        pref_set_ = this->toSystemBase(omega - paux);
        if (auto port = ports_.in.template get<Isogov1SignalInputs::pref>())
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
      int Isogov1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT    = static_cast<size_t>(Isogov1InternalVariables::XT);
        const auto VALVE = static_cast<size_t>(Isogov1InternalVariables::VALVE);
        const auto XI    = static_cast<size_t>(Isogov1InternalVariables::XI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]    = true;
        tag_[VALVE] = true;
        tag_[XI]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Isogov1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Isogov1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Isogov1ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Isogov1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Isogov1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Isogov1SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Isogov1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Isogov1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Isogov1ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Isogov1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Isogov1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Isogov1SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Isogov1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Isogov1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(Isogov1InternalVariables::XT);
        const auto VALVE = static_cast<size_t>(Isogov1InternalVariables::VALVE);
        const auto XI    = static_cast<size_t>(Isogov1InternalVariables::XI);
        const auto PMECH = static_cast<size_t>(Isogov1InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Isogov1ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Isogov1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Isogov1ExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT valve = y[VALVE];
        const ScalarT xi    = y[XI];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot    = yp[XT];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xi_dot    = yp[XI];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT ew = pref + paux - omega;

        f[XT]    = -xt_dot + (valve - xt) / T3_;
        f[VALVE] = -valve_dot + Math::antiwindup(valve, (ew / R_ + xi - valve) / T1_, Vmin_, Vmax_);
        f[XI]    = -xi_dot + Ki_ * ew;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(valve, xt, T2_, T3_) - Dt_ * omega;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Isogov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Isogov1");

        R_    = reader.readReal(Params::R).value_or(R_);
        Ki_   = reader.readNonNegative(Params::Ki).value_or(Ki_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        Vmax_ = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_ = reader.readReal(Params::Vmin).value_or(Vmin_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Dt_   = reader.readReal(Params::Dt).value_or(Dt_);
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
      void Isogov1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Isogov1InternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Isogov1InternalVariables::VALVE)]; });
        monitor_->set(Variable::integral, [this]
                      { return y_.getData()[static_cast<size_t>(Isogov1InternalVariables::XI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Isogov1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Isogov1: T1 and T3 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Isogov1<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
