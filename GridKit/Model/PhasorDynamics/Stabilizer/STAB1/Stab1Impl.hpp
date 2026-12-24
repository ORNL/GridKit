/**
 * @file Stab1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STAB1 stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB1/Stab1.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB1/Stab1Data.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a STAB1 stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Stab1<scalar_type, index_type>::Stab1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Stab1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Stab1<scalar_type, index_type>::~Stab1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Stab1InternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Stab1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Stab1SignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the STAB1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stab1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stab1");

        checks.check(ports_.in.template get<Stab1SignalInputs::speed>().connected(), "speed input signal must be assigned");

        auto check_attached_signal = [&]<Stab1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Stab1SignalInputs::speed>("speed");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Stab1InternalVariables::X1);
        const auto X2  = static_cast<size_t>(Stab1InternalVariables::X2);
        const auto X3  = static_cast<size_t>(Stab1InternalVariables::X3);
        const auto VSS = static_cast<size_t>(Stab1InternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Stab1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Stab1SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);

        ret = std::isfinite(omega);
        if (!ret)
        {
          Log::error() << "Stab1: initial values must be finite\n";
          return 1;
        }

        const RealT x1  = omega;
        const RealT x2  = ZERO<RealT>;
        const RealT x3  = ZERO<RealT>;
        const RealT vss = ZERO<RealT>;

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x3;
        y[VSS] = vss;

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
      int Stab1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(Stab1InternalVariables::X1);
        const auto X2 = static_cast<size_t>(Stab1InternalVariables::X2);
        const auto X3 = static_cast<size_t>(Stab1InternalVariables::X3);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Stab1ExternalVariables::OMEGA);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Stab1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Stab1ExternalVariables::OMEGA);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;

        if (auto port = ports_.in.template get<Stab1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stab1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Stab1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(Stab1InternalVariables::X1);
        const auto X2  = static_cast<size_t>(Stab1InternalVariables::X2);
        const auto X3  = static_cast<size_t>(Stab1InternalVariables::X3);
        const auto VSS = static_cast<size_t>(Stab1InternalVariables::VSS);

        const auto OMEGA = static_cast<size_t>(Stab1ExternalVariables::OMEGA);

        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];

        const ScalarT omega = ws[OMEGA];

        const ScalarT v1 = K_T_ * (omega - x1);
        const ScalarT v2 = x2 + T1_T3_ * (v1 - x2);
        const ScalarT v3 = x3 + T2_T4_ * (v2 - x3);

        f[X1]  = -x1_dot + (omega - x1) / T_;
        f[X2]  = -x2_dot + (v1 - x2) / T3_;
        f[X3]  = -x3_dot + (v2 - x3) / T4_;
        f[VSS] = -vss + Math::clamp(v3, -Hlim_, Hlim_);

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
      void Stab1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Stab1");

        K_T_   = reader.readReal(Params::K_T).value_or(K_T_);
        T_     = reader.readNonNegative(Params::T).value_or(T_);
        T1_T3_ = reader.readNonNegative(Params::T1_T3).value_or(T1_T3_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        T2_T4_ = reader.readNonNegative(Params::T2_T4).value_or(T2_T4_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        Hlim_  = reader.readNonNegative(Params::Hlim).value_or(Hlim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Stab1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Stab1InternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Stab1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Stab1: T, T3, and T4 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stab1<scalar_type, index_type>::setDerivedParameters()
      {
        if (T_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T_  = std::max(T_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
