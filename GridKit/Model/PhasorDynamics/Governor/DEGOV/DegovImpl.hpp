/**
 * @file DegovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DEGOV governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV/Degov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV/DegovData.hpp>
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
       * @brief Construct a DEGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Degov<scalar_type, index_type>::Degov(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<DegovInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Degov<scalar_type, index_type>::~Degov()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(DegovInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<DegovExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<DegovSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the DEGOV configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Degov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Degov");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Td_ == ZERO<RealT>, "transport delay Td is not supported");
        checks.check(Tmin_ < Tmax_, "Tmin must be less than Tmax");
        checks.check(ports_.out.template get<DegovSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<DegovSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<DegovSignalInputs::speed>("speed");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::initialize()
      {
        const auto X1    = static_cast<size_t>(DegovInternalVariables::X1);
        const auto X2    = static_cast<size_t>(DegovInternalVariables::X2);
        const auto X3    = static_cast<size_t>(DegovInternalVariables::X3);
        const auto X4    = static_cast<size_t>(DegovInternalVariables::X4);
        const auto TQ    = static_cast<size_t>(DegovInternalVariables::TQ);
        const auto PMECH = static_cast<size_t>(DegovInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Degov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<DegovSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);

        ret = std::isfinite(pmech) && std::isfinite(omega);
        if (!ret)
        {
          Log::error() << "Degov: initial values must be finite\n";
          return 1;
        }

        ret = std::abs(omega) <= std::numeric_limits<RealT>::epsilon();
        if (!ret)
        {
          Log::error() << "Degov: initial speed deviation must be zero\n";
          return 1;
        }

        const RealT tq = this->toComponentBase(pmech) / (ONE<RealT> + omega);

        ret = tq >= Tmin_ && tq <= Tmax_;
        if (!ret)
        {
          Log::error() << "Degov: initial torque is outside the limits\n";
          return 1;
        }

        const RealT x1 = ZERO<RealT>;
        const RealT x2 = ZERO<RealT>;
        const RealT x3 = ZERO<RealT>;
        const RealT x4 = ZERO<RealT>;

        y[X1] = x1;
        y[X2] = x2;
        y[X3] = x3;
        y[X4] = x4;
        y[TQ] = tq;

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
      int Degov<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(DegovInternalVariables::X1);
        const auto X2 = static_cast<size_t>(DegovInternalVariables::X2);
        const auto X3 = static_cast<size_t>(DegovInternalVariables::X3);
        const auto X4 = static_cast<size_t>(DegovInternalVariables::X4);
        const auto TQ = static_cast<size_t>(DegovInternalVariables::TQ);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[TQ] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(DegovExternalVariables::OMEGA);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<DegovSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(DegovExternalVariables::OMEGA);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;

        if (auto port = ports_.in.template get<DegovSignalInputs::speed>())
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
      const Model::VariableMonitorBase* Degov<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Degov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1    = static_cast<size_t>(DegovInternalVariables::X1);
        const auto X2    = static_cast<size_t>(DegovInternalVariables::X2);
        const auto X3    = static_cast<size_t>(DegovInternalVariables::X3);
        const auto X4    = static_cast<size_t>(DegovInternalVariables::X4);
        const auto TQ    = static_cast<size_t>(DegovInternalVariables::TQ);
        const auto PMECH = static_cast<size_t>(DegovInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(DegovExternalVariables::OMEGA);

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT x3    = y[X3];
        const ScalarT x4    = y[X4];
        const ScalarT tq    = y[TQ];
        const ScalarT pmech = y[PMECH];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT tq_dot = yp[TQ];

        const ScalarT omega = ws[OMEGA];

        const ScalarT err  = -omega;
        const ScalarT ybox = x1 + T3_ / T1_ * x2;

        f[X1]    = -x1_dot + x2 / T1_;
        f[X2]    = -x2_dot + (err - x1 - x2) / T2_;
        f[X3]    = -x3_dot + (ybox - x3) / T5_;
        f[X4]    = -x4_dot + (Math::leadlag(ybox, x3, lead_, T5_) - x4) / T6_;
        f[TQ]    = -tq_dot + Math::antiwindup(tq, K_ * x4, Tmin_, Tmax_);
        f[PMECH] = -this->toComponentBase(pmech) + (ONE<RealT> + omega) * tq;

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
      void Degov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Degov");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        K_    = reader.readReal(Params::K).value_or(K_);
        T4_   = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_   = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_   = reader.readNonNegative(Params::T6).value_or(T6_);
        Td_   = reader.readReal(Params::Td).value_or(Td_);
        Tmax_ = reader.readReal(Params::Tmax).value_or(Tmax_);
        Tmin_ = reader.readReal(Params::Tmin).value_or(Tmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Degov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(DegovInternalVariables::PMECH)]; });
        monitor_->set(Variable::torque, [this]
                      { return y_.getData()[static_cast<size_t>(DegovInternalVariables::TQ)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Degov<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Degov: T1, T2, T5, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Degov<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);

        if (T5_ > TIME_CONSTANT_MINIMUM)
        {
          lead_ = T4_;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
