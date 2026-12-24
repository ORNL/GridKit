/**
 * @file Maxex1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MAXEX1 limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX1/Maxex1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX1/Maxex1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a MAXEX1 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Maxex1<scalar_type, index_type>::Maxex1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Maxex1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Maxex1<scalar_type, index_type>::~Maxex1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::allocate()
      {
        const auto VOEL = static_cast<size_t>(Maxex1InternalVariables::VOEL);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Maxex1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Maxex1SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the MAXEX1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Maxex1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Maxex1");

        checks.check(EfdRated_ > ZERO<RealT>, "EfdRated must be positive");
        checks.check(Efd1_ < Efd2_ && Efd2_ < Efd3_, "Efd1, Efd2, and Efd3 must increase");
        checks.check(Kmx_ > ZERO<RealT>, "Kmx must be positive");
        checks.check(Vlow_ < ZERO<RealT>, "Vlow must be negative");
        checks.check(ports_.out.template get<Maxex1SignalOutputs::voel>().connected(), "voel output signal must be assigned");
        checks.check(ports_.in.template get<Maxex1SignalInputs::efd>().connected(), "efd input signal must be assigned");

        auto check_attached_signal = [&]<Maxex1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Maxex1SignalInputs::efd>("efd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::initialize()
      {
        const auto VOEL = static_cast<size_t>(Maxex1InternalVariables::VOEL);
        const auto XT   = static_cast<size_t>(Maxex1InternalVariables::XT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Maxex1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Maxex1SignalInputs::efd>())
        {
          efd_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT efd = static_cast<RealT>(efd_set_);

        ret = std::isfinite(efd);
        if (!ret)
        {
          Log::error() << "Maxex1: initial values must be finite\n";
          return 1;
        }

        const RealT uf     = efd / EfdRated_;
        const RealT tallow = Time1_ + Math::linseg(uf, Efd1_, Efd2_, Time2_ - Time1_) + Math::linseg(uf, Efd2_, Efd3_, Time3_ - Time2_);
        const RealT over   = Math::above(uf, Efd1_);
        const RealT xt     = over * Time1_ / (tallow * (ONE<RealT> - over));

        ret = xt < HALF<RealT>;
        if (!ret)
        {
          Log::error() << "Maxex1: initial field voltage exceeds the first point of the characteristic\n";
          return 1;
        }

        const RealT voel = ZERO<RealT>;

        y[VOEL] = voel;
        y[XT]   = xt;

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
      int Maxex1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VOEL = static_cast<size_t>(Maxex1InternalVariables::VOEL);
        const auto XT   = static_cast<size_t>(Maxex1InternalVariables::XT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VOEL] = true;
        tag_[XT]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::setSignalIndices()
      {
        const auto EFD = static_cast<size_t>(Maxex1ExternalVariables::EFD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Maxex1SignalInputs::efd>())
        {
          ws_indices_[EFD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::evaluateResidual()
      {
        const auto EFD = static_cast<size_t>(Maxex1ExternalVariables::EFD);

        auto* ws = ws_.getData();

        ws[EFD] = efd_set_;

        if (auto port = ports_.in.template get<Maxex1SignalInputs::efd>())
        {
          ws[EFD] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Maxex1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Maxex1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto VOEL = static_cast<size_t>(Maxex1InternalVariables::VOEL);
        const auto XT   = static_cast<size_t>(Maxex1InternalVariables::XT);

        const auto EFD = static_cast<size_t>(Maxex1ExternalVariables::EFD);

        const ScalarT voel = y[VOEL];
        const ScalarT xt   = y[XT];

        const ScalarT voel_dot = yp[VOEL];
        const ScalarT xt_dot   = yp[XT];

        const ScalarT efd = ws[EFD];

        const ScalarT uf     = efd / EfdRated_;
        const ScalarT tallow = Time1_ + Math::linseg(uf, Efd1_, Efd2_, Time2_ - Time1_) + Math::linseg(uf, Efd2_, Efd3_, Time3_ - Time2_);
        const ScalarT over   = Math::above(uf, Efd1_);
        const ScalarT active = Math::above(xt, xarm_) * Math::above(uf, EfdDes_);
        const ScalarT z      = Kmx_ * (efd - EfdDes_ * EfdRated_) / Vlow_;

        f[VOEL] = -voel_dot + (-Vlow_ * Math::above(xt, ONE<RealT>) * Math::clamp(z, -ONE<RealT>, ZERO<RealT>) - voel) / TIME_CONSTANT_MINIMUM;
        f[XT]   = -xt_dot + Math::antiwindup(xt, over * Time1_ / tallow + (ONE<RealT> - over) * (active * (ONE<RealT> + xt) - xt), ZERO<RealT>, xmax_) / Time1_;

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
      void Maxex1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Maxex1");

        EfdRated_ = reader.readReal(Params::EfdRated).value_or(EfdRated_);
        Efd1_     = reader.readReal(Params::Efd1).value_or(Efd1_);
        Time1_    = reader.readNonNegative(Params::Time1).value_or(Time1_);
        Efd2_     = reader.readReal(Params::Efd2).value_or(Efd2_);
        Time2_    = reader.readNonNegative(Params::Time2).value_or(Time2_);
        Efd3_     = reader.readReal(Params::Efd3).value_or(Efd3_);
        Time3_    = reader.readNonNegative(Params::Time3).value_or(Time3_);
        EfdDes_   = reader.readReal(Params::EfdDes).value_or(EfdDes_);
        Kmx_      = reader.readReal(Params::Kmx).value_or(Kmx_);
        Vlow_     = reader.readReal(Params::Vlow).value_or(Vlow_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Maxex1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[static_cast<size_t>(Maxex1InternalVariables::VOEL)]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[static_cast<size_t>(Maxex1InternalVariables::XT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Maxex1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Maxex1: Time1, Time2, and Time3 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Maxex1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Time1_ < TIME_CONSTANT_MINIMUM || Time2_ < TIME_CONSTANT_MINIMUM || Time3_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Time1_ = std::max(Time1_, TIME_CONSTANT_MINIMUM);
        Time2_ = std::max(Time2_, TIME_CONSTANT_MINIMUM);
        Time3_ = std::max(Time3_, TIME_CONSTANT_MINIMUM);

        xarm_ = static_cast<RealT>(0.95);
        xmax_ = static_cast<RealT>(1.05);
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
