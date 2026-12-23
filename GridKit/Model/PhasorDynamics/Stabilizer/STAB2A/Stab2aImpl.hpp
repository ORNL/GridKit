/**
 * @file Stab2aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STAB2A stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB2A/Stab2a.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB2A/Stab2aData.hpp>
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
       * @brief Construct a STAB2A stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Stab2a<scalar_type, index_type>::Stab2a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Stab2aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Stab2a<scalar_type, index_type>::~Stab2a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Stab2a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stab2a<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Stab2aInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Stab2aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Stab2aSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the STAB2A configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stab2a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stab2a");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(T2_ > ZERO<RealT>, "T2 must be positive");
        checks.check(ports_.in.template get<Stab2aSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Stab2aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Stab2aSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Stab2a<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Stab2aInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Stab2aInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Stab2aInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Stab2aInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Stab2aInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Stab2aInternalVariables::X6);
        const auto VSS = static_cast<size_t>(Stab2aInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Stab2a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Stab2aSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Stab2a: initial values must be finite\n";
          return 1;
        }

        const RealT x1  = pelec;
        const RealT x2  = ZERO<RealT>;
        const RealT x3  = ZERO<RealT>;
        const RealT x4  = ZERO<RealT>;
        const RealT x5  = ZERO<RealT>;
        const RealT x6  = ZERO<RealT>;
        const RealT vss = ZERO<RealT>;

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x3;
        y[X4]  = x4;
        y[X5]  = x5;
        y[X6]  = x6;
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
      int Stab2a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(Stab2aInternalVariables::X1);
        const auto X2 = static_cast<size_t>(Stab2aInternalVariables::X2);
        const auto X3 = static_cast<size_t>(Stab2aInternalVariables::X3);
        const auto X4 = static_cast<size_t>(Stab2aInternalVariables::X4);
        const auto X5 = static_cast<size_t>(Stab2aInternalVariables::X5);
        const auto X6 = static_cast<size_t>(Stab2aInternalVariables::X6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Stab2a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Stab2a<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC = static_cast<size_t>(Stab2aExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Stab2aSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Stab2a<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC = static_cast<size_t>(Stab2aExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<Stab2aSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stab2a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Stab2a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(Stab2aInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Stab2aInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Stab2aInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Stab2aInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Stab2aInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Stab2aInternalVariables::X6);
        const auto VSS = static_cast<size_t>(Stab2aInternalVariables::VSS);

        const auto PELEC = static_cast<size_t>(Stab2aExternalVariables::PELEC);

        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT x5  = y[X5];
        const ScalarT x6  = y[X6];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];
        const ScalarT x6_dot = yp[X6];

        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT v1 = K2_ * (pelec - x1);
        const ScalarT v2 = K2_ * (v1 - x2);
        const ScalarT v3 = -K2_ * (v2 - x3);

        f[X1]  = -x1_dot + (pelec - x1) / T2_;
        f[X2]  = -x2_dot + (v1 - x2) / T2_;
        f[X3]  = -x3_dot + (v2 - x3) / T2_;
        f[X4]  = -x4_dot + (K3_ * v3 - x4) / T3_;
        f[X5]  = -x5_dot + (K5_ * (x4 + K4_ * v3) - x5) / T5_;
        f[X6]  = -x6_dot + (K5_ * x5 - x6) / T5_;
        f[VSS] = -vss + Math::clamp(x6, -Hlim_, Hlim_);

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
      void Stab2a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Stab2a");

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        K2_   = reader.readReal(Params::K2).value_or(K2_);
        T2_   = reader.readReal(Params::T2).value_or(T2_);
        K3_   = reader.readReal(Params::K3).value_or(K3_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        K4_   = reader.readReal(Params::K4).value_or(K4_);
        K5_   = reader.readReal(Params::K5).value_or(K5_);
        T5_   = reader.readNonNegative(Params::T5).value_or(T5_);
        Hlim_ = reader.readNonNegative(Params::Hlim).value_or(Hlim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Stab2a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Stab2aInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Stab2a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Stab2a: T3 and T5 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stab2a<scalar_type, index_type>::setDerivedParameters()
      {
        if (T3_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
