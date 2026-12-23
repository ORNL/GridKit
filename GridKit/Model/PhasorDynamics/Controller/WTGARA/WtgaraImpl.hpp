/**
 * @file WtgaraImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGARA aerodynamic model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGARA/Wtgara.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGARA/WtgaraData.hpp>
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
       * @brief Construct a WTGARA aerodynamic from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgara<scalar_type, index_type>::Wtgara(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WtgaraInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wtgara<scalar_type, index_type>::~Wtgara()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(WtgaraInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WtgaraExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WtgaraSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WTGARA configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgara<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgara");

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ports_.out.template get<WtgaraSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<WtgaraSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WtgaraSignalInputs::theta>("theta");
        check_attached_signal.template operator()<WtgaraSignalInputs::pm0>("pm0");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::initialize()
      {
        const auto PMECH = static_cast<size_t>(WtgaraInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wtgara: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        ret = std::isfinite(pmech);
        if (!ret)
        {
          Log::error() << "Wtgara: initial values must be finite\n";
          return 1;
        }

        theta_set_ = Theta_;
        if (auto port = ports_.in.template get<WtgaraSignalInputs::theta>())
        {
          port.writeValue(theta_set_);
        }
        pm0_set_ = this->toSystemBase(this->toComponentBase(pmech));
        if (auto port = ports_.in.template get<WtgaraSignalInputs::pm0>())
        {
          port.writeValue(pm0_set_);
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
      int Wtgara<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::setSignalIndices()
      {
        const auto THETA = static_cast<size_t>(WtgaraExternalVariables::THETA);
        const auto PM0   = static_cast<size_t>(WtgaraExternalVariables::PM0);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgaraSignalInputs::theta>())
        {
          ws_indices_[THETA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WtgaraSignalInputs::pm0>())
        {
          ws_indices_[PM0] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::evaluateResidual()
      {
        const auto THETA = static_cast<size_t>(WtgaraExternalVariables::THETA);
        const auto PM0   = static_cast<size_t>(WtgaraExternalVariables::PM0);

        auto* ws = ws_.getData();

        ws[THETA] = theta_set_;
        ws[PM0]   = pm0_set_;

        if (auto port = ports_.in.template get<WtgaraSignalInputs::theta>())
        {
          ws[THETA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WtgaraSignalInputs::pm0>())
        {
          ws[PM0] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgara<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wtgara<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PMECH = static_cast<size_t>(WtgaraInternalVariables::PMECH);

        const auto THETA = static_cast<size_t>(WtgaraExternalVariables::THETA);
        const auto PM0   = static_cast<size_t>(WtgaraExternalVariables::PM0);

        const ScalarT pmech = y[PMECH];

        const ScalarT theta = ws[THETA];
        const ScalarT pm0   = this->toComponentBase(ws[PM0]);

        f[PMECH] = -this->toComponentBase(pmech) + pm0 - Ka_ * theta * (theta - Theta_);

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
      void Wtgara<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wtgara");

        Ka_      = reader.readReal(Params::Ka).value_or(Ka_);
        Theta_   = reader.readNonNegative(Params::Theta).value_or(Theta_);
        MVABase_ = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgara<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(WtgaraInternalVariables::PMECH)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgara<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
