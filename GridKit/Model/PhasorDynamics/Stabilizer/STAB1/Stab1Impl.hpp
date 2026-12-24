/**
 * @file Stab1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STAB1 stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB1/Stab1.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB1/Stab1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
        size_   = static_cast<IdxT>(Utilities::enum_size<Stab1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Stab1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Stab1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Stab1<scalar_type, index_type>::~Stab1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Stab1SignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the STAB1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stab1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stab1");

        checks.check(ports_.in.template get<Stab1SignalInputs::speed>().connected(), "speed input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Stab1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};

        y[X1]  = omega;
        y[X2]  = ZERO<RealT>;
        y[X3]  = ZERO<RealT>;
        y[VSS] = output_;

        w[OMEGA] = ScalarT{speed_};

        w_.setDataUpdated();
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
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Stab1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Stab1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stab1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Stab1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];

        const ScalarT omega = w[OMEGA];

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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Stab1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Stab1");
        const Model::ParameterReader    reader(data, "Stab1");

        output_ = initial_values.requireReal(InitialValue::output);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);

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
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stab1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<STAB1_MANIFEST>({&T_, &T3_, &T4_});
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
