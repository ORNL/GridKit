/**
 * @file DegovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DEGOV governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV/Degov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV/DegovData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
        size_   = static_cast<IdxT>(Utilities::enum_size<DegovInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<DegovExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<DegovCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Degov<scalar_type, index_type>::~Degov() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<DegovSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the DEGOV configuration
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

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Degov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};

        const ScalarT err  = -omega;
        const ScalarT ybox = T3_ / T1_ * err;

        y[X1]    = ZERO<RealT>;
        y[X2]    = err;
        y[X3]    = ybox;
        y[X4]    = ybox;
        y[TQ]    = this->toComponentBase(pmech) / (ONE<RealT> + omega);
        y[PMECH] = pmech_;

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
      int Degov<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[TQ] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Degov<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Degov<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Degov<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Degov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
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

        const ScalarT omega = w[OMEGA];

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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Degov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Degov");
        const Model::ParameterReader    reader(data, "Degov");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);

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
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::torque, [this]
                      { return y_.getData()[TQ]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Degov<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<DEGOV_MANIFEST>({&T1_, &T2_, &T5_, &T6_});

        if (T5_ > TIME_CONSTANT_MINIMUM<RealT>)
        {
          lead_ = T4_;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
