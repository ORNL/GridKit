/**
 * @file Maxex1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MAXEX1 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX1/Maxex1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX1/Maxex1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
        size_   = static_cast<IdxT>(Utilities::enum_size<Maxex1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Maxex1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Maxex1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Maxex1<scalar_type, index_type>::~Maxex1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Maxex1SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the MAXEX1 configuration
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

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Maxex1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT efd{efd_};

        const ScalarT uf     = efd / EfdRated_;
        const ScalarT over   = Math::above(uf, Efd1_);
        const ScalarT tallow = Time1_ + Math::linseg(uf, Efd1_, Efd2_, Time2_ - Time1_) + Math::linseg(uf, Efd2_, Efd3_, Time3_ - Time2_);

        y[VOEL] = voel_;
        y[XT]   = over * Time1_ / (tallow * (ONE<RealT> - over));

        w[EFD] = ScalarT{efd_};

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
      int Maxex1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VOEL] = true;
        tag_[XT]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Maxex1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Maxex1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Maxex1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT voel = y[VOEL];
        const ScalarT xt   = y[XT];

        const ScalarT voel_dot = yp[VOEL];
        const ScalarT xt_dot   = yp[XT];

        const ScalarT efd = w[EFD];

        const ScalarT uf     = efd / EfdRated_;
        const ScalarT tallow = Time1_ + Math::linseg(uf, Efd1_, Efd2_, Time2_ - Time1_) + Math::linseg(uf, Efd2_, Efd3_, Time3_ - Time2_);
        const ScalarT over   = Math::above(uf, Efd1_);
        const ScalarT active = Math::above(xt, xarm_) * Math::above(uf, EfdDes_);
        const ScalarT z      = Kmx_ * (efd - EfdDes_ * EfdRated_) / Vlow_;

        f[VOEL] = -voel_dot + (-Vlow_ * Math::above(xt, ONE<RealT>) * Math::clamp(z, -ONE<RealT>, ZERO<RealT>) - voel) / TIME_CONSTANT_MINIMUM<RealT>;
        f[XT]   = -xt_dot + Math::antiwindup(xt, over * Time1_ / tallow + (ONE<RealT> - over) * (active * (ONE<RealT> + xt) - xt), ZERO<RealT>, xmax_) / Time1_;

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
      void Maxex1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Maxex1");
        const Model::ParameterReader    reader(data, "Maxex1");

        voel_ = initial_values.requireReal(InitialValue::voel);
        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);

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
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[XT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Maxex1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<MAXEX1_MANIFEST>({&Time1_, &Time2_, &Time3_});

        xarm_ = static_cast<RealT>(0.95);
        xmax_ = static_cast<RealT>(1.05);
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
