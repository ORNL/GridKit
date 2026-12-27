#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/DefiniteTimeRelay/DefiniteTimeRelay.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      DefiniteTimeRelay<scalar_type, index_type>::DefiniteTimeRelay(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<DefiniteTimeRelayInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<DefiniteTimeRelayExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<DefiniteTimeRelayCouplingTerms>());

        this->initialize_derivatives_ = true;
        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      DefiniteTimeRelay<scalar_type, index_type>::~DefiniteTimeRelay() = default;

      template <typename scalar_type, typename index_type>
      void DefiniteTimeRelay<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "DefiniteTimeRelay");

        Mpickup_ = reader.readReal(Parameter::Mpickup).value_or(Mpickup_);
        Mref_    = reader.readReal(Parameter::Mref).value_or(Mref_);
        Ttrip_   = reader.readReal(Parameter::Ttrip).value_or(Ttrip_);
        Tr_      = reader.readReal(Parameter::Tr).value_or(Tr_);
        Ts_      = reader.readReal(Parameter::Ts).value_or(Ts_);

        if (!reader.readBool(Parameter::Lockout).value_or(true))
        {
          lockout_ = ZERO<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<DefiniteTimeRelaySignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks DefiniteTimeRelay<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("DefiniteTimeRelay");

        checks.check(Mpickup_ > ZERO<RealT>, "Mpickup is required and must be positive");
        checks.check(Mref_ >= ZERO<RealT>, "Mref is required and must be nonnegative");
        checks.check(Mpickup_ != Mref_, "Mpickup and Mref must differ");
        checks.check(Ttrip_ > ZERO<RealT>, "Ttrip is required and must be positive");
        checks.check(Tr_ > ZERO<RealT>, "Tr is required and must be positive");
        checks.check(Ts_ > ZERO<RealT>, "Ts is required and must be positive");

        checks.check(ports_.in.template get<DefiniteTimeRelaySignalInputs::mr>().linked(), "mr requires a linked source");
        if (auto port = ports_.in.template get<DefiniteTimeRelaySignalInputs::mi>())
        {
          checks.check(port.linked(), "mi requires a linked source");
        }
        checks.check(ports_.out.template get<DefiniteTimeRelaySignalOutputs::trip>().linked(), "trip output is required");

        return checks;
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::setSignalIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);
        auto* w_indices = w_indices_.getData();

        w_indices[MR] = ports_.in.template get<DefiniteTimeRelaySignalInputs::mr>().getSignalIndex();
        if (auto port = ports_.in.template get<DefiniteTimeRelaySignalInputs::mi>())
        {
          w_indices[MI] = port.getSignalIndex();
        }

        w_indices_.setDataUpdated();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      void DefiniteTimeRelay<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        w[MR] = ports_.in.template get<DefiniteTimeRelaySignalInputs::mr>().readSignal();
        if (auto port = ports_.in.template get<DefiniteTimeRelaySignalInputs::mi>())
        {
          w[MI] = port.readSignal();
        }

        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          return 1;
        }

        y_.setToZero();
        yp_.setToZero();

        // A system first initializes all trip states and computes their input signals.
        if (this->parent_ == nullptr)
        {
          gather();
          evaluateResidual();
          yp_.copyFromExternal(f_);
        }

        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[X] = true;
        tag_[S] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int DefiniteTimeRelay<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT d     = (w[MR] * w[MR] + w[MI] * w[MI] - Mpickup_ * Mpickup_) / (Mpickup_ * Mpickup_ - Mref_ * Mref_);
        const ScalarT p     = Math::sigmoid(d);
        const ScalarT fx    = p / Ttrip_ - (ONE<RealT> - p) * y[X] / Tr_;
        const ScalarT reset = (ONE<RealT> - lockout_) * (ONE<RealT> - p);

        f[X] = -yp[X] + (ONE<RealT> - lockout_ * y[S]) * Math::antiwindup(y[X], fx, ZERO<RealT>, ONE<RealT>);
        f[S] = -yp[S] + Math::latch(y[S], Math::sigmoid(y[X] - ONE<RealT>), reset) / Ts_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::evaluateResidual()
      {
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* w  = w_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, w, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* DefiniteTimeRelay<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void DefiniteTimeRelay<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::m,
            [this]
            {
              const auto* w = w_.getData();
              return std::sqrt(w[MR] * w[MR] + w[MI] * w[MI]);
            });
        monitor_->set(
            Variable::x,
            [this]
            {
              const auto* y = y_.getData();
              return y[X];
            });
        monitor_->set(
            Variable::trip,
            [this]
            {
              const auto* y = y_.getData();
              return y[S];
            });
      }

    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
