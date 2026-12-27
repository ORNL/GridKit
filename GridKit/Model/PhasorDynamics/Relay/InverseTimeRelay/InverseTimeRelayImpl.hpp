#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/InverseTimeRelay/InverseTimeRelay.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      InverseTimeRelay<scalar_type, index_type>::InverseTimeRelay(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<InverseTimeRelayInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<InverseTimeRelayExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<InverseTimeRelayCouplingTerms>());

        this->initialize_derivatives_ = true;
        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      InverseTimeRelay<scalar_type, index_type>::~InverseTimeRelay() = default;

      template <typename scalar_type, typename index_type>
      void InverseTimeRelay<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "InverseTimeRelay");

        Ipickup_  = reader.readReal(Parameter::Ipickup).value_or(Ipickup_);
        TD_       = reader.readReal(Parameter::TD).value_or(TD_);
        A_        = reader.readReal(Parameter::A).value_or(A_);
        B_        = reader.readReal(Parameter::B).value_or(B_);
        exponent_ = reader.readReal(Parameter::alpha).value_or(exponent_);
        tr_       = reader.readReal(Parameter::tr).value_or(tr_);
        Ts_       = reader.readReal(Parameter::Ts).value_or(Ts_);
      }

      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<InverseTimeRelaySignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks InverseTimeRelay<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("InverseTimeRelay");

        checks.check(Ipickup_ > ZERO<RealT>, "Ipickup is required and must be positive");
        checks.check(TD_ > ZERO<RealT>, "TD is required and must be positive");
        checks.check(A_ > ZERO<RealT>, "A is required and must be positive");
        checks.check(B_ >= ZERO<RealT>, "B is required and must be nonnegative");
        checks.check(exponent_ > ZERO<RealT>, "alpha is required and must be positive");
        checks.check(tr_ > ZERO<RealT>, "tr is required and must be positive");
        checks.check(Ts_ > ZERO<RealT>, "Ts is required and must be positive");

        checks.check(ports_.in.template get<InverseTimeRelaySignalInputs::ir>().linked(), "ir requires a linked source");
        checks.check(ports_.in.template get<InverseTimeRelaySignalInputs::ii>().linked(), "ii requires a linked source");
        checks.check(ports_.out.template get<InverseTimeRelaySignalOutputs::trip>().linked(), "trip output is required");

        return checks;
      }

      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::setSignalIndices()
      {
        auto* w_indices = w_indices_.getData();

        w_indices[IR] = ports_.in.template get<InverseTimeRelaySignalInputs::ir>().getSignalIndex();
        w_indices[II] = ports_.in.template get<InverseTimeRelaySignalInputs::ii>().getSignalIndex();

        w_indices_.setDataUpdated();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      void InverseTimeRelay<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        w[IR] = ports_.in.template get<InverseTimeRelaySignalInputs::ir>().readSignal();
        w[II] = ports_.in.template get<InverseTimeRelaySignalInputs::ii>().readSignal();

        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::initialize()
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
      int InverseTimeRelay<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[X] = true;
        tag_[S] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int InverseTimeRelay<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT d  = (w[IR] * w[IR] + w[II] * w[II]) / (Ipickup_ * Ipickup_) - ONE<RealT>;
        const ScalarT p  = Math::sigmoid(d);
        const ScalarT K  = std::exp(HALF<RealT> * exponent_ * std::log1p(p * d)) - ONE<RealT>;
        const ScalarT fx = K / (TD_ * (A_ + B_ * Math::ramp(K))) + (ONE<RealT> - p) * d / (TD_ * tr_);

        f[X] = -yp[X] + (ONE<RealT> - y[S]) * Math::antiwindup(y[X], fx, ZERO<RealT>, ONE<RealT>);
        f[S] = -yp[S] + Math::latch(y[S], Math::sigmoid(y[X] - ONE<RealT>), ScalarT{0.0}) / Ts_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::evaluateResidual()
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
      const Model::VariableMonitorBase* InverseTimeRelay<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void InverseTimeRelay<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::im,
            [this]
            {
              const auto* w = w_.getData();
              return std::sqrt(w[IR] * w[IR] + w[II] * w[II]);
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
