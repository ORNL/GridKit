/**
 * @file DefiniteTimeRelayImpl.hpp
 * @brief Definite-time relay equations and signal connections.
 */
#pragma once

#include <cmath>
#include <format>
#include <stdexcept>
#include <type_traits>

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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(NUM_STATES);

        ports_.in.template get<DefiniteTimeRelaySignalInputs::mr>().allowComputed();
        ports_.in.template get<DefiniteTimeRelaySignalInputs::mi>().allowComputed();
      }

      template <typename scalar_type, typename index_type>
      DefiniteTimeRelay<scalar_type, index_type>::~DefiniteTimeRelay() = default;

      template <typename scalar_type, typename index_type>
      void DefiniteTimeRelay<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;
        const Model::ParameterReader reader(data, "DefiniteTimeRelay");

        const auto required = [&](Parameter key)
        {
          const auto value = reader.readReal(key);
          if (!value)
          {
            throw std::invalid_argument(std::format("DefiniteTimeRelay: parameter '{}' is required", Utilities::enum_name(key)));
          }
          return *value;
        };

        Mpickup_ = required(Parameter::Mpickup);
        Mref_    = required(Parameter::Mref);
        Ttrip_   = required(Parameter::Ttrip);
        Tr_      = required(Parameter::Tr);
        Ts_      = required(Parameter::Ts);
        s_lock_  = reader.readBool(Parameter::Lockout).value_or(true) ? ONE<RealT> : ZERO<RealT>;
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
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }

        tag_.assign(NUM_STATES, false);
        variable_indices_.resize(NUM_STATES);
        residual_indices_.resize(NUM_STATES);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        if (auto trip_port = ports_.out.template get<DefiniteTimeRelaySignalOutputs::trip>())
        {
          trip_port.link(&y_.getData()[S], &this->getVariableIndex(S));
        }

        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks DefiniteTimeRelay<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("DefiniteTimeRelay");
        checks.check(Mpickup_ > ZERO<RealT>, "Mpickup must be positive");
        checks.check(Mref_ >= ZERO<RealT>, "Mref must be non-negative");
        checks.check(Mpickup_ != Mref_, "Mpickup and Mref must differ");
        checks.check(Ttrip_ > ZERO<RealT>, "Ttrip must be positive");
        checks.check(Tr_ > ZERO<RealT>, "Tr must be positive");
        checks.check(Ts_ > ZERO<RealT>, "Ts must be positive");

        const auto& mr_port   = ports_.in.template get<DefiniteTimeRelaySignalInputs::mr>();
        const auto& mi_port   = ports_.in.template get<DefiniteTimeRelaySignalInputs::mi>();
        const auto& trip_port = ports_.out.template get<DefiniteTimeRelaySignalOutputs::trip>();
        checks.check(mr_port.linked(), "mr requires a linked source");
        checks.check(!mi_port.connected() || mi_port.linked(), "mi signal attached with no linked source");
        checks.check(trip_port.linked(), "trip output must be connected before allocation");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      auto DefiniteTimeRelay<scalar_type, index_type>::measurements() const -> std::array<ScalarT, NUM_INPUTS>
      {
        const auto& mr_port = ports_.in.template get<DefiniteTimeRelaySignalInputs::mr>();
        const auto& mi_port = ports_.in.template get<DefiniteTimeRelaySignalInputs::mi>();
        return {mr_port.readSignal(), mi_port ? mi_port.readSignal() : ScalarT{ZERO<RealT>}};
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          return 1;
        }

        y_.setToZero();
        const auto ws = measurements();

        const std::array<ScalarT, NUM_STATES> zero{};
        evaluateInternalResidual(y_.getData(), zero.data(), nullptr, ws.data(), yp_.getData());
        yp_.setDataUpdated();

        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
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
      [[gnu::always_inline]] inline int DefiniteTimeRelay<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y, const ScalarT* yp, const ScalarT*, const ScalarT* ws, ScalarT* f)
      {
        const ScalarT x  = y[X];
        const ScalarT s  = y[S];
        const ScalarT mr = ws[MR];
        const ScalarT mi = ws[MI];

        const ScalarT d   = (mr * mr + mi * mi - Mpickup_ * Mpickup_) / (Mpickup_ * Mpickup_ - Mref_ * Mref_);
        const ScalarT p   = Math::sigmoid(d);
        const ScalarT f_x = p / Ttrip_ - (ONE<RealT> - p) * x / Tr_;

        f[X] = -yp[X] + (ONE<RealT> - s_lock_ * s) * Math::antiwindup(x, f_x, ZERO<RealT>, ONE<RealT>);
        f[S] = -yp[S] + Math::latch(s, Math::sigmoid(x - ONE<RealT>), (ONE<RealT> - s_lock_) * (ONE<RealT> - p)) / Ts_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::evaluateResidual()
      {
        const auto ws = measurements();
        evaluateInternalResidual(y_.getData(), yp_.getData(), nullptr, ws.data(), f_.getData());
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
        monitor_->set(Variable::m, [this]
                      {
                        const auto [mr, mi] = measurements();
                        return std::sqrt(mr * mr + mi * mi); });
        monitor_->set(Variable::x, [this]
                      { return y_.getData()[X]; });
        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
