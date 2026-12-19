/**
 * @file PmuImpl.hpp
 * @brief PMU equations and initialization.
 */
#pragma once
#include <cmath>
#include <numbers>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Measurement/PMU/Pmu.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      Pmu<scalar_type, index_type>::Pmu(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Pmu<scalar_type, index_type>::~Pmu() = default;

      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::allocate()
      {
        constexpr auto FREQ = static_cast<size_t>(InternalVariablesT::FREQ);

        if (!allocated_)
          this->allocateVectors(size_);
        const auto size = static_cast<size_t>(size_);
        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }
        wb_.resize(2);
        wb_.setToZero();
        auto* y = y_.getData();
        if (auto port = ports_.out.template get<PmuSignalOutputs::freq>())
        {
          port.link(&y[FREQ], &this->getVariableIndex(static_cast<IdxT>(FREQ)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pmu<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pmu");
        bus_ports_.verify(checks);
        checks.check(std::isfinite(freq_system_base_) && freq_system_base_ > 0, "system frequency base must be positive");
        checks.check(T_ > 0, "T must be positive");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::initialize()
      {
        if (!this->readyToInitialize("Pmu"))
          return 1;

        const auto&   bus  = bus_ports_.template get<PmuBuses::bus>();
        const ScalarT wb[] = {bus->initialVr(), bus->initialVi()};
        if (wb[0] == ZERO<RealT> && wb[1] == ZERO<RealT>)
        {
          Log::error() << "Pmu: initial bus voltage must be nonzero\n";
          return 1;
        }

        const ScalarT y[] = {std::atan2(wb[1], wb[0]), ScalarT{freq_}};
        return this->finishInitialization(*this, y, wb, nullptr);
      }

      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[static_cast<size_t>(InternalVariablesT::X)] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pmu<scalar_type, index_type>::evaluateResidual()
      {
        const auto& bus = bus_ports_.template get<PmuBuses::bus>();
        auto*       wb  = wb_.getData();
        wb[0]           = bus->Vr();
        wb[1]           = bus->Vi();
        evaluateInternalResidual<ScalarT>(y_.getData(), yp_.getData(), wb, nullptr, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline int Pmu<scalar_type, index_type>::evaluateInternalResidual(const ValueT* y, const ValueT* yp, const ValueT* wb, [[maybe_unused]] const ValueT* ws, ValueT* f)
      {
        constexpr auto X      = static_cast<size_t>(InternalVariablesT::X);
        constexpr auto FREQ   = static_cast<size_t>(InternalVariablesT::FREQ);
        constexpr auto two_pi = TWO<RealT> * std::numbers::pi_v<RealT>;

        const ValueT c  = std::cos(y[X]);
        const ValueT s  = std::sin(y[X]);
        const ValueT vr = wb[0], vi = wb[1];
        const ValueT d = vr * c + vi * s;
        const ValueT q = vi * c - vr * s;

        // Hold the angle at zero voltage without differentiating atan2(0, 0).
        const RealT  valid      = static_cast<RealT>(vr != ZERO<RealT> || vi != ZERO<RealT>);
        const ValueT rate       = std::atan2(valid * q, d + (ONE<RealT> - valid)) / T_;
        const RealT  omega_base = two_pi * freq_system_base_;
        f[X]                    = -yp[X] + rate;
        f[FREQ]                 = -y[FREQ] + ONE<RealT> + rate / omega_base;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Pmu<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Pmu");
        T_ = parameters.readReal(Params::T).value_or(T_);

        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Pmu");
          freq_                     = initial_values.requireReal(InitialValue::freq);
          this->has_initial_values_ = true;
        }
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pmu<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Pmu<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto FREQ = static_cast<size_t>(InternalVariablesT::FREQ);
        monitor_->set(PmuMonitorableVariables::freq, [this]
                      { return y_.getData()[FREQ]; });
      }
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit
