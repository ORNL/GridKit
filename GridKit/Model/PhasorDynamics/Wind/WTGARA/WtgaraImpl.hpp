/**
 * @file WtgaraImpl.hpp
 * @brief WTGARA equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGARA/Wtgara.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      Wtgara<scalar_type, index_type>::Wtgara(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Wtgara<scalar_type, index_type>::~Wtgara() = default;

      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::allocate()
      {
        constexpr auto PMECH = static_cast<size_t>(InternalVariablesT::PMECH);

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
        const auto signal_size = Utilities::enum_size<ExternalVariablesT>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);
        auto* y = y_.getData();
        if (auto port = ports_.out.template get<WtgaraSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &this->getVariableIndex(static_cast<IdxT>(PMECH)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgara<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgara");
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        checks.check(std::isfinite(va_component_base_) && va_component_base_ > 0, "component power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(Ka_ >= 0, "Ka must be nonnegative");

        return checks;
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::initialize()
      {
        constexpr auto PMECH = static_cast<size_t>(InternalVariablesT::PMECH);

        if (!this->readyToInitialize("Wtgara"))
          return 1;
        const ScalarT ws[] = {ScalarT{pitch_}};
        ScalarT       y[Utilities::enum_size<InternalVariablesT>()]{};
        theta_ref_ = pitch_;
        pmech_ref_ = this->toComponentBase(pmech_);
        y[PMECH]   = pmech_;

        return this->finishInitialization(*this, y, nullptr, ws);
      }

      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto PITCH = static_cast<size_t>(ExternalVariablesT::PITCH);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgaraSignalInputs::pitch>())
          ws_indices_[PITCH] = port.signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgara<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto PITCH = static_cast<size_t>(ExternalVariablesT::PITCH);

        auto* ws  = ws_.getData();
        ws[PITCH] = pitch_;
        if (auto port = ports_.in.template get<WtgaraSignalInputs::pitch>())
          ws[PITCH] = port.readSignal();
        evaluateInternalResidual(y_.getData(), yp_.getData(), nullptr, ws, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int Wtgara<scalar_type, index_type>::evaluateInternalResidual(const ScalarT* y, [[maybe_unused]] const ScalarT* yp, [[maybe_unused]] const ScalarT* wb, const ScalarT* ws, ScalarT* f)
      {
        constexpr auto PMECH = static_cast<size_t>(InternalVariablesT::PMECH);
        constexpr auto PITCH = static_cast<size_t>(ExternalVariablesT::PITCH);

        const ScalarT theta = ws[PITCH];
        f[PMECH]            = -this->toComponentBase(y[PMECH]) + pmech_ref_ - Ka_ * theta * (theta - theta_ref_);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Wtgara<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Wtgara");
        mva_ = parameters.requireReal(Params::mva);
        Ka_  = parameters.readReal(Params::Ka).value_or(Ka_);
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Wtgara");
          pitch_                    = initial_values.requireReal(InitialValue::pitch);
          pmech_                    = initial_values.requireReal(InitialValue::pmech);
          this->has_initial_values_ = true;
        }
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgara<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Wtgara<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto PMECH = static_cast<size_t>(InternalVariablesT::PMECH);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
      }
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
