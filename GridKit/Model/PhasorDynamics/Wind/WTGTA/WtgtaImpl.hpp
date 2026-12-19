/**
 * @file WtgtaImpl.hpp
 * @brief WTGTA equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGTA/Wtgta.hpp>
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
      Wtgta<scalar_type, index_type>::Wtgta(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Wtgta<scalar_type, index_type>::~Wtgta() = default;

      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::allocate()
      {
        constexpr auto OMEGAT = static_cast<size_t>(InternalVariablesT::OMEGAT);
        constexpr auto OMEGA  = static_cast<size_t>(InternalVariablesT::OMEGA);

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
        if (auto port = ports_.out.template get<WtgtaSignalOutputs::tspeed>())
        {
          port.link(&y[OMEGAT], &this->getVariableIndex(static_cast<IdxT>(OMEGAT)));
        }
        if (auto port = ports_.out.template get<WtgtaSignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &this->getVariableIndex(static_cast<IdxT>(OMEGA)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgta<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgta");
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        checks.check(std::isfinite(va_component_base_) && va_component_base_ > 0, "component power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(this->freq_system_base_ > 0, "system frequency must be positive");
        checks.check(Ht_ > 0 && Hg_ > 0, "Ht and Hg must be positive");
        checks.check(Dshaft_ >= 0 && Kshaft_ > 0, "Dshaft must be nonnegative and Kshaft positive");

        return checks;
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::initialize()
      {
        constexpr auto OMEGAT     = static_cast<size_t>(InternalVariablesT::OMEGAT);
        constexpr auto DELTASHAFT = static_cast<size_t>(InternalVariablesT::DELTASHAFT);
        constexpr auto OMEGA      = static_cast<size_t>(InternalVariablesT::OMEGA);
        constexpr auto DELTA      = static_cast<size_t>(InternalVariablesT::DELTA);
        constexpr auto TSHAFT     = static_cast<size_t>(InternalVariablesT::TSHAFT);

        if (!this->readyToInitialize("Wtgta"))
          return 1;
        const ScalarT ws[] = {ScalarT{pe_}, ScalarT{pmech_}};
        ScalarT       y[Utilities::enum_size<InternalVariablesT>()]{};
        if (speed_ <= -1 || tspeed_ <= -1 || std::abs(tspeed_ - speed_) > INITIAL_STATE_TOLERANCE<RealT> || std::abs(pe_ - pmech_) > INITIAL_STATE_TOLERANCE<RealT>)
        {
          Log::error() << "WTGTA: inconsistent shaft operating point\n";
          return 1;
        }
        const RealT omega_base = 2 * std::numbers::pi_v<RealT> * this->freq_system_base_;
        const RealT torque     = this->toComponentBase(pe_) / (1 + speed_);
        omega_ref_             = speed_;
        y[DELTA]               = 0;
        y[OMEGAT]              = tspeed_;
        y[DELTASHAFT]          = torque * omega_base / Kshaft_;
        y[OMEGA]               = speed_;
        y[TSHAFT]              = torque;

        return this->finishInitialization(*this, y, nullptr, ws);
      }

      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::tagDifferentiable()
      {
        constexpr auto OMEGAT     = static_cast<size_t>(InternalVariablesT::OMEGAT);
        constexpr auto DELTASHAFT = static_cast<size_t>(InternalVariablesT::DELTASHAFT);
        constexpr auto OMEGA      = static_cast<size_t>(InternalVariablesT::OMEGA);
        constexpr auto DELTA      = static_cast<size_t>(InternalVariablesT::DELTA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OMEGAT]     = true;
        tag_[DELTASHAFT] = true;
        tag_[OMEGA]      = true;
        tag_[DELTA]      = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto PE    = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto PMECH = static_cast<size_t>(ExternalVariablesT::PMECH);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgtaSignalInputs::pe>())
          ws_indices_[PE] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<WtgtaSignalInputs::pmech>())
          ws_indices_[PMECH] = port.signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgta<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto PE    = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto PMECH = static_cast<size_t>(ExternalVariablesT::PMECH);

        auto* ws = ws_.getData();
        ws[PE]   = pe_;
        if (auto port = ports_.in.template get<WtgtaSignalInputs::pe>())
          ws[PE] = port.readSignal();
        ws[PMECH] = pmech_;
        if (auto port = ports_.in.template get<WtgtaSignalInputs::pmech>())
          ws[PMECH] = port.readSignal();
        evaluateInternalResidual(y_.getData(), yp_.getData(), nullptr, ws, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int Wtgta<scalar_type, index_type>::evaluateInternalResidual(const ScalarT* y, [[maybe_unused]] const ScalarT* yp, [[maybe_unused]] const ScalarT* wb, const ScalarT* ws, ScalarT* f)
      {
        constexpr auto OMEGAT     = static_cast<size_t>(InternalVariablesT::OMEGAT);
        constexpr auto DELTASHAFT = static_cast<size_t>(InternalVariablesT::DELTASHAFT);
        constexpr auto OMEGA      = static_cast<size_t>(InternalVariablesT::OMEGA);
        constexpr auto DELTA      = static_cast<size_t>(InternalVariablesT::DELTA);
        constexpr auto TSHAFT     = static_cast<size_t>(InternalVariablesT::TSHAFT);
        constexpr auto PE         = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto PMECH      = static_cast<size_t>(ExternalVariablesT::PMECH);

        const RealT   omega_base = 2 * std::numbers::pi_v<RealT> * this->freq_system_base_;
        const ScalarT slip       = y[OMEGAT] - y[OMEGA];
        const ScalarT tm         = this->toComponentBase(ws[PMECH]) / (ONE<RealT> + y[OMEGAT]);
        const ScalarT te         = this->toComponentBase(ws[PE]) / (ONE<RealT> + y[OMEGA]);

        f[OMEGAT]     = -yp[OMEGAT] + (tm - y[TSHAFT]) / (2 * Ht_);
        f[DELTASHAFT] = -yp[DELTASHAFT] + omega_base * slip;
        f[OMEGA]      = -yp[OMEGA] + (y[TSHAFT] - te) / (2 * Hg_);
        f[DELTA]      = -yp[DELTA] + omega_base * (y[OMEGA] - omega_ref_);
        f[TSHAFT]     = -y[TSHAFT] + (Kshaft_ / omega_base) * y[DELTASHAFT] + Dshaft_ * slip;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Wtgta<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Wtgta");
        mva_    = parameters.requireReal(Params::mva);
        Ht_     = parameters.requireReal(Params::Ht);
        Hg_     = parameters.requireReal(Params::Hg);
        Dshaft_ = parameters.requireReal(Params::Dshaft);
        Kshaft_ = parameters.requireReal(Params::Kshaft);
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Wtgta");
          pe_                       = initial_values.requireReal(InitialValue::pe);
          pmech_                    = initial_values.requireReal(InitialValue::pmech);
          tspeed_                   = initial_values.requireReal(InitialValue::tspeed);
          speed_                    = initial_values.requireReal(InitialValue::speed);
          this->has_initial_values_ = true;
        }
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgta<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Wtgta<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto OMEGAT     = static_cast<size_t>(InternalVariablesT::OMEGAT);
        constexpr auto DELTASHAFT = static_cast<size_t>(InternalVariablesT::DELTASHAFT);
        constexpr auto OMEGA      = static_cast<size_t>(InternalVariablesT::OMEGA);
        constexpr auto DELTA      = static_cast<size_t>(InternalVariablesT::DELTA);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::tspeed, [this]
                      { return y_.getData()[OMEGAT]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[OMEGA]; });
        monitor_->set(Variable::shaftangle, [this]
                      { return y_.getData()[DELTASHAFT]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[DELTA]; });
      }
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
