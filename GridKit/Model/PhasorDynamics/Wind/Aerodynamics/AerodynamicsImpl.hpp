/**
 * @file AerodynamicsImpl.hpp
 * @brief Aerodynamics equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/Aerodynamics/Aerodynamics.hpp>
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
      Aerodynamics<scalar_type, index_type>::Aerodynamics(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Aerodynamics<scalar_type, index_type>::~Aerodynamics() = default;

      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::allocate()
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
        if (auto port = ports_.out.template get<AerodynamicsSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &this->getVariableIndex(static_cast<IdxT>(PMECH)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Aerodynamics<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Aerodynamics");
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(radius_ > 0, "radius must be positive");
        checks.check(rho_ > 0, "rho must be positive");
        checks.check(omega_rated_ > 0, "omega_rated must be positive");
        checks.check(turbines_ > 0 && std::in_range<long int>(turbines_), "turbines must be a positive integer");
        checks.check(cutin_ > 0 && cutout_ >= cutin_ + 2, "cutin must be positive and cutout at least 2 m/s higher");

        return checks;
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::initialize()
      {
        constexpr auto PMECH = static_cast<size_t>(InternalVariablesT::PMECH);

        if (!this->readyToInitialize("Aerodynamics"))
          return 1;
        const auto& wind = ports_.in[AerodynamicsSignalInputs::windspeed];
        if (wind && wind.signalVariableIndex() == INVALID_INDEX<IdxT>
            && std::abs(static_cast<RealT>(wind.readSignal()) - windspeed_) > INITIAL_STATE_TOLERANCE<RealT>)
        {
          Log::error() << "Aerodynamics: wind input at t = 0 disagrees with windspeed\n";
          return 1;
        }
        if (windspeed_ < 0 || tspeed_ <= -1 || pitch_ < 0)
        {
          Log::error() << "Aerodynamics: infeasible wind speed, turbine speed or pitch\n";
          return 1;
        }
        const ScalarT ws[] = {ScalarT{windspeed_}, ScalarT{tspeed_}, ScalarT{pitch_}};
        ScalarT       y[Utilities::enum_size<InternalVariablesT>()]{};
        y[PMECH] = pmech_;

        return this->finishInitialization(*this, y, nullptr, ws);
      }

      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto WINDSPEED = static_cast<size_t>(ExternalVariablesT::WINDSPEED);
        constexpr auto OMEGAT    = static_cast<size_t>(ExternalVariablesT::OMEGAT);
        constexpr auto PITCH     = static_cast<size_t>(ExternalVariablesT::PITCH);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<AerodynamicsSignalInputs::windspeed>())
          ws_indices_[WINDSPEED] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<AerodynamicsSignalInputs::tspeed>())
          ws_indices_[OMEGAT] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<AerodynamicsSignalInputs::pitch>())
          ws_indices_[PITCH] = port.signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Aerodynamics<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto WINDSPEED = static_cast<size_t>(ExternalVariablesT::WINDSPEED);
        constexpr auto OMEGAT    = static_cast<size_t>(ExternalVariablesT::OMEGAT);
        constexpr auto PITCH     = static_cast<size_t>(ExternalVariablesT::PITCH);

        auto* ws      = ws_.getData();
        ws[WINDSPEED] = windSpeed();
        ws[OMEGAT]    = tspeed_;
        if (auto port = ports_.in.template get<AerodynamicsSignalInputs::tspeed>())
          ws[OMEGAT] = port.readSignal();
        ws[PITCH] = pitch_;
        if (auto port = ports_.in.template get<AerodynamicsSignalInputs::pitch>())
          ws[PITCH] = port.readSignal();
        evaluateInternalResidual<ScalarT>(y_.getData(), yp_.getData(), nullptr, ws, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline int Aerodynamics<scalar_type, index_type>::evaluateInternalResidual(const ValueT* y, [[maybe_unused]] const ValueT* yp, [[maybe_unused]] const ValueT* wb, const ValueT* ws, ValueT* f)
      {
        constexpr auto PMECH     = static_cast<size_t>(InternalVariablesT::PMECH);
        constexpr auto WINDSPEED = static_cast<size_t>(ExternalVariablesT::WINDSPEED);
        constexpr auto OMEGAT    = static_cast<size_t>(ExternalVariablesT::OMEGAT);
        constexpr auto PITCH     = static_cast<size_t>(ExternalVariablesT::PITCH);

        // Keep the same signal dependencies in parked and generating conditions.
        const auto positive = [](const ValueT& x)
        { return 0.5 * (x + std::abs(x)); };
        const auto transition = [&positive](const ValueT& x)
        {
          const ValueT u = positive(x) - positive(x - 1);
          return u * u * (3 - 2 * u);
        };
        const ValueT v         = ws[WINDSPEED];
        const ValueT theta     = positive(ws[PITCH]);
        const ValueT lambda    = radius_ * omega_rated_ * (1 + ws[OMEGAT]) / Math::max(v, cutin_);
        const ValueT z         = 1 / Math::max(lambda + 0.08 * theta, 0.01) - 0.035 / (1 + theta * theta * theta);
        const ValueT cp        = positive(0.5176 * (116 * z - 0.4 * theta - 5) * std::exp(-21 * z) + 0.0068 * lambda);
        const ValueT operating = transition(v - cutin_) * transition(cutout_ - v);
        f[PMECH]               = -y[PMECH] + 0.5 * rho_ * area_ * v * v * v * cp * operating / va_system_base_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Aerodynamics<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Aerodynamics");
        radius_      = parameters.requireReal(Params::radius);
        rho_         = parameters.readReal(Params::rho).value_or(rho_);
        omega_rated_ = parameters.requireReal(Params::omega_rated);
        turbines_    = parameters.readInteger(Params::turbines).value_or(turbines_);
        cutin_       = parameters.readReal(Params::cutin).value_or(cutin_);
        cutout_      = parameters.readReal(Params::cutout).value_or(cutout_);
        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Aerodynamics");
          windspeed_                = initial_values.requireReal(InitialValue::windspeed);
          tspeed_                   = initial_values.requireReal(InitialValue::tspeed);
          pitch_                    = initial_values.requireReal(InitialValue::pitch);
          pmech_                    = initial_values.requireReal(InitialValue::pmech);
          this->has_initial_values_ = true;
        }
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Aerodynamics<scalar_type, index_type>::setDerivedParameters()
      {
        area_ = static_cast<RealT>(turbines_) * std::numbers::pi_v<RealT> * radius_ * radius_;
      }

      template <typename scalar_type, typename index_type>
      auto Aerodynamics<scalar_type, index_type>::windSpeed() const -> ScalarT
      {
        const auto& port = ports_.in[AerodynamicsSignalInputs::windspeed];
        return port ? port.readSignal() : ScalarT{windspeed_};
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Aerodynamics<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Aerodynamics<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto PMECH = static_cast<size_t>(InternalVariablesT::PMECH);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::windspeed, [this]
                      { return windSpeed(); });
        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
      }
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
