/**
 * @file Tgov1Impl.hpp
 * @brief Definition of the steady state of Tgov1.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/Tgov1/Tgov1.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Tgov1<scalar_type, index_type>::Tgov1(const ModelDataT& data)
        : ComponentT(std::type_identity<Tgov1>{}, data.id)
      {
        using Params = Tgov1Parameters;
        const Model::ParameterReader reader(data, "Tgov1");

        this->setComponentBase(reader.readReal(Params::Trate).value_or(100.0) * static_cast<RealT>(1.0e6));
        R_     = reader.readReal(Params::R).value_or(R_);
        Pvmin_ = reader.readReal(Params::Pvmin).value_or(Pvmin_);
        Pvmax_ = reader.readReal(Params::Pvmax).value_or(Pvmax_);
        Dt_    = reader.readReal(Params::Dt).value_or(Dt_);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov1");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "Trate must be finite and positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must not exceed Pvmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::tagInequality()
      {
        const auto VALVE = static_cast<size_t>(Tgov1InternalConstraints::VALVE);

        this->tag_[VALVE] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::initialize()
      {
        const auto VALVE = static_cast<size_t>(Tgov1InternalConstraints::VALVE);

        this->g_lower_.getData()[VALVE] = Pvmin_;
        this->g_upper_.getData()[VALVE] = Pvmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Tgov1<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto PM        = static_cast<size_t>(Tgov1InternalVariables::PM);
        const auto OMEGA     = static_cast<size_t>(Tgov1ExternalVariables::OMEGA);
        const auto PREF      = static_cast<size_t>(Tgov1ExternalVariables::PREF);
        const auto REFERENCE = static_cast<size_t>(Tgov1InternalConstraints::REFERENCE);
        const auto VALVE     = static_cast<size_t>(Tgov1InternalConstraints::VALVE);

        const ScalarT omega = external[OMEGA];
        const ScalarT pv    = this->toComponentBase(x[PM]) + Dt_ * omega;

        g[REFERENCE] = -external[PREF] + this->toSystemBase(omega + R_ * pv);
        g[VALVE]     = pv;
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
