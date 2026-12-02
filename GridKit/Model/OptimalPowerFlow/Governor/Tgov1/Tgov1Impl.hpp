/**
 * @file Tgov1Impl.hpp
 * @brief Definition of an optimal power flow steam turbine-governor.
 */

#pragma once

#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/Tgov1/Tgov1.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      Tgov1<scalar_type, index_type>::Tgov1(const ModelDataT& data)
        : ComponentT(std::type_identity<Tgov1>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov1");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must be less than or equal to Pvmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::tagInequality()
      {
        const auto VALVE   = static_cast<size_t>(Tgov1InternalConstraints::VALVE);
        const auto TURBINE = static_cast<size_t>(Tgov1InternalConstraints::TURBINE);

        tag_[VALVE]   = false;
        tag_[TURBINE] = false;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::initialize()
      {
        const auto PV = static_cast<size_t>(Tgov1InternalVariables::PV);

        x_lower_.getData()[PV] = Pvmin_;
        x_upper_.getData()[PV] = Pvmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Tgov1<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto PV      = static_cast<size_t>(Tgov1InternalVariables::PV);
        const auto PREF    = static_cast<size_t>(Tgov1InternalVariables::PREF);
        const auto PM      = static_cast<size_t>(Tgov1ExternalVariables::PM);
        const auto VALVE   = static_cast<size_t>(Tgov1InternalConstraints::VALVE);
        const auto TURBINE = static_cast<size_t>(Tgov1InternalConstraints::TURBINE);

        g[VALVE]   = -x[PV] + x[PREF] / R_;
        g[TURBINE] = -this->toComponentBase(external[PM]) + x[PV];
      }

      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Governor::Tgov1Parameters;

        const Model::ParameterReader reader(data, "Tgov1");

        Trate_ = reader.readReal(Params::Trate).value_or(Trate_);
        R_     = reader.readReal(Params::R).value_or(R_);
        Pvmax_ = reader.readReal(Params::Pvmax).value_or(Pvmax_);
        Pvmin_ = reader.readReal(Params::Pvmin).value_or(Pvmin_);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(MEGA<RealT> * Trate_);
      }
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit
