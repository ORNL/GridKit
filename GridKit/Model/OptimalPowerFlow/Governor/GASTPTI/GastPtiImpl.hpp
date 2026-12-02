/**
 * @file GastPtiImpl.hpp
 * @brief Definition of an optimal power flow gas turbine-governor.
 */

#pragma once

#include <algorithm>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/GASTPTI/GastPti.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      GastPti<scalar_type, index_type>::GastPti(const ModelDataT& data)
        : ComponentT(std::type_identity<GastPti>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks GastPti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("GastPti");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(At_ >= ZERO<RealT>, "At must be non-negative");
        checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        checks.check(Vmin_ <= At_, "Vmin must be less than or equal to At");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::tagInequality()
      {
        const auto VALVE   = static_cast<size_t>(GastPtiInternalConstraints::VALVE);
        const auto TURBINE = static_cast<size_t>(GastPtiInternalConstraints::TURBINE);

        tag_[VALVE]   = false;
        tag_[TURBINE] = false;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::initialize()
      {
        const auto XF = static_cast<size_t>(GastPtiInternalVariables::XF);

        // The temperature limit passes the load demand while the fuel flow is below At
        x_lower_.getData()[XF] = Vmin_;
        x_upper_.getData()[XF] = std::min(Vmax_, At_);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      GastPti<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                            const ScalarT* external,
                                                            ScalarT*       g) const
      {
        const auto XF      = static_cast<size_t>(GastPtiInternalVariables::XF);
        const auto PREF    = static_cast<size_t>(GastPtiInternalVariables::PREF);
        const auto PM      = static_cast<size_t>(GastPtiExternalVariables::PM);
        const auto VALVE   = static_cast<size_t>(GastPtiInternalConstraints::VALVE);
        const auto TURBINE = static_cast<size_t>(GastPtiInternalConstraints::TURBINE);

        g[VALVE]   = -x[XF] + x[PREF];
        g[TURBINE] = -this->toComponentBase(external[PM]) + x[XF];
      }

      template <typename scalar_type, typename index_type>
      void GastPti<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Governor::GastPtiParameters;

        const Model::ParameterReader reader(data, "GastPti");

        Trate_ = reader.readReal(Params::Trate).value_or(Trate_);
        At_    = reader.readReal(Params::At).value_or(At_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void GastPti<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(MEGA<RealT> * Trate_);
      }
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit
