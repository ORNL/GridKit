/**
 * @file GastPtiImpl.hpp
 * @brief Definition of the steady state of GastPti.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/GASTPTI/GastPti.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      GastPti<scalar_type, index_type>::GastPti(const ModelDataT& data)
        : ComponentT(std::type_identity<GastPti>{}, data.id)
      {
        using Params = GastPtiParameters;
        const Model::ParameterReader reader(data, "GastPti");

        this->setComponentBase(reader.readReal(Params::Trate).value_or(0.0) * static_cast<RealT>(1.0e6));
        R_     = reader.readReal(Params::R).value_or(R_);
        At_    = reader.readReal(Params::At).value_or(At_);
        Kt_    = reader.readReal(Params::Kt).value_or(Kt_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Dturb_ = reader.readReal(Params::Dturb).value_or(Dturb_);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks GastPti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("GastPti");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "Trate must be finite and positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(At_ >= ZERO<RealT> && Kt_ >= ZERO<RealT> && Dturb_ >= ZERO<RealT>, "At, Kt and Dturb must be non-negative");
        checks.check(Vmin_ <= Vmax_, "Vmin must not exceed Vmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::tagInequality()
      {
        const auto FLOW = static_cast<size_t>(GastPtiInternalConstraints::FLOW);

        this->tag_[FLOW] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::initialize()
      {
        const auto FLOW = static_cast<size_t>(GastPtiInternalConstraints::FLOW);

        this->g_lower_.getData()[FLOW] = Vmin_;
        this->g_upper_.getData()[FLOW] = Vmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      GastPti<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                            const ScalarT* external,
                                                            ScalarT*       g) const
      {
        const auto PM       = static_cast<size_t>(GastPtiInternalVariables::PM);
        const auto OMEGA    = static_cast<size_t>(GastPtiExternalVariables::OMEGA);
        const auto PREF     = static_cast<size_t>(GastPtiExternalVariables::PREF);
        const auto SELECTOR = static_cast<size_t>(GastPtiInternalConstraints::SELECTOR);
        const auto FLOW     = static_cast<size_t>(GastPtiInternalConstraints::FLOW);

        const ScalarT omega = external[OMEGA];
        const ScalarT flow  = this->toComponentBase(x[PM]) + Dturb_ * omega;
        const ScalarT load  = this->toComponentBase(external[PREF]) - omega / R_;
        const ScalarT temp  = At_ + Kt_ * (At_ - flow);

        // With a fixed valve the initializer sets the load demand to the fuel flow.
        g[SELECTOR] = -flow + load - static_cast<RealT>(Vmin_ != Vmax_) * Math::ramp(load - temp);
        g[FLOW]     = flow;
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
