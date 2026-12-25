/**
 * @file HygovImpl.hpp
 * @brief Definition of the steady state of Hygov.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Governor/HYGOV/Hygov.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Hygov<scalar_type, index_type>::Hygov(const ModelDataT& data)
        : ComponentT(std::type_identity<Hygov>{}, data.id)
      {
        using Params = HygovParameters;
        const Model::ParameterReader reader(data, "Hygov");

        this->setComponentBase(reader.readReal(Params::Trate).value_or(0.0) * static_cast<RealT>(1.0e6));
        Rperm_ = reader.readReal(Params::Rperm).value_or(Rperm_);
        Gmin_  = reader.readReal(Params::Gmin).value_or(Gmin_);
        Gmax_  = reader.readReal(Params::Gmax).value_or(Gmax_);
        At_    = reader.readReal(Params::At).value_or(At_);
        Qnl_   = reader.readReal(Params::Qnl).value_or(Qnl_);
        Hdam_  = reader.readReal(Params::Hdam).value_or(Hdam_);

        Gv_[0]  = reader.readReal(Params::Gv0).value_or(Gv_[0]);
        Gv_[1]  = reader.readReal(Params::Gv1).value_or(Gv_[1]);
        Gv_[2]  = reader.readReal(Params::Gv2).value_or(Gv_[2]);
        Gv_[3]  = reader.readReal(Params::Gv3).value_or(Gv_[3]);
        Gv_[4]  = reader.readReal(Params::Gv4).value_or(Gv_[4]);
        Gv_[5]  = reader.readReal(Params::Gv5).value_or(Gv_[5]);
        Pgv_[0] = reader.readReal(Params::Pgv0).value_or(Pgv_[0]);
        Pgv_[1] = reader.readReal(Params::Pgv1).value_or(Pgv_[1]);
        Pgv_[2] = reader.readReal(Params::Pgv2).value_or(Pgv_[2]);
        Pgv_[3] = reader.readReal(Params::Pgv3).value_or(Pgv_[3]);
        Pgv_[4] = reader.readReal(Params::Pgv4).value_or(Pgv_[4]);
        Pgv_[5] = reader.readReal(Params::Pgv5).value_or(Pgv_[5]);

        if (Gv_ == std::array<RealT, 6>{} && Pgv_ == std::array<RealT, 6>{})
        {
          Gv_  = {0.0, 0.2, 0.4, 0.6, 0.8, 1.0};
          Pgv_ = Gv_;
        }
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygov");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "Trate must be finite and positive");
        checks.check(Hdam_ > ZERO<RealT> && At_ > ZERO<RealT>, "Hdam and At must be positive");
        checks.check(Gv_.front() <= Gmin_ && Gmin_ < Gmax_ && Gmax_ <= Gv_.back(), "Gate limits must lie within the gate curve");
        for (size_t i = 1; i < Gv_.size(); ++i)
        {
          checks.check(Gv_[i - 1] < Gv_[i] && Pgv_[i - 1] <= Pgv_[i], "Gate points must increase and power must be non-decreasing");
        }
        checks.check(Pgv_.front() < Pgv_.back(), "Gate curve must have a nonzero power range");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::initialize()
      {
        const auto GATE = static_cast<size_t>(HygovInternalVariables::GATE);

        this->x_lower_.getData()[GATE] = Gmin_;
        this->x_upper_.getData()[GATE] = Gmax_;
        this->x_.getData()[GATE]       = HALF<RealT> * (Gmin_ + Gmax_);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Hygov<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto PM         = static_cast<size_t>(HygovInternalVariables::PM);
        const auto GATE       = static_cast<size_t>(HygovInternalVariables::GATE);
        const auto PREF       = static_cast<size_t>(HygovExternalVariables::PREF);
        const auto PAUX       = static_cast<size_t>(HygovExternalVariables::PAUX);
        const auto MECHANICAL = static_cast<size_t>(HygovInternalConstraints::MECHANICAL);
        const auto REFERENCE  = static_cast<size_t>(HygovInternalConstraints::REFERENCE);

        const ScalarT gate = x[GATE];
        const ScalarT pgv  = Pgv_[0]
                            + Math::linseg(gate, Gv_[0], Gv_[1], Pgv_[1] - Pgv_[0])
                            + Math::linseg(gate, Gv_[1], Gv_[2], Pgv_[2] - Pgv_[1])
                            + Math::linseg(gate, Gv_[2], Gv_[3], Pgv_[3] - Pgv_[2])
                            + Math::linseg(gate, Gv_[3], Gv_[4], Pgv_[4] - Pgv_[3])
                            + Math::linseg(gate, Gv_[4], Gv_[5], Pgv_[5] - Pgv_[4]);
        const ScalarT flow = std::sqrt(Hdam_) * pgv;

        g[MECHANICAL] = -this->toComponentBase(x[PM]) + At_ * Hdam_ * (flow - Qnl_);
        g[REFERENCE]  = -this->toComponentBase(external[PREF] + external[PAUX]) + Rperm_ * gate;
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
