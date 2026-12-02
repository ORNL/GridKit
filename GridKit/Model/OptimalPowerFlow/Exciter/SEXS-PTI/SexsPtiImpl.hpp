/**
 * @file SexsPtiImpl.hpp
 * @brief Definition of an optimal power flow SEXS-PTI exciter.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/SEXS-PTI/SexsPti.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      SexsPti<scalar_type, index_type>::SexsPti(const ModelDataT& data)
        : ComponentT(std::type_identity<SexsPti>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks SexsPti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("SexsPti");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::tagInequality()
      {
        const auto REGULATOR = static_cast<size_t>(SexsPtiInternalConstraints::REGULATOR);
        const auto FIELD     = static_cast<size_t>(SexsPtiInternalConstraints::FIELD);

        tag_[REGULATOR] = false;
        tag_[FIELD]     = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::initialize()
      {
        const auto VREF  = static_cast<size_t>(SexsPtiInternalVariables::VREF);
        const auto FIELD = static_cast<size_t>(SexsPtiInternalConstraints::FIELD);

        x_.getData()[VREF] = ONE<RealT>;

        g_lower_.getData()[FIELD] = Efdmin_;
        g_upper_.getData()[FIELD] = Efdmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      SexsPti<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                            const ScalarT* external,
                                                            ScalarT*       g) const
      {
        const auto VREF      = static_cast<size_t>(SexsPtiInternalVariables::VREF);
        const auto VR        = static_cast<size_t>(SexsPtiExternalVariables::VR);
        const auto VI        = static_cast<size_t>(SexsPtiExternalVariables::VI);
        const auto EFD       = static_cast<size_t>(SexsPtiExternalVariables::EFD);
        const auto REGULATOR = static_cast<size_t>(SexsPtiInternalConstraints::REGULATOR);
        const auto FIELD     = static_cast<size_t>(SexsPtiInternalConstraints::FIELD);

        const ScalarT vr  = external[VR];
        const ScalarT vi  = external[VI];
        const ScalarT efd = external[EFD];

        g[REGULATOR] = -efd + K_ * (x[VREF] - std::sqrt(vr * vr + vi * vi));
        g[FIELD]     = efd;
      }

      template <typename scalar_type, typename index_type>
      void SexsPti<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Exciter::SexsPtiParameters;

        const Model::ParameterReader reader(data, "SexsPti");

        K_      = reader.readReal(Params::K).value_or(K_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
      }
    } // namespace Exciter
  } // namespace OptimalPowerFlow
} // namespace GridKit
