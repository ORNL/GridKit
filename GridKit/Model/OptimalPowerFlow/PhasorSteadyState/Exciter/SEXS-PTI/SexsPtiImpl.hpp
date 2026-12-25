/**
 * @file SexsPtiImpl.hpp
 * @brief Definition of the steady state of SexsPti.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/SEXS-PTI/SexsPti.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      SexsPti<scalar_type, index_type>::SexsPti(const ModelDataT& data)
        : ComponentT(std::type_identity<SexsPti>{}, data.id)
      {
        using Params = SexsPtiParameters;
        // Separate limiter coefficients keep the summing junction sparse in Enzyme.
        uel_on_      = static_cast<RealT>(data.signal_inputs.contains(SexsPtiSignalInputs::vuel));
        oel_on_      = static_cast<RealT>(data.signal_inputs.contains(SexsPtiSignalInputs::voel));
        const Model::ParameterReader reader(data, "SexsPti");

        K_      = reader.readReal(Params::K).value_or(K_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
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
      int SexsPti<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(SexsPtiInternalVariables::EFD);

        this->x_lower_.getData()[EFD] = Efdmin_;
        this->x_upper_.getData()[EFD] = Efdmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      SexsPti<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                            const ScalarT* external,
                                                            ScalarT*       g) const
      {
        const auto EFD       = static_cast<size_t>(SexsPtiInternalVariables::EFD);
        const auto VR        = static_cast<size_t>(SexsPtiExternalVariables::VR);
        const auto VI        = static_cast<size_t>(SexsPtiExternalVariables::VI);
        const auto VREF      = static_cast<size_t>(SexsPtiExternalVariables::VREF);
        const auto VS        = static_cast<size_t>(SexsPtiExternalVariables::VS);
        const auto VUEL      = static_cast<size_t>(SexsPtiExternalVariables::VUEL);
        const auto VOEL      = static_cast<size_t>(SexsPtiExternalVariables::VOEL);
        const auto REFERENCE = static_cast<size_t>(SexsPtiInternalConstraints::REFERENCE);

        const ScalarT v = std::sqrt(external[VR] * external[VR] + external[VI] * external[VI]);

        g[REFERENCE] = -external[VREF] + v + x[EFD] / K_ - external[VS] - uel_on_ * external[VUEL] - oel_on_ * external[VOEL];
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
