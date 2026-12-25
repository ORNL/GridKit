/**
 * @file GenClassicalImpl.hpp
 * @brief Definition of the steady state of GenClassical.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GenClassical/GenClassical.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      GenClassical<scalar_type, index_type>::GenClassical(const ModelDataT& data)
        : ComponentT(std::type_identity<GenClassical>{}, data.id)
      {
        using Params = GenClassicalParameters;
        const Model::ParameterReader reader(data, "GenClassical");

        this->setComponentBase(reader.readReal(Params::mva).value_or(100.0) * static_cast<RealT>(1.0e6));
        Ra_         = reader.readReal(Params::Ra).value_or(Ra_);
        Xdp_        = reader.readReal(Params::Xdp).value_or(Xdp_);
        in_service_ = reader.readBool(Params::in_service).value_or(true);
        u_          = static_cast<RealT>(in_service_);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks GenClassical<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("GenClassical");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "mva must be finite and positive");
        checks.check(Ra_ != ZERO<RealT> || Xdp_ != ZERO<RealT>, "Machine impedance must be nonzero");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int GenClassical<scalar_type, index_type>::initialize()
      {

        if (!in_service_)
        {
          this->fixVariable(static_cast<IdxT>(InternalVariablesT::P), ZERO<RealT>);
          this->fixVariable(static_cast<IdxT>(InternalVariablesT::Q), ZERO<RealT>);
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] typename GenClassical<scalar_type, index_type>::ScalarT
      GenClassical<scalar_type, index_type>::objective(const ScalarT* x, const ScalarT* external) const
      {
        const auto P  = static_cast<size_t>(GenClassicalInternalVariables::P);
        const auto Q  = static_cast<size_t>(GenClassicalInternalVariables::Q);
        const auto VR = static_cast<size_t>(GenClassicalExternalVariables::VR);
        const auto VI = static_cast<size_t>(GenClassicalExternalVariables::VI);

        const ScalarT p  = this->toComponentBase(u_ * x[P]);
        const ScalarT q  = this->toComponentBase(u_ * x[Q]);
        const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];
        return this->toSystemBase((p * p + q * q) / v2);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      GenClassical<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                                 const ScalarT* external,
                                                                 ScalarT*       g) const
      {
        const auto OMEGA       = static_cast<size_t>(GenClassicalInternalVariables::OMEGA);
        const auto P           = static_cast<size_t>(GenClassicalInternalVariables::P);
        const auto Q           = static_cast<size_t>(GenClassicalInternalVariables::Q);
        const auto VR          = static_cast<size_t>(GenClassicalExternalVariables::VR);
        const auto VI          = static_cast<size_t>(GenClassicalExternalVariables::VI);
        const auto PM          = static_cast<size_t>(GenClassicalExternalVariables::PM);
        const auto EFD         = static_cast<size_t>(GenClassicalExternalVariables::EFD);
        const auto SYNCHRONOUS = static_cast<size_t>(GenClassicalInternalConstraints::SYNCHRONOUS);
        const auto MECHANICAL  = static_cast<size_t>(GenClassicalInternalConstraints::MECHANICAL);
        const auto FIELD       = static_cast<size_t>(GenClassicalInternalConstraints::FIELD);

        const ScalarT p  = this->toComponentBase(u_ * x[P]);
        const ScalarT q  = this->toComponentBase(u_ * x[Q]);
        const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];
        const ScalarT i2 = (p * p + q * q) / v2;

        g[SYNCHRONOUS] = -x[OMEGA];
        g[MECHANICAL]  = -external[PM] + this->toSystemBase(p + Ra_ * i2);

        const ScalarT er = v2 + Ra_ * p + Xdp_ * q;
        const ScalarT ei = Xdp_ * p - Ra_ * q;
        g[FIELD]         = -external[EFD] + std::sqrt((er * er + ei * ei) / v2);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      GenClassical<scalar_type, index_type>::externalConstraints(const ScalarT*                  x,
                                                                 [[maybe_unused]] const ScalarT* external,
                                                                 ScalarT*                        g) const
      {
        const auto P  = static_cast<size_t>(GenClassicalInternalVariables::P);
        const auto Q  = static_cast<size_t>(GenClassicalInternalVariables::Q);
        const auto DP = static_cast<size_t>(GenClassicalExternalConstraints::DP);
        const auto DQ = static_cast<size_t>(GenClassicalExternalConstraints::DQ);

        g[DP] = u_ * x[P];
        g[DQ] = u_ * x[Q];
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
