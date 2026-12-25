/**
 * @file GensalImpl.hpp
 * @brief Definition of the steady state of Gensal.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENSAL/Gensal.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/QuadraticRamp.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Gensal<scalar_type, index_type>::Gensal(const ModelDataT& data)
        : ComponentT(std::type_identity<Gensal>{}, data.id)
      {
        using Params = GensalParameters;
        const Model::ParameterReader reader(data, "Gensal");

        this->setComponentBase(reader.readReal(Params::mva).value_or(100.0) * static_cast<RealT>(1.0e6));
        Ra_         = reader.readReal(Params::Ra).value_or(Ra_);
        Xd_         = reader.readReal(Params::Xd).value_or(Xd_);
        Xdp_        = reader.readReal(Params::Xdp).value_or(Xdp_);
        Xq_         = reader.readReal(Params::Xq).value_or(Xq_);
        S10_        = reader.readReal(Params::S10).value_or(S10_);
        S12_        = reader.readReal(Params::S12).value_or(S12_);
        in_service_ = reader.readBool(Params::in_service).value_or(true);
        u_          = static_cast<RealT>(in_service_);
        if (verify().passed() && S12_ != ZERO<RealT>)
        {
          const RealT s112 = std::sqrt(S10_ / S12_);
          SA_              = (ONE<RealT> - S12_FLUX * s112) / (ONE<RealT> - s112);
          SB_              = S12_ / ((SA_ - S12_FLUX) * (SA_ - S12_FLUX));
        }
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gensal<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gensal");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "mva must be finite and positive");
        checks.check((S10_ == ZERO<RealT> && S12_ == ZERO<RealT>) || (S10_ >= ZERO<RealT> && S10_ < S12_),
                     "S10 and S12 must both be zero or satisfy 0 <= S10 < S12");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Gensal<scalar_type, index_type>::initialize()
      {

        if (!in_service_)
        {
          this->fixVariable(static_cast<IdxT>(InternalVariablesT::P), ZERO<RealT>);
          this->fixVariable(static_cast<IdxT>(InternalVariablesT::Q), ZERO<RealT>);
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] typename Gensal<scalar_type, index_type>::ScalarT
      Gensal<scalar_type, index_type>::objective(const ScalarT* x, const ScalarT* external) const
      {
        const auto P  = static_cast<size_t>(GensalInternalVariables::P);
        const auto Q  = static_cast<size_t>(GensalInternalVariables::Q);
        const auto VR = static_cast<size_t>(GensalExternalVariables::VR);
        const auto VI = static_cast<size_t>(GensalExternalVariables::VI);

        const ScalarT p  = this->toComponentBase(u_ * x[P]);
        const ScalarT q  = this->toComponentBase(u_ * x[Q]);
        const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];
        return this->toSystemBase((p * p + q * q) / v2);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Gensal<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto OMEGA       = static_cast<size_t>(GensalInternalVariables::OMEGA);
        const auto P           = static_cast<size_t>(GensalInternalVariables::P);
        const auto Q           = static_cast<size_t>(GensalInternalVariables::Q);
        const auto VR          = static_cast<size_t>(GensalExternalVariables::VR);
        const auto VI          = static_cast<size_t>(GensalExternalVariables::VI);
        const auto PM          = static_cast<size_t>(GensalExternalVariables::PM);
        const auto EFD         = static_cast<size_t>(GensalExternalVariables::EFD);
        const auto SYNCHRONOUS = static_cast<size_t>(GensalInternalConstraints::SYNCHRONOUS);
        const auto MECHANICAL  = static_cast<size_t>(GensalInternalConstraints::MECHANICAL);
        const auto FIELD       = static_cast<size_t>(GensalInternalConstraints::FIELD);

        const ScalarT p  = this->toComponentBase(u_ * x[P]);
        const ScalarT q  = this->toComponentBase(u_ * x[Q]);
        const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];
        const ScalarT i2 = (p * p + q * q) / v2;

        g[SYNCHRONOUS] = -x[OMEGA];
        g[MECHANICAL]  = -external[PM] + this->toSystemBase(p + Ra_ * i2);

        // E is the magnitude of V + (Ra + j Xq) I, on the quadrature axis.
        const ScalarT er   = v2 + Ra_ * p + Xq_ * q;
        const ScalarT ei   = Xq_ * p - Ra_ * q;
        const ScalarT e    = std::sqrt((er * er + ei * ei) / v2);
        const ScalarT id   = (q + Xq_ * i2) / e;
        const ScalarT eqp  = e + (Xdp_ - Xq_) * id;
        const ScalarT ksat = SB_ * qramp(eqp - SA_);

        g[FIELD] = -external[EFD] + (ONE<RealT> + ksat) * eqp + (Xd_ - Xdp_) * id;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Gensal<scalar_type, index_type>::externalConstraints(const ScalarT*                  x,
                                                           [[maybe_unused]] const ScalarT* external,
                                                           ScalarT*                        g) const
      {
        const auto P  = static_cast<size_t>(GensalInternalVariables::P);
        const auto Q  = static_cast<size_t>(GensalInternalVariables::Q);
        const auto DP = static_cast<size_t>(GensalExternalConstraints::DP);
        const auto DQ = static_cast<size_t>(GensalExternalConstraints::DQ);

        g[DP] = u_ * x[P];
        g[DQ] = u_ * x[Q];
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
