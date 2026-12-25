/**
 * @file GenrouImpl.hpp
 * @brief Definition of the steady state of a round-rotor machine.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorDynamics/QuadraticRamp.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
    {
      template <typename scalar_type, typename index_type>
      Genrou<scalar_type, index_type>::Genrou(const ModelDataT& data)
        : ComponentT(std::type_identity<Genrou>{}, data.id)
      {
        initializeParameters(data);
        if (verify().passed())
        {
          setDerivedParameters();
        }
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Genrou<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Genrou");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "mva must be finite and positive");
        checks.check(Xd_ != Xl_, "Xd must differ from Xl");
        checks.check((S10_ == ZERO<RealT> && S12_ == ZERO<RealT>) || (S10_ >= ZERO<RealT> && S10_ < S12_),
                     "S10 and S12 must both be zero or satisfy 0 <= S10 < S12");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Genrou<scalar_type, index_type>::initialize()
      {
        if (!in_service_)
        {
          this->fixVariable(static_cast<IdxT>(GenrouInternalVariables::P), ZERO<RealT>);
          this->fixVariable(static_cast<IdxT>(GenrouInternalVariables::Q), ZERO<RealT>);
        }
        return 0;
      }

      /// Squared current magnitude of the power on the machine base, scaled to the system base
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] typename Genrou<scalar_type, index_type>::ScalarT
      Genrou<scalar_type, index_type>::objective(const ScalarT* x, const ScalarT* external) const
      {
        const auto P  = static_cast<size_t>(GenrouInternalVariables::P);
        const auto Q  = static_cast<size_t>(GenrouInternalVariables::Q);
        const auto VR = static_cast<size_t>(GenrouExternalVariables::VR);
        const auto VI = static_cast<size_t>(GenrouExternalVariables::VI);

        const ScalarT p  = this->toComponentBase(u_ * x[P]);
        const ScalarT q  = this->toComponentBase(u_ * x[Q]);
        const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];

        return this->toSystemBase((p * p + q * q) / v2);
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Genrou<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto P          = static_cast<size_t>(GenrouInternalVariables::P);
        const auto Q          = static_cast<size_t>(GenrouInternalVariables::Q);
        const auto KSAT       = static_cast<size_t>(GenrouInternalVariables::KSAT);
        const auto VR         = static_cast<size_t>(GenrouExternalVariables::VR);
        const auto VI         = static_cast<size_t>(GenrouExternalVariables::VI);
        const auto SATURATION = static_cast<size_t>(GenrouInternalConstraints::SATURATION);

        const ScalarT p  = this->toComponentBase(u_ * x[P]);
        const ScalarT q  = this->toComponentBase(u_ * x[Q]);
        const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];

        // Sub-transient flux in the frame of the terminal voltage, times its magnitude
        const ScalarT psir = v2 + Ra_ * p + Xqpp_ * q;
        const ScalarT psii = Xqpp_ * p - Ra_ * q;

        g[SATURATION] = -x[KSAT] + SB_ * qramp(std::sqrt((psir * psir + psii * psii) / v2) - SA_);
      }

      /// Power into the bus, and the mechanical power and field voltage of the terminal current
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Genrou<scalar_type, index_type>::externalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto P     = static_cast<size_t>(GenrouInternalVariables::P);
        const auto Q     = static_cast<size_t>(GenrouInternalVariables::Q);
        const auto KSAT  = static_cast<size_t>(GenrouInternalVariables::KSAT);
        const auto VR    = static_cast<size_t>(GenrouExternalVariables::VR);
        const auto VI    = static_cast<size_t>(GenrouExternalVariables::VI);
        const auto DP    = static_cast<size_t>(GenrouExternalConstraints::DP);
        const auto DQ    = static_cast<size_t>(GenrouExternalConstraints::DQ);
        const auto PMECH = static_cast<size_t>(GenrouExternalConstraints::PMECH);
        const auto EFD   = static_cast<size_t>(GenrouExternalConstraints::EFD);

        const ScalarT p    = this->toComponentBase(u_ * x[P]);
        const ScalarT q    = this->toComponentBase(u_ * x[Q]);
        const ScalarT ksat = x[KSAT];
        const ScalarT v2   = external[VR] * external[VR] + external[VI] * external[VI];

        // Phasors in the frame of the terminal voltage, times its magnitude
        const ScalarT kq   = ONE<RealT> + Xqd_ * ksat;
        const ScalarT xe   = kq * Xdpp_ + Xq_ - Xqpp_;
        const ScalarT psir = v2 + Ra_ * p + Xqpp_ * q;
        const ScalarT psii = Xqpp_ * p - Ra_ * q;
        const ScalarT er   = kq * (v2 + Ra_ * p) + xe * q;
        const ScalarT ei   = xe * p - kq * Ra_ * q;

        g[DP]    = u_ * x[P];
        g[DQ]    = u_ * x[Q];
        g[PMECH] = this->toSystemBase(p + Ra_ * (p * p + q * q) / v2);
        g[EFD]   = ((ONE<RealT> + ksat) * (psir * er + psii * ei) + (Xd_ - Xdpp_) * (p * ei + q * er))
                 / std::sqrt((er * er + ei * ei) * v2);
      }

      template <typename scalar_type, typename index_type>
      void Genrou<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = GenrouParameters;

        const Model::ParameterReader parameters(data, "Genrou");

        Ra_         = parameters.readReal(Params::Ra).value_or(Ra_);
        Xd_         = parameters.readReal(Params::Xd).value_or(Xd_);
        Xdpp_       = parameters.readReal(Params::Xdpp).value_or(Xdpp_);
        Xq_         = parameters.readReal(Params::Xq).value_or(Xq_);
        Xqpp_       = parameters.readReal(Params::Xqpp).value_or(Xqpp_);
        Xl_         = parameters.readReal(Params::Xl).value_or(Xl_);
        S10_        = parameters.readReal(Params::S10).value_or(S10_);
        S12_        = parameters.readReal(Params::S12).value_or(S12_);
        in_service_ = parameters.readBool(Params::in_service).value_or(in_service_);
        this->setComponentBase(parameters.readReal(Params::mva).value_or(100.0) * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      void Genrou<scalar_type, index_type>::setDerivedParameters()
      {
        u_ = ZERO<RealT>;
        if (in_service_)
        {
          u_ = ONE<RealT>;
        }

        SA_ = ZERO<RealT>;
        SB_ = ZERO<RealT>;
        if (S12_ != ZERO<RealT>)
        {
          const RealT s112 = std::sqrt(S10_ / S12_);

          SA_ = (ONE<RealT> - S12_FLUX * s112) / (ONE<RealT> - s112);
          SB_ = S12_ / ((SA_ - S12_FLUX) * (SA_ - S12_FLUX));
        }
        Xqd_ = (Xq_ - Xl_) / (Xd_ - Xl_);
      }
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit
