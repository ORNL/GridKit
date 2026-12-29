/**
 * @file GenrouImpl.hpp
 * @brief Definition of the steady state of a round-rotor machine.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Machine/GENROU/Genrou.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/QuadraticRamp.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Genrou<scalar_type, index_type>::Genrou(const ModelDataT& data)
        : ComponentT(std::type_identity<Genrou>{}, data.id)
      {
        this->setSignalInputs(signal_ports_);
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
        checks.check(std::isfinite(this->va_component_base_)
                         && this->va_component_base_ > ZERO<RealT>,
                     "mva must be finite and positive");
        checks.check(Xd_ != Xl_, "Xd must differ from Xl");
        checks.check(Xdpp_ == Xqpp_, "Xdpp and Xqpp must be equal");
        checks.check((S10_ == ZERO<RealT> && S12_ == ZERO<RealT>)
                         || (S10_ >= ZERO<RealT> && S10_ < S12_),
                     "S10 and S12 must both be zero or satisfy 0 <= S10 < S12");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Genrou<scalar_type, index_type>::allocate()
      {
        for (const auto output : Utilities::enum_values<GenrouSignalOutputs>())
        {
          const auto variable = SIGNAL_OUTPUTS[static_cast<size_t>(output)];
          this->linkOutput(signal_ports_.out[output], static_cast<IdxT>(variable));
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Genrou<scalar_type, index_type>::initialize()
      {
        if (in_service_)
        {
          return 0;
        }
        const auto P = static_cast<IdxT>(InternalVariablesT::P);
        const auto Q = static_cast<IdxT>(InternalVariablesT::Q);
        if (this->fixVariable(P, ZERO<RealT>) != 0)
        {
          return 1;
        }
        return this->fixVariable(Q, ZERO<RealT>);
      }

      /// Squared machine current weighted by the machine to system base ratio
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] typename Genrou<scalar_type, index_type>::ScalarT
      Genrou<scalar_type, index_type>::objective(const ScalarT* x,
                                                 const ScalarT* external) const
      {
        const auto P  = static_cast<size_t>(InternalVariablesT::P);
        const auto Q  = static_cast<size_t>(InternalVariablesT::Q);
        const auto VR = static_cast<size_t>(ExternalVariablesT::VR);
        const auto VI = static_cast<size_t>(ExternalVariablesT::VI);

        const ScalarT p  = this->toComponentBase(u_ * x[P]);
        const ScalarT q  = this->toComponentBase(u_ * x[Q]);
        const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];

        return this->toSystemBase((p * p + q * q) / v2);
      }

      /// Machine at rest, in the frame of the terminal voltage
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Genrou<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto OMEGA       = static_cast<size_t>(InternalVariablesT::OMEGA);
        const auto P           = static_cast<size_t>(InternalVariablesT::P);
        const auto Q           = static_cast<size_t>(InternalVariablesT::Q);
        const auto KSAT        = static_cast<size_t>(InternalVariablesT::KSAT);
        const auto VR          = static_cast<size_t>(ExternalVariablesT::VR);
        const auto VI          = static_cast<size_t>(ExternalVariablesT::VI);
        const auto PM          = static_cast<size_t>(ExternalVariablesT::PM);
        const auto EFD         = static_cast<size_t>(ExternalVariablesT::EFD);
        const auto SYNCHRONOUS = static_cast<size_t>(InternalConstraintsT::SYNCHRONOUS);
        const auto MECHANICAL  = static_cast<size_t>(InternalConstraintsT::MECHANICAL);
        const auto FIELD       = static_cast<size_t>(InternalConstraintsT::FIELD);
        const auto SATURATION  = static_cast<size_t>(InternalConstraintsT::SATURATION);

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

        const ScalarT losses = Ra_ * (p * p + q * q) / v2;
        const ScalarT psi    = std::sqrt((psir * psir + psii * psii) / v2);

        g[SYNCHRONOUS] = -x[OMEGA];
        g[MECHANICAL]  = -external[PM] + this->toSystemBase(p + losses);
        g[FIELD]       = -external[EFD]
                   + ((ONE<RealT> + ksat) * (psir * er + psii * ei)
                      + (Xd_ - Xdpp_) * (p * ei + q * er))
                         / std::sqrt((er * er + ei * ei) * v2);
        g[SATURATION] = -ksat + SB_ * qramp(psi - SA_);
      }

      /// Power into the bus
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Genrou<scalar_type, index_type>::externalConstraints(
          const ScalarT*                  x,
          [[maybe_unused]] const ScalarT* external,
          ScalarT*                        g) const
      {
        const auto P  = static_cast<size_t>(InternalVariablesT::P);
        const auto Q  = static_cast<size_t>(InternalVariablesT::Q);
        const auto DP = static_cast<size_t>(ExternalConstraintsT::DP);
        const auto DQ = static_cast<size_t>(ExternalConstraintsT::DQ);

        g[DP] = u_ * x[P];
        g[DQ] = u_ * x[Q];
      }

      template <typename scalar_type, typename index_type>
      void Genrou<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using ParamsT = GenrouParameters;

        const Model::ParameterReader parameters(data, "Genrou");

        Ra_             = parameters.readReal(ParamsT::Ra).value_or(Ra_);
        Xd_             = parameters.readReal(ParamsT::Xd).value_or(Xd_);
        Xdpp_           = parameters.readReal(ParamsT::Xdpp).value_or(Xdpp_);
        Xq_             = parameters.readReal(ParamsT::Xq).value_or(Xq_);
        Xqpp_           = parameters.readReal(ParamsT::Xqpp).value_or(Xqpp_);
        Xl_             = parameters.readReal(ParamsT::Xl).value_or(Xl_);
        S10_            = parameters.readReal(ParamsT::S10).value_or(S10_);
        S12_            = parameters.readReal(ParamsT::S12).value_or(S12_);
        in_service_     = parameters.readBool(ParamsT::in_service).value_or(in_service_);
        const RealT mva = parameters.readReal(ParamsT::mva).value_or(100.0);
        this->setComponentBase(mva * static_cast<RealT>(1.0e6));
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
    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
