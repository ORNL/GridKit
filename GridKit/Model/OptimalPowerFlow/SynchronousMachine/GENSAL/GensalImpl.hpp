/**
 * @file GensalImpl.hpp
 * @brief Definition of an optimal power flow salient-pole machine.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GENSAL/Gensal.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    Gensal<scalar_type, index_type>::Gensal(const ModelDataT& data)
      : ComponentT(std::type_identity<Gensal>{}, data.disambiguation_string)
    {
      initializeParameters(data);
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Gensal<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Gensal");
      checks.check(mva_ > ZERO<RealT>, "mva must be positive");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::tagInequality()
    {
      const auto MECHANICAL = static_cast<size_t>(GensalInternalConstraints::MECHANICAL);
      const auto FIELD      = static_cast<size_t>(GensalInternalConstraints::FIELD);
      const auto SATURATION = static_cast<size_t>(GensalInternalConstraints::SATURATION);
      const auto IM2        = static_cast<size_t>(GensalInternalConstraints::IM2);

      tag_[MECHANICAL] = false;
      tag_[FIELD]      = false;
      tag_[SATURATION] = false;
      tag_[IM2]        = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::initialize()
    {
      const auto IR  = static_cast<size_t>(GensalInternalVariables::IR);
      const auto II  = static_cast<size_t>(GensalInternalVariables::II);
      const auto EFD = static_cast<size_t>(GensalInternalVariables::EFD);
      const auto IM2 = static_cast<size_t>(GensalInternalConstraints::IM2);

      ScalarT* x       = x_.getData();
      RealT*   x_lower = x_lower_.getData();
      RealT*   x_upper = x_upper_.getData();
      RealT*   g_upper = g_upper_.getData();

      x[EFD] = ONE<RealT>;

      g_upper[IM2] = IMAX * IMAX;

      if (!in_service_)
      {
        x_lower[IR] = ZERO<RealT>;
        x_upper[IR] = ZERO<RealT>;
        x_lower[II] = ZERO<RealT>;
        x_upper[II] = ZERO<RealT>;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] typename Gensal<scalar_type, index_type>::ScalarT
    Gensal<scalar_type, index_type>::objective(const ScalarT* x, [[maybe_unused]] const ScalarT* external) const
    {
      const auto IR = static_cast<size_t>(GensalInternalVariables::IR);
      const auto II = static_cast<size_t>(GensalInternalVariables::II);

      return u_ * this->toSystemBase(x[IR] * x[IR] + x[II] * x[II]);
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    Gensal<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                         const ScalarT* external,
                                                         ScalarT*       g) const
    {
      const auto IR         = static_cast<size_t>(GensalInternalVariables::IR);
      const auto II         = static_cast<size_t>(GensalInternalVariables::II);
      const auto PM         = static_cast<size_t>(GensalInternalVariables::PM);
      const auto EFD        = static_cast<size_t>(GensalInternalVariables::EFD);
      const auto KSAT       = static_cast<size_t>(GensalInternalVariables::KSAT);
      const auto VR         = static_cast<size_t>(GensalExternalVariables::VR);
      const auto VI         = static_cast<size_t>(GensalExternalVariables::VI);
      const auto MECHANICAL = static_cast<size_t>(GensalInternalConstraints::MECHANICAL);
      const auto FIELD      = static_cast<size_t>(GensalInternalConstraints::FIELD);
      const auto SATURATION = static_cast<size_t>(GensalInternalConstraints::SATURATION);
      const auto IM2        = static_cast<size_t>(GensalInternalConstraints::IM2);

      const ScalarT ir   = x[IR];
      const ScalarT ii   = x[II];
      const ScalarT ksat = x[KSAT];
      const ScalarT vr   = external[VR];
      const ScalarT vi   = external[VI];

      const ScalarT im2 = ir * ir + ii * ii;
      const ScalarT er  = vr + Ra_ * ir - Xq_ * ii;
      const ScalarT ei  = vi + Ra_ * ii + Xq_ * ir;
      const ScalarT e   = std::sqrt(er * er + ei * ei);
      const ScalarT id  = (ir * ei - ii * er) / e;
      const ScalarT eqp = e - (Xq_ - Xdp_) * id;

      g[MECHANICAL] = -x[PM] + this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
      g[FIELD]      = -x[EFD] + (ONE<RealT> + ksat) * eqp + (Xd_ - Xdp_) * id;
      g[SATURATION] = -ksat + SB_ * qramp(eqp - SA_);
      g[IM2]        = im2;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    Gensal<scalar_type, index_type>::externalConstraints(const ScalarT* x,
                                                         const ScalarT* external,
                                                         ScalarT*       g) const
    {
      const auto IR = static_cast<size_t>(GensalInternalVariables::IR);
      const auto II = static_cast<size_t>(GensalInternalVariables::II);
      const auto VR = static_cast<size_t>(GensalExternalVariables::VR);
      const auto VI = static_cast<size_t>(GensalExternalVariables::VI);
      const auto DP = static_cast<size_t>(GensalExternalConstraints::DP);
      const auto DQ = static_cast<size_t>(GensalExternalConstraints::DQ);

      g[DP] = this->toSystemBase(external[VR] * x[IR] + external[VI] * x[II]);
      g[DQ] = this->toSystemBase(external[VI] * x[IR] - external[VR] * x[II]);
    }

    template <typename scalar_type, typename index_type>
    void Gensal<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = PhasorDynamics::GensalParameters;
      using InitialValue = PhasorDynamics::GensalInitialValues;

      const Model::ParameterReader    parameters(data, "Gensal");
      const Model::InitialValueReader initial_values(data, "Gensal");

      Ra_         = parameters.readReal(Params::Ra).value_or(Ra_);
      Xd_         = parameters.readReal(Params::Xd).value_or(Xd_);
      Xdp_        = parameters.readReal(Params::Xdp).value_or(Xdp_);
      Xq_         = parameters.readReal(Params::Xq).value_or(Xq_);
      S10_        = parameters.readReal(Params::S10).value_or(S10_);
      S12_        = parameters.readReal(Params::S12).value_or(S12_);
      mva_        = parameters.readReal(Params::mva).value_or(mva_);
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(in_service_);
      setDerivedParameters();
    }

    template <typename scalar_type, typename index_type>
    void Gensal<scalar_type, index_type>::setDerivedParameters()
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

        SA_ = (S12_FLUX * s112 + ONE<RealT>) / (s112 + ONE<RealT>);
        SB_ = (S12_FLUX * s112 - ONE<RealT>) / (s112 - ONE<RealT>);
        if (SB_ < SA_)
        {
          SA_ = SB_;
        }
        SB_ = S12_ / ((SA_ - S12_FLUX) * (SA_ - S12_FLUX));
      }

      this->setComponentBase(MEGA<RealT> * mva_);
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
