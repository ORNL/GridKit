/**
 * @file GenClassicalImpl.hpp
 * @brief Definition of an optimal power flow classical machine.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/SynchronousMachine/GenClassical/GenClassical.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    GenClassical<scalar_type, index_type>::GenClassical(const ModelDataT& data)
      : ComponentT(std::type_identity<GenClassical>{}, data.disambiguation_string)
    {
      initializeParameters(data);
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks GenClassical<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("GenClassical");
      checks.check(mva_ > ZERO<RealT>, "mva must be positive");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::tagInequality()
    {
      const auto MECHANICAL = static_cast<size_t>(GenClassicalInternalConstraints::MECHANICAL);
      const auto FIELD      = static_cast<size_t>(GenClassicalInternalConstraints::FIELD);
      const auto IM2        = static_cast<size_t>(GenClassicalInternalConstraints::IM2);

      tag_[MECHANICAL] = false;
      tag_[FIELD]      = false;
      tag_[IM2]        = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::initialize()
    {
      const auto IR  = static_cast<size_t>(GenClassicalInternalVariables::IR);
      const auto II  = static_cast<size_t>(GenClassicalInternalVariables::II);
      const auto EFD = static_cast<size_t>(GenClassicalInternalVariables::EFD);
      const auto IM2 = static_cast<size_t>(GenClassicalInternalConstraints::IM2);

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
    [[gnu::always_inline]] typename GenClassical<scalar_type, index_type>::ScalarT
    GenClassical<scalar_type, index_type>::objective(const ScalarT* x, [[maybe_unused]] const ScalarT* external) const
    {
      const auto IR = static_cast<size_t>(GenClassicalInternalVariables::IR);
      const auto II = static_cast<size_t>(GenClassicalInternalVariables::II);

      return u_ * this->toSystemBase(x[IR] * x[IR] + x[II] * x[II]);
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    GenClassical<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                               const ScalarT* external,
                                                               ScalarT*       g) const
    {
      const auto IR         = static_cast<size_t>(GenClassicalInternalVariables::IR);
      const auto II         = static_cast<size_t>(GenClassicalInternalVariables::II);
      const auto PM         = static_cast<size_t>(GenClassicalInternalVariables::PM);
      const auto EFD        = static_cast<size_t>(GenClassicalInternalVariables::EFD);
      const auto VR         = static_cast<size_t>(GenClassicalExternalVariables::VR);
      const auto VI         = static_cast<size_t>(GenClassicalExternalVariables::VI);
      const auto MECHANICAL = static_cast<size_t>(GenClassicalInternalConstraints::MECHANICAL);
      const auto FIELD      = static_cast<size_t>(GenClassicalInternalConstraints::FIELD);
      const auto IM2        = static_cast<size_t>(GenClassicalInternalConstraints::IM2);

      const ScalarT ir = x[IR];
      const ScalarT ii = x[II];
      const ScalarT vr = external[VR];
      const ScalarT vi = external[VI];

      const ScalarT im2 = ir * ir + ii * ii;
      const ScalarT er  = vr + Ra_ * ir - Xdp_ * ii;
      const ScalarT ei  = vi + Ra_ * ii + Xdp_ * ir;

      g[MECHANICAL] = -x[PM] + this->toSystemBase(vr * ir + vi * ii + Ra_ * im2);
      g[FIELD]      = -x[EFD] + std::sqrt(er * er + ei * ei);
      g[IM2]        = im2;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    GenClassical<scalar_type, index_type>::externalConstraints(const ScalarT* x,
                                                               const ScalarT* external,
                                                               ScalarT*       g) const
    {
      const auto IR = static_cast<size_t>(GenClassicalInternalVariables::IR);
      const auto II = static_cast<size_t>(GenClassicalInternalVariables::II);
      const auto VR = static_cast<size_t>(GenClassicalExternalVariables::VR);
      const auto VI = static_cast<size_t>(GenClassicalExternalVariables::VI);
      const auto DP = static_cast<size_t>(GenClassicalExternalConstraints::DP);
      const auto DQ = static_cast<size_t>(GenClassicalExternalConstraints::DQ);

      g[DP] = this->toSystemBase(external[VR] * x[IR] + external[VI] * x[II]);
      g[DQ] = this->toSystemBase(external[VI] * x[IR] - external[VR] * x[II]);
    }

    template <typename scalar_type, typename index_type>
    void GenClassical<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = PhasorDynamics::GenClassicalParameters;
      using InitialValue = PhasorDynamics::GenClassicalInitialValues;

      const Model::ParameterReader    parameters(data, "GenClassical");
      const Model::InitialValueReader initial_values(data, "GenClassical");

      Ra_         = parameters.readReal(Params::Ra).value_or(Ra_);
      Xdp_        = parameters.readReal(Params::Xdp).value_or(Xdp_);
      mva_        = parameters.readReal(Params::mva).value_or(mva_);
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(in_service_);
      setDerivedParameters();
    }

    template <typename scalar_type, typename index_type>
    void GenClassical<scalar_type, index_type>::setDerivedParameters()
    {
      u_ = ZERO<RealT>;
      if (in_service_)
      {
        u_ = ONE<RealT>;
      }

      this->setComponentBase(MEGA<RealT> * mva_);
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
