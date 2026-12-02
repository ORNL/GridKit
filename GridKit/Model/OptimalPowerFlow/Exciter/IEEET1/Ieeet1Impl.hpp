/**
 * @file Ieeet1Impl.hpp
 * @brief Definition of an optimal power flow IEEE Type 1 exciter.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/IEEET1/Ieeet1.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      Ieeet1<scalar_type, index_type>::Ieeet1(const ModelDataT& data)
        : ComponentT(std::type_identity<Ieeet1>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeet1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeet1");

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");

        const bool saturation_disabled =
            Se1_ == ZERO<RealT> && Se2_ == ZERO<RealT>;

        if (!saturation_disabled)
        {
          checks.check(E1_ > ZERO<RealT>, "E1 must be positive when saturation is enabled");
          checks.check(E2_ > ZERO<RealT>, "E2 must be positive when saturation is enabled");
          checks.check(Se1_ >= ZERO<RealT>, "Se1 must be non-negative when saturation is enabled");
          checks.check(Se2_ >= ZERO<RealT>, "Se2 must be non-negative when saturation is enabled");

          const bool sat_ordered = (E2_ > E1_ && Se2_ > Se1_) || (E2_ < E1_ && Se2_ < Se1_);
          checks.check(sat_ordered, "E1/E2 and Se1/Se2 must be ordered consistently");
        }

        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::tagInequality()
      {
        const auto REGULATOR  = static_cast<size_t>(Ieeet1InternalConstraints::REGULATOR);
        const auto EXCITER    = static_cast<size_t>(Ieeet1InternalConstraints::EXCITER);
        const auto SATURATION = static_cast<size_t>(Ieeet1InternalConstraints::SATURATION);

        tag_[REGULATOR]  = false;
        tag_[EXCITER]    = false;
        tag_[SATURATION] = false;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::initialize()
      {
        const auto VREG = static_cast<size_t>(Ieeet1InternalVariables::VREG);
        const auto KE   = static_cast<size_t>(Ieeet1InternalVariables::KE);
        const auto VREF = static_cast<size_t>(Ieeet1InternalVariables::VREF);

        ScalarT* x       = x_.getData();
        RealT*   x_lower = x_lower_.getData();
        RealT*   x_upper = x_upper_.getData();

        x[KE]   = Ke_;
        x[VREF] = ONE<RealT>;

        x_lower[VREG] = Vrmin_;
        x_upper[VREG] = Vrmax_;
        x_lower[KE]   = Ke_;
        x_upper[KE]   = Ke_;

        // A zero Ke requests its calculation, with the regulator output given
        if (Ke_ == ZERO<RealT>)
        {
          x_lower[VREG] = AUTOMATIC_VR * Vrmax_;
          x_upper[VREG] = AUTOMATIC_VR * Vrmax_;
          x_lower[KE]   = -UNBOUNDED<RealT>;
          x_upper[KE]   = UNBOUNDED<RealT>;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Ieeet1<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto VREG       = static_cast<size_t>(Ieeet1InternalVariables::VREG);
        const auto KE         = static_cast<size_t>(Ieeet1InternalVariables::KE);
        const auto KSAT       = static_cast<size_t>(Ieeet1InternalVariables::KSAT);
        const auto VREF       = static_cast<size_t>(Ieeet1InternalVariables::VREF);
        const auto VR         = static_cast<size_t>(Ieeet1ExternalVariables::VR);
        const auto VI         = static_cast<size_t>(Ieeet1ExternalVariables::VI);
        const auto EFD        = static_cast<size_t>(Ieeet1ExternalVariables::EFD);
        const auto REGULATOR  = static_cast<size_t>(Ieeet1InternalConstraints::REGULATOR);
        const auto EXCITER    = static_cast<size_t>(Ieeet1InternalConstraints::EXCITER);
        const auto SATURATION = static_cast<size_t>(Ieeet1InternalConstraints::SATURATION);

        const ScalarT vr  = external[VR];
        const ScalarT vi  = external[VI];
        const ScalarT efd = external[EFD];

        g[REGULATOR]  = -x[VREG] + Ka_ * (x[VREF] - std::sqrt(vr * vr + vi * vi));
        g[EXCITER]    = x[VREG] - x[KSAT] - x[KE] * efd;
        g[SATURATION] = -x[KSAT] + SB_ * qramp(efd - SA_);
      }

      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Exciter::Ieeet1Parameters;

        const Model::ParameterReader reader(data, "Ieeet1");

        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        Se1_   = reader.readReal(Params::Se1).value_or(Se1_);
        Se2_   = reader.readReal(Params::Se2).value_or(Se2_);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::setDerivedParameters()
      {
        SA_ = ZERO<RealT>;
        SB_ = ZERO<RealT>;

        const bool saturation_disabled =
            Se1_ == ZERO<RealT> && Se2_ == ZERO<RealT>;

        if (saturation_disabled)
        {
          return;
        }

        const bool sat_ordered = (E2_ > E1_ && Se2_ > Se1_) || (E2_ < E1_ && Se2_ < Se1_);
        if (E1_ <= ZERO<RealT> || E2_ <= ZERO<RealT>
            || Se1_ < ZERO<RealT> || Se2_ < ZERO<RealT>
            || !sat_ordered)
        {
          return;
        }

        if (Se1_ == ZERO<RealT>)
        {
          const RealT dE = E2_ - E1_;
          SA_            = E1_;
          SB_            = Se2_ * E2_ / (dE * dE);
          return;
        }

        if (Se2_ == ZERO<RealT>)
        {
          const RealT dE = E1_ - E2_;
          SA_            = E2_;
          SB_            = Se1_ * E1_ / (dE * dE);
          return;
        }

        const RealT C = std::sqrt(Se2_ * E2_ / (Se1_ * E1_));

        SA_ = (C * E1_ - E2_) / (C - ONE<RealT>);
        SB_ = Se1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
      }
    } // namespace Exciter
  } // namespace OptimalPowerFlow
} // namespace GridKit
