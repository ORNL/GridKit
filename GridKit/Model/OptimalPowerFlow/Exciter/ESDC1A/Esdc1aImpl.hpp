/**
 * @file Esdc1aImpl.hpp
 * @brief Definition of an optimal power flow IEEE Type DC1A exciter.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Exciter/ESDC1A/Esdc1a.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      Esdc1a<scalar_type, index_type>::Esdc1a(const ModelDataT& data)
        : ComponentT(std::type_identity<Esdc1a>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc1a");

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(UEL_ <= UEL_MAXIMUM, "UEL must be 0, 1, 2, or 3");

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
      int Esdc1a<scalar_type, index_type>::tagInequality()
      {
        const auto REGULATOR  = static_cast<size_t>(Esdc1aInternalConstraints::REGULATOR);
        const auto EXCITER    = static_cast<size_t>(Esdc1aInternalConstraints::EXCITER);
        const auto SATURATION = static_cast<size_t>(Esdc1aInternalConstraints::SATURATION);
        const auto FIELD      = static_cast<size_t>(Esdc1aInternalConstraints::FIELD);

        tag_[REGULATOR]  = false;
        tag_[EXCITER]    = false;
        tag_[SATURATION] = false;
        tag_[FIELD]      = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::initialize()
      {
        const auto VREG  = static_cast<size_t>(Esdc1aInternalVariables::VREG);
        const auto KE    = static_cast<size_t>(Esdc1aInternalVariables::KE);
        const auto VREF  = static_cast<size_t>(Esdc1aInternalVariables::VREF);
        const auto FIELD = static_cast<size_t>(Esdc1aInternalConstraints::FIELD);

        ScalarT* x       = x_.getData();
        RealT*   x_lower = x_lower_.getData();
        RealT*   x_upper = x_upper_.getData();
        RealT*   g_lower = g_lower_.getData();

        x[KE]   = Ke_;
        x[VREF] = ONE<RealT>;

        x_lower[VREG] = Vrmin_;
        x_upper[VREG] = Vrmax_;
        x_lower[KE]   = Ke_;
        x_upper[KE]   = Ke_;

        // The high-value gate passes the regulator input only above the limiter input, which is zero
        if (UEL_ < UEL_SUMMING)
        {
          x_lower[VREG] = std::max(Vrmin_, ZERO<RealT>);
        }

        // A zero Ke requests its calculation, with the regulator output given
        if (Ke_ == ZERO<RealT>)
        {
          x_lower[VREG] = AUTOMATIC_VR * Vrmax_;
          x_upper[VREG] = AUTOMATIC_VR * Vrmax_;
          x_lower[KE]   = -UNBOUNDED<RealT>;
          x_upper[KE]   = UNBOUNDED<RealT>;
        }

        if (exclim_)
        {
          g_lower[FIELD] = ZERO<RealT>;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Esdc1a<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto VREG       = static_cast<size_t>(Esdc1aInternalVariables::VREG);
        const auto KE         = static_cast<size_t>(Esdc1aInternalVariables::KE);
        const auto KSAT       = static_cast<size_t>(Esdc1aInternalVariables::KSAT);
        const auto VREF       = static_cast<size_t>(Esdc1aInternalVariables::VREF);
        const auto VR         = static_cast<size_t>(Esdc1aExternalVariables::VR);
        const auto VI         = static_cast<size_t>(Esdc1aExternalVariables::VI);
        const auto EFD        = static_cast<size_t>(Esdc1aExternalVariables::EFD);
        const auto REGULATOR  = static_cast<size_t>(Esdc1aInternalConstraints::REGULATOR);
        const auto EXCITER    = static_cast<size_t>(Esdc1aInternalConstraints::EXCITER);
        const auto SATURATION = static_cast<size_t>(Esdc1aInternalConstraints::SATURATION);
        const auto FIELD      = static_cast<size_t>(Esdc1aInternalConstraints::FIELD);

        const ScalarT vr  = external[VR];
        const ScalarT vi  = external[VI];
        const ScalarT efd = external[EFD];

        g[REGULATOR]  = -x[VREG] + Ka_ * (x[VREF] - std::sqrt(vr * vr + vi * vi));
        g[EXCITER]    = x[VREG] - x[KSAT] - x[KE] * efd;
        g[SATURATION] = -x[KSAT] + SB_ * qramp(efd - SA_);
        g[FIELD]      = efd;
      }

      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Exciter::Esdc1aParameters;

        const Model::ParameterReader reader(data, "Esdc1a");

        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        Se1_    = reader.readReal(Params::Se1).value_or(Se1_);
        Se2_    = reader.readReal(Params::Se2).value_or(Se2_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        exclim_ = reader.readBool(Params::exclim).value_or(exclim_);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Esdc1a<scalar_type, index_type>::setDerivedParameters()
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
