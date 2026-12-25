/**
 * @file Esdc1aImpl.hpp
 * @brief Definition of the steady state of Esdc1a.
 */

#pragma once

#include <cmath>
#include <tuple>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/Saturation.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/QuadraticRamp.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Esdc1a<scalar_type, index_type>::Esdc1a(const ModelDataT& data)
        : ComponentT(std::type_identity<Esdc1a>{}, data.id)
      {
        using Params = Esdc1aParameters;
        const Model::ParameterReader reader(data, "Esdc1a");

        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        Se1_    = reader.readReal(Params::Se1).value_or(Se1_);
        Se2_    = reader.readReal(Params::Se2).value_or(Se2_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        exclim_ = reader.readBool(Params::exclim).value_or(exclim_);
        if (verify().passed())
        {
          std::tie(SA_, SB_) = exciterSaturation(E1_, Se1_, E2_, Se2_);
        }
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc1a");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must not exceed Vrmax");
        if (Se1_ != ZERO<RealT> || Se2_ != ZERO<RealT>)
        {
          checks.check(E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && Se1_ >= ZERO<RealT> && Se2_ >= ZERO<RealT>, "Invalid saturation points");
          checks.check((E1_ < E2_ && Se1_ < Se2_) || (E1_ > E2_ && Se1_ > Se2_), "Saturation points must be ordered consistently");
        }
        checks.check(UEL_ <= 3, "UEL must be 0, 1, 2 or 3");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::tagInequality()
      {
        const auto REGULATOR = static_cast<size_t>(Esdc1aInternalConstraints::REGULATOR);

        this->tag_[REGULATOR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esdc1a<scalar_type, index_type>::initialize()
      {
        const auto EFD       = static_cast<size_t>(Esdc1aInternalVariables::EFD);
        const auto REGULATOR = static_cast<size_t>(Esdc1aInternalConstraints::REGULATOR);

        this->g_lower_.getData()[REGULATOR] = Vrmin_;
        this->g_upper_.getData()[REGULATOR] = Vrmax_;
        this->x_.getData()[EFD]             = ONE<RealT>;
        if (exclim_)
        {
          this->x_lower_.getData()[EFD] = ZERO<RealT>;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Esdc1a<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto EFD       = static_cast<size_t>(Esdc1aInternalVariables::EFD);
        const auto EV        = static_cast<size_t>(Esdc1aInternalVariables::EV);
        const auto GATE      = static_cast<size_t>(Esdc1aInternalConstraints::GATE);
        const auto VR        = static_cast<size_t>(Esdc1aExternalVariables::VR);
        const auto VI        = static_cast<size_t>(Esdc1aExternalVariables::VI);
        const auto OMEGA     = static_cast<size_t>(Esdc1aExternalVariables::OMEGA);
        const auto VREF      = static_cast<size_t>(Esdc1aExternalVariables::VREF);
        const auto VS        = static_cast<size_t>(Esdc1aExternalVariables::VS);
        const auto VUEL      = static_cast<size_t>(Esdc1aExternalVariables::VUEL);
        const auto REFERENCE = static_cast<size_t>(Esdc1aInternalConstraints::REFERENCE);
        const auto REGULATOR = static_cast<size_t>(Esdc1aInternalConstraints::REGULATOR);

        const ScalarT v    = std::sqrt(external[VR] * external[VR] + external[VI] * external[VI]);
        const ScalarT efdp = x[EFD] / (ONE<RealT> + static_cast<RealT>(Spdmlt_) * external[OMEGA]);
        const ScalarT se   = SB_ * qramp(efdp - SA_);
        // At Ke = 0 the dynamic initializer selects Ke to give Vrmax / 10.
        const ScalarT vr   = Ke_ * efdp + static_cast<RealT>(Ke_ != ZERO<RealT>) * se + static_cast<RealT>(Ke_ == ZERO<RealT>) * Vrmax_ / 10.0;

        // Keep the error as a variable so a flat start begins at the gate knee.
        const ScalarT ev  = x[EV];
        const ScalarT vhv = external[VUEL] + static_cast<RealT>(UEL_ < 2) * Math::ramp(ev - external[VUEL]) + static_cast<RealT>(UEL_ >= 2) * ev;
        g[REFERENCE]      = -ev + external[VREF] + external[VS] - v;
        g[REGULATOR]      = vr;
        g[GATE]           = -vr / Ka_ + vhv;
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
