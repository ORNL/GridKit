/**
 * @file Ieeet1Impl.hpp
 * @brief Definition of the steady state of Ieeet1.
 */

#pragma once

#include <cmath>
#include <tuple>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Exciter/Saturation.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/QuadraticRamp.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Ieeet1<scalar_type, index_type>::Ieeet1(const ModelDataT& data)
        : ComponentT(std::type_identity<Ieeet1>{}, data.id)
      {
        using Params = Ieeet1Parameters;
        // Separate limiter coefficients keep the summing junction sparse in Enzyme.
        uel_on_      = static_cast<RealT>(data.signal_inputs.contains(Ieeet1SignalInputs::vuel));
        oel_on_      = static_cast<RealT>(data.signal_inputs.contains(Ieeet1SignalInputs::voel));
        const Model::ParameterReader reader(data, "Ieeet1");

        Ka_      = reader.readReal(Params::Ka).value_or(Ka_);
        Ke_      = reader.readReal(Params::Ke).value_or(Ke_);
        Vrmin_   = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vrmax_   = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        E1_      = reader.readReal(Params::E1).value_or(E1_);
        E2_      = reader.readReal(Params::E2).value_or(E2_);
        Se1_     = reader.readReal(Params::Se1).value_or(Se1_);
        Se2_     = reader.readReal(Params::Se2).value_or(Se2_);
        Ispdlim_ = reader.readReal(Params::Ispdlim).value_or(Ispdlim_);
        if (verify().passed())
        {
          std::tie(SA_, SB_) = exciterSaturation(E1_, Se1_, E2_, Se2_);
        }
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeet1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeet1");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must not exceed Vrmax");
        if (Se1_ != ZERO<RealT> || Se2_ != ZERO<RealT>)
        {
          checks.check(E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && Se1_ >= ZERO<RealT> && Se2_ >= ZERO<RealT>, "Invalid saturation points");
          checks.check((E1_ < E2_ && Se1_ < Se2_) || (E1_ > E2_ && Se1_ > Se2_), "Saturation points must be ordered consistently");
        }
        checks.check(Ispdlim_ == ZERO<RealT> || Ispdlim_ == ONE<RealT>, "Ispdlim must be 0 or 1");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::tagInequality()
      {
        const auto REGULATOR = static_cast<size_t>(Ieeet1InternalConstraints::REGULATOR);

        this->tag_[REGULATOR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::initialize()
      {
        const auto EFD       = static_cast<size_t>(Ieeet1InternalVariables::EFD);
        const auto REGULATOR = static_cast<size_t>(Ieeet1InternalConstraints::REGULATOR);

        this->g_lower_.getData()[REGULATOR] = Vrmin_;
        this->g_upper_.getData()[REGULATOR] = Vrmax_;
        this->x_.getData()[EFD]             = ONE<RealT>;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Ieeet1<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto EFD       = static_cast<size_t>(Ieeet1InternalVariables::EFD);
        const auto VR        = static_cast<size_t>(Ieeet1ExternalVariables::VR);
        const auto VI        = static_cast<size_t>(Ieeet1ExternalVariables::VI);
        const auto OMEGA     = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        const auto VREF      = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        const auto VS        = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        const auto VUEL      = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        const auto VOEL      = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);
        const auto REFERENCE = static_cast<size_t>(Ieeet1InternalConstraints::REFERENCE);
        const auto REGULATOR = static_cast<size_t>(Ieeet1InternalConstraints::REGULATOR);

        const ScalarT v    = std::sqrt(external[VR] * external[VR] + external[VI] * external[VI]);
        const ScalarT efdp = x[EFD] / (ONE<RealT> + Ispdlim_ * external[OMEGA]);
        const ScalarT se   = SB_ * qramp(efdp - SA_);
        // At Ke = 0 the dynamic initializer selects Ke to give Vrmax / 10.
        const ScalarT vr   = Ke_ * efdp + static_cast<RealT>(Ke_ != ZERO<RealT>) * se + static_cast<RealT>(Ke_ == ZERO<RealT>) * Vrmax_ / 10.0;

        g[REGULATOR] = vr;
        g[REFERENCE] = -external[VREF] + v + vr / Ka_ - external[VS] - uel_on_ * external[VUEL] - oel_on_ * external[VOEL];
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
