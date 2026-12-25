/**
 * @file RepcaImpl.hpp
 * @brief Definition of the steady state of Repca.
 */

#pragma once

#include <cmath>
#include <numeric>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REPCA/Repca.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Repca<scalar_type, index_type>::Repca(const ModelDataT& data)
        : ComponentT(std::type_identity<Repca>{}, data.id)
      {
        using Params = RepcaParameters;
        const Model::ParameterReader reader(data, "Repca");

        this->setComponentBase(reader.readReal(Params::mva).value_or(100.0) * static_cast<RealT>(1.0e6));
        VcompFlag_ = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        RefFlag_   = reader.readBool(Params::RefFlag).value_or(RefFlag_);
        Freqflag_  = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        Rc_        = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_        = reader.readReal(Params::Xc).value_or(Xc_);
        Kc_        = reader.readReal(Params::Kc).value_or(Kc_);
        dbdlow_    = reader.readReal(Params::dbdlow).value_or(dbdlow_);
        dbdupper_  = reader.readReal(Params::dbdupper).value_or(dbdupper_);
        emax_      = reader.readReal(Params::emax).value_or(emax_);
        emin_      = reader.readReal(Params::emin).value_or(emin_);
        Qmax_      = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_      = reader.readReal(Params::Qmin).value_or(Qmin_);
        fdbd1_     = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_     = reader.readReal(Params::fdbd2).value_or(fdbd2_);
        femax_     = reader.readReal(Params::femax).value_or(femax_);
        femin_     = reader.readReal(Params::femin).value_or(femin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);

        // Inputs giving zero error after the smooth clamp and deadband.
        const auto zero_error = [](RealT lower, RealT upper)
        {
          constexpr RealT tolerance = 1.0e-12;
          constexpr RealT offset    = 0.1;
          if (upper - lower <= tolerance)
          {
            return lower;
          }
          if (-lower <= tolerance)
          {
            return lower - offset;
          }
          if (upper <= tolerance)
          {
            return upper + offset;
          }
          const RealT mu = Math::MU<RealT>;
          return std::log(std::expm1(mu * lower) / std::expm1(-mu * upper)) / mu;
        };
        ep_                = zero_error(femin_, femax_);
        const RealT target = zero_error(emin_, emax_);
        erq_               = std::midpoint(dbdlow_, dbdupper_);
        if (std::abs(target) > 1.0e-12)
        {
          RealT lower = target < ZERO<RealT> ? dbdlow_ + target : erq_;
          RealT upper = target > ZERO<RealT> ? dbdupper_ + target : erq_;
          for (int i = 0; i < 128; ++i)
          {
            erq_              = std::midpoint(lower, upper);
            const RealT error = Math::deadband2(erq_, dbdlow_, dbdupper_) - target;
            if (std::abs(error) <= 1.0e-12)
            {
              break;
            }
            if (error < ZERO<RealT>)
            {
              lower = erq_;
            }
            else
            {
              upper = erq_;
            }
          }
        }
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repca<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repca");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "mva must be finite and positive");
        checks.check(dbdlow_ <= ZERO<RealT> && ZERO<RealT> <= dbdupper_ && fdbd1_ <= ZERO<RealT> && ZERO<RealT> <= fdbd2_, "Deadbands must contain zero");
        checks.check(emin_ <= ZERO<RealT> && emax_ >= ZERO<RealT> && femin_ <= ZERO<RealT> && femax_ >= ZERO<RealT>, "Error limits must contain zero");
        checks.check(Qmin_ <= Qmax_, "Qmin must not exceed Qmax");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::tagInequality()
      {
        const auto ACTIVE_POWER = static_cast<size_t>(RepcaInternalConstraints::ACTIVE_POWER);

        this->tag_[ACTIVE_POWER] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::initialize()
      {
        const auto QEXT         = static_cast<size_t>(RepcaInternalVariables::QEXT);
        const auto PEXT         = static_cast<size_t>(RepcaInternalVariables::PEXT);
        const auto ACTIVE_POWER = static_cast<size_t>(RepcaInternalConstraints::ACTIVE_POWER);

        this->x_lower_.getData()[QEXT] = this->toSystemBase(Qmin_);
        this->x_upper_.getData()[QEXT] = this->toSystemBase(Qmax_);
        if (Freqflag_)
        {
          this->x_lower_.getData()[PEXT] = this->toSystemBase(Pmin_);
          this->x_upper_.getData()[PEXT] = this->toSystemBase(Pmax_);
        }
        else
        {
          this->fixVariable(static_cast<IdxT>(InternalVariablesT::PEXT), ZERO<RealT>);
          this->g_lower_.getData()[ACTIVE_POWER] = Pmin_;
          this->g_upper_.getData()[ACTIVE_POWER] = Pmax_;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Repca<scalar_type, index_type>::internalConstraints([[maybe_unused]] const ScalarT* x,
                                                          const ScalarT*                  external,
                                                          ScalarT*                        g) const
      {
        const auto VR                  = static_cast<size_t>(RepcaExternalVariables::VR);
        const auto VI                  = static_cast<size_t>(RepcaExternalVariables::VI);
        const auto IR                  = static_cast<size_t>(RepcaExternalVariables::IR);
        const auto II                  = static_cast<size_t>(RepcaExternalVariables::II);
        const auto P                   = static_cast<size_t>(RepcaExternalVariables::P);
        const auto Q                   = static_cast<size_t>(RepcaExternalVariables::Q);
        const auto FREQ                = static_cast<size_t>(RepcaExternalVariables::FREQ);
        const auto VREF                = static_cast<size_t>(RepcaExternalVariables::VREF);
        const auto PREF                = static_cast<size_t>(RepcaExternalVariables::PREF);
        const auto QREF                = static_cast<size_t>(RepcaExternalVariables::QREF);
        const auto FREQREF             = static_cast<size_t>(RepcaExternalVariables::FREQREF);
        const auto VOLTAGE_REFERENCE   = static_cast<size_t>(RepcaInternalConstraints::VOLTAGE_REFERENCE);
        const auto ACTIVE_REFERENCE    = static_cast<size_t>(RepcaInternalConstraints::ACTIVE_REFERENCE);
        const auto REACTIVE_REFERENCE  = static_cast<size_t>(RepcaInternalConstraints::REACTIVE_REFERENCE);
        const auto FREQUENCY_REFERENCE = static_cast<size_t>(RepcaInternalConstraints::FREQUENCY_REFERENCE);
        const auto ACTIVE_POWER        = static_cast<size_t>(RepcaInternalConstraints::ACTIVE_POWER);

        const ScalarT v = std::sqrt(external[VR] * external[VR] + external[VI] * external[VI]);

        const ScalarT ir     = this->toComponentBase(external[IR]);
        const ScalarT ii     = this->toComponentBase(external[II]);
        const ScalarT vr     = external[VR] - Rc_ * ir + Xc_ * ii;
        const ScalarT vi     = external[VI] - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc   = std::sqrt(vr * vr + vi * vi);
        const ScalarT vdroop = v + Kc_ * this->toComponentBase(external[Q]);
        const ScalarT vctrl  = static_cast<RealT>(VcompFlag_) * vldc + static_cast<RealT>(!VcompFlag_) * vdroop;

        g[VOLTAGE_REFERENCE]   = -external[VREF] + vctrl + static_cast<RealT>(RefFlag_) * erq_;
        g[REACTIVE_REFERENCE]  = -external[QREF] + external[Q] + this->toSystemBase(static_cast<RealT>(!RefFlag_) * erq_);
        g[ACTIVE_REFERENCE]    = -external[PREF] + external[P] + this->toSystemBase(ep_);
        g[FREQUENCY_REFERENCE] = -external[FREQREF] + external[FREQ] + HALF<RealT> * (fdbd1_ + fdbd2_);
        g[ACTIVE_POWER]        = this->toComponentBase(external[P]);
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
