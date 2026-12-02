/**
 * @file ReecbImpl.hpp
 * @brief Definition of an optimal power flow REECB electrical control.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Controller/REECB/Reecb.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      Reecb<scalar_type, index_type>::Reecb(const ModelDataT& data)
        : ComponentT(std::type_identity<Reecb>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reecb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reecb");
        checks.check(mva_ > ZERO<RealT>, "mva must be positive");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(Qmin_ <= Qmax_, "Qmin must be less than or equal to Qmax");
        checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        checks.check(Pmin_ <= Pmax_, "Pmin must be less than or equal to Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::tagInequality()
      {
        const auto VOLTAGE        = static_cast<size_t>(ReecbInternalConstraints::VOLTAGE);
        const auto ACTIVE_POWER   = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_POWER);
        const auto REACTIVE_POWER = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_POWER);
        const auto POWER_FACTOR   = static_cast<size_t>(ReecbInternalConstraints::POWER_FACTOR);
        const auto REACTIVE_LIMIT = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_LIMIT);
        const auto IM2            = static_cast<size_t>(ReecbInternalConstraints::IM2);

        tag_[VOLTAGE]        = false;
        tag_[ACTIVE_POWER]   = false;
        tag_[REACTIVE_POWER] = false;
        tag_[POWER_FACTOR]   = false;
        tag_[REACTIVE_LIMIT] = true;
        tag_[IM2]            = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::initialize()
      {
        const auto VT             = static_cast<size_t>(ReecbInternalVariables::VT);
        const auto PREF           = static_cast<size_t>(ReecbInternalVariables::PREF);
        const auto PFAREF         = static_cast<size_t>(ReecbInternalVariables::PFAREF);
        const auto REACTIVE_LIMIT = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_LIMIT);
        const auto IM2            = static_cast<size_t>(ReecbInternalConstraints::IM2);

        ScalarT* x       = x_.getData();
        RealT*   x_lower = x_lower_.getData();
        RealT*   x_upper = x_upper_.getData();
        RealT*   g_lower = g_lower_.getData();
        RealT*   g_upper = g_upper_.getData();

        x[VT] = ONE<RealT>;

        x_lower[VT]     = std::max(Vdip_, VMEAS_MINIMUM);
        x_upper[VT]     = Vup_;
        x_lower[PREF]   = std::max(Pmin_, ZERO<RealT>);
        x_upper[PREF]   = Pmax_;
        x_lower[PFAREF] = -HALF<RealT> * std::numbers::pi_v<RealT>;
        x_upper[PFAREF] = HALF<RealT> * std::numbers::pi_v<RealT>;
        g_upper[IM2]    = Imax_ * Imax_;

        // Volt/VAr control holds the terminal voltage inside its command limits
        if (QFlag_)
        {
          x_lower[VT] = std::max(x_lower[VT], Vmin_);
          x_upper[VT] = std::min(x_upper[VT], Vmax_);
        }

        // The reactive-power controller holds the feedback inside its limits
        if (QFlag_ && VFlag_)
        {
          g_lower[REACTIVE_LIMIT] = Qmin_;
          g_upper[REACTIVE_LIMIT] = Qmax_;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Reecb<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto VT             = static_cast<size_t>(ReecbInternalVariables::VT);
        const auto PREF           = static_cast<size_t>(ReecbInternalVariables::PREF);
        const auto QEXT           = static_cast<size_t>(ReecbInternalVariables::QEXT);
        const auto PFAREF         = static_cast<size_t>(ReecbInternalVariables::PFAREF);
        const auto VR             = static_cast<size_t>(ReecbExternalVariables::VR);
        const auto VI             = static_cast<size_t>(ReecbExternalVariables::VI);
        const auto IPCMD          = static_cast<size_t>(ReecbExternalVariables::IPCMD);
        const auto IQCMD          = static_cast<size_t>(ReecbExternalVariables::IQCMD);
        const auto PE             = static_cast<size_t>(ReecbExternalVariables::PE);
        const auto QGEN           = static_cast<size_t>(ReecbExternalVariables::QGEN);
        const auto VOLTAGE        = static_cast<size_t>(ReecbInternalConstraints::VOLTAGE);
        const auto ACTIVE_POWER   = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_POWER);
        const auto REACTIVE_POWER = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_POWER);
        const auto POWER_FACTOR   = static_cast<size_t>(ReecbInternalConstraints::POWER_FACTOR);
        const auto REACTIVE_LIMIT = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_LIMIT);
        const auto IM2            = static_cast<size_t>(ReecbInternalConstraints::IM2);

        const ScalarT vt    = x[VT];
        const ScalarT vr    = external[VR];
        const ScalarT vi    = external[VI];
        const ScalarT ip    = this->toComponentBase(external[IPCMD]);
        const ScalarT iq    = this->toComponentBase(external[IQCMD]);
        const ScalarT pmeas = this->toComponentBase(external[PE]);
        const ScalarT qgen  = this->toComponentBase(external[QGEN]);

        const ScalarT qtarget = q_off_ * vt * iq + q_pi_on_ * qgen;

        g[VOLTAGE]        = -vt * vt + vr * vr + vi * vi;
        g[ACTIVE_POWER]   = -x[PREF] + vt * ip;
        g[REACTIVE_POWER] = -x[QEXT] + v_ref_on_ * vt + q_ref_on_ * pf_off_ * this->toSystemBase(qtarget);
        g[POWER_FACTOR]   = -pf_off_ * x[PFAREF] + pf_on_ * (-qtarget + pmeas * std::tan(x[PFAREF]));
        g[REACTIVE_LIMIT] = qgen;
        g[IM2]            = ip * ip + iq * iq;
      }

      template <typename scalar_type, typename index_type>
      void Reecb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Controller::ReecbParameters;

        const Model::ParameterReader reader(data, "Reecb");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        PfFlag_ = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_  = reader.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_  = reader.readBool(Params::QFlag).value_or(QFlag_);
        Vdip_   = reader.readReal(Params::Vdip).value_or(Vdip_);
        Vup_    = reader.readReal(Params::Vup).value_or(Vup_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Imax_   = reader.readReal(Params::Imax).value_or(Imax_);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Reecb<scalar_type, index_type>::setDerivedParameters()
      {
        pf_on_ = ZERO<RealT>;
        if (PfFlag_)
        {
          pf_on_ = ONE<RealT>;
        }
        pf_off_ = ONE<RealT> - pf_on_;

        q_off_ = ONE<RealT>;
        if (QFlag_)
        {
          q_off_ = ZERO<RealT>;
        }

        q_pi_on_ = ZERO<RealT>;
        if (QFlag_ && VFlag_)
        {
          q_pi_on_ = ONE<RealT>;
        }

        v_ref_on_ = ZERO<RealT>;
        if (QFlag_ && !VFlag_)
        {
          v_ref_on_ = ONE<RealT>;
        }
        q_ref_on_ = ONE<RealT> - v_ref_on_;

        this->setComponentBase(MEGA<RealT> * mva_);
      }
    } // namespace Controller
  } // namespace OptimalPowerFlow
} // namespace GridKit
