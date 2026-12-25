/**
 * @file ReecbImpl.hpp
 * @brief Definition of the steady state of Reecb.
 */

#pragma once

#include <cmath>
#include <limits>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Controller/REECB/Reecb.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Reecb<scalar_type, index_type>::Reecb(const ModelDataT& data)
        : ComponentT(std::type_identity<Reecb>{}, data.id)
      {
        using Params = ReecbParameters;
        const Model::ParameterReader reader(data, "Reecb");

        this->setComponentBase(reader.readReal(Params::mva).value_or(0.0) * static_cast<RealT>(1.0e6));
        const bool PfFlag = reader.readBool(Params::PfFlag).value_or(false);
        const bool VFlag  = reader.readBool(Params::VFlag).value_or(false);
        const bool QFlag  = reader.readBool(Params::QFlag).value_or(false);
        const bool Pqflag = reader.readBool(Params::Pqflag).value_or(false);
        Vref0_            = reader.readReal(Params::Vref0).value_or(Vref0_);
        dbd1_             = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_             = reader.readReal(Params::dbd2).value_or(dbd2_);
        kqv_              = reader.readReal(Params::kqv).value_or(kqv_);
        Iql1_             = reader.readReal(Params::Iql1).value_or(Iql1_);
        Iqh1_             = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Qmax_             = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_             = reader.readReal(Params::Qmin).value_or(Qmin_);
        Vmax_             = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_             = reader.readReal(Params::Vmin).value_or(Vmin_);
        Pmax_             = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_             = reader.readReal(Params::Pmin).value_or(Pmin_);
        Imax_             = reader.readReal(Params::Imax).value_or(Imax_);
        pf_on_            = static_cast<RealT>(PfFlag && (!QFlag || VFlag));
        q_pi_on_          = static_cast<RealT>(QFlag && VFlag);
        v_ref_on_         = static_cast<RealT>(QFlag && !VFlag);
        vref0_on_         = static_cast<RealT>(data.parameters.contains(Params::Vref0));
        q_off_            = static_cast<RealT>(!QFlag);
        q_on_             = static_cast<RealT>(QFlag);
        pq_off_           = static_cast<RealT>(!Pqflag);
        pq_on_            = static_cast<RealT>(Pqflag);
        pe_connected_     = data.signal_inputs.contains(ReecbSignalInputs::pe);
        qgen_connected_   = data.signal_inputs.contains(ReecbSignalInputs::qgen);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reecb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reecb");
        checks.check(std::isfinite(this->va_component_base_) && this->va_component_base_ > ZERO<RealT>, "mva must be finite and positive");
        checks.check(dbd1_ <= ZERO<RealT> && ZERO<RealT> <= dbd2_, "The voltage deadband must contain zero");
        checks.check(kqv_ >= ZERO<RealT>, "kqv must be non-negative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must not exceed Iqh1");
        checks.check(Qmin_ <= Qmax_, "Qmin must not exceed Qmax");
        checks.check(Vmin_ <= Vmax_, "Vmin must not exceed Vmax");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::tagInequality()
      {
        const auto ACTIVE_POWER      = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_POWER);
        const auto VOLTAGE           = static_cast<size_t>(ReecbInternalConstraints::VOLTAGE);
        const auto ACTIVE_FEEDBACK   = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_FEEDBACK);
        const auto REACTIVE_FEEDBACK = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_FEEDBACK);

        this->tag_[ACTIVE_POWER]      = true;
        this->tag_[VOLTAGE]           = true;
        // Open feedback ports use the measured voltage and current commands.
        this->tag_[ACTIVE_FEEDBACK]   = pe_connected_;
        this->tag_[REACTIVE_FEEDBACK] = qgen_connected_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::initialize()
      {
        const auto ILCAP        = static_cast<size_t>(ReecbInternalVariables::ILCAP);
        const auto ACTIVE_POWER = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_POWER);
        const auto VOLTAGE      = static_cast<size_t>(ReecbInternalConstraints::VOLTAGE);

        this->x_lower_.getData()[ILCAP]        = ZERO<RealT>;
        this->x_.getData()[ILCAP]              = Imax_;
        this->g_lower_.getData()[ACTIVE_POWER] = Pmin_;
        this->g_upper_.getData()[ACTIVE_POWER] = Pmax_;
        if (q_pi_on_ != ZERO<RealT>)
        {
          this->g_lower_.getData()[VOLTAGE] = Vmin_;
          this->g_upper_.getData()[VOLTAGE] = Vmax_;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Reecb<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto IQCMD             = static_cast<size_t>(ReecbInternalVariables::IQCMD);
        const auto IPCMD             = static_cast<size_t>(ReecbInternalVariables::IPCMD);
        const auto IQCTL             = static_cast<size_t>(ReecbInternalVariables::IQCTL);
        const auto ILCAP             = static_cast<size_t>(ReecbInternalVariables::ILCAP);
        const auto IQV               = static_cast<size_t>(ReecbInternalVariables::IQV);
        const auto QREF              = static_cast<size_t>(ReecbInternalVariables::QREF);
        const auto VR                = static_cast<size_t>(ReecbExternalVariables::VR);
        const auto VI                = static_cast<size_t>(ReecbExternalVariables::VI);
        const auto PE                = static_cast<size_t>(ReecbExternalVariables::PE);
        const auto QGEN              = static_cast<size_t>(ReecbExternalVariables::QGEN);
        const auto QEXT              = static_cast<size_t>(ReecbExternalVariables::QEXT);
        const auto PFAREF            = static_cast<size_t>(ReecbExternalVariables::PFAREF);
        const auto PREF              = static_cast<size_t>(ReecbExternalVariables::PREF);
        const auto ACTIVE_CURRENT    = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_CURRENT);
        const auto REACTIVE_CURRENT  = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_CURRENT);
        const auto CONTROL           = static_cast<size_t>(ReecbInternalConstraints::CONTROL);
        const auto UNUSED_REFERENCE  = static_cast<size_t>(ReecbInternalConstraints::UNUSED_REFERENCE);
        const auto ACTIVE_POWER      = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_POWER);
        const auto VOLTAGE           = static_cast<size_t>(ReecbInternalConstraints::VOLTAGE);
        const auto ACTIVE_FEEDBACK   = static_cast<size_t>(ReecbInternalConstraints::ACTIVE_FEEDBACK);
        const auto REACTIVE_FEEDBACK = static_cast<size_t>(ReecbInternalConstraints::REACTIVE_FEEDBACK);
        const auto CAPACITY          = static_cast<size_t>(ReecbInternalConstraints::CAPACITY);
        const auto SUPPORT           = static_cast<size_t>(ReecbInternalConstraints::SUPPORT);
        const auto REFERENCE         = static_cast<size_t>(ReecbInternalConstraints::REFERENCE);

        const ScalarT v = std::sqrt(external[VR] * external[VR] + external[VI] * external[VI]);

        const ScalarT vsafe = Math::max(v, VMEAS_MINIMUM);
        const ScalarT ip    = this->toComponentBase(x[IPCMD]);
        const ScalarT iq    = this->toComponentBase(x[IQCMD]);
        const ScalarT pref  = this->toComponentBase(external[PREF]);

        // The lower-priority axis receives the remaining current capacity.
        const ScalarT   high     = pq_on_ * ip + pq_off_ * iq;
        const ScalarT   square   = (Imax_ - high) * (Imax_ + high);
        constexpr RealT width    = ONE<RealT> / Math::MU<RealT>;
        constexpr RealT knee     = 100.0 * std::numeric_limits<RealT>::epsilon() * width;
        const ScalarT   positive = HALF<RealT> * (square + std::sqrt(square * square + knee * knee));
        g[CAPACITY]              = -x[ILCAP] + positive / std::sqrt(positive + width * width);
        const ScalarT capacity   = x[ILCAP];
        const ScalarT ipmax      = pq_on_ * Imax_ + pq_off_ * capacity;
        const ScalarT iqmax      = pq_on_ * capacity + pq_off_ * Imax_;

        const ScalarT verr   = Math::deadband2(vref0_on_ * (Vref0_ - v), dbd1_, dbd2_);
        g[SUPPORT]           = -x[IQV] + Math::clamp(kqv_ * verr, Iql1_, Iqh1_);
        const ScalarT iqbase = q_on_ * Math::clamp(x[IQCTL], -iqmax, iqmax) + q_off_ * x[IQCTL];
        g[ACTIVE_CURRENT]    = -ip + Math::clamp(pref / vsafe, ZERO<RealT>, ipmax);
        g[REACTIVE_CURRENT]  = -iq + Math::clamp(iqbase + x[IQV], -iqmax, iqmax);

        // The Volt/VAr port carries a voltage in direct voltage control.
        const ScalarT qref = x[QREF];
        g[REFERENCE]       = -qref + this->toComponentBase(pf_on_ * external[PE] * std::tan(external[PFAREF]) + (ONE<RealT> - pf_on_) * external[QEXT]);
        g[CONTROL]         = q_off_ * (qref / vsafe - x[IQCTL])
                     + v_ref_on_ * (Math::clamp(external[QEXT], Vmin_, Vmax_) - v)
                     + q_pi_on_ * (Math::clamp(qref, Qmin_, Qmax_) - this->toComponentBase(external[QGEN]));
        g[UNUSED_REFERENCE]  = pf_on_ * external[QEXT] + (ONE<RealT> - pf_on_) * external[PFAREF];
        g[ACTIVE_POWER]      = pref;
        g[VOLTAGE]           = v;
        g[ACTIVE_FEEDBACK]   = -external[PE] + vsafe * x[IPCMD];
        g[REACTIVE_FEEDBACK] = -external[QGEN] + vsafe * x[IQCMD];
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit
