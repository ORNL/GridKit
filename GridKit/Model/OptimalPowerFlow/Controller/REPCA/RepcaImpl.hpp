/**
 * @file RepcaImpl.hpp
 * @brief Definition of an optimal power flow REPCA plant control.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Controller/REPCA/Repca.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      Repca<scalar_type, index_type>::Repca(const ModelDataT& data)
        : ComponentT(std::type_identity<Repca>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repca<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repca");
        checks.check(mva_ > ZERO<RealT>, "mva must be positive");
        checks.check(dbdlow_ <= ZERO<RealT> && ZERO<RealT> <= dbdupper_, "dbdlow/dbdupper must satisfy dbdlow <= 0 <= dbdupper");
        checks.check(Qmin_ <= Qmax_, "Qmin must be less than or equal to Qmax");
        checks.check(Pmin_ <= Pmax_, "Pmin must be less than or equal to Pmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::tagInequality()
      {
        const auto VOLTAGE        = static_cast<size_t>(RepcaInternalConstraints::VOLTAGE);
        const auto REACTIVE_POWER = static_cast<size_t>(RepcaInternalConstraints::REACTIVE_POWER);
        const auto ACTIVE_POWER   = static_cast<size_t>(RepcaInternalConstraints::ACTIVE_POWER);
        const auto REACTIVE_LIMIT = static_cast<size_t>(RepcaInternalConstraints::REACTIVE_LIMIT);

        tag_[VOLTAGE]        = false;
        tag_[REACTIVE_POWER] = false;
        tag_[ACTIVE_POWER]   = false;
        tag_[REACTIVE_LIMIT] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::initialize()
      {
        const auto VREF           = static_cast<size_t>(RepcaInternalVariables::VREF);
        const auto PREF           = static_cast<size_t>(RepcaInternalVariables::PREF);
        const auto REACTIVE_LIMIT = static_cast<size_t>(RepcaInternalConstraints::REACTIVE_LIMIT);

        x_.getData()[VREF] = ONE<RealT>;

        // At steady state the active-power command is the branch active power
        x_lower_.getData()[PREF] = Pmin_;
        x_upper_.getData()[PREF] = Pmax_;

        g_lower_.getData()[REACTIVE_LIMIT] = Qmin_;
        g_upper_.getData()[REACTIVE_LIMIT] = Qmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Repca<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto VREF           = static_cast<size_t>(RepcaInternalVariables::VREF);
        const auto QREF           = static_cast<size_t>(RepcaInternalVariables::QREF);
        const auto PREF           = static_cast<size_t>(RepcaInternalVariables::PREF);
        const auto VR             = static_cast<size_t>(RepcaExternalVariables::VR);
        const auto VI             = static_cast<size_t>(RepcaExternalVariables::VI);
        const auto IR             = static_cast<size_t>(RepcaExternalVariables::IR);
        const auto II             = static_cast<size_t>(RepcaExternalVariables::II);
        const auto P              = static_cast<size_t>(RepcaExternalVariables::P);
        const auto Q              = static_cast<size_t>(RepcaExternalVariables::Q);
        const auto QEXT           = static_cast<size_t>(RepcaExternalVariables::QEXT);
        const auto VOLTAGE        = static_cast<size_t>(RepcaInternalConstraints::VOLTAGE);
        const auto REACTIVE_POWER = static_cast<size_t>(RepcaInternalConstraints::REACTIVE_POWER);
        const auto ACTIVE_POWER   = static_cast<size_t>(RepcaInternalConstraints::ACTIVE_POWER);
        const auto REACTIVE_LIMIT = static_cast<size_t>(RepcaInternalConstraints::REACTIVE_LIMIT);

        const ScalarT vr = external[VR];
        const ScalarT vi = external[VI];
        const ScalarT ir = this->toComponentBase(external[IR]);
        const ScalarT ii = this->toComponentBase(external[II]);
        const ScalarT p  = this->toComponentBase(external[P]);
        const ScalarT q  = this->toComponentBase(external[Q]);

        const ScalarT vldcr  = vr - Rc_ * ir + Xc_ * ii;
        const ScalarT vldci  = vi - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc   = std::sqrt(vldcr * vldcr + vldci * vldci);
        const ScalarT vdroop = std::sqrt(vr * vr + vi * vi) + Kc_ * q;
        const ScalarT vmeas  = vcomp_on_ * vldc + vcomp_off_ * vdroop;

        g[VOLTAGE]        = -x[VREF] + vmeas + ref_on_ * deadband_;
        g[REACTIVE_POWER] = -x[QREF] + q + ref_off_ * deadband_;
        g[ACTIVE_POWER]   = -x[PREF] + p;
        g[REACTIVE_LIMIT] = this->toComponentBase(external[QEXT]);
      }

      template <typename scalar_type, typename index_type>
      void Repca<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Controller::RepcaParameters;

        const Model::ParameterReader reader(data, "Repca");

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        VcompFlag_ = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        RefFlag_   = reader.readBool(Params::RefFlag).value_or(RefFlag_);
        Rc_        = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_        = reader.readReal(Params::Xc).value_or(Xc_);
        Kc_        = reader.readReal(Params::Kc).value_or(Kc_);
        dbdlow_    = reader.readReal(Params::dbdlow).value_or(dbdlow_);
        dbdupper_  = reader.readReal(Params::dbdupper).value_or(dbdupper_);
        Qmax_      = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_      = reader.readReal(Params::Qmin).value_or(Qmin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Repca<scalar_type, index_type>::setDerivedParameters()
      {
        vcomp_on_ = ZERO<RealT>;
        if (VcompFlag_)
        {
          vcomp_on_ = ONE<RealT>;
        }
        vcomp_off_ = ONE<RealT> - vcomp_on_;

        ref_on_ = ZERO<RealT>;
        if (RefFlag_)
        {
          ref_on_ = ONE<RealT>;
        }
        ref_off_ = ONE<RealT> - ref_on_;

        deadband_ = HALF<RealT> * (dbdlow_ + dbdupper_);

        this->setComponentBase(MEGA<RealT> * mva_);
      }
    } // namespace Controller
  } // namespace OptimalPowerFlow
} // namespace GridKit
