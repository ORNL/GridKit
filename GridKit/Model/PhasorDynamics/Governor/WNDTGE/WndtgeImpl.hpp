/**
 * @file WndtgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WNDTGE governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTGE/Wndtge.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTGE/WndtgeData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WNDTGE governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wndtge<scalar_type, index_type>::Wndtge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WndtgeInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WndtgeExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WndtgeCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wndtge<scalar_type, index_type>::~Wndtge() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WndtgeSignalOutputs::pord>())
        {
          port.link(&y[PORD], &indices[PORD]);
        }
        if (auto port = ports_.out.template get<WndtgeSignalOutputs::speedt>())
        {
          port.link(&y[OMEGAT], &indices[OMEGAT]);
        }
        if (auto port = ports_.out.template get<WndtgeSignalOutputs::speedg>())
        {
          port.link(&y[OMEGAG], &indices[OMEGAG]);
        }
        return 0;
      }

      /**
       * @brief Validate the WNDTGE configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wndtge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wndtge");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Usize_ == static_cast<RealT>(1.5) || Usize_ == static_cast<RealT>(3.6), "Usize must be 1.5 or 3.6");
        checks.check(Nmass_ == 1 || Nmass_ == 2, "Nmass must be 1 or 2");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Nmass_ == 1 || (Hg_ > ZERO<RealT> && Ktg_ > ZERO<RealT>), "Hg and Ktg must be positive with two masses");
        checks.check(Wbase_ > ZERO<RealT>, "Wbase must be positive");
        checks.check(PIMin_ < PIMax_ && PIMax_ > ZERO<RealT>, "PIMax must be positive and exceed PIMin");
        checks.check(PIRat_ > ZERO<RealT>, "PIRat must be positive");
        checks.check(PWmin_ < PWmax_, "PWmin must be less than PWmax");
        checks.check(PWrat_ > ZERO<RealT>, "PWrat must be positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(Apcflg_ == 0, "active power control is not modeled; Apcflg must be 0");
        checks.check(Kwi_ == ZERO<RealT>, "WindINERTIA is not modeled; Kwi must be 0");
        checks.check(wfflg_ == 0, "WindFREE is not modeled; wfflg must be 0");
        checks.check(ports_.out.template get<WndtgeSignalOutputs::pord>().connected(), "pord output signal must be assigned");
        checks.check(ports_.in.template get<WndtgeSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wndtge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pord{pord_};
        const ScalarT omegat{speedt_};
        const ScalarT omegag{speedg_};
        const ScalarT theta{theta_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pdbr{this->toComponentBase(pdbr_)};
        const ScalarT vwind{vwind_};

        const ScalarT ratio = Kb_ * omegat / vwind;
        const ScalarT po    = this->toComponentBase(pord);
        const ScalarT ep    = po - pstl_;

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};

        const ScalarT xc = -closed;
        const ScalarT wref{static_cast<RealT>(0.51) + pelec * (static_cast<RealT>(1.42) - static_cast<RealT>(0.67) * pelec)};
        const ScalarT ew = omegag - wref;
        const ScalarT xp{restingIntegral(static_cast<RealT>(theta), PIMin_, PIMax_) - Kpp_ * ew};
        const ScalarT pload = pelec + pdbr;

        ScalarT twist{ZERO<RealT>};
        if (Nmass_ == 2)
        {
          twist = pload / (omegag * Ktg_);
        }

        y[THETA]    = theta_;
        y[XP]       = xp;
        y[XT]       = po / omegag - Kptrq_ * ew;
        y[XC]       = xc;
        y[PO]       = po;
        y[WREF]     = wref;
        y[OMEGAT]   = speedt_;
        y[TWIST]    = twist;
        y[OMEGAG]   = speedg_;
        y[XW]       = Math::ramp(ep);
        y[RATIO]    = ratio;
        y[PMECH]    = this->toSystemBase(rotor_ * vwind * vwind * vwind * powerCoefficient(ratio, theta));
        y[THETAREF] = Math::clamp(xp + Kpp_ * ew, PIMin_, PIMax_) + Math::clamp(xc + Kpc_ * ep, ZERO<RealT>, PIMax_);
        y[PORD]     = pord_;

        w[PELEC] = ScalarT{pelec_};
        w[PDBR]  = ScalarT{pdbr_};
        w[VWIND] = ScalarT{vwind_};

        w_.setDataUpdated();
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[THETA]  = true;
        tag_[XP]     = true;
        tag_[XT]     = true;
        tag_[XC]     = true;
        tag_[PO]     = true;
        tag_[WREF]   = true;
        tag_[OMEGAT] = true;
        tag_[TWIST]  = true;
        tag_[OMEGAG] = true;
        tag_[XW]     = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wndtge<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wndtge<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wndtge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT theta    = y[THETA];
        const ScalarT xp       = y[XP];
        const ScalarT xt       = y[XT];
        const ScalarT xc       = y[XC];
        const ScalarT po       = y[PO];
        const ScalarT wref     = y[WREF];
        const ScalarT omegat   = y[OMEGAT];
        const ScalarT twist    = y[TWIST];
        const ScalarT omegag   = y[OMEGAG];
        const ScalarT xw       = y[XW];
        const ScalarT ratio    = y[RATIO];
        const ScalarT pmech    = y[PMECH];
        const ScalarT thetaref = y[THETAREF];
        const ScalarT pord     = y[PORD];

        const ScalarT theta_dot  = yp[THETA];
        const ScalarT xp_dot     = yp[XP];
        const ScalarT xt_dot     = yp[XT];
        const ScalarT xc_dot     = yp[XC];
        const ScalarT po_dot     = yp[PO];
        const ScalarT wref_dot   = yp[WREF];
        const ScalarT omegat_dot = yp[OMEGAT];
        const ScalarT twist_dot  = yp[TWIST];
        const ScalarT omegag_dot = yp[OMEGAG];
        const ScalarT xw_dot     = yp[XW];

        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pdbr  = this->toComponentBase(w[PDBR]);
        const ScalarT vwind = w[VWIND];

        const ScalarT ew     = omegag - wref;
        const ScalarT ep     = po - pstl_;
        const ScalarT tmech  = this->toComponentBase(pmech) / omegat;
        const ScalarT tload  = (pelec + pdbr) / omegag;
        const ScalarT tshaft = Ktg_ * twist + Dtg_ * (omegat - omegag);
        const ScalarT accel  = (tmech - two_mass_ * tshaft - (ONE<RealT> - two_mass_) * tload) / (TWO<RealT> * H_);
        const ScalarT porate = ((Kptrq_ * ew + xt) * omegag - po) / Tpc_;

        f[THETA]    = -theta_dot + Math::antiwindup(theta, Math::slew((thetaref - theta) / Tp_, PIRat_), PIMin_, PIMax_);
        f[XP]       = -xp_dot + Math::antiwindup(xp, Kip_ * ew, PIMin_, PIMax_);
        f[XT]       = -xt_dot + Math::antiwindup(po, Kitrq_ * ew, PWmin_, PWmax_);
        f[XC]       = -xc_dot + Math::antiwindup(xc, Kic_ * ep, ZERO<RealT>, PIMax_);
        f[PO]       = -po_dot + Math::antiwindup(po, Math::slew(porate, PWrat_), PWmin_, PWmax_);
        f[WREF]     = -wref_dot + (static_cast<RealT>(0.51) + pelec * (static_cast<RealT>(1.42) - static_cast<RealT>(0.67) * pelec) - wref) / static_cast<RealT>(5.0);
        f[OMEGAT]   = -omegat_dot + accel;
        f[TWIST]    = -twist_dot + Wbase_ * (omegat - omegag);
        f[OMEGAG]   = -omegag_dot + gain_gen_ * (tshaft - tload) + (ONE<RealT> - two_mass_) * accel;
        f[XW]       = -xw_dot + (Math::ramp(ep) - xw) / Tw_;
        f[RATIO]    = -ratio + Kb_ * omegat / vwind;
        f[PMECH]    = -this->toComponentBase(pmech) + rotor_ * vwind * vwind * vwind * powerCoefficient(ratio, theta);
        f[THETAREF] = -thetaref + Math::clamp(xp + Kpp_ * ew, PIMin_, PIMax_) + Math::clamp(xc + Kpc_ * ep, ZERO<RealT>, PIMax_);
        f[PORD]     = -this->toComponentBase(pord) + po - xw;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the wind power coefficient
       *
       * @param[in] ratio Tip speed ratio.
       * @param[in] theta Blade pitch angle in degrees.
       * @return Power coefficient.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wndtge<scalar_type, index_type>::powerCoefficient(ScalarT ratio, ScalarT theta) const
      {
        const ScalarT c0 = static_cast<RealT>(-4.1909e-1) + ratio * (static_cast<RealT>(2.1808e-1) + ratio * (static_cast<RealT>(-1.2406e-2) + ratio * (static_cast<RealT>(-1.3365e-4) + ratio * (static_cast<RealT>(1.1524e-5)))));
        const ScalarT c1 = static_cast<RealT>(-6.7606e-2) + ratio * (static_cast<RealT>(6.0405e-2) + ratio * (static_cast<RealT>(-1.3934e-2) + ratio * (static_cast<RealT>(1.0683e-3) + ratio * (static_cast<RealT>(-2.3895e-5)))));
        const ScalarT c2 = static_cast<RealT>(1.5727e-2) + ratio * (static_cast<RealT>(-1.0996e-2) + ratio * (static_cast<RealT>(2.1495e-3) + ratio * (static_cast<RealT>(-1.4855e-4) + ratio * (static_cast<RealT>(2.7937e-6)))));
        const ScalarT c3 = static_cast<RealT>(-8.6018e-4) + ratio * (static_cast<RealT>(5.7051e-4) + ratio * (static_cast<RealT>(-1.0479e-4) + ratio * (static_cast<RealT>(5.9924e-6) + ratio * (static_cast<RealT>(-8.9194e-8)))));
        const ScalarT c4 = static_cast<RealT>(1.4787e-5) + ratio * (static_cast<RealT>(-9.4839e-6) + ratio * (static_cast<RealT>(1.6167e-6) + ratio * (static_cast<RealT>(-7.1535e-8) + ratio * (static_cast<RealT>(4.9686e-10)))));
        return c0 + theta * (c1 + theta * (c2 + theta * (c3 + theta * (c4))));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wndtge");
        const Model::ParameterReader    reader(data, "Wndtge");

        pord_   = initial_values.requireReal(InitialValue::pord);
        speedt_ = initial_values.requireReal(InitialValue::speedt);
        speedg_ = initial_values.requireReal(InitialValue::speedg);
        theta_  = initial_values.requireReal(InitialValue::theta);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pdbr_   = initial_values.readReal(InitialValue::pdbr).value_or(pdbr_);
        vwind_  = initial_values.readReal(InitialValue::vwind).value_or(vwind_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Usize_  = reader.readReal(Params::Usize).value_or(Usize_);
        Spdwl_  = reader.readReal(Params::Spdwl).value_or(Spdwl_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tpc_    = reader.readNonNegative(Params::Tpc).value_or(Tpc_);
        Kpp_    = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_    = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kptrq_  = reader.readNonNegative(Params::Kptrq).value_or(Kptrq_);
        Kitrq_  = reader.readNonNegative(Params::Kitrq).value_or(Kitrq_);
        Kpc_    = reader.readNonNegative(Params::Kpc).value_or(Kpc_);
        Kic_    = reader.readNonNegative(Params::Kic).value_or(Kic_);
        PIMax_  = reader.readReal(Params::PIMax).value_or(PIMax_);
        PIMin_  = reader.readReal(Params::PIMin).value_or(PIMin_);
        PIRat_  = reader.readReal(Params::PIRat).value_or(PIRat_);
        PWmax_  = reader.readReal(Params::PWmax).value_or(PWmax_);
        PWmin_  = reader.readReal(Params::PWmin).value_or(PWmin_);
        PWrat_  = reader.readReal(Params::PWrat).value_or(PWrat_);
        H_      = reader.readReal(Params::H).value_or(H_);
        Nmass_  = reader.readInteger(Params::Nmass).value_or(Nmass_);
        Hg_     = reader.readNonNegative(Params::Hg).value_or(Hg_);
        Ktg_    = reader.readNonNegative(Params::Ktg).value_or(Ktg_);
        Dtg_    = reader.readNonNegative(Params::Dtg).value_or(Dtg_);
        Wbase_  = reader.readReal(Params::Wbase).value_or(Wbase_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Apcflg_ = reader.readInteger(Params::Apcflg).value_or(Apcflg_);
        Tpav_   = reader.readNonNegative(Params::Tpav).value_or(Tpav_);
        Pa_     = reader.readReal(Params::Pa).value_or(Pa_);
        Pbc_    = reader.readReal(Params::Pbc).value_or(Pbc_);
        Pd_     = reader.readReal(Params::Pd).value_or(Pd_);
        Fa_     = reader.readReal(Params::Fa).value_or(Fa_);
        Fb_     = reader.readReal(Params::Fb).value_or(Fb_);
        Fc_     = reader.readReal(Params::Fc).value_or(Fc_);
        Fd_     = reader.readReal(Params::Fd).value_or(Fd_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Kwi_    = reader.readReal(Params::Kwi).value_or(Kwi_);
        dbwi_   = reader.readNonNegative(Params::dbwi).value_or(dbwi_);
        Tlpwi_  = reader.readNonNegative(Params::Tlpwi).value_or(Tlpwi_);
        Twowi_  = reader.readNonNegative(Params::Twowi).value_or(Twowi_);
        urlwi_  = reader.readReal(Params::urlwi).value_or(urlwi_);
        drlwi_  = reader.readReal(Params::drlwi).value_or(drlwi_);
        Pmxwi_  = reader.readReal(Params::Pmxwi).value_or(Pmxwi_);
        Pmnwi_  = reader.readReal(Params::Pmnwi).value_or(Pmnwi_);
        wfflg_  = reader.readInteger(Params::wfflg).value_or(wfflg_);
        Td1_    = reader.readNonNegative(Params::Td1).value_or(Td1_);
        Tpset_  = reader.readNonNegative(Params::Tpset).value_or(Tpset_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[PORD]; });
        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::theta, [this]
                      { return y_.getData()[THETA]; });
        monitor_->set(Variable::speedt, [this]
                      { return y_.getData()[OMEGAT]; });
        monitor_->set(Variable::speedg, [this]
                      { return y_.getData()[OMEGAG]; });
        monitor_->set(Variable::wref, [this]
                      { return y_.getData()[WREF]; });
        monitor_->set(Variable::twist, [this]
                      { return y_.getData()[TWIST]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wndtge<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WNDTGE_MANIFEST>({&Tp_, &Tpc_, &Tw_});

        if (Nmass_ == 2)
        {
          two_mass_ = ONE<RealT>;
        }
        if (Nmass_ == 2 && Hg_ > ZERO<RealT>)
        {
          gain_gen_ = HALF<RealT> / Hg_;
        }
        rotor_ = static_cast<RealT>(0.00159);
        if (Usize_ > TWO<RealT>)
        {
          rotor_ = static_cast<RealT>(0.00145);
        }
        Kb_ = static_cast<RealT>(56.6);
        if (Usize_ > TWO<RealT>)
        {
          Kb_ = static_cast<RealT>(69.5);
        }
        pstl_ = std::min(std::max(ONE<RealT>, Pmin_), Pmax_);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
