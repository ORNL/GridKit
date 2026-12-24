/**
 * @file UcbgtImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the UCBGT governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCBGT/Ucbgt.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCBGT/UcbgtData.hpp>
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
       * @brief Construct a UCBGT governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ucbgt<scalar_type, index_type>::Ucbgt(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<UcbgtInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<UcbgtExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<UcbgtCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ucbgt<scalar_type, index_type>::~Ucbgt() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<UcbgtSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the UCBGT configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ucbgt<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ucbgt");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check((Rp_ == ZERO<RealT> && Kmwp_ == ZERO<RealT> && Kmwi_ == ZERO<RealT>) || ports_.in.template get<UcbgtSignalInputs::pelec>().connected(), "pelec signal is required when Rp, Kmwp or Kmwi is nonzero");
        checks.check(rfmin_ < ZERO<RealT> && ZERO<RealT> < rfmax_, "rfmin must be negative and rfmax positive");
        checks.check(errmax_ > ZERO<RealT>, "Err must be nonzero");
        checks.check(Kpg_ > ZERO<RealT> && Kpa_ > ZERO<RealT> && Kpt_ > ZERO<RealT>, "Kpg, Kpa and Kpt must be positive");
        checks.check(FMin_ < Fmax_, "FMin must be less than Fmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Fm_ > ZERO<RealT> && Kt_ > ZERO<RealT>, "Fm and Kt must be positive");
        checks.check(Ttn2_ == ZERO<RealT> || Ttd2_ > ZERO<RealT>, "Ttd2 must be positive when Ttn2 is nonzero");
        checks.check(x1_ < x2_ && x2_ < x3_, "x points must be strictly increasing");
        checks.check(curve_on_ == ZERO<RealT> || (Fx1_ > ZERO<RealT> && Fx2_ > ZERO<RealT> && Fx3_ > ZERO<RealT>), "Fx points must be positive");
        checks.check(ports_.out.template get<UcbgtSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ucbgt: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT pmwset{this->toComponentBase(pmwset_)};

        const ScalarT z1    = this->toComponentBase(pmech);
        const ScalarT heat  = z1 / Kt_ + Wfo_;
        const ScalarT valve = heat / Fm_;
        const ScalarT hn    = heat / speedCurve(omega);

        ScalarT xg{ZERO<RealT>};
        ScalarT xa{ZERO<RealT>};
        ScalarT xt{ZERO<RealT>};
        if (Kig_ > ZERO<RealT>)
        {
          xg = valve;
        }
        if (Kia_ > ZERO<RealT>)
        {
          xa = valve;
        }
        if (Kit_ > ZERO<RealT>)
        {
          xt = valve;
        }

        const ScalarT umw = Kmwp_ * (pmwset - pelec);
        const ScalarT rf  = Math::clamp(freq_system_base_ * umw, freq_system_base_ * rfmin_, freq_system_base_ * rfmax_) / freq_system_base_;
        const ScalarT eg  = limitError(pref + rf - Rp_ * pelec - Rv_ * valve - omega);

        y[Z1]    = z1;
        y[Z2]    = ZERO<RealT>;
        y[VALVE] = valve;
        y[XD]    = eg;
        y[TEX]   = hn;
        y[XW]    = omega;
        y[XE]    = pelec;
        y[XG]    = xg;
        y[XA]    = xa;
        y[XT]    = xt;
        y[XH]    = hn;
        y[XMW]   = ZERO<RealT>;
        y[EG]    = eg;
        y[FV]    = valve;
        y[PMECH] = pmech_;

        w[OMEGA]  = ScalarT{speed_};
        w[PELEC]  = ScalarT{pelec_};
        w[PREF]   = ScalarT{pref_};
        w[PMWSET] = ScalarT{pmwset_};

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
      int Ucbgt<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[Z1]    = true;
        tag_[Z2]    = true;
        tag_[VALVE] = true;
        tag_[XD]    = true;
        tag_[TEX]   = true;
        tag_[XW]    = true;
        tag_[XE]    = true;
        tag_[XG]    = true;
        tag_[XA]    = true;
        tag_[XT]    = true;
        tag_[XH]    = true;
        tag_[XMW]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ucbgt<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ucbgt<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT z1    = y[Z1];
        const ScalarT z2    = y[Z2];
        const ScalarT valve = y[VALVE];
        const ScalarT xd    = y[XD];
        const ScalarT tex   = y[TEX];
        const ScalarT xw    = y[XW];
        const ScalarT xe    = y[XE];
        const ScalarT xg    = y[XG];
        const ScalarT xa    = y[XA];
        const ScalarT xt    = y[XT];
        const ScalarT xh    = y[XH];
        const ScalarT xmw   = y[XMW];
        const ScalarT eg    = y[EG];
        const ScalarT fv    = y[FV];
        const ScalarT pmech = y[PMECH];

        const ScalarT z1_dot    = yp[Z1];
        const ScalarT z2_dot    = yp[Z2];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT tex_dot   = yp[TEX];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xe_dot    = yp[XE];
        const ScalarT xg_dot    = yp[XG];
        const ScalarT xa_dot    = yp[XA];
        const ScalarT xt_dot    = yp[XT];
        const ScalarT xh_dot    = yp[XH];
        const ScalarT xmw_dot   = yp[XMW];

        const ScalarT omega  = w[OMEGA];
        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT pmwset = this->toComponentBase(w[PMWSET]);

        const ScalarT umw   = Kmwp_ * (pmwset - xe) + xmw;
        const ScalarT rf    = Math::clamp(freq_system_base_ * umw, freq_system_base_ * rfmin_, freq_system_base_ * rfmax_) / freq_system_base_;
        const ScalarT dg    = Kdg_ / Tdg_ * (eg - xd);
        const ScalarT ug    = xg + Kpg_ * eg + dg;
        const ScalarT accel = (omega - xw) / Ta_;
        const ScalarT ua    = xa + Kpa_ * (aset_ - accel);
        const ScalarT ut    = xt + Kpt_ * (Tlimit_ - tex);
        const ScalarT heat  = Fm_ * valve;
        const ScalarT hn    = heat / speedCurve(omega);
        const ScalarT z2d   = (Kt_ * (heat - Wfo_) - z1 - Ttd1_ * z2) / tden2_;

        f[Z1]    = -z1_dot + z2;
        f[Z2]    = -z2_dot + z2d;
        f[VALVE] = -valve_dot + Math::antiwindup(valve, (fv - valve) / Tv_, Vmin_, Vmax_);
        f[XD]    = -xd_dot + (eg - xd) / Tdg_;
        f[TEX]   = -tex_dot + (Math::leadlag(hn, xh, Tn_, Td_) - tex) / Tthcp_;
        f[XW]    = -xw_dot + accel;
        f[XE]    = -xe_dot + (pelec - xe) / Tp_;
        f[XG]    = -xg_dot + Kig_ / Kpg_ * (fv - dg - xg);
        f[XA]    = -xa_dot + Kia_ / Kpa_ * (fv - xa);
        f[XT]    = -xt_dot + Kit_ / Kpt_ * (fv - xt);
        f[XH]    = -xh_dot + (hn - xh) / Td_;
        f[XMW]   = -xmw_dot + Math::antiwindup(freq_system_base_ * umw, freq_system_base_ * Kmwi_ * (pmwset - xe), freq_system_base_ * rfmin_, freq_system_base_ * rfmax_) / freq_system_base_;
        f[EG]    = -eg + limitError(pref + rf - Rp_ * xe - Rv_ * fv - omega);
        f[FV]    = -fv + Math::clamp(Math::min(ug, Math::min(ua, ut)), FMin_, Fmax_);
        f[PMECH] = -this->toComponentBase(pmech) + z1 + Ttn1_ * z2 + Ttn2_ * z2d;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the temperature curve of speed
       *
       * Sum of two linear segments, or one when no curve is supplied.
       *
       * @param[in] omega Machine speed deviation.
       * @return Divisor of the fuel flow.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ucbgt<scalar_type, index_type>::speedCurve(ScalarT omega) const
      {
        const ScalarT speed = omega + ONE<RealT>;
        const ScalarT curve = Fx1_ + Math::linseg(speed, x1_, x2_, Fx2_ - Fx1_) + Math::linseg(speed, x2_, x3_, Fx3_ - Fx2_);
        return ONE<RealT> + curve_on_ * (curve - ONE<RealT>);
      }

      /**
       * @brief Apply the deadband and the limit to the speed error
       *
       * Evaluated on the system frequency base.
       *
       * @param[in] error Speed error.
       * @return Limited speed error.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ucbgt<scalar_type, index_type>::limitError(ScalarT error) const
      {
        const RealT band  = freq_system_base_ * dband_;
        const RealT limit = freq_system_base_ * errmax_;
        return Math::clamp(Math::deadband2(freq_system_base_ * error, -band, band), -limit, limit) / freq_system_base_;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ucbgt");
        const Model::ParameterReader    reader(data, "Ucbgt");

        pmech_  = initial_values.requireReal(InitialValue::pmech);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        pmwset_ = initial_values.readReal(InitialValue::pmwset).value_or(pmwset_);

        Rp_     = reader.readReal(Params::Rp).value_or(Rp_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Rv_     = reader.readReal(Params::Rv).value_or(Rv_);
        Kmwp_   = reader.readReal(Params::Kmwp).value_or(Kmwp_);
        Kmwi_   = reader.readReal(Params::Kmwi).value_or(Kmwi_);
        rfmax_  = reader.readReal(Params::rfmax).value_or(rfmax_);
        rfmin_  = reader.readReal(Params::rfmin).value_or(rfmin_);
        Dbd_    = reader.readReal(Params::Dbd).value_or(Dbd_);
        Err_    = reader.readReal(Params::Err).value_or(Err_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        aset_   = reader.readReal(Params::aset).value_or(aset_);
        Kpg_    = reader.readReal(Params::Kpg).value_or(Kpg_);
        Kig_    = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Kdg_    = reader.readReal(Params::Kdg).value_or(Kdg_);
        Tdg_    = reader.readNonNegative(Params::Tdg).value_or(Tdg_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_    = reader.readNonNegative(Params::Kia).value_or(Kia_);
        Kpt_    = reader.readReal(Params::Kpt).value_or(Kpt_);
        Kit_    = reader.readNonNegative(Params::Kit).value_or(Kit_);
        Fmax_   = reader.readReal(Params::Fmax).value_or(Fmax_);
        FMin_   = reader.readReal(Params::FMin).value_or(FMin_);
        Tlimit_ = reader.readReal(Params::Tlimit).value_or(Tlimit_);
        Tthcp_  = reader.readNonNegative(Params::Tthcp).value_or(Tthcp_);
        Tn_     = reader.readNonNegative(Params::Tn).value_or(Tn_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Fm_     = reader.readReal(Params::Fm).value_or(Fm_);
        Wfo_    = reader.readReal(Params::Wfo).value_or(Wfo_);
        Kt_     = reader.readReal(Params::Kt).value_or(Kt_);
        Ttn1_   = reader.readReal(Params::Ttn1).value_or(Ttn1_);
        Ttn2_   = reader.readReal(Params::Ttn2).value_or(Ttn2_);
        Ttd1_   = reader.readNonNegative(Params::Ttd1).value_or(Ttd1_);
        Ttd2_   = reader.readNonNegative(Params::Ttd2).value_or(Ttd2_);
        x1_     = reader.readReal(Params::x1).value_or(x1_);
        Fx1_    = reader.readReal(Params::Fx1).value_or(Fx1_);
        x2_     = reader.readReal(Params::x2).value_or(x2_);
        Fx2_    = reader.readReal(Params::Fx2).value_or(Fx2_);
        x3_     = reader.readReal(Params::x3).value_or(x3_);
        Fx3_    = reader.readReal(Params::Fx3).value_or(Fx3_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::fueldemand, [this]
                      { return y_.getData()[FV]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[VALVE]; });
        monitor_->set(Variable::temperature, [this]
                      { return y_.getData()[TEX]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ucbgt<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<UCBGT_MANIFEST>({&Tp_, &Ta_, &Tdg_, &Tthcp_, &Td_, &Tv_, &Ttd1_});

        dband_                    = std::abs(Dbd_);
        errmax_                   = std::abs(Err_);
        tden2_                    = std::max(Ttd2_, TIME_CONSTANT_MINIMUM<RealT> * Ttd1_);
        const bool curve_supplied = x1_ != ZERO<RealT> || x2_ != ZERO<RealT> || x3_ != ZERO<RealT> || Fx1_ != ZERO<RealT> || Fx2_ != ZERO<RealT> || Fx3_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          x2_ = HALF<RealT>;
          x3_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
