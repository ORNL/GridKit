/**
 * @file Ggov2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GGOV2 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV2/Ggov2.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV2/Ggov2Data.hpp>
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
       * @brief Construct a GGOV2 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ggov2<scalar_type, index_type>::Ggov2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ggov2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ggov2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ggov2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ggov2<scalar_type, index_type>::~Ggov2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ggov2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ggov2SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the GGOV2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ggov2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ggov2");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Rselect_ == 1 || Rselect_ == 0 || Rselect_ == static_cast<IdxT>(-1) || Rselect_ == static_cast<IdxT>(-2), "Rselect must be 1, 0, -1 or -2");
        checks.check(Flag_ == 0 || Flag_ == 1, "Flag must be 0 or 1");
        checks.check((Rselect_ != 1 && Kimw_ == ZERO<RealT>) || ports_.in.template get<Ggov2SignalInputs::pelec>().connected(), "pelec signal is required when Rselect is 1 or Kimw is nonzero");
        checks.check(Minerr_ < ZERO<RealT> && ZERO<RealT> < Maxerr_, "Minerr must be negative and Maxerr positive");
        checks.check(Kpgov_ + Kigov_ > ZERO<RealT>, "Kpgov or Kigov must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Rclose_ < ZERO<RealT> && ZERO<RealT> < Ropen_, "Rclose must be negative and Ropen positive");
        checks.check(Kturb_ > ZERO<RealT>, "Kturb must be positive");
        checks.check(Tc_ == ZERO<RealT> || Tb_ > TIME_CONSTANT_MINIMUM<RealT>, "Tb must be positive when Tc is nonzero");
        checks.check(Tsa_ == ZERO<RealT> || Tsb_ > TIME_CONSTANT_MINIMUM<RealT>, "Tsb must be positive when Tsa is nonzero");
        checks.check(Teng_ == ZERO<RealT>, "transport delay Teng is not supported");
        checks.check(Ka_ == ZERO<RealT> || Aset_ > ZERO<RealT>, "Aset must be positive when Ka is nonzero");
        checks.check(Flim1_ == ZERO<RealT> || Prate_ > ZERO<RealT>, "Prate must be positive when Flim1 is nonzero");
        checks.check((Flim2_ == ZERO<RealT> || Flim2_ < Flim1_) && (Flim3_ == ZERO<RealT> || Flim3_ < Flim2_) && (Flim4_ == ZERO<RealT> || Flim4_ < Flim3_) && (Flim5_ == ZERO<RealT> || Flim5_ < Flim4_) && (Flim6_ == ZERO<RealT> || Flim6_ < Flim5_) && (Flim7_ == ZERO<RealT> || Flim7_ < Flim6_) && (Flim8_ == ZERO<RealT> || Flim8_ < Flim7_) && (Flim9_ == ZERO<RealT> || Flim9_ < Flim8_) && (Flim10_ == ZERO<RealT> || Flim10_ < Flim9_), "Flim thresholds must decrease and end at the first zero");
        checks.check((Flim1_ == ZERO<RealT> || Plim1_ > Vmin_) && (Flim2_ == ZERO<RealT> || Plim2_ > Vmin_) && (Flim3_ == ZERO<RealT> || Plim3_ > Vmin_) && (Flim4_ == ZERO<RealT> || Plim4_ > Vmin_) && (Flim5_ == ZERO<RealT> || Plim5_ > Vmin_) && (Flim6_ == ZERO<RealT> || Plim6_ > Vmin_) && (Flim7_ == ZERO<RealT> || Plim7_ > Vmin_) && (Flim8_ == ZERO<RealT> || Plim8_ > Vmin_) && (Flim9_ == ZERO<RealT> || Plim9_ > Vmin_) && (Flim10_ == ZERO<RealT> || Plim10_ > Vmin_), "Plim limits in use must exceed Vmin");
        checks.check(ports_.out.template get<Ggov2SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ggov2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ggov2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT ldref{this->toComponentBase(ldref_)};
        const ScalarT omega{speed_};

        if (ports_.in.template get<Ggov2SignalInputs::ldref>().connected())
        {
          ldref_on_ = ONE<RealT>;
        }

        const ScalarT freq  = freq_system_base_ * (ONE<RealT> + omega);
        const ScalarT vset  = Vmax_ * Math::above(freq, Flim1_) + Plim1_ * Math::inside(freq, Flim2_, Flim1_) + Plim2_ * Math::inside(freq, Flim3_, Flim2_) + Plim3_ * Math::inside(freq, Flim4_, Flim3_) + Plim4_ * Math::inside(freq, Flim5_, Flim4_) + Plim5_ * Math::inside(freq, Flim6_, Flim5_) + Plim6_ * Math::inside(freq, Flim7_, Flim6_) + Plim7_ * Math::inside(freq, Flim8_, Flim7_) + Plim8_ * Math::inside(freq, Flim9_, Flim8_) + Plim9_ * Math::inside(freq, Flim10_, Flim9_) + Plim10_ * Math::below(freq, Flim10_);
        const ScalarT xturb = this->toComponentBase(pmech) + damping_ * omega;
        const ScalarT xact  = (xturb / Kturb_ + Wfnl_) / (ONE<RealT> + speed_on_ * omega);
        const ScalarT fuel  = xact * (ONE<RealT> + speed_on_ * omega);
        const ScalarT texh  = fuel * std::exp(exponent_ * std::log1p(omega));
        const ScalarT lref  = Ldref_ + ldref_on_ * (ldref - Ldref_);
        const ScalarT eload = (lref + paux) / Kturb_ + Wfnl_ - texh;

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        ScalarT xldint{ONE<RealT> + static_cast<RealT>(36.0) / Math::MU<RealT>};
        if (Kpload_ > ZERO<RealT>)
        {
          xldint = xact;
        }
        else if (int_load_ > ZERO<RealT>)
        {
          xldint = ONE<RealT> + eload;
        }

        const ScalarT yr = pe_on_ * pelec + valve_on_ * xact + out_on_ * xact;
        const ScalarT eg = limitError(pref + paux - omega - R_ * yr);

        y[PMEAS]  = pelec;
        y[XD]     = eg;
        y[XI]     = xact;
        y[XACT]   = xact;
        y[XTURB]  = xturb;
        y[XLOAD]  = texh;
        y[XLDINT] = xldint;
        y[XMW]    = ZERO<RealT>;
        y[XACC]   = omega;
        y[XTEMP]  = texh;
        y[XTRACK] = xact;
        y[VLIM]   = vset;
        y[VSET]   = vset;
        y[EG]     = eg;
        y[FSRN]   = Kpgov_ * eg + xact;
        y[FSRA]   = xact + Ka_ * Ta_ * Aset_;
        y[FSRT]   = Math::min(xldint + Kpload_ * eload, ONE<RealT>);
        y[FSR]    = xact;
        y[PMECH]  = pmech_;

        w[PREF]   = ScalarT{pref_};
        w[PAUX]   = ScalarT{paux_};
        w[PMWSET] = ScalarT{pmwset_};
        w[PELEC]  = ScalarT{pelec_};
        w[LDREF]  = ScalarT{ldref_};
        w[OMEGA]  = ScalarT{speed_};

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
      int Ggov2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PMEAS]  = true;
        tag_[XD]     = true;
        tag_[XI]     = true;
        tag_[XACT]   = true;
        tag_[XTURB]  = true;
        tag_[XLOAD]  = true;
        tag_[XLDINT] = true;
        tag_[XMW]    = true;
        tag_[XACC]   = true;
        tag_[XTEMP]  = true;
        tag_[XTRACK] = true;
        tag_[VLIM]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ggov2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ggov2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ggov2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ggov2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ggov2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT pmeas  = y[PMEAS];
        const ScalarT xd     = y[XD];
        const ScalarT xi     = y[XI];
        const ScalarT xact   = y[XACT];
        const ScalarT xturb  = y[XTURB];
        const ScalarT xload  = y[XLOAD];
        const ScalarT xldint = y[XLDINT];
        const ScalarT xmw    = y[XMW];
        const ScalarT xacc   = y[XACC];
        const ScalarT xtemp  = y[XTEMP];
        const ScalarT xtrack = y[XTRACK];
        const ScalarT vlim   = y[VLIM];
        const ScalarT vset   = y[VSET];
        const ScalarT eg     = y[EG];
        const ScalarT fsrn   = y[FSRN];
        const ScalarT fsra   = y[FSRA];
        const ScalarT fsrt   = y[FSRT];
        const ScalarT fsr    = y[FSR];
        const ScalarT pmech  = y[PMECH];

        const ScalarT pmeas_dot  = yp[PMEAS];
        const ScalarT xd_dot     = yp[XD];
        const ScalarT xi_dot     = yp[XI];
        const ScalarT xact_dot   = yp[XACT];
        const ScalarT xturb_dot  = yp[XTURB];
        const ScalarT xload_dot  = yp[XLOAD];
        const ScalarT xldint_dot = yp[XLDINT];
        const ScalarT xmw_dot    = yp[XMW];
        const ScalarT xacc_dot   = yp[XACC];
        const ScalarT xtemp_dot  = yp[XTEMP];
        const ScalarT xtrack_dot = yp[XTRACK];
        const ScalarT vlim_dot   = yp[VLIM];

        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT paux   = this->toComponentBase(w[PAUX]);
        const ScalarT pmwset = this->toComponentBase(w[PMWSET]);
        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT ldref  = this->toComponentBase(w[LDREF]);
        const ScalarT omega  = w[OMEGA];

        const ScalarT freq  = freq_system_base_ * (ONE<RealT> + omega);
        const ScalarT yr    = pe_on_ * pmeas + valve_on_ * xact + out_on_ * fsr;
        const ScalarT lref  = Ldref_ + ldref_on_ * (ldref - Ldref_);
        const ScalarT dg    = Kdgov_ / Tdgov_ * (eg - xd);
        const ScalarT accel = (omega - xacc) / Ta_;
        const ScalarT fuel  = xact * (ONE<RealT> + speed_on_ * omega);
        const ScalarT texh  = fuel * std::exp(exponent_ * std::log1p(omega));
        const ScalarT eload = (lref + paux) / Kturb_ + Wfnl_ - xload;
        const ScalarT pfuel = Kturb_ * (fuel - Wfnl_);
        const ScalarT fsrl  = Math::min(fsrn, fsrt);

        f[PMEAS]  = -pmeas_dot + (pelec - pmeas) / Tpelec_;
        f[XD]     = -xd_dot + (eg - xd) / Tdgov_;
        f[XI]     = -xi_dot + rate_gov_ * (fsr - xi) + Math::antiwindup(fsrn, int_gov_ * eg, Vmin_, Vmax_);
        f[XACT]   = -xact_dot + Math::clamp((fsr - xact) / Tact_, Rclose_, Ropen_);
        f[XTURB]  = -xturb_dot + (pfuel - xturb) / Tb_;
        f[XLOAD]  = -xload_dot + (Math::leadlag(texh, xtemp, Tsa_, Tsb_) - xload) / Tfload_;
        f[XLDINT] = -xldint_dot + rate_load_ * (fsr - xldint) + int_load_ * (eload - Math::ramp(xldint - ONE<RealT>));
        f[XMW]    = -xmw_dot + Math::antiwindup(freq_system_base_ * xmw, freq_system_base_ * Kimw_ * (pmwset - pmeas), static_cast<RealT>(-1.1) * freq_system_base_ * R_, static_cast<RealT>(1.1) * freq_system_base_ * R_) / freq_system_base_;
        f[XACC]   = -xacc_dot + accel;
        f[XTEMP]  = -xtemp_dot + (texh - xtemp) / Tsb_;
        f[XTRACK] = -xtrack_dot + (fsr - xtrack) / Ta_;
        f[VLIM]   = -vlim_dot + Prate_ * (Math::above(vset - vlim, ZERO<RealT>) - Math::below(vset - vlim, ZERO<RealT>));
        f[VSET]   = -vset + Vmax_ * Math::above(freq, Flim1_) + Plim1_ * Math::inside(freq, Flim2_, Flim1_) + Plim2_ * Math::inside(freq, Flim3_, Flim2_) + Plim3_ * Math::inside(freq, Flim4_, Flim3_) + Plim4_ * Math::inside(freq, Flim5_, Flim4_) + Plim5_ * Math::inside(freq, Flim6_, Flim5_) + Plim6_ * Math::inside(freq, Flim7_, Flim6_) + Plim7_ * Math::inside(freq, Flim8_, Flim7_) + Plim8_ * Math::inside(freq, Flim9_, Flim8_) + Plim9_ * Math::inside(freq, Flim10_, Flim9_) + Plim10_ * Math::below(freq, Flim10_);
        f[EG]     = -eg + limitError(pref + paux + xmw - omega - R_ * yr);
        f[FSRN]   = -fsrn + Kpgov_ * eg + xi + dg;
        f[FSRA]   = -fsra + xtrack + Ka_ * Ta_ * (Aset_ - accel);
        f[FSRT]   = -fsrt + Math::min(xldint + Kpload_ * eload, ONE<RealT>);
        f[FSR]    = -fsr + Math::clamp(fsrl - acc_on_ * Math::ramp(fsrl - fsra), Vmin_, vlim);
        f[PMECH]  = -this->toComponentBase(pmech) + Math::leadlag(pfuel, xturb, Tc_, Tb_) - damping_ * omega;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Apply the deadband and the limits to the governor error
       *
       * Evaluated on the system frequency base.
       *
       * @param[in] error Governor error.
       * @return Limited governor error.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ggov2<scalar_type, index_type>::limitError(ScalarT error) const
      {
        const RealT band = freq_system_base_ * Db_;
        return Math::clamp(Math::deadband2(freq_system_base_ * error, -band, band), freq_system_base_ * Minerr_, freq_system_base_ * Maxerr_) / freq_system_base_;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ggov2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ggov2");
        const Model::ParameterReader    reader(data, "Ggov2");

        pmech_  = initial_values.requireReal(InitialValue::pmech);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_   = initial_values.readReal(InitialValue::paux).value_or(paux_);
        pmwset_ = initial_values.readReal(InitialValue::pmwset).value_or(pmwset_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        ldref_  = initial_values.readReal(InitialValue::ldref).value_or(ldref_);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Rselect_ = reader.readInteger(Params::Rselect).value_or(Rselect_);
        Flag_    = reader.readInteger(Params::Flag).value_or(Flag_);
        R_       = reader.readNonNegative(Params::R).value_or(R_);
        Tpelec_  = reader.readNonNegative(Params::Tpelec).value_or(Tpelec_);
        Maxerr_  = reader.readReal(Params::Maxerr).value_or(Maxerr_);
        Minerr_  = reader.readReal(Params::Minerr).value_or(Minerr_);
        Kpgov_   = reader.readNonNegative(Params::Kpgov).value_or(Kpgov_);
        Kigov_   = reader.readNonNegative(Params::Kigov).value_or(Kigov_);
        Kdgov_   = reader.readNonNegative(Params::Kdgov).value_or(Kdgov_);
        Tdgov_   = reader.readNonNegative(Params::Tdgov).value_or(Tdgov_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        Tact_    = reader.readNonNegative(Params::Tact).value_or(Tact_);
        Kturb_   = reader.readReal(Params::Kturb).value_or(Kturb_);
        Wfnl_    = reader.readReal(Params::Wfnl).value_or(Wfnl_);
        Tb_      = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_      = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Teng_    = reader.readReal(Params::Teng).value_or(Teng_);
        Tfload_  = reader.readNonNegative(Params::Tfload).value_or(Tfload_);
        Kpload_  = reader.readNonNegative(Params::Kpload).value_or(Kpload_);
        Kiload_  = reader.readNonNegative(Params::Kiload).value_or(Kiload_);
        Ldref_   = reader.readReal(Params::Ldref).value_or(Ldref_);
        Dm_      = reader.readReal(Params::Dm).value_or(Dm_);
        Ropen_   = reader.readReal(Params::Ropen).value_or(Ropen_);
        Rclose_  = reader.readReal(Params::Rclose).value_or(Rclose_);
        Kimw_    = reader.readNonNegative(Params::Kimw).value_or(Kimw_);
        Aset_    = reader.readReal(Params::Aset).value_or(Aset_);
        Ka_      = reader.readNonNegative(Params::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Db_      = reader.readNonNegative(Params::Db).value_or(Db_);
        Tsa_     = reader.readNonNegative(Params::Tsa).value_or(Tsa_);
        Tsb_     = reader.readNonNegative(Params::Tsb).value_or(Tsb_);
        Rup_     = reader.readReal(Params::Rup).value_or(Rup_);
        Rdown_   = reader.readReal(Params::Rdown).value_or(Rdown_);
        Prate_   = reader.readReal(Params::Prate).value_or(Prate_);
        Flim1_   = reader.readNonNegative(Params::Flim1).value_or(Flim1_);
        Plim1_   = reader.readReal(Params::Plim1).value_or(Plim1_);
        Flim2_   = reader.readNonNegative(Params::Flim2).value_or(Flim2_);
        Plim2_   = reader.readReal(Params::Plim2).value_or(Plim2_);
        Flim3_   = reader.readNonNegative(Params::Flim3).value_or(Flim3_);
        Plim3_   = reader.readReal(Params::Plim3).value_or(Plim3_);
        Flim4_   = reader.readNonNegative(Params::Flim4).value_or(Flim4_);
        Plim4_   = reader.readReal(Params::Plim4).value_or(Plim4_);
        Flim5_   = reader.readNonNegative(Params::Flim5).value_or(Flim5_);
        Plim5_   = reader.readReal(Params::Plim5).value_or(Plim5_);
        Flim6_   = reader.readNonNegative(Params::Flim6).value_or(Flim6_);
        Plim6_   = reader.readReal(Params::Plim6).value_or(Plim6_);
        Flim7_   = reader.readNonNegative(Params::Flim7).value_or(Flim7_);
        Plim7_   = reader.readReal(Params::Plim7).value_or(Plim7_);
        Flim8_   = reader.readNonNegative(Params::Flim8).value_or(Flim8_);
        Plim8_   = reader.readReal(Params::Plim8).value_or(Plim8_);
        Flim9_   = reader.readNonNegative(Params::Flim9).value_or(Flim9_);
        Plim9_   = reader.readReal(Params::Plim9).value_or(Plim9_);
        Flim10_  = reader.readNonNegative(Params::Flim10).value_or(Flim10_);
        Plim10_  = reader.readReal(Params::Plim10).value_or(Plim10_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ggov2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::pelec_meas, [this]
                      { return y_.getData()[PMEAS]; });
        monitor_->set(Variable::xd, [this]
                      { return y_.getData()[XD]; });
        monitor_->set(Variable::xi, [this]
                      { return y_.getData()[XI]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[XACT]; });
        monitor_->set(Variable::turbine_ll, [this]
                      { return y_.getData()[XTURB]; });
        monitor_->set(Variable::load_limiter, [this]
                      { return y_.getData()[XLOAD]; });
        monitor_->set(Variable::load_int, [this]
                      { return y_.getData()[XLDINT]; });
        monitor_->set(Variable::mw_control, [this]
                      { return y_.getData()[XMW]; });
        monitor_->set(Variable::accel_control, [this]
                      { return y_.getData()[XACC]; });
        monitor_->set(Variable::temp_ll, [this]
                      { return y_.getData()[XTEMP]; });
        monitor_->set(Variable::fsrn, [this]
                      { return y_.getData()[FSRN]; });
        monitor_->set(Variable::fsra, [this]
                      { return y_.getData()[FSRA]; });
        monitor_->set(Variable::fsrt, [this]
                      { return y_.getData()[FSRT]; });
        monitor_->set(Variable::fsr, [this]
                      { return y_.getData()[FSR]; });
        monitor_->set(Variable::vlim, [this]
                      { return y_.getData()[VLIM]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ggov2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<GGOV2_MANIFEST>({&Tpelec_, &Tdgov_, &Tact_, &Tb_, &Tfload_, &Ta_, &Tsb_});

        if (Rselect_ == 1)
        {
          pe_on_ = ONE<RealT>;
        }
        if (Rselect_ == static_cast<IdxT>(-1))
        {
          valve_on_ = ONE<RealT>;
        }
        if (Rselect_ == static_cast<IdxT>(-2))
        {
          out_on_ = ONE<RealT>;
        }
        if (Flag_ == 1)
        {
          speed_on_ = ONE<RealT>;
        }
        if (Ka_ > ZERO<RealT>)
        {
          acc_on_ = ONE<RealT>;
        }
        if (Kpgov_ > ZERO<RealT>)
        {
          rate_gov_ = Kigov_ / Kpgov_;
        }
        else
        {
          int_gov_ = Kigov_;
        }
        if (Kpload_ > ZERO<RealT>)
        {
          rate_load_ = Kiload_ / Kpload_;
        }
        else
        {
          int_load_ = Kiload_;
        }
        damping_  = std::max(Dm_, ZERO<RealT>);
        exponent_ = std::min(Dm_, ZERO<RealT>);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
