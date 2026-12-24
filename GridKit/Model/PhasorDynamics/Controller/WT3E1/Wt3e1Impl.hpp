/**
 * @file Wt3e1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3E1 electrical-control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT3E1 electrical-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3e1<scalar_type, index_type>::Wt3e1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt3e1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3e1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3e1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt3e1<scalar_type, index_type>::~Wt3e1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::eqcmd>())
        {
          port.link(&y[EQCMD], &indices[EQCMD]);
        }
        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &indices[IPCMD]);
        }
        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::pord>())
        {
          port.link(&y[PORD], &indices[PORD]);
        }
        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::wref>())
        {
          port.link(&y[WREF], &indices[WREF]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT3E1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3e1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3e1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(varflg_ == 0 || varflg_ == 1 || varflg_ == static_cast<IdxT>(-1), "varflg must be -1, 0 or 1");
        checks.check(vltflg_ == 0 || vltflg_ == 1 || vltflg_ == 2, "vltflg must be 0, 1 or 2");
        checks.check(vltflg_ == 0 || Kqv_ > ZERO<RealT>, "Kqv must be positive with terminal voltage control");
        checks.check(Kpp_ + Kip_ > ZERO<RealT>, "Kpp and Kip must not both be zero");
        checks.check(Pmin_ < P20_ && Pmin_ < Pmax_, "Pmin must be less than 0.2 and Pmax");
        checks.check(PWP_ > P60_, "PWP must exceed 0.6");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(XIqmin_ < XIqmax_, "XIqmin must be less than XIqmax");
        checks.check(Ipmax_ > ZERO<RealT>, "Ipmax must be positive");
        checks.check(RPMin_ < ZERO<RealT> && RPMax_ > ZERO<RealT>, "RPMin must be negative and RPMax positive");
        checks.check(Fn_ > ZERO<RealT>, "Fn must be positive");
        checks.check(ports_.out.template get<Wt3e1SignalOutputs::eqcmd>().connected(), "eqcmd output signal must be assigned");
        checks.check(ports_.out.template get<Wt3e1SignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<Wt3e1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<Wt3e1SignalInputs::qelec>().connected(), "qelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt3e1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT eqcmd{eqcmd_};
        const ScalarT ipcmd{ipcmd_};
        const ScalarT wref{wref_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT qelec{this->toComponentBase(qelec_)};
        const ScalarT vref{vref_};
        const ScalarT qref{this->toComponentBase(qref_)};
        const ScalarT pfaref{pfaref_};

        const ScalarT ev   = (vref - ec) / Fn_;
        const ScalarT xpv  = Kpv_ * ev;
        const ScalarT xiv  = qelec - xpv;
        const ScalarT qord = Math::clamp(xpv + xiv, Qmin_, Qmax_);
        const ScalarT ip   = rating_ * this->toComponentBase(ipcmd);
        const ScalarT po   = Math::max(ec, Vdiv_) * ip;

        y[VQ]    = ec + (ONE<RealT> - volt_on_) * eqcmd;
        y[EQ]    = eqcmd;
        y[XPV]   = xpv;
        y[VM]    = ec;
        y[XIV]   = xiv;
        y[QORD]  = qord;
        y[PM]    = pelec;
        y[WREF]  = wref_;
        y[XT]    = po / wref;
        y[PO]    = po;
        y[QCMD]  = Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pelec * std::tan(pfaref), Qmin_, Qmax_);
        y[EQCMD] = eqcmd_;
        y[PORD]  = pord_;
        y[IPCMD] = ipcmd_;

        w[PELEC]  = ScalarT{pelec_};
        w[QELEC]  = ScalarT{qelec_};
        w[OMEGAG] = ScalarT{speedg_};
        w[VREF]   = ScalarT{vref_};
        w[QREF]   = ScalarT{qref_};
        w[PFAREF] = ScalarT{pfaref_};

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
      int Wt3e1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[EQ]   = true;
        tag_[XPV]  = true;
        tag_[VM]   = true;
        tag_[XIV]  = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        tag_[WREF] = true;
        tag_[XT]   = true;
        tag_[PO]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt3e1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3e1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3e1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vq    = y[VQ];
        const ScalarT eq    = y[EQ];
        const ScalarT xpv   = y[XPV];
        const ScalarT vm    = y[VM];
        const ScalarT xiv   = y[XIV];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT wref  = y[WREF];
        const ScalarT xt    = y[XT];
        const ScalarT po    = y[PO];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT eqcmd = y[EQCMD];
        const ScalarT pord  = y[PORD];
        const ScalarT ipcmd = y[IPCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT eq_dot   = yp[EQ];
        const ScalarT xpv_dot  = yp[XPV];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xiv_dot  = yp[XIV];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT wref_dot = yp[WREF];
        const ScalarT xt_dot   = yp[XT];
        const ScalarT po_dot   = yp[PO];

        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT qelec  = this->toComponentBase(w[QELEC]);
        const ScalarT omegag = w[OMEGAG];
        const ScalarT vref   = w[VREF];
        const ScalarT qref   = this->toComponentBase(w[QREF]);
        const ScalarT pfaref = w[PFAREF];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT ev     = (vref - vm) / Fn_;
        const ScalarT eqlo   = offset_on_ * ec + XIqmin_;
        const ScalarT eqhi   = offset_on_ * ec + XIqmax_;
        const ScalarT wcurve = speedCurve(rating_ * pelec);
        const ScalarT ew     = omegag - wref;
        const ScalarT porate = ((Kpp_ * ew + xt) * omegag - po) / Tfp_;

        f[VQ]    = -vq_dot + Math::antiwindup(vq, Kqi_ * (qcmd - qelec), Vmin_, Vmax_);
        f[EQ]    = -eq_dot + volt_on_ * Math::clamp(Kqv_ * (vq - ec), (eqlo - eq) / TIME_CONSTANT_MINIMUM<RealT>, (eqhi - eq) / TIME_CONSTANT_MINIMUM<RealT>);
        f[XPV]   = -xpv_dot + (Kpv_ * ev - xpv) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XIV]   = -xiv_dot + plant_on_ * Kiv_ * ev;
        f[QORD]  = -qord_dot + (Math::clamp(xpv + xiv, Qmin_, Qmax_) - qord) / Tfv_;
        f[PM]    = -pm_dot + (pelec - pm) / Tp_;
        f[WREF]  = -wref_dot + (wcurve - wref) / Tpwr_;
        f[XT]    = -xt_dot + Kip_ * ew;
        f[PO]    = -po_dot + Math::antiwindup(po, Math::clamp(porate, RPMin_, RPMax_), Pmin_, Pmax_);
        f[QCMD]  = -qcmd + Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pm * std::tan(pfaref), Qmin_, Qmax_);
        f[EQCMD] = -eqcmd + volt_on_ * eq + (ONE<RealT> - volt_on_) * (vq - ec);
        f[PORD]  = -rating_ * this->toComponentBase(pord) + po;
        f[IPCMD] = -rating_ * this->toComponentBase(ipcmd) + Math::min(po / Math::max(ec, Vdiv_), Ipmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Speed reference of the power-speed curve
       *
       * @param[in] power Electrical power per unit of the turbine rating.
       * @return Absolute per-unit speed reference.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wt3e1<scalar_type, index_type>::speedCurve(ScalarT power) const
      {
        return Wpmin_ + Math::linseg(power, Pmin_, P20_, WP20_ - Wpmin_)
               + Math::linseg(power, P20_, P40_, WP40_ - WP20_)
               + Math::linseg(power, P40_, P60_, WP60_ - WP40_)
               + Math::linseg(power, P60_, PWP_, WP100_ - WP60_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt3e1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3e1");
        const Model::ParameterReader    reader(data, "Wt3e1");

        eqcmd_  = initial_values.requireReal(InitialValue::eqcmd);
        ipcmd_  = initial_values.requireReal(InitialValue::ipcmd);
        pord_   = initial_values.requireReal(InitialValue::pord);
        wref_   = initial_values.requireReal(InitialValue::wref);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        qelec_  = initial_values.readReal(InitialValue::qelec).value_or(qelec_);
        speedg_ = initial_values.readReal(InitialValue::speedg).value_or(speedg_);
        vref_   = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_   = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_ = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Prated_ = reader.readNonNegative(Params::Prated).value_or(Prated_);
        varflg_ = reader.readInteger(Params::varflg).value_or(varflg_);
        vltflg_ = reader.readInteger(Params::vltflg).value_or(vltflg_);
        Tfv_    = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Kpv_    = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        Tfp_    = reader.readNonNegative(Params::Tfp).value_or(Tfp_);
        Kpp_    = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_    = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Ipmax_  = reader.readReal(Params::Ipmax).value_or(Ipmax_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        RPMax_  = reader.readReal(Params::RPMax).value_or(RPMax_);
        RPMin_  = reader.readReal(Params::RPMin).value_or(RPMin_);
        Tpwr_   = reader.readNonNegative(Params::Tpwr).value_or(Tpwr_);
        Kqi_    = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Kqv_    = reader.readNonNegative(Params::Kqv).value_or(Kqv_);
        XIqmin_ = reader.readReal(Params::XIqmin).value_or(XIqmin_);
        XIqmax_ = reader.readReal(Params::XIqmax).value_or(XIqmax_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Fn_     = reader.readReal(Params::Fn).value_or(Fn_);
        Wpmin_  = reader.readReal(Params::Wpmin).value_or(Wpmin_);
        WP20_   = reader.readReal(Params::WP20).value_or(WP20_);
        WP40_   = reader.readReal(Params::WP40).value_or(WP40_);
        WP60_   = reader.readReal(Params::WP60).value_or(WP60_);
        PWP_    = reader.readReal(Params::PWP).value_or(PWP_);
        WP100_  = reader.readReal(Params::WP100).value_or(WP100_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3e1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::eqcmd, [this]
                      { return y_.getData()[EQCMD]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[IPCMD]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[PORD]; });
        monitor_->set(Variable::wref, [this]
                      { return y_.getData()[WREF]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[QCMD]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3e1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT3E1_MANIFEST>({&Tfv_, &Tfp_, &Tr_, &Tpwr_, &Tv_, &Tp_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        rating_ = ONE<RealT>;
        if (Prated_ > ZERO<RealT>)
        {
          rating_ = mva_ / Prated_;
        }
        if (varflg_ == 0)
        {
          qset_on_ = ONE<RealT>;
        }
        if (varflg_ == 1)
        {
          plant_on_ = ONE<RealT>;
        }
        if (varflg_ == static_cast<IdxT>(-1))
        {
          pf_on_ = ONE<RealT>;
        }
        if (vltflg_ > 0)
        {
          volt_on_ = ONE<RealT>;
        }
        if (vltflg_ == 1)
        {
          offset_on_ = ONE<RealT>;
        }
        P20_  = static_cast<RealT>(0.2);
        P40_  = static_cast<RealT>(0.4);
        P60_  = static_cast<RealT>(0.6);
        Vdiv_ = static_cast<RealT>(0.01);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
