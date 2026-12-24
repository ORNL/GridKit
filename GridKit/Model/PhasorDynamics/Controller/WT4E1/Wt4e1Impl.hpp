/**
 * @file Wt4e1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT4E1 electrical control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E1/Wt4e1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E1/Wt4e1Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a WT4E1 electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt4e1<scalar_type, index_type>::Wt4e1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt4e1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt4e1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt4e1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt4e1<scalar_type, index_type>::~Wt4e1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt4e1SignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &indices[IQCMD]);
        }
        if (auto port = ports_.out.template get<Wt4e1SignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &indices[IPCMD]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT4E1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt4e1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt4e1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kvi_ > ZERO<RealT>, "Kvi must be positive");
        checks.check(Kpp_ + Kip_ > ZERO<RealT>, "Kpp and Kip must not both be zero");
        checks.check(Qmin_ < Qmax_ && Qmax_ > ZERO<RealT>, "Qmax must be positive and exceed Qmin");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(dPmin_ < dPmax_, "dPmin must be less than dPmax");
        checks.check(Iplim_ > ZERO<RealT>, "Ipmax and Iphl must be positive");
        checks.check(ImaxTD_ > ZERO<RealT> && Iqhl_ > ZERO<RealT>, "ImaxTD and Iqhl must be positive");
        checks.check(ports_.out.template get<Wt4e1SignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<Wt4e1SignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<Wt4e1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<Wt4e1SignalInputs::qelec>().connected(), "qelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt4e1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT iqcmd{iqcmd_};
        const ScalarT ipcmd{ipcmd_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT qelec{this->toComponentBase(qelec_)};
        const ScalarT vref{vref_};

        const ScalarT ev  = vref - ec;
        const ScalarT xpv = Kpv_ * ev;

        ScalarT angle{ZERO<RealT>};
        if (pelec > ZERO<RealT>)
        {
          angle = std::atan(qelec / pelec);
        }

        const ScalarT iq    = this->toComponentBase(iqcmd);
        const ScalarT ih    = pq_on_ * this->toComponentBase(ipcmd) + (ONE<RealT> - pq_on_) * iq;
        const ScalarT icirc = sqrtramp((ImaxTD_ - ih) * (ImaxTD_ + ih));
        const ScalarT iqv   = Iqv0_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Iqv0_);
        const ScalarT ip    = this->toComponentBase(ipcmd);
        const ScalarT pord  = Math::max(ec, Vdiv_) * ip;
        const ScalarT dp    = pelec - pord;

        y[VQ]    = ec;
        y[IQ]    = iq;
        y[XPV]   = xpv;
        y[VM]    = ec;
        y[XIV]   = qelec;
        y[QORD]  = Math::clamp(xpv + qelec, Qmin_, Qmax_);
        y[PM]    = pelec;
        y[PF]    = pelec;
        y[XDP]   = dp;
        y[XF]    = dp;
        y[QCMD]  = qelec;
        y[DP]    = dp;
        y[ICIRC] = icirc;
        y[IQMAX] = Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        y[IPMAX] = Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iplim_);
        y[IQCMD] = iqcmd_;
        y[IPCMD] = ipcmd_;

        w[PELEC]  = ScalarT{pelec_};
        w[QELEC]  = ScalarT{qelec_};
        w[VREF]   = ScalarT{vref_};
        w[QREF]   = ScalarT{qref_};
        w[PFAREF] = ScalarT{pfaref_};
        w[PREF]   = ScalarT{pref_};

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
      int Wt4e1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[IQ]   = true;
        tag_[XPV]  = true;
        tag_[VM]   = true;
        tag_[XIV]  = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        tag_[PF]   = true;
        tag_[XDP]  = true;
        tag_[XF]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt4e1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt4e1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt4e1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vq    = y[VQ];
        const ScalarT iq    = y[IQ];
        const ScalarT xpv   = y[XPV];
        const ScalarT vm    = y[VM];
        const ScalarT xiv   = y[XIV];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT pf    = y[PF];
        const ScalarT xdp   = y[XDP];
        const ScalarT xf    = y[XF];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT dp    = y[DP];
        const ScalarT icirc = y[ICIRC];
        const ScalarT iqmax = y[IQMAX];
        const ScalarT ipmax = y[IPMAX];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ipcmd = y[IPCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT xpv_dot  = yp[XPV];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xiv_dot  = yp[XIV];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT pf_dot   = yp[PF];
        const ScalarT xdp_dot  = yp[XDP];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT qelec  = this->toComponentBase(w[QELEC]);
        const ScalarT vref   = w[VREF];
        const ScalarT qref   = this->toComponentBase(w[QREF]);
        const ScalarT pfaref = w[PFAREF];
        const ScalarT pref   = this->toComponentBase(w[PREF]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT vql = Math::clamp(vq, Vmin_, Vmax_);
        const ScalarT ev  = vref - vm;
        const ScalarT ep  = pf - pref - Kf_ / Tf_ * (dp - xf);
        const ScalarT udp = Kpp_ * ep + xdp;
        const ScalarT ih  = pq_on_ * this->toComponentBase(ipcmd) + (ONE<RealT> - pq_on_) * iq;
        const ScalarT iqv = Iqv0_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Iqv0_);

        f[VQ]    = -vq_dot + Kqi_ * Math::antiwindup(vq, qcmd - qelec, Vmin_, Vmax_);
        f[IQ]    = -iq_dot + Math::max(Math::min(Kvi_ * (vql - ec), (iqmax - iq) / TIME_CONSTANT_MINIMUM<RealT>), (-iqmax - iq) / TIME_CONSTANT_MINIMUM<RealT>);
        f[XPV]   = -xpv_dot + (Kpv_ * ev - xpv) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XIV]   = -xiv_dot + plant_on_ * Kiv_ * ev;
        f[QORD]  = -qord_dot + (Math::clamp(xpv + xiv, Qmin_, Qmax_) - qord) / Tfv_;
        f[PM]    = -pm_dot + (pelec - pm) / Tp_;
        f[PF]    = -pf_dot + (pelec - pf) / Tpwr_;
        f[XDP]   = -xdp_dot + Kip_ * Math::antiwindup(udp, ep, dPmin_, dPmax_);
        f[XF]    = -xf_dot + (dp - xf) / Tf_;
        f[QCMD]  = -qcmd + Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pm * std::tan(pfaref), Qmin_, Qmax_);
        f[DP]    = -dp + Math::clamp(udp, dPmin_, dPmax_);
        f[ICIRC] = -icirc + sqrtramp((ImaxTD_ - ih) * (ImaxTD_ + ih));
        f[IQMAX] = -iqmax + Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        f[IPMAX] = -ipmax + Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iplim_);
        f[IQCMD] = -this->toComponentBase(iqcmd) + iq;
        f[IPCMD] = -this->toComponentBase(ipcmd) + Math::min((pref - dp) / Math::max(ec, Vdiv_), ipmax);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt4e1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt4e1");
        const Model::ParameterReader    reader(data, "Wt4e1");

        iqcmd_  = initial_values.requireReal(InitialValue::iqcmd);
        ipcmd_  = initial_values.requireReal(InitialValue::ipcmd);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        qelec_  = initial_values.readReal(InitialValue::qelec).value_or(qelec_);
        vref_   = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_   = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_ = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        pfaflg_ = reader.readBool(Params::pfaflg).value_or(pfaflg_);
        varflg_ = reader.readBool(Params::varflg).value_or(varflg_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Tfv_    = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Kpv_    = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        Kpp_    = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_    = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kf_     = reader.readNonNegative(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Ipmax_  = reader.readReal(Params::Ipmax).value_or(Ipmax_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        dPmax_  = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_  = reader.readReal(Params::dPmin).value_or(dPmin_);
        Tpwr_   = reader.readNonNegative(Params::Tpwr).value_or(Tpwr_);
        Kqi_    = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        ImaxTD_ = reader.readReal(Params::ImaxTD).value_or(ImaxTD_);
        Iphl_   = reader.readReal(Params::Iphl).value_or(Iphl_);
        Iqhl_   = reader.readReal(Params::Iqhl).value_or(Iqhl_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt4e1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[IQCMD]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[IPCMD]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[QCMD]; });
        monitor_->set(Variable::vqref, [this]
                      { return y_.getData()[VQ]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt4e1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT4E1_MANIFEST>({&Tfv_, &Tf_, &Tr_, &Tpwr_, &Tv_, &Tp_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (varflg_)
        {
          plant_on_ = ONE<RealT>;
        }
        if (!varflg_ && pfaflg_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (!varflg_ && !pfaflg_)
        {
          qset_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        Iplim_ = std::min(Ipmax_, Iphl_);
        Iqv0_  = static_cast<RealT>(1.6);
        Vdiv_  = static_cast<RealT>(0.01);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
