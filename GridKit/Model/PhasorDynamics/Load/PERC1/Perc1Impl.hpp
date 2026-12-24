/**
 * @file Perc1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PERC1 load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a PERC1 load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Perc1<scalar_type, index_type>::Perc1(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<Perc1InternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<Perc1ExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<Perc1CouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Perc1<scalar_type, index_type>::~Perc1() = default;

    /**
     * @brief Validate the PERC1 configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Perc1<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Perc1");

      bus_ports_.verify(checks, this->parent_);

      checks.check(Dbfl_ <= ZERO<RealT>, "Dbfl must not be positive");
      checks.check(Fcease_ == ZERO<RealT>, "Fcease must be 0; cease and reconnect logic is not modeled");
      checks.check(Ipmin_ < Ipmax_ && Iqmin_ < Iqmax_, "Ipmin and Iqmin must be less than Ipmax and Iqmax");

      this->verifySignalInputs(ports_, checks);

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Perc1: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto*       y   = y_.getData();
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ec = std::sqrt(vr * vr + vi * vi);
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT freq{freq_};

      const ScalarT p = -(vr * ir + vi * ii);

      if (p <= ZERO<RealT>)
      {
        Log::error() << "Perc1: the load base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(p * va_system_base_ / Lf_));
      Vinit_ = static_cast<RealT>(ec);

      const ScalarT wf    = Math::above(ec, Vfreq_) * (freq - ONE<RealT>);
      const ScalarT vd    = Math::max(ec, Vmin_);
      const ScalarT pctrl = vd * Lf_ / ec;
      const ScalarT q     = -(vi * ir - vr * ii);
      const ScalarT qctrl = vd * this->toComponentBase(q) / ec;
      const ScalarT logv  = std::log(vd / Vinit_);
      Pinit_              = static_cast<RealT>(pctrl - Kdroop_ * Math::deadband2(freq_system_base_ * wf, freq_system_base_ * Dbfl_, freq_system_base_ * Dbfh_) / freq_system_base_);
      const ScalarT wdb   = Math::deadband2(freq_system_base_ * wf, freq_system_base_ * Dbfl_, freq_system_base_ * Dbfh_) / freq_system_base_;
      const ScalarT pin   = Pinit_ + Kdroop_ * wdb;
      const ScalarT pctl  = Math::leadlag(pin, pctrl, Tap1_, Tbp_);
      const ScalarT ipv   = Math::clamp(pctl * std::exp(nP_ * logv) / vd, Ipmin_, Ipmax_);
      Qinit_              = static_cast<RealT>(qctrl);
      const ScalarT qin{Qinit_};
      const ScalarT qctl = Math::leadlag(qin, qctrl, Taq1_, Tbq_);
      const ScalarT iqv  = Math::clamp(qctl * std::exp(nQ_ * logv) / vd, Iqmin_, Iqmax_);

      y[PCTRL] = pctrl;
      y[QCTRL] = qctrl;
      y[DP]    = ec;
      y[DQ]    = ec;
      y[WF]    = wf;
      y[VF]    = ec;
      y[IP]    = ipv;
      y[IQ]    = iqv;
      y[Y_IR]  = ir_;
      y[Y_II]  = ii_;

      w[FREQ] = ScalarT{freq_};

      w_.setDataUpdated();
      auto* h = h_.getData();
      h[H_IR] = y[Y_IR];
      h[H_II] = y[Y_II];
      h_.setDataUpdated();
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
    int Perc1<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[PCTRL] = in_service_;
      tag_[QCTRL] = in_service_;
      tag_[DP]    = in_service_;
      tag_[DQ]    = in_service_;
      tag_[WF]    = in_service_;
      tag_[VF]    = in_service_;
      tag_[IP]    = in_service_;
      tag_[IQ]    = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::scatter()
    {
      const auto* h   = h_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      if (bus.canScatter())
      {
        bus->Ir() += h[H_IR];
        bus->Ii() += h[H_II];
      }
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Perc1<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Perc1<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT pctrl = y[PCTRL];
      const ScalarT qctrl = y[QCTRL];
      const ScalarT dp    = y[DP];
      const ScalarT dq    = y[DQ];
      const ScalarT wf    = y[WF];
      const ScalarT vf    = y[VF];
      const ScalarT ip    = y[IP];
      const ScalarT iq    = y[IQ];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];

      const ScalarT pctrl_dot = yp[PCTRL];
      const ScalarT qctrl_dot = yp[QCTRL];
      const ScalarT dp_dot    = yp[DP];
      const ScalarT dq_dot    = yp[DQ];
      const ScalarT wf_dot    = yp[WF];
      const ScalarT vf_dot    = yp[VF];
      const ScalarT ip_dot    = yp[IP];
      const ScalarT iq_dot    = yp[IQ];

      const ScalarT freq = w[FREQ];

      const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT wdb  = Math::deadband2(freq_system_base_ * wf, freq_system_base_ * Dbfl_, freq_system_base_ * Dbfh_) / freq_system_base_;
      const ScalarT pin  = Pinit_ + Kdroop_ * wdb + Gvp_ * (ec - dp);
      const ScalarT qin  = Qinit_ + Gvq_ * (ec - dq);
      const ScalarT pctl = Math::leadlag(pin, pctrl, Tap1_, Tbp_);
      const ScalarT qctl = Math::leadlag(qin, qctrl, Taq1_, Tbq_);
      const ScalarT vd   = Math::max(vf, Vmin_);
      const ScalarT logv = std::log(vd / Vinit_);
      const ScalarT ipv  = Math::clamp(pctl * std::exp(nP_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT iqv  = Math::clamp(qctl * std::exp(nQ_ * logv) / vd, Iqmin_, Iqmax_);

      f[PCTRL] = -pctrl_dot + (pin - pctrl) / Tbp_;
      f[QCTRL] = -qctrl_dot + (qin - qctrl) / Tbq_;
      f[DP]    = -dp_dot + (ec - dp) / Tvp_;
      f[DQ]    = -dq_dot + (ec - dq) / Tvq_;
      f[WF]    = -wf_dot + (Math::above(ec, Vfreq_) * (freq - ONE<RealT>) -wf) / Tf_;
      f[VF]    = -vf_dot + (ec - vf) / Tv_;
      f[IP]    = -ip_dot + (ipv - ip) / Tt_;
      f[IQ]    = -iq_dot + (iqv - iq) / Tt_;
      f[Y_IR]  = -this->toComponentBase(ir) - (vr * ip + vi * iq) / ec;
      f[Y_II]  = -this->toComponentBase(ii) - (vi * ip - vr * iq) / ec;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Perc1<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT* y,
        const ScalarT*,
        const ScalarT*,
        ScalarT* h)
    {
      h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
      h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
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
    void Perc1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Perc1");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Perc1");

      ir_   = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_   = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

      Lfm_    = reader.readNonNegative(Params::Lfm).value_or(Lfm_);
      Dbfl_   = reader.readReal(Params::Dbfl).value_or(Dbfl_);
      Dbfh_   = reader.readNonNegative(Params::Dbfh).value_or(Dbfh_);
      Kdroop_ = reader.readReal(Params::Kdroop).value_or(Kdroop_);
      Kvp_    = reader.readReal(Params::Kvp).value_or(Kvp_);
      Tvp_    = reader.readNonNegative(Params::Tvp).value_or(Tvp_);
      Kvq_    = reader.readReal(Params::Kvq).value_or(Kvq_);
      Tvq_    = reader.readNonNegative(Params::Tvq).value_or(Tvq_);
      Tap_    = reader.readNonNegative(Params::Tap).value_or(Tap_);
      Tbp_    = reader.readNonNegative(Params::Tbp).value_or(Tbp_);
      Taq_    = reader.readNonNegative(Params::Taq).value_or(Taq_);
      Tbq_    = reader.readNonNegative(Params::Tbq).value_or(Tbq_);
      nP_     = reader.readReal(Params::nP).value_or(nP_);
      nQ_     = reader.readReal(Params::nQ).value_or(nQ_);
      Ipmax_  = reader.readReal(Params::Ipmax).value_or(Ipmax_);
      Ipmin_  = reader.readReal(Params::Ipmin).value_or(Ipmin_);
      Iqmax_  = reader.readReal(Params::Iqmax).value_or(Iqmax_);
      Iqmin_  = reader.readReal(Params::Iqmin).value_or(Iqmin_);
      Fcease_ = reader.readReal(Params::Fcease).value_or(Fcease_);
      Tt_     = reader.readNonNegative(Params::Tt).value_or(Tt_);
      Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
      Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
      monitor_->set(Variable::vfilt, [this]
                    { return y_.getData()[VF]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<PERC1_MANIFEST>({&Tvp_, &Tvq_, &Tbp_, &Tbq_, &Tt_, &Tv_, &Tf_});

      Lf_ = Lfm_;
      if (Lfm_ < static_cast<RealT>(1.0e-3))
      {
        Lf_ = static_cast<RealT>(0.8);
      }
      if (Tvp_ > TIME_CONSTANT_MINIMUM<RealT>)
      {
        Gvp_ = Kvp_ / Tvp_;
      }
      if (Tvq_ > TIME_CONSTANT_MINIMUM<RealT>)
      {
        Gvq_ = Kvq_ / Tvq_;
      }
      if (Tbp_ > TIME_CONSTANT_MINIMUM<RealT>)
      {
        Tap1_ = Tap_;
      }
      if (Tbq_ > TIME_CONSTANT_MINIMUM<RealT>)
      {
        Taq1_ = Taq_;
      }
      Vmin_  = static_cast<RealT>(1.0e-3);
      Vfreq_ = static_cast<RealT>(0.7);
    }

  } // namespace PhasorDynamics
} // namespace GridKit
