/**
 * @file Ldev1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LDEV1 load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDEV1/Ldev1.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDEV1/Ldev1Data.hpp>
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
     * @brief Construct a LDEV1 load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Ldev1<scalar_type, index_type>::Ldev1(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<Ldev1InternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<Ldev1ExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<Ldev1CouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Ldev1<scalar_type, index_type>::~Ldev1() = default;

    /**
     * @brief Validate the LDEV1 configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ldev1<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ldev1");

      bus_ports_.verify(checks, this->parent_);

      checks.check(FrA_ + FrB_ + FrC_ <= ONE<RealT>, "FrA, FrB, and FrC must not sum above 1");
      checks.check(FcA_ == ZERO<RealT> && FcB_ == ZERO<RealT> && FcC_ == ZERO<RealT>, "FcA, FcB, and FcC must be 0; cease and reconnect logic is not modeled");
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
    int Ldev1<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Ldev1: cannot initialize with invalid configuration\n";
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
        Log::error() << "Ldev1: the load base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(p * va_system_base_ / Lf_));
      Vinit_ = static_cast<RealT>(ec);

      const ScalarT wf    = freq - ONE<RealT>;
      const ScalarT vd    = Math::max(ec, Vmin_);
      const ScalarT pctrl = vd * Lf_ / ec;
      const ScalarT q     = -(vi * ir - vr * ii);
      const ScalarT qctrl = vd * this->toComponentBase(q) / ec;
      const ScalarT logv  = std::log(vd / Vinit_);
      Pinit_              = static_cast<RealT>(pctrl - Kdroop_ * Math::deadband2(freq_system_base_ * wf, freq_system_base_ * -Dbd_, freq_system_base_ * Dbd_) / freq_system_base_);
      const ScalarT wdb   = Math::deadband2(freq_system_base_ * wf, freq_system_base_ * -Dbd_, freq_system_base_ * Dbd_) / freq_system_base_;
      const ScalarT pin   = Pinit_ + Kdroop_ * wdb;
      const ScalarT pctl  = Math::leadlag(pin, pctrl, Tap1_, Tb_);
      const ScalarT ipva  = Math::clamp(pctl * std::exp(nPA_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT ipvb  = Math::clamp(pctl * std::exp(nPB_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT ipvc  = Math::clamp(pctl * std::exp(nPC_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT ipvd  = Math::clamp(pctl * std::exp(nPD_ * logv) / vd, Ipmin_, Ipmax_);
      Qinit_              = static_cast<RealT>(qctrl);
      const ScalarT qin{Qinit_};
      const ScalarT qctl = Math::leadlag(qin, qctrl, Tap1_, Tb_);
      const ScalarT iqva = Math::clamp(qctl * std::exp(nQA_ * logv) / vd, Iqmin_, Iqmax_);
      const ScalarT iqvb = Math::clamp(qctl * std::exp(nQB_ * logv) / vd, Iqmin_, Iqmax_);
      const ScalarT iqvc = Math::clamp(qctl * std::exp(nQC_ * logv) / vd, Iqmin_, Iqmax_);
      const ScalarT iqvd = Math::clamp(qctl * std::exp(nQD_ * logv) / vd, Iqmin_, Iqmax_);

      y[PCTRL] = pctrl;
      y[QCTRL] = qctrl;
      y[DP]    = ec;
      y[DQ]    = ec;
      y[WF]    = wf;
      y[VF]    = ec;
      y[IPA]   = ipva;
      y[IQA]   = iqva;
      y[IPB]   = ipvb;
      y[IQB]   = iqvb;
      y[IPC]   = ipvc;
      y[IQC]   = iqvc;
      y[IPD]   = ipvd;
      y[IQD]   = iqvd;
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
    int Ldev1<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[PCTRL] = in_service_;
      tag_[QCTRL] = in_service_;
      tag_[DP]    = in_service_;
      tag_[DQ]    = in_service_;
      tag_[WF]    = in_service_;
      tag_[VF]    = in_service_;
      tag_[IPA]   = in_service_;
      tag_[IQA]   = in_service_;
      tag_[IPB]   = in_service_;
      tag_[IQB]   = in_service_;
      tag_[IPC]   = in_service_;
      tag_[IQC]   = in_service_;
      tag_[IPD]   = in_service_;
      tag_[IQD]   = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::setIndices()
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
    void Ldev1<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Ldev1<scalar_type, index_type>::scatter()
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
    int Ldev1<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ldev1<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldev1<scalar_type, index_type>::evaluateInternalResidual(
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
      const ScalarT ipa   = y[IPA];
      const ScalarT iqa   = y[IQA];
      const ScalarT ipb   = y[IPB];
      const ScalarT iqb   = y[IQB];
      const ScalarT ipc   = y[IPC];
      const ScalarT iqc   = y[IQC];
      const ScalarT ipd   = y[IPD];
      const ScalarT iqd   = y[IQD];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];

      const ScalarT pctrl_dot = yp[PCTRL];
      const ScalarT qctrl_dot = yp[QCTRL];
      const ScalarT dp_dot    = yp[DP];
      const ScalarT dq_dot    = yp[DQ];
      const ScalarT wf_dot    = yp[WF];
      const ScalarT vf_dot    = yp[VF];
      const ScalarT ipa_dot   = yp[IPA];
      const ScalarT iqa_dot   = yp[IQA];
      const ScalarT ipb_dot   = yp[IPB];
      const ScalarT iqb_dot   = yp[IQB];
      const ScalarT ipc_dot   = yp[IPC];
      const ScalarT iqc_dot   = yp[IQC];
      const ScalarT ipd_dot   = yp[IPD];
      const ScalarT iqd_dot   = yp[IQD];

      const ScalarT freq = w[FREQ];

      const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT wdb  = Math::deadband2(freq_system_base_ * wf, freq_system_base_ * -Dbd_, freq_system_base_ * Dbd_) / freq_system_base_;
      const ScalarT pin  = Pinit_ + Kdroop_ * wdb + Gvp_ * (ec - dp);
      const ScalarT qin  = Qinit_ + Gvq_ * (ec - dq);
      const ScalarT pctl = Math::leadlag(pin, pctrl, Tap1_, Tb_);
      const ScalarT qctl = Math::leadlag(qin, qctrl, Tap1_, Tb_);
      const ScalarT vd   = Math::max(vf, Vmin_);
      const ScalarT logv = std::log(vd / Vinit_);
      const ScalarT ipva = Math::clamp(pctl * std::exp(nPA_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT iqva = Math::clamp(qctl * std::exp(nQA_ * logv) / vd, Iqmin_, Iqmax_);
      const ScalarT ipvb = Math::clamp(pctl * std::exp(nPB_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT iqvb = Math::clamp(qctl * std::exp(nQB_ * logv) / vd, Iqmin_, Iqmax_);
      const ScalarT ipvc = Math::clamp(pctl * std::exp(nPC_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT iqvc = Math::clamp(qctl * std::exp(nQC_ * logv) / vd, Iqmin_, Iqmax_);
      const ScalarT ipvd = Math::clamp(pctl * std::exp(nPD_ * logv) / vd, Ipmin_, Ipmax_);
      const ScalarT iqvd = Math::clamp(qctl * std::exp(nQD_ * logv) / vd, Iqmin_, Iqmax_);
      const ScalarT ipt  = FrA_ * ipa + FrB_ * ipb + FrC_ * ipc + FrD_ * ipd;
      const ScalarT iqt  = FrA_ * iqa + FrB_ * iqb + FrC_ * iqc + FrD_ * iqd;

      f[PCTRL] = -pctrl_dot + (pin - pctrl) / Tb_;
      f[QCTRL] = -qctrl_dot + (qin - qctrl) / Tb_;
      f[DP]    = -dp_dot + (ec - dp) / Tvp_;
      f[DQ]    = -dq_dot + (ec - dq) / Tvq_;
      f[WF]    = -wf_dot + (freq - ONE<RealT> - wf) / Tfltr_;
      f[VF]    = -vf_dot + (ec - vf) / Tfltr_;
      f[IPA]   = -ipa_dot + (ipva - ipa) / Tnum_;
      f[IQA]   = -iqa_dot + (iqva - iqa) / Tnum_;
      f[IPB]   = -ipb_dot + (ipvb - ipb) / Tnum_;
      f[IQB]   = -iqb_dot + (iqvb - iqb) / Tnum_;
      f[IPC]   = -ipc_dot + (ipvc - ipc) / Tnum_;
      f[IQC]   = -iqc_dot + (iqvc - iqc) / Tnum_;
      f[IPD]   = -ipd_dot + (ipvd - ipd) / Tnum_;
      f[IQD]   = -iqd_dot + (iqvd - iqd) / Tnum_;
      f[Y_IR]  = -this->toComponentBase(ir) - (vr * ipt + vi * iqt) / ec;
      f[Y_II]  = -this->toComponentBase(ii) - (vi * ipt - vr * iqt) / ec;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldev1<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Ldev1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ldev1");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Ldev1");

      ir_   = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_   = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

      Lfm_    = reader.readNonNegative(Params::Lfm).value_or(Lfm_);
      Tfltr_  = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
      Dbd_    = reader.readNonNegative(Params::Dbd).value_or(Dbd_);
      Kdroop_ = reader.readReal(Params::Kdroop).value_or(Kdroop_);
      Kvp_    = reader.readReal(Params::Kvp).value_or(Kvp_);
      Tvp_    = reader.readNonNegative(Params::Tvp).value_or(Tvp_);
      Kvq_    = reader.readReal(Params::Kvq).value_or(Kvq_);
      Tvq_    = reader.readNonNegative(Params::Tvq).value_or(Tvq_);
      Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
      Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
      FrA_    = reader.readNonNegative(Params::FrA).value_or(FrA_);
      FrB_    = reader.readNonNegative(Params::FrB).value_or(FrB_);
      FrC_    = reader.readNonNegative(Params::FrC).value_or(FrC_);
      nPA_    = reader.readReal(Params::nPA).value_or(nPA_);
      nQA_    = reader.readReal(Params::nQA).value_or(nQA_);
      nPB_    = reader.readReal(Params::nPB).value_or(nPB_);
      nQB_    = reader.readReal(Params::nQB).value_or(nQB_);
      nPC_    = reader.readReal(Params::nPC).value_or(nPC_);
      nQC_    = reader.readReal(Params::nQC).value_or(nQC_);
      nPD_    = reader.readReal(Params::nPD).value_or(nPD_);
      nQD_    = reader.readReal(Params::nQD).value_or(nQD_);
      FcA_    = reader.readReal(Params::FcA).value_or(FcA_);
      FcB_    = reader.readReal(Params::FcB).value_or(FcB_);
      FcC_    = reader.readReal(Params::FcC).value_or(FcC_);
      Ipmax_  = reader.readReal(Params::Ipmax).value_or(Ipmax_);
      Ipmin_  = reader.readReal(Params::Ipmin).value_or(Ipmin_);
      Iqmax_  = reader.readReal(Params::Iqmax).value_or(Iqmax_);
      Iqmin_  = reader.readReal(Params::Iqmin).value_or(Iqmin_);
      Tnum_   = reader.readNonNegative(Params::Tnum).value_or(Tnum_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Ldev1<scalar_type, index_type>::initializeMonitor()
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
    void Ldev1<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<LDEV1_MANIFEST>({&Tfltr_, &Tvp_, &Tvq_, &Tb_, &Tnum_});

      Lf_ = Lfm_;
      if (Lfm_ < static_cast<RealT>(1.0e-3))
      {
        Lf_ = ONE<RealT>;
      }
      if (Tvp_ > TIME_CONSTANT_MINIMUM<RealT>)
      {
        Gvp_ = Kvp_ / Tvp_;
      }
      if (Tvq_ > TIME_CONSTANT_MINIMUM<RealT>)
      {
        Gvq_ = Kvq_ / Tvq_;
      }
      if (Tb_ > TIME_CONSTANT_MINIMUM<RealT>)
      {
        Tap1_ = Ta_;
      }
      FrD_  = ONE<RealT> - FrA_ - FrB_ - FrC_;
      Vmin_ = static_cast<RealT>(1.0e-3);
    }

  } // namespace PhasorDynamics
} // namespace GridKit
