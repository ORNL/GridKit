/**
 * @file Ldev1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LDEV1 load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDEV1/Ldev1.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDEV1/Ldev1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Ldev1InternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Ldev1<scalar_type, index_type>::~Ldev1()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<size_t>(size_);

      tag_.assign(size, false);
      variable_indices_.resize(size);
      residual_indices_.resize(size);

      wb_.resize(2);
      wb_.setToZero();
      h_.resize(2);
      h_.setToZero();

      const auto signal_size = Utilities::enum_size<Ldev1ExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the LDEV1 configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ldev1<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ldev1");

      bus_ports_.verify(checks);

      checks.check(FrA_ + FrB_ + FrC_ <= ONE<RealT>, "FrA, FrB, and FrC must not sum above 1");
      checks.check(FcA_ == ZERO<RealT> && FcB_ == ZERO<RealT> && FcC_ == ZERO<RealT>, "FcA, FcB, and FcC must be 0; cease and reconnect logic is not modeled");
      checks.check(Ipmin_ < Ipmax_ && Iqmin_ < Iqmax_, "Ipmin and Iqmin must be less than Ipmax and Iqmax");

      auto check_attached_signal = [&]<Ldev1SignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<Ldev1SignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::initialize()
    {
      const auto PCTRL = static_cast<size_t>(Ldev1InternalVariables::PCTRL);
      const auto QCTRL = static_cast<size_t>(Ldev1InternalVariables::QCTRL);
      const auto DP    = static_cast<size_t>(Ldev1InternalVariables::DP);
      const auto DQ    = static_cast<size_t>(Ldev1InternalVariables::DQ);
      const auto WF    = static_cast<size_t>(Ldev1InternalVariables::WF);
      const auto VF    = static_cast<size_t>(Ldev1InternalVariables::VF);
      const auto IPA   = static_cast<size_t>(Ldev1InternalVariables::IPA);
      const auto IQA   = static_cast<size_t>(Ldev1InternalVariables::IQA);
      const auto IPB   = static_cast<size_t>(Ldev1InternalVariables::IPB);
      const auto IQB   = static_cast<size_t>(Ldev1InternalVariables::IQB);
      const auto IPC   = static_cast<size_t>(Ldev1InternalVariables::IPC);
      const auto IQC   = static_cast<size_t>(Ldev1InternalVariables::IQC);
      const auto IPD   = static_cast<size_t>(Ldev1InternalVariables::IPD);
      const auto IQD   = static_cast<size_t>(Ldev1InternalVariables::IQD);
      const auto IR    = static_cast<size_t>(Ldev1InternalVariables::IR);
      const auto II    = static_cast<size_t>(Ldev1InternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Ldev1: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      if (auto port = ports_.in.template get<Ldev1SignalInputs::freq>())
      {
        freq_set_ = static_cast<RealT>(port.readSignal());
      }

      const RealT freq = static_cast<RealT>(freq_set_);

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
      if (!ret)
      {
        Log::error() << "Ldev1: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldev1: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);
      const RealT q = -(vi * ir - vr * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldev1: initial active power must be drawn from the bus\n";
        return 1;
      }

      this->setComponentBase(p * va_system_base_ / Lf_);
      Vinit_            = ec;
      const RealT ipset = Lf_ / ec;
      const RealT iqset = this->toComponentBase(q) / ec;

      ret = Ipmin_ < ipset && ipset < Ipmax_;
      if (!ret)
      {
        Log::error() << "Ldev1: initial active current is outside the limits\n";
        return 1;
      }

      ret = Iqmin_ < iqset && iqset < Iqmax_;
      if (!ret)
      {
        Log::error() << "Ldev1: initial reactive current is outside the limits\n";
        return 1;
      }

      const RealT wf    = freq - ONE<RealT>;
      const RealT vf    = ec;
      const RealT dp    = ec;
      const RealT dq    = ec;
      const RealT vd    = Math::max(vf, Vmin_);
      const RealT pctrl = vd * inverseClamp(ipset, Ipmin_, Ipmax_);
      const RealT qctrl = vd * inverseClamp(iqset, Iqmin_, Iqmax_);
      Pinit_            = pctrl - Kdroop_ * Math::deadband2(freq_system_base_ * wf, freq_system_base_ * -Dbd_, freq_system_base_ * Dbd_) / freq_system_base_;
      Qinit_            = qctrl;
      const RealT ipa   = ipset;
      const RealT ipb   = ipset;
      const RealT ipc   = ipset;
      const RealT ipd   = ipset;
      const RealT iqa   = iqset;
      const RealT iqb   = iqset;
      const RealT iqc   = iqset;
      const RealT iqd   = iqset;

      y[PCTRL] = pctrl;
      y[QCTRL] = qctrl;
      y[DP]    = dp;
      y[DQ]    = dq;
      y[WF]    = wf;
      y[VF]    = vf;
      y[IPA]   = ipa;
      y[IQA]   = iqa;
      y[IPB]   = ipb;
      y[IQB]   = iqb;
      y[IPC]   = ipc;
      y[IQC]   = iqc;
      y[IPD]   = ipd;
      y[IQD]   = iqd;
      y[IR]    = ir;
      y[II]    = ii;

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
      const auto PCTRL = static_cast<size_t>(Ldev1InternalVariables::PCTRL);
      const auto QCTRL = static_cast<size_t>(Ldev1InternalVariables::QCTRL);
      const auto DP    = static_cast<size_t>(Ldev1InternalVariables::DP);
      const auto DQ    = static_cast<size_t>(Ldev1InternalVariables::DQ);
      const auto WF    = static_cast<size_t>(Ldev1InternalVariables::WF);
      const auto VF    = static_cast<size_t>(Ldev1InternalVariables::VF);
      const auto IPA   = static_cast<size_t>(Ldev1InternalVariables::IPA);
      const auto IQA   = static_cast<size_t>(Ldev1InternalVariables::IQA);
      const auto IPB   = static_cast<size_t>(Ldev1InternalVariables::IPB);
      const auto IQB   = static_cast<size_t>(Ldev1InternalVariables::IQB);
      const auto IPC   = static_cast<size_t>(Ldev1InternalVariables::IPC);
      const auto IQC   = static_cast<size_t>(Ldev1InternalVariables::IQC);
      const auto IPD   = static_cast<size_t>(Ldev1InternalVariables::IPD);
      const auto IQD   = static_cast<size_t>(Ldev1InternalVariables::IQD);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[PCTRL] = true;
      tag_[QCTRL] = true;
      tag_[DP]    = true;
      tag_[DQ]    = true;
      tag_[WF]    = true;
      tag_[VF]    = true;
      tag_[IPA]   = true;
      tag_[IQA]   = true;
      tag_[IPB]   = true;
      tag_[IQB]   = true;
      tag_[IPC]   = true;
      tag_[IQC]   = true;
      tag_[IPD]   = true;
      tag_[IQD]   = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Ldev1ExternalVariables::FREQ);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<Ldev1SignalInputs::freq>())
      {
        ws_indices_[FREQ] = port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(Ldev1ExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = freq_set_;

      if (auto port = ports_.in.template get<Ldev1SignalInputs::freq>())
      {
        ws[FREQ] = port.readSignal();
      }

      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, ws, f);
      f_.setDataUpdated();

      auto* h = h_.getData();
      evaluateBusResidual(y, yp, wb, h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ldev1<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /**
     * @brief Evaluate the internal residual
     *
     * The body is free of branches so sparse automatic differentiation sees a fixed structure.
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[in] ws Signal values.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldev1<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto PCTRL = static_cast<size_t>(Ldev1InternalVariables::PCTRL);
      const auto QCTRL = static_cast<size_t>(Ldev1InternalVariables::QCTRL);
      const auto DP    = static_cast<size_t>(Ldev1InternalVariables::DP);
      const auto DQ    = static_cast<size_t>(Ldev1InternalVariables::DQ);
      const auto WF    = static_cast<size_t>(Ldev1InternalVariables::WF);
      const auto VF    = static_cast<size_t>(Ldev1InternalVariables::VF);
      const auto IPA   = static_cast<size_t>(Ldev1InternalVariables::IPA);
      const auto IQA   = static_cast<size_t>(Ldev1InternalVariables::IQA);
      const auto IPB   = static_cast<size_t>(Ldev1InternalVariables::IPB);
      const auto IQB   = static_cast<size_t>(Ldev1InternalVariables::IQB);
      const auto IPC   = static_cast<size_t>(Ldev1InternalVariables::IPC);
      const auto IQC   = static_cast<size_t>(Ldev1InternalVariables::IQC);
      const auto IPD   = static_cast<size_t>(Ldev1InternalVariables::IPD);
      const auto IQD   = static_cast<size_t>(Ldev1InternalVariables::IQD);
      const auto IR    = static_cast<size_t>(Ldev1InternalVariables::IR);
      const auto II    = static_cast<size_t>(Ldev1InternalVariables::II);

      const auto FREQ = static_cast<size_t>(Ldev1ExternalVariables::FREQ);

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
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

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

      const ScalarT freq = ws[FREQ];

      const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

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
      f[IR]    = -this->toComponentBase(ir) - (vr * ipt + vi * iqt) / ec;
      f[II]    = -this->toComponentBase(ii) - (vi * ipt - vr * iqt) / ec;

      return 0;
    }

    /**
     * @brief Evaluate the terminal-current contribution to the bus
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] h Bus-current contributions on system base.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldev1<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Ldev1InternalVariables::IR);
      const auto II = static_cast<size_t>(Ldev1InternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Invert the smooth clamp strictly inside its limits
     *
     * Used only by initialize().
     *
     * @param[in] value Smooth-clamp output strictly between the limits.
     * @param[in] lower Lower limit.
     * @param[in] upper Upper limit.
     * @return Input whose smooth-clamp output equals @p value.
     */
    template <typename scalar_type, typename index_type>
    typename Ldev1<scalar_type, index_type>::RealT Ldev1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
    {
      const RealT mu = Math::MU<RealT>;
      return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
    }

    /**
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Ldev1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ldev1");
      const Model::ParameterReader    reader(data, "Ldev1");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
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
                    { return y_.getData()[static_cast<size_t>(Ldev1InternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Ldev1InternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Ldev1InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Ldev1InternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Ldev1InternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Ldev1InternalVariables::II)]; });
      monitor_->set(Variable::vfilt, [this]
                    { return y_.getData()[static_cast<size_t>(Ldev1InternalVariables::VF)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Ldev1<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Ldev1: Tfltr, Tvp, Tvq, Tb, and Tnum below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Ldev1<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tfltr_ < TIME_CONSTANT_MINIMUM || Tvp_ < TIME_CONSTANT_MINIMUM || Tvq_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tnum_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tfltr_ = std::max(Tfltr_, TIME_CONSTANT_MINIMUM);
      Tvp_   = std::max(Tvp_, TIME_CONSTANT_MINIMUM);
      Tvq_   = std::max(Tvq_, TIME_CONSTANT_MINIMUM);
      Tb_    = std::max(Tb_, TIME_CONSTANT_MINIMUM);
      Tnum_  = std::max(Tnum_, TIME_CONSTANT_MINIMUM);

      Lf_ = Lfm_;
      if (Lfm_ < static_cast<RealT>(1.0e-3))
      {
        Lf_ = ONE<RealT>;
      }
      if (Tvp_ > TIME_CONSTANT_MINIMUM)
      {
        Gvp_ = Kvp_ / Tvp_;
      }
      if (Tvq_ > TIME_CONSTANT_MINIMUM)
      {
        Gvq_ = Kvq_ / Tvq_;
      }
      if (Tb_ > TIME_CONSTANT_MINIMUM)
      {
        Tap1_ = Ta_;
      }
      FrD_  = ONE<RealT> - FrA_ - FrB_ - FrC_;
      Vmin_ = static_cast<RealT>(1.0e-3);
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldev1<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldev1<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldev1<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldev1<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
