/**
 * @file Perc1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PERC1 load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1Data.hpp>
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
     * @brief Construct a PERC1 load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Perc1<scalar_type, index_type>::Perc1(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Perc1InternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Perc1<scalar_type, index_type>::~Perc1()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::allocate()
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

      const auto signal_size = Utilities::enum_size<Perc1ExternalVariables>();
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
     * @brief Validate the PERC1 configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Perc1<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Perc1");

      bus_ports_.verify(checks);

      checks.check(Dbfl_ <= ZERO<RealT>, "Dbfl must not be positive");
      checks.check(Fcease_ == ZERO<RealT>, "Fcease must be 0; cease and reconnect logic is not modeled");
      checks.check(Ipmin_ < Ipmax_ && Iqmin_ < Iqmax_, "Ipmin and Iqmin must be less than Ipmax and Iqmax");

      auto check_attached_signal = [&]<Perc1SignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<Perc1SignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::initialize()
    {
      const auto PCTRL = static_cast<size_t>(Perc1InternalVariables::PCTRL);
      const auto QCTRL = static_cast<size_t>(Perc1InternalVariables::QCTRL);
      const auto DP    = static_cast<size_t>(Perc1InternalVariables::DP);
      const auto DQ    = static_cast<size_t>(Perc1InternalVariables::DQ);
      const auto WF    = static_cast<size_t>(Perc1InternalVariables::WF);
      const auto VF    = static_cast<size_t>(Perc1InternalVariables::VF);
      const auto IP    = static_cast<size_t>(Perc1InternalVariables::IP);
      const auto IQ    = static_cast<size_t>(Perc1InternalVariables::IQ);
      const auto IR    = static_cast<size_t>(Perc1InternalVariables::IR);
      const auto II    = static_cast<size_t>(Perc1InternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Perc1: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      if (auto port = ports_.in.template get<Perc1SignalInputs::freq>())
      {
        freq_set_ = static_cast<RealT>(port.readSignal());
      }

      const RealT freq = static_cast<RealT>(freq_set_);

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
      if (!ret)
      {
        Log::error() << "Perc1: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Perc1: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);
      const RealT q = -(vi * ir - vr * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Perc1: initial active power must be drawn from the bus\n";
        return 1;
      }

      this->setComponentBase(p * va_system_base_ / Lf_);
      Vinit_            = ec;
      const RealT ipset = Lf_ / ec;
      const RealT iqset = this->toComponentBase(q) / ec;

      ret = Ipmin_ < ipset && ipset < Ipmax_;
      if (!ret)
      {
        Log::error() << "Perc1: initial active current is outside the limits\n";
        return 1;
      }

      ret = Iqmin_ < iqset && iqset < Iqmax_;
      if (!ret)
      {
        Log::error() << "Perc1: initial reactive current is outside the limits\n";
        return 1;
      }

      const RealT wf    = Math::above(ec, Vfreq_) * (freq - ONE<RealT>);
      const RealT vf    = ec;
      const RealT dp    = ec;
      const RealT dq    = ec;
      const RealT vd    = Math::max(vf, Vmin_);
      const RealT pctrl = vd * inverseClamp(ipset, Ipmin_, Ipmax_);
      const RealT qctrl = vd * inverseClamp(iqset, Iqmin_, Iqmax_);
      Pinit_            = pctrl - Kdroop_ * Math::deadband2(freq_system_base_ * wf, freq_system_base_ * Dbfl_, freq_system_base_ * Dbfh_) / freq_system_base_;
      Qinit_            = qctrl;
      const RealT ip    = ipset;
      const RealT iq    = iqset;

      y[PCTRL] = pctrl;
      y[QCTRL] = qctrl;
      y[DP]    = dp;
      y[DQ]    = dq;
      y[WF]    = wf;
      y[VF]    = vf;
      y[IP]    = ip;
      y[IQ]    = iq;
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
    int Perc1<scalar_type, index_type>::tagDifferentiable()
    {
      const auto PCTRL = static_cast<size_t>(Perc1InternalVariables::PCTRL);
      const auto QCTRL = static_cast<size_t>(Perc1InternalVariables::QCTRL);
      const auto DP    = static_cast<size_t>(Perc1InternalVariables::DP);
      const auto DQ    = static_cast<size_t>(Perc1InternalVariables::DQ);
      const auto WF    = static_cast<size_t>(Perc1InternalVariables::WF);
      const auto VF    = static_cast<size_t>(Perc1InternalVariables::VF);
      const auto IP    = static_cast<size_t>(Perc1InternalVariables::IP);
      const auto IQ    = static_cast<size_t>(Perc1InternalVariables::IQ);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[PCTRL] = true;
      tag_[QCTRL] = true;
      tag_[DP]    = true;
      tag_[DQ]    = true;
      tag_[WF]    = true;
      tag_[VF]    = true;
      tag_[IP]    = true;
      tag_[IQ]    = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Perc1ExternalVariables::FREQ);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<Perc1SignalInputs::freq>())
      {
        ws_indices_[FREQ] = port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(Perc1ExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = freq_set_;

      if (auto port = ports_.in.template get<Perc1SignalInputs::freq>())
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
    const Model::VariableMonitorBase* Perc1<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Perc1<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto PCTRL = static_cast<size_t>(Perc1InternalVariables::PCTRL);
      const auto QCTRL = static_cast<size_t>(Perc1InternalVariables::QCTRL);
      const auto DP    = static_cast<size_t>(Perc1InternalVariables::DP);
      const auto DQ    = static_cast<size_t>(Perc1InternalVariables::DQ);
      const auto WF    = static_cast<size_t>(Perc1InternalVariables::WF);
      const auto VF    = static_cast<size_t>(Perc1InternalVariables::VF);
      const auto IP    = static_cast<size_t>(Perc1InternalVariables::IP);
      const auto IQ    = static_cast<size_t>(Perc1InternalVariables::IQ);
      const auto IR    = static_cast<size_t>(Perc1InternalVariables::IR);
      const auto II    = static_cast<size_t>(Perc1InternalVariables::II);

      const auto FREQ = static_cast<size_t>(Perc1ExternalVariables::FREQ);

      const ScalarT pctrl = y[PCTRL];
      const ScalarT qctrl = y[QCTRL];
      const ScalarT dp    = y[DP];
      const ScalarT dq    = y[DQ];
      const ScalarT wf    = y[WF];
      const ScalarT vf    = y[VF];
      const ScalarT ip    = y[IP];
      const ScalarT iq    = y[IQ];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT pctrl_dot = yp[PCTRL];
      const ScalarT qctrl_dot = yp[QCTRL];
      const ScalarT dp_dot    = yp[DP];
      const ScalarT dq_dot    = yp[DQ];
      const ScalarT wf_dot    = yp[WF];
      const ScalarT vf_dot    = yp[VF];
      const ScalarT ip_dot    = yp[IP];
      const ScalarT iq_dot    = yp[IQ];

      const ScalarT freq = ws[FREQ];

      const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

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
      f[IR]    = -this->toComponentBase(ir) - (vr * ip + vi * iq) / ec;
      f[II]    = -this->toComponentBase(ii) - (vi * ip - vr * iq) / ec;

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
    __attribute__((always_inline)) inline int Perc1<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Perc1InternalVariables::IR);
      const auto II = static_cast<size_t>(Perc1InternalVariables::II);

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
    typename Perc1<scalar_type, index_type>::RealT Perc1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
    void Perc1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Perc1");
      const Model::ParameterReader    reader(data, "Perc1");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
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
                    { return y_.getData()[static_cast<size_t>(Perc1InternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Perc1InternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Perc1InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Perc1InternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Perc1InternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Perc1InternalVariables::II)]; });
      monitor_->set(Variable::vfilt, [this]
                    { return y_.getData()[static_cast<size_t>(Perc1InternalVariables::VF)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Perc1: Tvp, Tvq, Tbp, Tbq, Tt, Tv, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tvp_ < TIME_CONSTANT_MINIMUM || Tvq_ < TIME_CONSTANT_MINIMUM || Tbp_ < TIME_CONSTANT_MINIMUM || Tbq_ < TIME_CONSTANT_MINIMUM || Tt_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tvp_ = std::max(Tvp_, TIME_CONSTANT_MINIMUM);
      Tvq_ = std::max(Tvq_, TIME_CONSTANT_MINIMUM);
      Tbp_ = std::max(Tbp_, TIME_CONSTANT_MINIMUM);
      Tbq_ = std::max(Tbq_, TIME_CONSTANT_MINIMUM);
      Tt_  = std::max(Tt_, TIME_CONSTANT_MINIMUM);
      Tv_  = std::max(Tv_, TIME_CONSTANT_MINIMUM);
      Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

      Lf_ = Lfm_;
      if (Lfm_ < static_cast<RealT>(1.0e-3))
      {
        Lf_ = static_cast<RealT>(0.8);
      }
      if (Tvp_ > TIME_CONSTANT_MINIMUM)
      {
        Gvp_ = Kvp_ / Tvp_;
      }
      if (Tvq_ > TIME_CONSTANT_MINIMUM)
      {
        Gvq_ = Kvq_ / Tvq_;
      }
      if (Tbp_ > TIME_CONSTANT_MINIMUM)
      {
        Tap1_ = Tap_;
      }
      if (Tbq_ > TIME_CONSTANT_MINIMUM)
      {
        Taq1_ = Taq_;
      }
      Vmin_  = static_cast<RealT>(1.0e-3);
      Vfreq_ = static_cast<RealT>(0.7);
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Perc1<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Perc1<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Perc1<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Perc1<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
