#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Load/PERC1/Perc1.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    Perc1<scalar_type, index_type>::Perc1(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_ = static_cast<IdxT>(N);
      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Perc1<scalar_type, index_type>::~Perc1() = default;

    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::ParameterReader    parameters(data, "Perc1");
      const Model::InitialValueReader initial_values(data, "Perc1");

      ir_         = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_         = initial_values.readReal(InitialValue::ii).value_or(ii_);
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(in_service_);

      Lfm_     = parameters.readReal(Parameter::Lfm).value_or(Lfm_);
      QPratio_ = parameters.readReal(Parameter::QPratio).value_or(QPratio_);
      Dbfl_    = parameters.readReal(Parameter::Dbfl).value_or(Dbfl_);
      Dbfh_    = parameters.readReal(Parameter::Dbfh).value_or(Dbfh_);
      Kdroop_  = parameters.readReal(Parameter::Kdroop).value_or(Kdroop_);
      Kvp_     = parameters.readReal(Parameter::Kvp).value_or(Kvp_);
      Tvp_     = parameters.readNonNegative(Parameter::Tvp).value_or(Tvp_);
      Kvq_     = parameters.readReal(Parameter::Kvq).value_or(Kvq_);
      Tvq_     = parameters.readNonNegative(Parameter::Tvq).value_or(Tvq_);
      Tap_     = parameters.readNonNegative(Parameter::Tap).value_or(Tap_);
      Tbp_     = parameters.readNonNegative(Parameter::Tbp).value_or(Tbp_);
      Taq_     = parameters.readNonNegative(Parameter::Taq).value_or(Taq_);
      Tbq_     = parameters.readNonNegative(Parameter::Tbq).value_or(Tbq_);
      nP_      = parameters.readReal(Parameter::nP).value_or(nP_);
      nQ_      = parameters.readReal(Parameter::nQ).value_or(nQ_);
      Ipmax_   = parameters.readReal(Parameter::Ipmax).value_or(Ipmax_);
      Ipmin_   = parameters.readReal(Parameter::Ipmin).value_or(Ipmin_);
      Iqmax_   = parameters.readReal(Parameter::Iqmax).value_or(Iqmax_);
      Iqmin_   = parameters.readReal(Parameter::Iqmin).value_or(Iqmin_);
      Fcease_  = parameters.readNonNegative(Parameter::Fcease).value_or(Fcease_);
      Vcease_  = parameters.readNonNegative(Parameter::Vcease).value_or(Vcease_);
      Vrecon_  = parameters.readNonNegative(Parameter::Vrecon).value_or(Vrecon_);
      Frecon_  = parameters.readNonNegative(Parameter::Frecon).value_or(Frecon_);
      Tt_      = parameters.readNonNegative(Parameter::Tt).value_or(Tt_);
      Tv_      = parameters.readNonNegative(Parameter::Tv).value_or(Tv_);
      Tf_      = parameters.readNonNegative(Parameter::Tf).value_or(Tf_);

      cease_.set(parameters.readNonNegative(Parameter::Tcease).value_or(0.01));
      delay_.set(parameters.readNonNegative(Parameter::Tdelay).value_or(0.00));
      recon_.set(parameters.readNonNegative(Parameter::Trecon).value_or(0.05));
      ramp_.set(parameters.readNonNegative(Parameter::Tramp).value_or(1.00));

      if (Lfm_ < 0.001)
      {
        Lfm_ = 0.80;
      }
      Tbp_ = std::max(Tbp_, TIME_CONSTANT_MINIMUM);
      Tbq_ = std::max(Tbq_, TIME_CONSTANT_MINIMUM);
      Tvp_ = std::max(Tvp_, TIME_CONSTANT_MINIMUM);
      Tvq_ = std::max(Tvq_, TIME_CONSTANT_MINIMUM);
      Tv_  = std::max(Tv_, TIME_CONSTANT_MINIMUM);
      Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
      Tt_  = std::max(Tt_, TIME_CONSTANT_MINIMUM);
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Perc1<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Perc1");
      bus_ports_.verify(checks);

      const auto& freq = ports_.in.template get<Perc1SignalInputs::freq>();
      checks.check(!freq.connected() || freq.linked(), "freq signal attached with no linked source");
      checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0,
                   "system power base must be finite and positive");
      checks.check(Dbfl_ <= 0 && Dbfh_ >= 0, "Dbfl <= 0 <= Dbfh is required");
      checks.check(Ipmin_ <= Ipmax_, "Ipmin must not exceed Ipmax");
      checks.check(Iqmin_ <= Iqmax_, "Iqmin must not exceed Iqmax");
      checks.check(Fcease_ <= 1, "Fcease must not exceed one");
      checks.check(Vcease_ <= Vrecon_, "Vcease must not exceed Vrecon");
      checks.check(std::isfinite(Tap_ / Tbp_) && std::isfinite(Taq_ / Tbq_),
                   "lead-lag gains must be finite");
      checks.check(std::isfinite(Kvp_ / Tvp_) && std::isfinite(Kvq_ / Tvq_),
                   "washout gains must be finite");
      checks.check(std::isfinite(cease_.inverse) && std::isfinite(delay_.inverse)
                       && std::isfinite(recon_.inverse) && std::isfinite(ramp_.inverse),
                   "timer reciprocals must be finite");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::setGridKitComponentID(IdxT id)
    {
      this->gridkit_component_id_ = id;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }

      tag_.assign(N, false);
      variable_indices_.resize(N);
      residual_indices_.resize(N);
      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      wb_.resize(2);
      h_.resize(2);
      ws_.resize(1);
      ws_indices_.assign(1, INVALID_INDEX<IdxT>);
      allocated_ = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::setSignalIndices()
    {
      const auto& freq  = ports_.in.template get<Perc1SignalInputs::freq>();
      ws_indices_[FREQ] = freq ? freq.signalVariableIndex() : INVALID_INDEX<IdxT>;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::readInputs()
    {
      const auto& bus     = bus_ports_.template get<Perc1Buses::bus>();
      const auto& freq    = ports_.in.template get<Perc1SignalInputs::freq>();
      wb_.getData()[0]    = bus->Vr();
      wb_.getData()[1]    = bus->Vi();
      ws_.getData()[FREQ] = freq ? freq.readSignal() : ScalarT{1};
    }

    /// Invert the smooth clamp at an admissible initial current.
    template <typename scalar_type, typename index_type>
    auto Perc1<scalar_type, index_type>::iclamp(RealT value, RealT lower, RealT upper)
        -> std::optional<RealT>
    {
      if (lower == upper && value == lower)
      {
        return value;
      }
      if (!(lower < value && value < upper))
      {
        return std::nullopt;
      }
      const RealT lo = std::log(-std::expm1(-MU * (value - lower)));
      const RealT hi = std::log(-std::expm1(-MU * (upper - value)));
      return value + (lo - hi) / MU;
    }

    template <typename scalar_type, typename index_type>
    template <class T>
    [[gnu::always_inline]] inline T Perc1<scalar_type, index_type>::connectedFraction(
        const T& sh, const T& sc, const T& ta) const
    {
      const T ramp = ONE<RealT> - ramp_.timed
                     + ramp_.timed * Math::clamp(ta * ramp_.inverse, ZERO<RealT>, ONE<RealT>);
      return ONE<RealT> - Fcease_
             + Fcease_ * ((ONE<RealT> - sh) + sh * (ONE<RealT> - sc) * Frecon_ * ramp);
    }

    /// Recover the operating point from the terminal current injected into the bus.
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        return 1;
      }

      readInputs();
      const RealT vr     = static_cast<RealT>(wb_.getData()[0]);
      const RealT vi     = static_cast<RealT>(wb_.getData()[1]);
      const RealT freq   = static_cast<RealT>(ws_.getData()[FREQ]);
      const RealT v2     = vr * vr + vi * vi;
      const bool  loaded = in_service_ && (ir_ != 0 || ii_ != 0);
      if (!std::isfinite(v2) || !std::isfinite(freq) || (loaded && v2 == 0))
      {
        Log::error() << "Perc1: invalid initial voltage or frequency\n";
        return 1;
      }

      std::array<RealT, N> y{};
      y[IR] = in_service_ ? ir_ : 0;
      y[II] = in_service_ ? ii_ : 0;

      const RealT p    = -(vr * y[IR] + vi * y[II]);
      const RealT qnom = vr * y[II] - vi * y[IR];

      // A purely reactive load can leave roundoff in the voltage-current dot product.
      const RealT p_scale = std::abs(vr * y[IR]) + std::abs(vi * y[II]);
      const RealT pnom    = std::abs(p) <= std::numeric_limits<RealT>::epsilon() * p_scale ? ZERO<RealT> : p;
      if (!std::isfinite(p) || !std::isfinite(qnom) || pnom < 0)
      {
        Log::error() << "Perc1: initial consumption must be finite with nonnegative active power\n";
        return 1;
      }

      const RealT v = std::sqrt(v2 + VOLTAGE_EPSILON * VOLTAGE_EPSILON);
      y[V] = y[VMEAS] = y[XPWO] = y[XQWO] = v;
      y[VSAFE] = Vnom_safe_ = Math::max(v, VOLTAGE_MINIMUM);
      y[FRACON]             = 1;

      // Select the load equations once per initialization, including after a restart.
      dynamic_ = pnom > 0 && std::sqrt(v2) >= Vcease_ ? ONE<RealT> : ZERO<RealT>;
      history_ = Fcease_ > 0 ? dynamic_ : ZERO<RealT>;
      G_ = B_ = Pref_ = Qref_ = Iqextra_ = 0;
      if (dynamic_ == 0)
      {
        this->setComponentBase(va_system_base_);
        if (loaded)
        {
          G_ = pnom / v2;
          B_ = -qnom / v2;
        }
      }
      else
      {
        const RealT base = va_system_base_ * pnom / Lfm_;
        if (!(base > 0) || !std::isfinite(base) || !std::isfinite(va_system_base_ / base)
            || !std::isfinite(base / va_system_base_))
        {
          Log::error() << "Perc1: invalid component power base\n";
          return 1;
        }
        this->setComponentBase(base);

        const RealT s = Math::sigmoid(-HALF<RealT>);
        y[FRACON]     = connectedFraction(s, s, y[TA]);
        y[DFMEAS]     = Math::above(v, RealT{0.7}) * (freq - ONE<RealT>);
        y[IP]         = this->toComponentBase(pnom) * v / v2;
        y[IQ]         = this->toComponentBase(qnom) * v / v2;
        y[IPV]        = y[IP] / y[FRACON];
        y[IQV]        = QPratio_ * y[IPV];
        Iqextra_      = y[IQ] / y[FRACON] - y[IQV];

        const auto ip_raw = iclamp(y[IPV], Ipmin_, Ipmax_);
        const auto iq_raw = iclamp(y[IQV], Iqmin_, Iqmax_);
        if (!ip_raw || !iq_raw)
        {
          Log::error() << "Perc1: infeasible initial controlled current\n";
          return 1;
        }

        y[UP] = y[XPLAG] = y[PCTRL] = *ip_raw * Vnom_safe_;
        y[UQ] = y[XQLAG] = y[QCTRL] = *iq_raw * Vnom_safe_;
        Pref_                       = y[UP] - Kdroop_ * Math::deadband2(y[DFMEAS], Dbfl_, Dbfh_);
        Qref_                       = y[UQ];
      }

      if (!std::isfinite(G_) || !std::isfinite(B_) || !std::isfinite(Pref_)
          || !std::isfinite(Iqextra_)
          || !std::all_of(y.begin(), y.end(), [](RealT x)
                          { return std::isfinite(x); }))
      {
        Log::error() << "Perc1: nonfinite initial operating point\n";
        return 1;
      }

      auto* state = y_.getData();
      auto* yp    = yp_.getData();
      std::copy(y.begin(), y.end(), state);
      std::fill_n(yp, N, ZERO<RealT>);

      // With yp = 0 the internal residual gives the latch and clock rates.
      std::array<ScalarT, N> rates{};
      evaluateInternalResidual(state, yp, wb_.getData(), ws_.getData(), rates.data());
      for (size_t j = XD; j < V; ++j)
      {
        yp[j] = static_cast<RealT>(rates[j]);
      }
      y_.setDataUpdated();
      yp_.setDataUpdated();
      if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill_n(tag_.begin(), V, true);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] inline int Perc1<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y, const ScalarT* yp, const ScalarT* wb, const ScalarT* ws, ScalarT* f)
    {
      constexpr RealT one   = ONE<RealT>;
      constexpr RealT half  = HALF<RealT>;
      const ScalarT   vr    = wb[0];
      const ScalarT   vi    = wb[1];
      const ScalarT   v     = y[V];
      const ScalarT   vsafe = y[VSAFE];
      const ScalarT   on    = y[FRACON];

      // Electrical states
      f[XPLAG]  = -yp[XPLAG] + dynamic_ * (y[UP] - y[XPLAG]) / Tbp_;
      f[XQLAG]  = -yp[XQLAG] + dynamic_ * (y[UQ] - y[XQLAG]) / Tbq_;
      f[XPWO]   = -yp[XPWO] + dynamic_ * (v - y[XPWO]) / Tvp_;
      f[XQWO]   = -yp[XQWO] + dynamic_ * (v - y[XQWO]) / Tvq_;
      f[DFMEAS] = -yp[DFMEAS] + dynamic_ * (Math::above(v, RealT{0.7}) * (ws[FREQ] - one) - y[DFMEAS]) / Tf_;
      f[VMEAS]  = -yp[VMEAS] + dynamic_ * (v - y[VMEAS]) / Tv_;
      f[IP]     = -yp[IP] + dynamic_ * (on * y[IPV] - y[IP]) / Tt_;
      f[IQ]     = -yp[IQ] + dynamic_ * (on * (y[IQV] + Iqextra_) - y[IQ]) / Tt_;

      // Cessation, committed delay and reconnection
      const ScalarT sd    = Math::sigmoid(y[XD] - half);
      const ScalarT sc    = Math::sigmoid(y[XC] - half);
      const ScalarT sr    = Math::sigmoid(y[XR] - half);
      const ScalarT sh    = Math::sigmoid(y[XH] - half);
      const ScalarT cease = (one - sc) * (one - Math::sigmoid(y[XD] - 0.75))
                            * Math::sigmoid(MU * (Vcease_ - y[VMEAS]));
      const ScalarT recon = sc * (one - sd) * sh * Math::sigmoid(MU * (y[VMEAS] - Vrecon_))
                            * Math::sigmoid(one - y[TA] / TAU);
      const ScalarT advance = sr * (one - sc) * (one - sd) * (one - ramp_.done(y[TA]));
      const ScalarT reset   = one - ramp_.timed + ramp_.timed * sc;

      f[XD] = -yp[XD] + history_ / TAU * Math::latch(y[XD], cease * cease_.done(y[TC]), sc);
      f[XC] = -yp[XC] + history_ / TAU * Math::latch(y[XC], sd * delay_.done(y[TD]), sr);
      f[XR] = -yp[XR] + history_ / TAU * Math::latch(y[XR], recon * recon_.done(y[TR]), sd);
      f[XH] = -yp[XH] + history_ / TAU * Math::latch(y[XH], sc, ScalarT{0});
      f[TC] = -yp[TC] + history_ * cease_.rate(y[TC], cease);
      f[TD] = -yp[TD] + history_ * delay_.rate(y[TD], sd);
      f[TR] = -yp[TR] + history_ * recon_.rate(y[TR], recon);
      f[TA] = -yp[TA] + history_ * (advance - reset * y[TA] / TAU);

      // Voltage response and current limits
      const ScalarT log_ratio = std::log(vsafe / Vnom_safe_);

      f[V]      = -v * v + vr * vr + vi * vi + VOLTAGE_EPSILON * VOLTAGE_EPSILON;
      f[VSAFE]  = -vsafe + Math::max(y[VMEAS], VOLTAGE_MINIMUM);
      f[DP]     = -y[DP] + dynamic_ * (Kvp_ / Tvp_) * (v - y[XPWO]);
      f[DQ]     = -y[DQ] + dynamic_ * (Kvq_ / Tvq_) * (v - y[XQWO]);
      f[UP]     = -y[UP] + Pref_ + y[DP] + dynamic_ * Kdroop_ * Math::deadband2(y[DFMEAS], Dbfl_, Dbfh_);
      f[UQ]     = -y[UQ] + Qref_ + y[DQ];
      f[PCTRL]  = -y[PCTRL] + Math::leadlag(y[UP], y[XPLAG], Tap_, Tbp_);
      f[QCTRL]  = -y[QCTRL] + Math::leadlag(y[UQ], y[XQLAG], Taq_, Tbq_);
      f[IPV]    = -y[IPV] + dynamic_ * Math::clamp(y[PCTRL] / vsafe * std::exp(nP_ * log_ratio), Ipmin_, Ipmax_);
      f[IQV]    = -y[IQV] + dynamic_ * Math::clamp(y[QCTRL] / vsafe * std::exp(nQ_ * log_ratio), Iqmin_, Iqmax_);
      f[FRACON] = -on + (one - dynamic_) + dynamic_ * connectedFraction(sh, sc, y[TA]);

      // Use the same two terminal-current rows for PERC1 and LoadZ.
      f[IR] = -dynamic_ * (this->toComponentBase(v * y[IR]) + vr * y[IP] + vi * y[IQ])
              - (one - dynamic_) * y[IR] - G_ * vr + B_ * vi;
      f[II] = -dynamic_ * (this->toComponentBase(v * y[II]) + vi * y[IP] - vr * y[IQ])
              - (one - dynamic_) * y[II] - B_ * vr - G_ * vi;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] inline int Perc1<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT* y, const ScalarT*, const ScalarT*, ScalarT* h)
    {
      h[0] = y[IR];
      h[1] = y[II];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::evaluateResidual()
    {
      readInputs();
      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      const auto* wb = wb_.getData();
      auto*       h  = h_.getData();
      evaluateInternalResidual(y, yp, wb, ws_.getData(), f_.getData());
      evaluateBusResidual(y, yp, wb, h);

      const auto& bus  = bus_ports_.template get<Perc1Buses::bus>();
      bus->Ir()       += h[0];
      bus->Ii()       += h[1];
      if (bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }
      f_.setDataUpdated();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Perc1<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Perc1<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;
      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[II]; });
      monitor_->set(Variable::im, [this]
                    {
                      const auto* y = y_.getData();
                      return std::sqrt(y[IR] * y[IR] + y[II] * y[II]); });
      monitor_->set(Variable::p, [this]
                    {
                      const auto& bus = bus_ports_.template get<Perc1Buses::bus>();
                      const auto* y   = y_.getData();
                      return bus->Vr() * y[IR] + bus->Vi() * y[II]; });
      monitor_->set(Variable::q, [this]
                    {
                      const auto& bus = bus_ports_.template get<Perc1Buses::bus>();
                      const auto* y   = y_.getData();
                      return bus->Vi() * y[IR] - bus->Vr() * y[II]; });
      monitor_->set(Variable::ip, [this]
                    { return y_.getData()[IP]; });
      monitor_->set(Variable::iq, [this]
                    { return y_.getData()[IQ]; });
      monitor_->set(Variable::fracon, [this]
                    { return y_.getData()[FRACON]; });
    }
  } // namespace PhasorDynamics
} // namespace GridKit
