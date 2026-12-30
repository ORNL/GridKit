/**
 * @file ScmovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SCMOV branch model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/SCMOV/Scmov.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/SCMOV/ScmovData.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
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
     * @brief Construct a SCMOV branch from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Scmov<scalar_type, index_type>::Scmov(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<ScmovInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<ScmovExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<ScmovCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Scmov<scalar_type, index_type>::~Scmov() = default;

    /**
     * @brief Allocate the model vectors and link the output signals
     */
    template <typename scalar_type, typename index_type>
    int Scmov<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();
      auto* h         = h_.getData();
      auto* h_indices = h_indices_.getData();

      if (auto port = ports_.out.template get<ScmovSignalOutputs::ir1>())
      {
        port.link(&h[IR1], &h_indices[IR1]);
      }
      if (auto port = ports_.out.template get<ScmovSignalOutputs::ii1>())
      {
        port.link(&h[II1], &h_indices[II1]);
      }
      if (auto port = ports_.out.template get<ScmovSignalOutputs::ir2>())
      {
        port.link(&h[IR2], &h_indices[IR2]);
      }
      if (auto port = ports_.out.template get<ScmovSignalOutputs::ii2>())
      {
        port.link(&h[II2], &h_indices[II2]);
      }
      return 0;
    }

    /**
     * @brief Validate the SCMOV configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Scmov<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Scmov");

      bus_ports_.verify(checks, this->parent_);

      checks.check(R_ >= ZERO<RealT>, "R must be non-negative");
      checks.check(X_ < ZERO<RealT>, "X must be negative");
      checks.check(kv_ > ZERO<RealT>, "kv must be positive");
      checks.check(Icrated_ > ZERO<RealT>, "Icrated must be positive");
      checks.check(Icappro_ > ZERO<RealT>, "Icappro must be positive");
      checks.check(Iinsert_ > ZERO<RealT>, "Iinsert must be positive");
      checks.check(bypass_ == ZERO<RealT> || bypass_ == ONE<RealT>, "bypass must be 0 or 1");

      const RealT threshold = Ithresh_ * Icappro_ * ratedCurrent();
      checks.check(bypass_ == ONE<RealT> || ir2_ * ir2_ + ii2_ * ii2_ < threshold * threshold, "the initial current must be below the conduction threshold");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Scmov<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Scmov: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto* y = y_.getData();
      auto* w = w_.getData();
      auto* h = h_.getData();

      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      w[VR1]           = bus1->Vr();
      w[VI1]           = bus1->Vi();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
      w[VR2]           = bus2->Vr();
      w[VI2]           = bus2->Vi();

      w_.setDataUpdated();

      const RealT protective = Icappro_ * ratedCurrent();
      const RealT varistor   = (s_imov_ * Imovlim_ + ONE<RealT> - s_imov_) * ratedCurrent();
      const RealT capacitor  = (s_icap_ * Icaplim_ + ONE<RealT> - s_icap_) * ratedCurrent();
      gain_v_                = ONE<RealT> / (protective * protective);
      gain_m_                = ONE<RealT> / (varistor * varistor);
      gain_c_                = (Gc_ * Gc_ + Bc_ * Bc_) / (capacitor * capacitor);
      base_mw_               = va_system_base_ * static_cast<RealT>(1.0e-6);

      y[XV] = std::sqrt(gain_v_ * (ir2_ * ir2_ + ii2_ * ii2_));
      y[E]  = energy_;
      y[XE] = ZERO<RealT>;
      y[SE] = bypass_;
      y[XM] = ZERO<RealT>;
      y[XC] = ZERO<RealT>;
      y[XI] = ZERO<RealT>;
      y[S]  = bypass_;
      y_.setDataUpdated();
      yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

      h[IR1] = ir1_;
      h[II1] = ii1_;
      h[IR2] = ir2_;
      h[II2] = ii2_;
      h_.setDataUpdated();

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
    int Scmov<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[XV] = in_service_;
      tag_[E]  = in_service_;
      tag_[XE] = in_service_;
      tag_[SE] = in_service_;
      tag_[XM] = in_service_;
      tag_[XC] = in_service_;
      tag_[XI] = in_service_;
      tag_[S]  = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Scmov<scalar_type, index_type>::setIndices()
    {
      auto*       w_indices = w_indices_.getData();
      const auto& bus1      = bus_ports_.template get<ModelDataT::Buses::bus1>();
      bus1.setVoltageIndices(&w_indices[VR1]);
      this->setPublishedCurrentIndices(bus1, IR1, ports_.out[ScmovSignalOutputs::ir1], ports_.out[ScmovSignalOutputs::ii1]);
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
      bus2.setVoltageIndices(&w_indices[VR2]);
      this->setPublishedCurrentIndices(bus2, IR2, ports_.out[ScmovSignalOutputs::ir2], ports_.out[ScmovSignalOutputs::ii2]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Scmov<scalar_type, index_type>::gather()
    {
      auto*       w    = w_.getData();
      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      w[VR1]           = bus1->Vr();
      w[VI1]           = bus1->Vi();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
      w[VR2]           = bus2->Vr();
      w[VI2]           = bus2->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Scmov<scalar_type, index_type>::scatter()
    {
      const auto* h    = h_.getData();
      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      if (bus1.canScatter())
      {
        bus1->Ir() += h[IR1];
        bus1->Ii() += h[II1];
      }
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
      if (bus2.canScatter())
      {
        bus2->Ir() += h[IR2];
        bus2->Ii() += h[II2];
      }
    }

    template <typename scalar_type, typename index_type>
    int Scmov<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Scmov<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Scmov<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      const ScalarT xv = y[XV];
      const ScalarT e  = y[E];
      const ScalarT xe = y[XE];
      const ScalarT se = y[SE];
      const ScalarT xm = y[XM];
      const ScalarT xc = y[XC];
      const ScalarT xi = y[XI];
      const ScalarT s  = y[S];

      const ScalarT xv_dot = yp[XV];
      const ScalarT e_dot  = yp[E];
      const ScalarT xe_dot = yp[XE];
      const ScalarT se_dot = yp[SE];
      const ScalarT xm_dot = yp[XM];
      const ScalarT xc_dot = yp[XC];
      const ScalarT xi_dot = yp[XI];
      const ScalarT s_dot  = yp[S];

      const Admittance ya    = admittance(xv, s);
      const ScalarT    vsq   = voltageSquared(w);
      const ScalarT    isq   = (ya.g * ya.g + ya.b * ya.b) * vsq;
      const ScalarT    imsq  = (ya.gm * ya.gm + ya.bm * ya.bm) * vsq;
      const ScalarT    icsq  = (ONE<RealT> - s) * (ONE<RealT> - s) * vsq;
      const ScalarT    bb    = Math::above(s, static_cast<RealT>(0.9));
      const ScalarT    high  = Math::sigmoid(e / energy_limit_ - ONE<RealT>);
      const ScalarT    pe    = s_energy_ * (ONE<RealT> - bb) * high;
      const ScalarT    pm    = s_imov_ * Math::sigmoid(gain_m_ * imsq - ONE<RealT>);
      const ScalarT    pc    = s_icap_ * Math::sigmoid(gain_c_ * icsq - ONE<RealT>);
      const ScalarT    low   = Math::sigmoid(ONE<RealT> - gain_i_ * xv);
      const ScalarT    pi    = (ONE<RealT> - se) * Math::above(s, static_cast<RealT>(0.1)) * low;
      const ScalarT    fe    = pe / Enerdly_ - (ONE<RealT> - pe) * xe / TIMER_RESET_TIME<RealT>;
      const ScalarT    fi    = pi / Tinsert_ - (ONE<RealT> - pi) * xi / TIMER_RESET_TIME<RealT>;
      const ScalarT    am    = ONE<RealT> - Math::sigmoid(xm - TWO<RealT>);
      const ScalarT    ac    = ONE<RealT> - Math::sigmoid(xc - TWO<RealT>);
      const ScalarT    close = ONE<RealT> - (ONE<RealT> - se) * (am * ac);

      f[XV] = -xv_dot + (std::sqrt(gain_v_ * isq + std::numeric_limits<RealT>::min()) - xv) / CURRENT_LAG;
      f[E]  = -e_dot + base_mw_ * ya.gm * vsq;
      f[XE] = -xe_dot + Math::antiwindup(xe, fe, ZERO<RealT>, ONE<RealT>);
      f[SE] = -se_dot + Math::latch(se, Math::sigmoid(xe - ONE<RealT>), ScalarT{0}) / LATCH_TIME<RealT>;
      f[XM] = -xm_dot + currentTimer(xm, pm, bb, ImovTup_, Imovdly_);
      f[XC] = -xc_dot + currentTimer(xc, pc, bb, IcapTup_, Icapdly_);
      f[XI] = -xi_dot + Math::antiwindup(xi, fi, ZERO<RealT>, ONE<RealT>);
      f[S]  = -s_dot + Math::latch(s, close, Math::sigmoid(xi - ONE<RealT>)) / LATCH_TIME<RealT>;

      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Scmov<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        h)
    {
      const Admittance ya  = admittance(y[XV], y[S]);
      const ScalarT    dvr = w[VR1] - w[VR2];
      const ScalarT    dvi = w[VI1] - w[VI2];
      const ScalarT    ir  = ya.g * dvr - ya.b * dvi;
      const ScalarT    ii  = ya.b * dvr + ya.g * dvi;

      h[IR1] = -ir;
      h[II1] = -ii;
      h[IR2] = ir;
      h[II2] = ii;

      return 0;
    }

    //
    //  Private methods
    //

    /// Rated capacitor current on system base
    template <typename scalar_type, typename index_type>
    typename Scmov<scalar_type, index_type>::RealT Scmov<scalar_type, index_type>::ratedCurrent() const
    {
      return std::numbers::sqrt3_v<RealT> * kv_ * Icrated_ * static_cast<RealT>(1.0e3) / va_system_base_;
    }

    /// Admittances at the present state
    template <typename scalar_type, typename index_type>
    typename Scmov<scalar_type, index_type>::Admittance Scmov<scalar_type, index_type>::presentAdmittance() const
    {
      const auto* y = y_.getData();

      return admittance(y[XV], y[S]);
    }

    /// Magnitude of the current in the part of the series element with admittance g + jb
    template <typename scalar_type, typename index_type>
    scalar_type Scmov<scalar_type, index_type>::branchCurrent(ScalarT g, ScalarT b) const
    {
      const auto*      h  = h_.getData();
      const Admittance ya = presentAdmittance();
      const ScalarT    is = h[IR2] * h[IR2] + h[II2] * h[II2];

      return std::sqrt(is * (g * g + b * b) / (ya.g * ya.g + ya.b * ya.b));
    }

    /// Series resistance of the present mode
    template <typename scalar_type, typename index_type>
    scalar_type Scmov<scalar_type, index_type>::seriesResistance() const
    {
      const Admittance ya = presentAdmittance();

      return ya.g / (ya.g * ya.g + ya.b * ya.b);
    }

    /// Series reactance of the present mode
    template <typename scalar_type, typename index_type>
    scalar_type Scmov<scalar_type, index_type>::seriesReactance() const
    {
      const Admittance ya = presentAdmittance();

      return -ya.b / (ya.g * ya.g + ya.b * ya.b);
    }

    /// Capacitor with the linearized varistor, in parallel with the bypass
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline typename Scmov<scalar_type, index_type>::Admittance Scmov<scalar_type, index_type>::admittance(ScalarT xv, ScalarT s) const
    {
      const ScalarT i  = Math::clamp(xv, CURRENT_MIN, CURRENT_MAX);
      const ScalarT kr = KR0 + KR1 * std::exp(-AR1 * i)
                         - KR2 * std::exp(-AR2 * i) - KR3 * std::exp(-AR3 * i);
      const ScalarT kx    = KX0 - KX1 * i + KX2 * std::exp(-AX2 * i);
      const ScalarT pv    = Math::sigmoid(xv / Ithresh_ - ONE<RealT>);
      const ScalarT re    = R_ - pv * (R_ + X_ * kr);
      const ScalarT xe    = X_ - pv * (X_ - X_ * kx);
      const ScalarT inv_e = ONE<RealT> / (re * re + xe * xe);
      const ScalarT ge    = re * inv_e;
      const ScalarT be    = -xe * inv_e;
      const ScalarT in    = ONE<RealT> - s;
      const ScalarT rb    = s * R_BYPASS - in * X_;
      const ScalarT xb    = s * X_BYPASS;
      const ScalarT inv_b = s * (ONE<RealT> / (rb * rb + xb * xb));

      return {in * ge + rb * inv_b, in * be - xb * inv_b, in * (ge - Gc_), in * (be - Bc_)};
    }

    /// Rate of a timer with a pickup time, 0 to 1, and a bypass delay, 1 to 2
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Scmov<scalar_type, index_type>::currentTimer(ScalarT x, ScalarT p, ScalarT bypassed, RealT pickup, RealT delay) const
    {
      const ScalarT z     = Math::sigmoid(x - ONE<RealT>);
      const ScalarT reset = x / TIMER_RESET_TIME<RealT>;
      const ScalarT rate  = (ONE<RealT> - z) * (p / pickup - (ONE<RealT> - p) * reset) + z / delay;
      const ScalarT f     = (ONE<RealT> - bypassed) * rate - bypassed * reset;

      return Math::antiwindup(x, f, ZERO<RealT>, TWO<RealT>);
    }

    /// Squared voltage across the series element
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Scmov<scalar_type, index_type>::voltageSquared(const ScalarT* w) const
    {
      const ScalarT dvr = w[VR1] - w[VR2];
      const ScalarT dvi = w[VI1] - w[VI2];

      return dvr * dvr + dvi * dvi;
    }

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. The operating point supplies the required values.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Scmov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Scmov");
      const Model::ParameterReader    reader(data, "Scmov");

      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      if (in_service_)
      {
        ir1_ = initial_values.requireReal(InitialValue::ir1);
        ii1_ = initial_values.requireReal(InitialValue::ii1);
        ir2_ = initial_values.requireReal(InitialValue::ir2);
        ii2_ = initial_values.requireReal(InitialValue::ii2);
      }
      energy_ = initial_values.readReal(InitialValue::energy).value_or(energy_);
      bypass_ = initial_values.readReal(InitialValue::bypass).value_or(bypass_);

      R_       = reader.readReal(Params::R).value_or(R_);
      X_       = reader.readReal(Params::X).value_or(X_);
      kv_      = reader.readReal(Params::kv).value_or(kv_);
      Icrated_ = reader.readReal(Params::Icrated).value_or(Icrated_);
      Icappro_ = reader.readReal(Params::Icappro).value_or(Icappro_);
      Ithresh_ = reader.readReal(Params::Ithresh).value_or(Ithresh_);
      Daccel_  = reader.readReal(Params::Daccel).value_or(Daccel_);
      Enerlim_ = reader.readNonNegative(Params::Enerlim).value_or(Enerlim_);
      Enerdly_ = reader.readNonNegative(Params::Enerdly).value_or(Enerdly_);
      Imovlim_ = reader.readNonNegative(Params::Imovlim).value_or(Imovlim_);
      Imovdly_ = reader.readNonNegative(Params::Imovdly).value_or(Imovdly_);
      Icaplim_ = reader.readNonNegative(Params::Icaplim).value_or(Icaplim_);
      Icapdly_ = reader.readNonNegative(Params::Icapdly).value_or(Icapdly_);
      Operdly_ = reader.readNonNegative(Params::Operdly).value_or(Operdly_);
      Iinsert_ = reader.readReal(Params::Iinsert).value_or(Iinsert_);
      Tinsert_ = reader.readNonNegative(Params::Tinsert).value_or(Tinsert_);
      ImovTup_ = reader.readNonNegative(Params::ImovTup).value_or(ImovTup_);
      IcapTup_ = reader.readNonNegative(Params::IcapTup).value_or(IcapTup_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Scmov<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir1, [this]
                    { return h_.getData()[IR1]; });
      monitor_->set(Variable::ii1, [this]
                    { return h_.getData()[II1]; });
      monitor_->set(Variable::ir2, [this]
                    { return h_.getData()[IR2]; });
      monitor_->set(Variable::ii2, [this]
                    { return h_.getData()[II2]; });
      monitor_->set(Variable::itot, [this]
                    { return branchCurrent(presentAdmittance().g, presentAdmittance().b); });
      monitor_->set(Variable::icap, [this]
                    { return (ONE<RealT> - y_.getData()[S]) * branchCurrent(ScalarT{Gc_}, ScalarT{Bc_}); });
      monitor_->set(Variable::imov, [this]
                    { return branchCurrent(presentAdmittance().gm, presentAdmittance().bm); });
      monitor_->set(Variable::energy, [this]
                    { return y_.getData()[E]; });
      monitor_->set(Variable::r, [this]
                    { return seriesResistance(); });
      monitor_->set(Variable::x, [this]
                    { return seriesReactance(); });
      monitor_->set(Variable::bypass, [this]
                    { return y_.getData()[S]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Scmov<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<SCMOV_MANIFEST>({&Enerdly_, &Imovdly_, &Icapdly_, &Tinsert_, &ImovTup_, &IcapTup_});

      Ithresh_      = std::max(Ithresh_, CURRENT_MIN);
      s_energy_     = static_cast<RealT>(Enerlim_ > ZERO<RealT>);
      s_imov_       = static_cast<RealT>(Imovlim_ > ZERO<RealT>);
      s_icap_       = static_cast<RealT>(Icaplim_ > ZERO<RealT>);
      energy_limit_ = Enerlim_ + ONE<RealT> - s_energy_;
      gain_i_       = Icappro_ / Iinsert_;
      Gc_           = R_ / (R_ * R_ + X_ * X_);
      Bc_           = -X_ / (R_ * R_ + X_ * X_);
    }
  } // namespace PhasorDynamics
} // namespace GridKit
