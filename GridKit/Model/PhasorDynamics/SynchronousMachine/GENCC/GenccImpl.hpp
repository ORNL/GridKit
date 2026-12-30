/**
 * @file GenccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENCC machine model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENCC/Gencc.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENCC/GenccData.hpp>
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
     * @brief Construct a GENCC machine from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Gencc<scalar_type, index_type>::Gencc(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<GenccInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<GenccExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<GenccCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Gencc<scalar_type, index_type>::~Gencc() = default;

    /**
     * @brief Allocate the model vectors and link the output signals
     */
    template <typename scalar_type, typename index_type>
    int Gencc<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();
      auto* y         = y_.getData();
      auto* y_indices = y_indices_.getData();
      auto* h         = h_.getData();
      auto* h_indices = h_indices_.getData();

      if (auto port = ports_.out.template get<GenccSignalOutputs::speed>())
      {
        port.link(&y[OMEGA], &y_indices[OMEGA]);
      }
      if (auto port = ports_.out.template get<GenccSignalOutputs::ifd>())
      {
        port.link(&h[IFD], &h_indices[IFD]);
      }
      if (auto port = ports_.out.template get<GenccSignalOutputs::pelec>())
      {
        port.link(&h[PELEC], &h_indices[PELEC]);
      }
      if (auto port = ports_.out.template get<GenccSignalOutputs::ir>())
      {
        port.link(&h[IR], &h_indices[IR]);
      }
      if (auto port = ports_.out.template get<GenccSignalOutputs::ii>())
      {
        port.link(&h[II], &h_indices[II]);
      }
      return 0;
    }

    /**
     * @brief Validate the GENCC configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Gencc<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Gencc");

      bus_ports_.verify(checks, this->parent_);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(ZERO<RealT> <= Xl_ && Xl_ <= Xdpp_ && Xl_ <= Xqpp_, "Xl must be non-negative and at most Xdpp and Xqpp");
      checks.check(ZERO<RealT> < Xdpp_ && Xdpp_ < Xdp_ && Xdp_ <= Xd_, "Xdpp, Xdp, and Xd must satisfy 0 < Xdpp < Xdp <= Xd");
      checks.check(ZERO<RealT> < Xqpp_ && Xqpp_ < Xqp_ && Xqp_ <= Xq_, "Xqpp, Xqp, and Xq must satisfy 0 < Xqpp < Xqp <= Xq");
      checks.check((S10_ == ZERO<RealT> && S12_ == ZERO<RealT>) || S10_ < S12_, "S10 must be less than S12 when saturation is enabled");

      this->verifySignalInputs(ports_, checks);

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Gencc<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Gencc: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto* y = y_.getData();
      auto* w = w_.getData();
      auto* h = h_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();

      w[PMECH] = ScalarT{pmech_};
      w[EFD]   = ScalarT{efd_};
      w_.setDataUpdated();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ir{this->toComponentBase(ir_)};
      const ScalarT ii{this->toComponentBase(ii_)};
      const ScalarT vagr  = vr + Ra_ * ir - Xl_ * ii;
      const ScalarT vagi  = vi + Ra_ * ii + Xl_ * ir;
      const ScalarT psiag = std::sqrt(vagr * vagr + vagi * vagi);
      const ScalarT ksat  = SB_ * Math::qramp(psiag - SA_);
      const ScalarT satd  = ONE<RealT> + ksat;
      const ScalarT satq  = ONE<RealT> + Xq_ / Xd_ * ksat;
      const ScalarT xq    = (Xq_ - Xl_) / satq;
      const ScalarT delta = std::atan2(vagi + xq * ir, vagr - xq * ii);
      const ScalarT sind  = std::sin(delta);
      const ScalarT cosd  = std::cos(delta);
      const ScalarT id    = ir * sind - ii * cosd;
      const ScalarT iq    = ir * cosd + ii * sind;
      const ScalarT vq    = vr * cosd + vi * sind;
      const ScalarT xds   = Xl_ + (Xdpp_ - Xl_) / satd;
      const ScalarT eqpp  = vq + Ra_ * iq + xds * id;

      y[DELTA] = delta;
      y[OMEGA] = speed_;
      y[EQP]   = eqpp + (Xdp_ - Xdpp_) * id / satd;
      y[EQPP]  = eqpp;
      y[EDP]   = (Xq_ - Xqp_) * iq / satq;
      y[EDPP]  = (Xq_ - Xqpp_) * iq / satq;
      y[KSAT]  = ksat;
      y_.setDataUpdated();
      yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

      h[IR]    = ScalarT{ir_};
      h[II]    = ScalarT{ii_};
      h[IFD]   = ScalarT{ifd_};
      h[PELEC] = ScalarT{pelec_};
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
    int Gencc<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[DELTA] = in_service_;
      tag_[OMEGA] = in_service_;
      tag_[EQP]   = in_service_;
      tag_[EQPP]  = in_service_;
      tag_[EDP]   = in_service_;
      tag_[EDPP]  = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Gencc<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
      auto*       w_indices = w_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      this->setPublishedCurrentIndices(bus, IR, ports_.out[GenccSignalOutputs::ir], ports_.out[GenccSignalOutputs::ii]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Gencc<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Gencc<scalar_type, index_type>::scatter()
    {
      const auto* h   = h_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      if (bus.canScatter())
      {
        bus->Ir() += h[IR];
        bus->Ii() += h[II];
      }
    }

    template <typename scalar_type, typename index_type>
    int Gencc<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Gencc<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gencc<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      const ScalarT omega = y[OMEGA];
      const ScalarT eqp   = y[EQP];
      const ScalarT eqpp  = y[EQPP];
      const ScalarT edp   = y[EDP];
      const ScalarT edpp  = y[EDPP];
      const ScalarT ksat  = y[KSAT];

      const ScalarT delta_dot = yp[DELTA];
      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT eqp_dot   = yp[EQP];
      const ScalarT eqpp_dot  = yp[EQPP];
      const ScalarT edp_dot   = yp[EDP];
      const ScalarT edpp_dot  = yp[EDPP];

      const ScalarT pmech = this->toComponentBase(w[PMECH]);
      const ScalarT efd   = w[EFD];
      const Stator  st    = stator(y, w);
      const ScalarT vqag  = st.vq + Ra_ * st.iq + Xl_ * st.id;
      const ScalarT vdag  = st.vd + Ra_ * st.id - Xl_ * st.iq;
      const ScalarT psiag = std::sqrt(vqag * vqag + vdag * vdag + std::numeric_limits<RealT>::min());
      const ScalarT te    = (eqpp - st.xd * st.id) * st.iq + (edpp + st.xq * st.iq) * st.id;

      f[DELTA] = -delta_dot + TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * omega;
      f[OMEGA] = -omega_dot + ((pmech - D_ * omega) / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
      f[EQP]   = -eqp_dot + (efd - fieldCurrent(eqp, eqpp, st.satd)) / Tdop_;
      f[EQPP]  = -eqpp_dot + (st.satd * (eqp - eqpp) - (Xdp_ - Xdpp_) * st.id) / Tdopp_;
      f[EDP]   = -edp_dot + st.satq * (Xq1_ * edpp - (ONE<RealT> + Xq1_) * edp) / Tqop_;
      f[EDPP]  = -edpp_dot + (st.satq * (edp - edpp) + (Xqp_ - Xqpp_) * st.iq) / Tqopp_;
      f[KSAT]  = -ksat + SB_ * Math::qramp(psiag - SA_);

      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gencc<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        h)
    {
      const Stator  st = stator(y, w);
      const ScalarT ir = this->toSystemBase(st.id * st.sind + st.iq * st.cosd);
      const ScalarT ii = this->toSystemBase(st.iq * st.sind - st.id * st.cosd);

      h[IR]    = ir;
      h[II]    = ii;
      h[IFD]   = fieldCurrent(y[EQP], y[EQPP], st.satd);
      h[PELEC] = w[VR] * ir + w[VI] * ii;

      return 0;
    }

    //
    //  Private methods
    //

    /// Terminal voltages, saturation, saturated reactances and terminal currents
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline typename Gencc<scalar_type, index_type>::Stator Gencc<scalar_type, index_type>::stator(const ScalarT* y, const ScalarT* w) const
    {
      const ScalarT sind = std::sin(y[DELTA]);
      const ScalarT cosd = std::cos(y[DELTA]);
      const ScalarT vd   = w[VR] * sind - w[VI] * cosd;
      const ScalarT vq   = w[VR] * cosd + w[VI] * sind;
      const ScalarT dvd  = (ONE<RealT> + y[OMEGA]) * y[EDPP] - vd;
      const ScalarT dvq  = (ONE<RealT> + y[OMEGA]) * y[EQPP] - vq;
      const ScalarT satd = ONE<RealT> + y[KSAT];
      const ScalarT satq = ONE<RealT> + Xq_ / Xd_ * y[KSAT];
      const ScalarT xd   = Xl_ + (Xdpp_ - Xl_) / satd;
      const ScalarT xq   = Xl_ + (Xqpp_ - Xl_) / satq;
      const ScalarT det  = Ra_ * Ra_ + xd * xq;
      const ScalarT id   = (Ra_ * dvd + xq * dvq) / det;
      const ScalarT iq   = (Ra_ * dvq - xd * dvd) / det;

      return {sind, cosd, vd, vq, satd, satq, xd, xq, id, iq};
    }

    /// Field current, equal to the field voltage at rest
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Gencc<scalar_type, index_type>::fieldCurrent(ScalarT eqp, ScalarT eqpp, ScalarT satd) const
    {
      return satd * ((ONE<RealT> + Xd1_) * eqp - Xd1_ * eqpp);
    }

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. The operating point supplies the required values.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Gencc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Gencc");
      const Model::ParameterReader    reader(data, "Gencc");

      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      if (in_service_)
      {
        ir_ = initial_values.requireReal(InitialValue::ir);
        ii_ = initial_values.requireReal(InitialValue::ii);
      }
      speed_ = initial_values.requireReal(InitialValue::speed);
      ifd_   = initial_values.requireReal(InitialValue::ifd);
      pelec_ = initial_values.requireReal(InitialValue::pelec);
      pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
      efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);

      H_     = reader.readNonNegative(Params::H).value_or(H_);
      D_     = reader.readReal(Params::D).value_or(D_);
      Ra_    = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Tdop_  = reader.readNonNegative(Params::Tdop).value_or(Tdop_);
      Tdopp_ = reader.readNonNegative(Params::Tdopp).value_or(Tdopp_);
      Tqop_  = reader.readNonNegative(Params::Tqop).value_or(Tqop_);
      Tqopp_ = reader.readNonNegative(Params::Tqopp).value_or(Tqopp_);
      Xd_    = reader.readReal(Params::Xd).value_or(Xd_);
      Xdp_   = reader.readReal(Params::Xdp).value_or(Xdp_);
      Xdpp_  = reader.readReal(Params::Xdpp).value_or(Xdpp_);
      Xq_    = reader.readReal(Params::Xq).value_or(Xq_);
      Xqp_   = reader.readReal(Params::Xqp).value_or(Xqp_);
      Xqpp_  = reader.readReal(Params::Xqpp).value_or(Xqpp_);
      Xl_    = reader.readReal(Params::Xl).value_or(Xl_);
      S10_   = reader.readNonNegative(Params::S10).value_or(S10_);
      S12_   = reader.readNonNegative(Params::S12).value_or(S12_);
      mva_   = reader.readReal(Params::mva).value_or(mva_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Gencc<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return h_.getData()[IR]; });
      monitor_->set(Variable::ii, [this]
                    { return h_.getData()[II]; });
      monitor_->set(Variable::p, [this]
                    { return h_.getData()[PELEC]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * h_.getData()[IR] - w_.getData()[VR] * h_.getData()[II]; });
      monitor_->set(Variable::delta, [this]
                    { return y_.getData()[DELTA]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[OMEGA]; });
      monitor_->set(Variable::ifd, [this]
                    { return h_.getData()[IFD]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Gencc<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<GENCC_MANIFEST>({&Tdop_, &Tdopp_, &Tqop_, &Tqopp_});

      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

      Xd1_ = (Xd_ - Xdp_) / (Xdp_ - Xdpp_);
      Xq1_ = (Xq_ - Xqp_) / (Xqp_ - Xqpp_);
      if (S12_ > S10_)
      {
        const RealT flux2 = static_cast<RealT>(1.2);
        const RealT ratio = std::sqrt(S10_ / S12_);
        SA_               = (flux2 * ratio - ONE<RealT>) / (ratio - ONE<RealT>);
        SB_               = S12_ / ((flux2 - SA_) * (flux2 - SA_));
      }
    }
  } // namespace PhasorDynamics
} // namespace GridKit
