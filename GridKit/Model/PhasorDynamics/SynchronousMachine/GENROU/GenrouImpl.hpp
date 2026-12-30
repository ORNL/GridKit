#pragma once

#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Constructor for a GENROU generator model with saturation
     */
    template <typename scalar_type, typename index_type>
    Genrou<scalar_type, index_type>::Genrou(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<GenrouInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<GenrouExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<GenrouCouplingTerms>());

      initializeParameters(data);
      setDerivedParams();
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Genrou<scalar_type, index_type>::~Genrou()
    {
    }

    /// Read model parameters and initial values from the data structure
    template <typename scalar_type, typename index_type>
    void Genrou<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;
      using Buses        = typename ModelDataT::Buses;

      const Model::ParameterReader    parameters(data, "Genrou");
      const Model::InitialValueReader initial_values(data, "Genrou");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      pmech_      = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
      efd_        = initial_values.readReal(InitialValue::efd).value_or(efd_);
      speed_      = initial_values.readReal(InitialValue::speed).value_or(speed_);

      ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
      H_        = parameters.readReal(Parameter::H).value_or(H_);
      D_        = parameters.readReal(Parameter::D).value_or(D_);
      Ra_       = parameters.readReal(Parameter::Ra).value_or(Ra_);
      Tdop_     = parameters.readReal(Parameter::Tdop).value_or(Tdop_);
      Tdopp_    = parameters.readReal(Parameter::Tdopp).value_or(Tdopp_);
      Tqopp_    = parameters.readReal(Parameter::Tqopp).value_or(Tqopp_);
      Tqop_     = parameters.readReal(Parameter::Tqop).value_or(Tqop_);
      Xd_       = parameters.readReal(Parameter::Xd).value_or(Xd_);
      Xdp_      = parameters.readReal(Parameter::Xdp).value_or(Xdp_);
      Xdpp_     = parameters.readReal(Parameter::Xdpp).value_or(Xdpp_);
      Xq_       = parameters.readReal(Parameter::Xq).value_or(Xq_);
      Xqp_      = parameters.readReal(Parameter::Xqp).value_or(Xqp_);
      Xqpp_     = parameters.readReal(Parameter::Xqpp).value_or(Xqpp_);
      Xl_       = parameters.readReal(Parameter::Xl).value_or(Xl_);
      S10_      = parameters.readReal(Parameter::S10).value_or(S10_);
      S12_      = parameters.readReal(Parameter::S12).value_or(S12_);
      mva_base_ = parameters.readReal(Parameter::mva).value_or(mva_base_);

      if (data.buses.contains(Buses::bus))
      {
        bus_id_ = data.buses.at(Buses::bus);
      }
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Genrou<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Genrou<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(
          Variable::ir,
          [this]
          {
            const auto* h = h_.getData();
            return h[IR];
          });
      monitor_->set(
          Variable::ii,
          [this]
          {
            const auto* h = h_.getData();
            return h[II];
          });
      monitor_->set(
          Variable::p,
          [this]
          {
            const auto* h   = h_.getData();
            const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
            const auto& vr  = bus->Vr();
            const auto& vi  = bus->Vi();
            return vr * h[IR] + vi * h[II];
          });
      monitor_->set(
          Variable::q,
          [this]
          {
            const auto* h   = h_.getData();
            const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
            const auto& vr  = bus->Vr();
            const auto& vi  = bus->Vi();
            return vi * h[IR] - vr * h[II];
          });
      monitor_->set(
          Variable::delta,
          [this]
          {
            const auto* y = y_.getData();
            return y[DELTA];
          });
      monitor_->set(
          Variable::omega,
          [this]
          {
            const auto* y = y_.getData();
            return y[OMEGA];
          });
      monitor_->set(
          Variable::speed,
          [this]
          {
            const auto* y = y_.getData();
            return 1.0 + y[OMEGA];
          });
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /*!
     * @brief allocate method computes sparsity pattern of the Jacobian.
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();

      auto* y         = y_.getData();
      auto* y_indices = y_indices_.getData();

      if (auto port = ports_.out.template get<GenrouSignalOutputs::speed>())
      {
        port.link(&y[OMEGA], &y_indices[OMEGA]);
      }

      auto* h         = h_.getData();
      auto* h_indices = h_indices_.getData();

      if (auto port = ports_.out.template get<GenrouSignalOutputs::ifd>())
      {
        port.link(&h[IFD], &h_indices[IFD]);
      }
      if (auto port = ports_.out.template get<GenrouSignalOutputs::pelec>())
      {
        port.link(&h[PE], &h_indices[PE]);
      }
      if (auto port = ports_.out.template get<GenrouSignalOutputs::ir>())
      {
        port.link(&h[IR], &h_indices[IR]);
      }
      if (auto port = ports_.out.template get<GenrouSignalOutputs::ii>())
      {
        port.link(&h[II], &h_indices[II]);
      }

      return 0;
    }

    /**
     * @brief verify method checks that attached signals are also linked
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Genrou<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Genrou");

      bus_ports_.verify(checks, this->parent_);

      auto pmech_port = ports_.in.template get<GenrouSignalInputs::pmech>();
      if (pmech_port.connected() && !pmech_port.linked())
      {
        checks.fail("pmech signal attached with no linked governor");
      }

      auto efd_port = ports_.in.template get<GenrouSignalInputs::efd>();
      if (efd_port.connected() && !efd_port.linked())
      {
        checks.fail("efd signal attached with no linked exciter");
      }

      return checks;
    }

    /// Initialize from this device's operating point and bus voltages.
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      // Network Frame Terminal Values
      ScalarT vr = bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      ScalarT vi = bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      ScalarT ir = this->toComponentBase(static_cast<ScalarT>(ir_));
      ScalarT ii = this->toComponentBase(static_cast<ScalarT>(ii_));

      // The subtransient-flux magnitude is invariant under the rotor-frame
      // rotation, so saturation is available directly from network quantities.
      const ScalarT Vint_r = vr + Ra_ * ir - Xqpp_ * ii;
      const ScalarT Vint_i = vi + Ra_ * ii + Xqpp_ * ir;
      ScalarT       psipp  = std::sqrt(Vint_r * Vint_r + Vint_i * Vint_i);
      ScalarT       ksat   = SB_ * Math::qramp(psipp - SA_);

      const ScalarT ksat_prime = ONE<RealT> + Xqd_ * ksat;
      const ScalarT xsat_delta = ksat_prime * Xdpp_ + Xq_ - Xqpp_;

      ScalarT delta = std::atan2((vi + Ra_ * ii) * ksat_prime + xsat_delta * ir,
                                 (vr + Ra_ * ir) * ksat_prime - xsat_delta * ii);
      ScalarT id    = ir * std::sin(delta) - ii * std::cos(delta);
      ScalarT iq    = ir * std::cos(delta) + ii * std::sin(delta);
      ScalarT vq    = vr * std::cos(delta) + vi * std::sin(delta) + id * Xqpp_ + iq * Ra_;
      ScalarT Edp   = (Xq1_ - Xqd_ * (Xqp_ - Xqpp_) * ksat) * iq / ksat_prime;
      ScalarT psiqp = Edp + Xq2_ * iq;
      ScalarT psidp = vq - (Xdpp_ - Xl_) * id;
      ScalarT Eqp   = psidp + (Xdp_ - Xl_) * id;

      const ScalarT omega{speed_};
      auto*         y  = y_.getData();
      auto*         h  = h_.getData();
      auto*         yp = yp_.getData();

      y[DELTA]       = delta;
      y[OMEGA]       = omega;
      y[EPQ]         = Eqp;
      y[PSIPD]       = psidp;
      y[PSIPQ]       = psiqp;
      y[EPD]         = Edp;
      ScalarT psiqpp = -psiqp * Xq4_ - Edp * Xq5_;
      ScalarT psidpp = psidp * Xd4_ + Eqp * Xd5_;
      y[PSIPPQ]      = psiqpp;
      y[PSIPPD]      = psidpp;
      y[PSIPP] = psipp = std::sqrt(psiqpp * psiqpp + psidpp * psidpp);
      y[KSAT] = ksat = SB_ * Math::qramp(psipp - SA_);
      ScalarT vd     = -psiqpp * (ONE<RealT> + omega);
      vq             = psidpp * (ONE<RealT> + omega);
      y[VD]          = vd;
      y[VQ]          = vq;
      y[TE]          = (psidpp - id * Xdpp_) * iq - (psiqpp - iq * Xdpp_) * id;
      y[ID]          = id;
      y[IQ]          = iq;
      h[IR]          = ir_;
      h[II]          = ii_;
      h[IFD]         = fieldCurrent(Eqp, psidp, psidpp * ksat, id);
      h[PE]          = vr * ir_ + vi * ii_;

      for (IdxT i = 0; i < size_; ++i)
      {
        yp[static_cast<size_t>(i)] = 0.0;
      }

      auto* w = w_.getData();
      w[PM]   = pmech_;
      w[EFD]  = efd_;
      w_.setDataUpdated();
      y_.setDataUpdated();
      h_.setDataUpdated();
      yp_.setDataUpdated();

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }

      return 0;
    }

    /**
     * \brief Identify differential variables.
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT i = 0; i < size_; ++i)
      {
        tag_[static_cast<size_t>(i)] = in_service_ && i < 6;
      }
      return 0;
    }

    /**
     * @brief Compute the absolute tolerance for each variable in the model
     *
     * @param rel_tol The relative tolerance which can be used to pick the
     *        absolute tolerance.
     * @tparam scalar_type Scalar data type
     * @tparam index_type Index data type
     * @return int 0 if successful, non-zero otherwise.
     *
     * This represents a "noise" level close to zero for which pure relative
     * error cannot be used.
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Internal residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Genrou<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      /* Read variables */
      ScalarT delta  = y[DELTA];
      ScalarT omega  = y[OMEGA];
      ScalarT Eqp    = y[EPQ];
      ScalarT psidp  = y[PSIPD];
      ScalarT psiqp  = y[PSIPQ];
      ScalarT Edp    = y[EPD];
      ScalarT psiqpp = y[PSIPPQ];
      ScalarT psidpp = y[PSIPPD];
      ScalarT psipp  = y[PSIPP];
      ScalarT ksat   = y[KSAT];
      ScalarT vd     = y[VD];
      ScalarT vq     = y[VQ];
      ScalarT telec  = y[TE];
      ScalarT id     = y[ID];
      ScalarT iq     = y[IQ];

      /* Read derivatives */
      ScalarT delta_dot = yp[DELTA];
      ScalarT omega_dot = yp[OMEGA];
      ScalarT Eqp_dot   = yp[EPQ];
      ScalarT psidp_dot = yp[PSIPD];
      ScalarT psiqp_dot = yp[PSIPQ];
      ScalarT Edp_dot   = yp[EPD];

      // External inputs
      ScalarT vr    = w[VR];
      ScalarT vi    = w[VI];
      ScalarT pmech = this->toComponentBase(w[PM]);
      ScalarT efd   = w[EFD];

      static constexpr auto pi = std::numbers::pi_v<RealT>;

      /* 6 Genrou differential equations */
      f[DELTA] = delta_dot - omega * (TWO<RealT> * pi * freq_system_base_);
      f[OMEGA] = omega_dot - (ONE<RealT> / (TWO<RealT> * H_)) * ((pmech - D_ * omega) / (ONE<RealT> + omega) - telec);
      f[EPQ]   = Eqp_dot - (ONE<RealT> / Tdop_) * (efd - fieldCurrent(Eqp, psidp, psidpp * ksat, id));
      f[PSIPD] = psidp_dot - (ONE<RealT> / Tdopp_) * (Eqp - psidp - Xd2_ * id);
      f[PSIPQ] = psiqp_dot - (ONE<RealT> / Tqopp_) * (Edp - psiqp + Xq2_ * iq);
      f[EPD]   = Edp_dot - (ONE<RealT> / Tqop_) * (-Edp + Xqd_ * psiqpp * ksat + Xq1_ * (iq - Xq3_ * (Edp + iq * Xq2_ - psiqp)));

      /* 9 Genrou algebraic equations */
      f[PSIPPQ] = psiqpp - (-psiqp * Xq4_ - Edp * Xq5_);
      f[PSIPPD] = psidpp - (psidp * Xd4_ + Eqp * Xd5_);
      f[PSIPP]  = psipp - std::sqrt((psidpp * psidpp) + (psiqpp * psiqpp));
      f[KSAT]   = ksat - SB_ * Math::qramp(psipp - SA_);
      f[VD]     = vd + psiqpp * (ONE<RealT> + omega);
      f[VQ]     = vq - psidpp * (ONE<RealT> + omega);
      f[TE]     = telec - ((psidpp - id * Xdpp_) * iq - (psiqpp - iq * Xdpp_) * id);

      const ScalarT dv_d = vd - (vr * std::sin(delta) - vi * std::cos(delta));
      const ScalarT dv_q = vq - (vr * std::cos(delta) + vi * std::sin(delta));
      f[ID]              = id - (G_ * dv_d - B_ * dv_q);
      f[IQ]              = iq - (B_ * dv_d + G_ * dv_q);

      return 0;
    }

    /**
     * @brief Field current from the direct axis flux linkages
     *
     * @param[in] Eqp Quadrature axis transient voltage.
     * @param[in] psidp Direct axis transient flux.
     * @param[in] saturation Saturation part of the field current.
     * @param[in] id Direct axis terminal current.
     * @return Field current, equal to the field voltage at rest.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline scalar_type Genrou<scalar_type, index_type>::fieldCurrent(
        ScalarT Eqp, ScalarT psidp, ScalarT saturation, ScalarT id) const
    {
      return Eqp + Xd1_ * (id + Xd3_ * (Eqp - psidp - Xd2_ * id)) + saturation;
    }

    /**
     * @brief Coupling residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Genrou<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        h)
    {
      const ScalarT delta = y[DELTA];
      const ScalarT vr    = w[VR];
      const ScalarT vi    = w[VI];
      const ScalarT vd    = y[VD];
      const ScalarT vq    = y[VQ];

      const ScalarT dv_r = vd * std::sin(delta) + vq * std::cos(delta) - vr;
      const ScalarT dv_i = -vd * std::cos(delta) + vq * std::sin(delta) - vi;

      const ScalarT ir = this->toSystemBase(G_ * dv_r - B_ * dv_i);
      const ScalarT ii = this->toSystemBase(B_ * dv_r + G_ * dv_i);

      h[IR]  = ir;
      h[II]  = ii;
      h[IFD] = fieldCurrent(y[EPQ], y[PSIPD], y[PSIPPD] * y[KSAT], y[ID]);
      h[PE]  = vr * ir + vi * ii;

      return 0;
    }

    /**
     * \brief Map external variables and coupling terms to system indices
     *
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::setIndices()
    {
      w_indices_.setToConst(INVALID_INDEX<IdxT>);

      auto* w_indices = w_indices_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      this->setPublishedCurrentIndices(bus, IR, ports_.out[GenrouSignalOutputs::ir], ports_.out[GenrouSignalOutputs::ii]);

      if (auto pmech_port = ports_.in.template get<GenrouSignalInputs::pmech>())
      {
        w_indices[PM] = pmech_port.signalVariableIndex();
      }

      if (auto efd_port = ports_.in.template get<GenrouSignalInputs::efd>())
      {
        w_indices[EFD] = efd_port.signalVariableIndex();
      }

      w_indices_.setDataUpdated();
      h_indices_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Genrou<scalar_type, index_type>::gather()
    {
      auto* w = w_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      w[VR] = bus->Vr();
      w[VI] = bus->Vi();

      // Mechanical Power
      if (auto pmech_port = ports_.in.template get<GenrouSignalInputs::pmech>())
      {
        w[PM] = pmech_port.readSignal();
      }

      // Exciter Efield
      if (auto efd_port = ports_.in.template get<GenrouSignalInputs::efd>())
      {
        w[EFD] = efd_port.readSignal();
      }

      w_.setDataUpdated();
    }

    /**
     * \brief Residual evaluation and contribution to the connected bus
     *
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    void Genrou<scalar_type, index_type>::scatter()
    {
      const auto* h = h_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      if (bus.canScatter())
      {
        bus->Ir() += h[IR];
        bus->Ii() += h[II];
      }
    }

    template <typename scalar_type, typename index_type>
    void Genrou<scalar_type, index_type>::setDerivedParams()
    {
      SA_ = 0;
      SB_ = 0;
      if (S12_ != 0)
      {
        RealT s112 = std::sqrt(S10_ / S12_);

        SA_ = (1.2 * s112 + ONE<RealT>) / (s112 + ONE<RealT>);
        SB_ = (1.2 * s112 - ONE<RealT>) / (s112 - ONE<RealT>);
        if (SB_ < SA_)
          SA_ = SB_;
        SB_ = S12_ / ((SA_ - 1.2) * (SA_ - 1.2));
      }
      Xd1_ = Xd_ - Xdp_;
      Xd2_ = Xdp_ - Xl_;
      Xd3_ = (Xdp_ - Xdpp_) / (Xd2_ * Xd2_);
      Xd4_ = (Xdp_ - Xdpp_) / Xd2_;
      Xd5_ = (Xdpp_ - Xl_) / Xd2_;
      Xq1_ = Xq_ - Xqp_;
      Xq2_ = Xqp_ - Xl_;
      Xq3_ = (Xqp_ - Xqpp_) / (Xq2_ * Xq2_);
      Xq4_ = (Xqp_ - Xqpp_) / Xq2_;
      Xq5_ = (Xqpp_ - Xl_) / Xq2_;
      Xqd_ = (Xq_ - Xl_) / (Xd_ - Xl_);
      G_   = Ra_ / (Ra_ * Ra_ + Xqpp_ * Xqpp_);
      B_   = -Xqpp_ / (Ra_ * Ra_ + Xqpp_ * Xqpp_);
      this->setComponentBase(mva_base_ * static_cast<RealT>(1.0e6));
    }
  } // namespace PhasorDynamics
} // namespace GridKit
