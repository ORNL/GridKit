#pragma once

#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/GensalData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Constructor for a GENSAL generator model with saturation
     */
    template <typename scalar_type, typename index_type>
    Gensal<scalar_type, index_type>::Gensal(const ModelDataT& data)
      : ComponentT(std::type_identity<Gensal>{}),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Gensal<scalar_type, index_type>::~Gensal()
    {
    }

    /// Read model parameters and initial values from the data structure
    template <typename scalar_type, typename index_type>
    void Gensal<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::ParameterReader    parameters(data, "Gensal");
      const Model::InitialValueReader initial_values(data, "Gensal");

      ir_ = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_ = initial_values.readReal(InitialValue::ii).value_or(ii_);

      ScalarT* p = p_.getData();

      p[static_cast<size_t>(Parameter::H)]     = parameters.readReal(Parameter::H).value_or(3.0);
      p[static_cast<size_t>(Parameter::D)]     = parameters.readReal(Parameter::D).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Ra)]    = parameters.readReal(Parameter::Ra).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Tdop)]  = parameters.readReal(Parameter::Tdop).value_or(7.0);
      p[static_cast<size_t>(Parameter::Tdopp)] = parameters.readReal(Parameter::Tdopp).value_or(0.04);
      p[static_cast<size_t>(Parameter::Tqopp)] = parameters.readReal(Parameter::Tqopp).value_or(0.05);
      p[static_cast<size_t>(Parameter::Xd)]    = parameters.readReal(Parameter::Xd).value_or(2.1);
      p[static_cast<size_t>(Parameter::Xdp)]   = parameters.readReal(Parameter::Xdp).value_or(0.2);
      p[static_cast<size_t>(Parameter::Xdpp)]  = parameters.readReal(Parameter::Xdpp).value_or(0.18);
      p[static_cast<size_t>(Parameter::Xq)]    = parameters.readReal(Parameter::Xq).value_or(0.5);
      p[static_cast<size_t>(Parameter::Xl)]    = parameters.readReal(Parameter::Xl).value_or(0.15);
      p[static_cast<size_t>(Parameter::S10)]   = parameters.readReal(Parameter::S10).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::S12)]   = parameters.readReal(Parameter::S12).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::mva)]   = parameters.readReal(Parameter::mva).value_or(100.0);

      setDerivedParameters(p);
    }

    /**
     * @brief Compute the saturation curve, the reactance ratios and the stator admittance
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void Gensal<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
    {
      ScalarT* d = p + Utilities::enum_size<GensalParameters>();

      const ScalarT Ra   = p[static_cast<size_t>(GensalParameters::Ra)];
      const ScalarT Xd   = p[static_cast<size_t>(GensalParameters::Xd)];
      const ScalarT Xdp  = p[static_cast<size_t>(GensalParameters::Xdp)];
      const ScalarT Xdpp = p[static_cast<size_t>(GensalParameters::Xdpp)];
      const ScalarT Xq   = p[static_cast<size_t>(GensalParameters::Xq)];
      const ScalarT Xl   = p[static_cast<size_t>(GensalParameters::Xl)];
      const ScalarT S10  = p[static_cast<size_t>(GensalParameters::S10)];
      const ScalarT S12  = p[static_cast<size_t>(GensalParameters::S12)];

      ScalarT SA{ZERO<RealT>};
      ScalarT SB{ZERO<RealT>};
      if (S12 != ZERO<RealT>)
      {
        const ScalarT s112 = std::sqrt(S10 / S12);

        SA = (1.2 * s112 + ONE<RealT>) / (s112 + ONE<RealT>);
        SB = (1.2 * s112 - ONE<RealT>) / (s112 - ONE<RealT>);
        if (SB < SA)
        {
          SA = SB;
        }
        SB = S12 / ((SA - 1.2) * (SA - 1.2));
      }

      const ScalarT Xd2 = Xdp - Xl;

      d[static_cast<size_t>(GensalDerivedParameters::SA)]  = SA;
      d[static_cast<size_t>(GensalDerivedParameters::SB)]  = SB;
      d[static_cast<size_t>(GensalDerivedParameters::Xd1)] = Xd - Xdp;
      d[static_cast<size_t>(GensalDerivedParameters::Xd2)] = Xd2;
      d[static_cast<size_t>(GensalDerivedParameters::Xd3)] = (Xdp - Xdpp) / (Xd2 * Xd2);
      d[static_cast<size_t>(GensalDerivedParameters::Xd4)] = (Xdp - Xdpp) / Xd2;
      d[static_cast<size_t>(GensalDerivedParameters::Xd5)] = (Xdpp - Xl) / Xd2;
      d[static_cast<size_t>(GensalDerivedParameters::Xq2)] = Xq - Xdpp;
      d[static_cast<size_t>(GensalDerivedParameters::G)]   = Ra / (Ra * Ra + Xdpp * Xdpp);
      d[static_cast<size_t>(GensalDerivedParameters::B)]   = -Xdpp / (Ra * Ra + Xdpp * Xdpp);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Gensal<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Gensal<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;
      // Convert monitored terminal values to system base.
      monitor_->set(Variable::ir, [this]
                    { return this->toSystemBase(y_.getData()[12], mva()); });
      monitor_->set(Variable::ii, [this]
                    { return this->toSystemBase(y_.getData()[13], mva()); });
      monitor_->set(Variable::p, [this]
                    { return this->toSystemBase(Vr() * y_.getData()[12] + Vi() * y_.getData()[13], mva()); });
      monitor_->set(Variable::q, [this]
                    { return this->toSystemBase(Vi() * y_.getData()[12] - Vr() * y_.getData()[13], mva()); });
      monitor_->set(Variable::delta, [this]
                    { return y_.getData()[0]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[1]; });
      monitor_->set(Variable::speed, [this]
                    { return 1.0 + y_.getData()[1]; });
      monitor_->set(Variable::Eqp, [this]
                    { return y_.getData()[2]; });
      monitor_->set(Variable::psidp, [this]
                    { return y_.getData()[3]; });
      monitor_->set(Variable::psiqpp, [this]
                    { return y_.getData()[4]; });
      monitor_->set(Variable::psidpp, [this]
                    { return y_.getData()[5]; });
      monitor_->set(Variable::vd, [this]
                    { return y_.getData()[7]; });
      monitor_->set(Variable::vq, [this]
                    { return y_.getData()[8]; });
      monitor_->set(Variable::te, [this]
                    { return y_.getData()[9]; });
      monitor_->set(Variable::id, [this]
                    { return y_.getData()[10]; });
      monitor_->set(Variable::iq, [this]
                    { return y_.getData()[11]; });
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /*!
     * @brief allocate method computes sparsity pattern of the Jacobian.
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<size_t>(size_);

      tag_.resize(size);

      variable_indices_.resize(size);
      residual_indices_.resize(size);
      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      // Resize bus data
      wb_.resize(2);
      h_.resize(2);

      // Resize signal variable data
      ws_.resize(2);
      ws_indices_.resize(2);
      ws_indices_[0] = INVALID_INDEX<IdxT>;
      ws_indices_[1] = INVALID_INDEX<IdxT>;

      // Set output signals
      if (auto speed_port = ports_.out.template get<GensalSignalOutputs::speed>())
      {
        speed_port.link(&y_.getData()[1], &(this->getVariableIndex(1)));
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief verify method checks that attached signals are also linked
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Gensal<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Gensal");

      bus_ports_.verify(checks);

      auto pmech_port = ports_.in.template get<GensalSignalInputs::pmech>();
      if (pmech_port.connected() && !pmech_port.linked())
      {
        checks.fail("pmech signal attached with no linked governor");
      }

      auto efd_port = ports_.in.template get<GensalSignalInputs::efd>();
      if (efd_port.connected() && !efd_port.linked())
      {
        checks.fail("efd signal attached with no linked exciter");
      }

      return checks;
    }

    /**
     * Initialization of the generator model
     *
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::initialize()
    {
      const ScalarT* p = p_.getData();
      const ScalarT* d = p + Utilities::enum_size<GensalParameters>();

      const RealT Ra   = static_cast<RealT>(p[static_cast<size_t>(GensalParameters::Ra)]);
      const RealT Xdpp = static_cast<RealT>(p[static_cast<size_t>(GensalParameters::Xdpp)]);
      const RealT Xq   = static_cast<RealT>(p[static_cast<size_t>(GensalParameters::Xq)]);
      const RealT Xl   = static_cast<RealT>(p[static_cast<size_t>(GensalParameters::Xl)]);
      const RealT mva  = static_cast<RealT>(p[static_cast<size_t>(GensalParameters::mva)]);

      const RealT SA  = static_cast<RealT>(d[static_cast<size_t>(GensalDerivedParameters::SA)]);
      const RealT SB  = static_cast<RealT>(d[static_cast<size_t>(GensalDerivedParameters::SB)]);
      const RealT Xd1 = static_cast<RealT>(d[static_cast<size_t>(GensalDerivedParameters::Xd1)]);
      const RealT Xd2 = static_cast<RealT>(d[static_cast<size_t>(GensalDerivedParameters::Xd2)]);
      const RealT Xd3 = static_cast<RealT>(d[static_cast<size_t>(GensalDerivedParameters::Xd3)]);
      const RealT Xq2 = static_cast<RealT>(d[static_cast<size_t>(GensalDerivedParameters::Xq2)]);

      // Network frame terminal values
      ScalarT vr = Vr();
      ScalarT vi = Vi();
      ScalarT ir = this->toComponentBase(static_cast<ScalarT>(ir_), mva);
      ScalarT ii = this->toComponentBase(static_cast<ScalarT>(ii_), mva);

      ScalarT Er    = vr + Ra * ir - Xq * ii;
      ScalarT Ei    = vi + Ra * ii + Xq * ir;
      ScalarT delta = std::atan2(Ei, Er);
      ScalarT omega(0.0);

      ScalarT id     = ir * std::sin(delta) - ii * std::cos(delta);
      ScalarT iq     = ir * std::cos(delta) + ii * std::sin(delta);
      ScalarT psiqpp = -Xq2 * iq;
      ScalarT vd     = -psiqpp * (ONE<RealT> + omega);
      ScalarT vq     = vr * std::cos(delta) + vi * std::sin(delta) + id * Xdpp + iq * Ra;
      ScalarT psidpp = vq / (ONE<RealT> + omega);
      ScalarT psidp  = psidpp - (Xdpp - Xl) * id;
      ScalarT Eqp    = psidp + Xd2 * id;
      ScalarT ksat   = SB * Math::qramp(Eqp - SA);
      ScalarT Te     = (psidpp - id * Xdpp) * iq - (psiqpp - iq * Xdpp) * id;

      auto* y  = y_.getData();
      auto* yp = yp_.getData();

      y[0]  = delta;
      y[1]  = omega;
      y[2]  = Eqp;
      y[3]  = psidp;
      y[4]  = psiqpp;
      y[5]  = psidpp;
      y[6]  = ksat;
      y[7]  = vd;
      y[8]  = vq;
      y[9]  = Te;
      y[10] = id;
      y[11] = iq;
      y[12] = ir;
      y[13] = ii;

      // Convert Te to system base for governor PM signal.
      pmech_set_ = static_cast<RealT>(this->toSystemBase(Te, mva));
      if (auto pmech_port = ports_.in.template get<GensalSignalInputs::pmech>())
      {
        pmech_port.writeValue(pmech_set_);
      }

      efd_set_ = static_cast<RealT>(Eqp + Xd1 * (id + Xd3 * (Eqp - psidp - Xd2 * id)) + Eqp * ksat);
      if (auto efd_port = ports_.in.template get<GensalSignalInputs::efd>())
      {
        efd_port.writeValue(efd_set_);
      }

      for (IdxT i = 0; i < size_; ++i)
      {
        yp[static_cast<size_t>(i)] = 0.0;
      }

      y_.setDataUpdated();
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
    int Gensal<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT i = 0; i < size_; ++i)
      {
        tag_[static_cast<size_t>(i)] = i < 5;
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
    int Gensal<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Internal residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gensal<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        const ScalarT* p,
        ScalarT*       f) const
    {
      const ScalarT* d = p + Utilities::enum_size<GensalParameters>();

      const ScalarT H     = p[static_cast<size_t>(GensalParameters::H)];
      const ScalarT D     = p[static_cast<size_t>(GensalParameters::D)];
      const ScalarT Tdop  = p[static_cast<size_t>(GensalParameters::Tdop)];
      const ScalarT Tdopp = p[static_cast<size_t>(GensalParameters::Tdopp)];
      const ScalarT Tqopp = p[static_cast<size_t>(GensalParameters::Tqopp)];
      const ScalarT Xdpp  = p[static_cast<size_t>(GensalParameters::Xdpp)];
      const ScalarT mva   = p[static_cast<size_t>(GensalParameters::mva)];

      const ScalarT SA  = d[static_cast<size_t>(GensalDerivedParameters::SA)];
      const ScalarT SB  = d[static_cast<size_t>(GensalDerivedParameters::SB)];
      const ScalarT Xd1 = d[static_cast<size_t>(GensalDerivedParameters::Xd1)];
      const ScalarT Xd2 = d[static_cast<size_t>(GensalDerivedParameters::Xd2)];
      const ScalarT Xd3 = d[static_cast<size_t>(GensalDerivedParameters::Xd3)];
      const ScalarT Xd4 = d[static_cast<size_t>(GensalDerivedParameters::Xd4)];
      const ScalarT Xd5 = d[static_cast<size_t>(GensalDerivedParameters::Xd5)];
      const ScalarT Xq2 = d[static_cast<size_t>(GensalDerivedParameters::Xq2)];
      const ScalarT G   = d[static_cast<size_t>(GensalDerivedParameters::G)];
      const ScalarT B   = d[static_cast<size_t>(GensalDerivedParameters::B)];

      /* Read variables */
      ScalarT delta  = y[0];
      ScalarT omega  = y[1];
      ScalarT Eqp    = y[2];
      ScalarT psidp  = y[3];
      ScalarT psiqpp = y[4];
      ScalarT psidpp = y[5];
      ScalarT ksat   = y[6];
      ScalarT vd     = y[7];
      ScalarT vq     = y[8];
      ScalarT telec  = y[9];
      ScalarT id     = y[10];
      ScalarT iq     = y[11];
      ScalarT ir     = y[12];
      ScalarT ii     = y[13];

      /* Read derivatives */
      ScalarT delta_dot  = yp[0];
      ScalarT omega_dot  = yp[1];
      ScalarT Eqp_dot    = yp[2];
      ScalarT psidp_dot  = yp[3];
      ScalarT psiqpp_dot = yp[4];

      // Set coupling variable aliases
      ScalarT vr = wb[0];
      ScalarT vi = wb[1];

      // Set signal variable aliases
      ScalarT pmech = this->toComponentBase(ws[0], mva);
      ScalarT efd   = ws[1];

      static constexpr auto pi = std::numbers::pi_v<RealT>;

      /* 5 Gensal differential equations */
      f[0] = delta_dot - omega * (TWO<RealT> * pi * freq_system_base_);
      f[1] = omega_dot - (ONE<RealT> / (TWO<RealT> * H)) * ((pmech - D * omega) / (ONE<RealT> + omega) - telec);
      f[2] = Eqp_dot - (ONE<RealT> / Tdop) * (efd - (Eqp + Xd1 * (id + Xd3 * (Eqp - psidp - Xd2 * id)) + Eqp * ksat));
      f[3] = psidp_dot - (ONE<RealT> / Tdopp) * (Eqp - psidp - Xd2 * id);
      f[4] = psiqpp_dot - (ONE<RealT> / Tqopp) * (-psiqpp - Xq2 * iq);

      /* 9 Gensal algebraic equations */
      f[5]  = psidpp - (psidp * Xd4 + Eqp * Xd5);
      f[6]  = ksat - SB * Math::qramp(Eqp - SA);
      f[7]  = vd + psiqpp * (ONE<RealT> + omega);
      f[8]  = vq - psidpp * (ONE<RealT> + omega);
      f[9]  = telec - ((psidpp - id * Xdpp) * iq - (psiqpp - iq * Xdpp) * id);
      f[10] = id - (ir * std::sin(delta) - ii * std::cos(delta));
      f[11] = iq - (ir * std::cos(delta) + ii * std::sin(delta));
      f[12] = ir - (G * (std::sin(delta) * vd + std::cos(delta) * vq - vr) - B * (-std::cos(delta) * vd + std::sin(delta) * vq - vi));
      f[13] = ii - (B * (std::sin(delta) * vd + std::cos(delta) * vq - vr) + G * (-std::cos(delta) * vd + std::sin(delta) * vq - vi));

      return 0;
    }

    /**
     * @brief Bus residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gensal<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        const ScalarT*                  p,
        ScalarT*                        h) const
    {
      const ScalarT mva = p[static_cast<size_t>(GensalParameters::mva)];

      ScalarT ir = y[12];
      ScalarT ii = y[13];

      // Convert current injection to system base for the network.
      h[0] = this->toSystemBase(ir, mva);
      h[1] = this->toSystemBase(ii, mva);

      return 0;
    }

    /**
     * \brief Set the system variable indices of the connected signal inputs
     *
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::setSignalIndices()
    {
      ws_indices_[0] = INVALID_INDEX<IdxT>;
      if (auto pmech_port = ports_.in.template get<GensalSignalInputs::pmech>())
      {
        ws_indices_[0] = pmech_port.signalVariableIndex();
      }

      ws_indices_[1] = INVALID_INDEX<IdxT>;
      if (auto efd_port = ports_.in.template get<GensalSignalInputs::efd>())
      {
        ws_indices_[1] = efd_port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * \brief Residual evaluation and contribution to the connected bus
     *
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateResidual()
    {
      auto* ws = ws_.getData();

      // Mechanical Power
      ws[0] = pmech_set_;
      if (auto pmech_port = ports_.in.template get<GensalSignalInputs::pmech>())
      {
        ws[0] = pmech_port.readSignal();
      }

      // Exciter Efield
      ws[1] = efd_set_;
      if (auto efd_port = ports_.in.template get<GensalSignalInputs::efd>())
      {
        ws[1] = efd_port.readSignal();
      }

      // Bus voltages
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      // Residual evaluation
      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();
      auto*       h  = h_.getData();
      evaluateInternalResidual(y, yp, wb, ws, p_.getData(), f);
      evaluateBusResidual(y, yp, wb, p_.getData(), h);

      // Gensal contribution to bus algebraic equations
      Ir() += h[0];
      Ii() += h[1];

      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }
      f_.setDataUpdated();

      return 0;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
