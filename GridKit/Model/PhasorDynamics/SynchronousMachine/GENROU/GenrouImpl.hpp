#pragma once

#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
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
      : ComponentT(std::type_identity<Genrou>{}),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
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

      ir_ = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_ = initial_values.readReal(InitialValue::ii).value_or(ii_);

      ScalarT* p = p_.getData();

      p[static_cast<size_t>(Parameter::H)]     = parameters.readReal(Parameter::H).value_or(3.0);
      p[static_cast<size_t>(Parameter::D)]     = parameters.readReal(Parameter::D).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Ra)]    = parameters.readReal(Parameter::Ra).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Tdop)]  = parameters.readReal(Parameter::Tdop).value_or(7.0);
      p[static_cast<size_t>(Parameter::Tdopp)] = parameters.readReal(Parameter::Tdopp).value_or(0.04);
      p[static_cast<size_t>(Parameter::Tqopp)] = parameters.readReal(Parameter::Tqopp).value_or(0.05);
      p[static_cast<size_t>(Parameter::Tqop)]  = parameters.readReal(Parameter::Tqop).value_or(0.75);
      p[static_cast<size_t>(Parameter::Xd)]    = parameters.readReal(Parameter::Xd).value_or(2.1);
      p[static_cast<size_t>(Parameter::Xdp)]   = parameters.readReal(Parameter::Xdp).value_or(0.2);
      p[static_cast<size_t>(Parameter::Xdpp)]  = parameters.readReal(Parameter::Xdpp).value_or(0.18);
      p[static_cast<size_t>(Parameter::Xq)]    = parameters.readReal(Parameter::Xq).value_or(0.5);
      p[static_cast<size_t>(Parameter::Xqp)]   = parameters.readReal(Parameter::Xqp).value_or(0.5);
      p[static_cast<size_t>(Parameter::Xqpp)]  = parameters.readReal(Parameter::Xqpp).value_or(0.18);
      p[static_cast<size_t>(Parameter::Xl)]    = parameters.readReal(Parameter::Xl).value_or(0.15);
      p[static_cast<size_t>(Parameter::S10)]   = parameters.readReal(Parameter::S10).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::S12)]   = parameters.readReal(Parameter::S12).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::mva)]   = parameters.readReal(Parameter::mva).value_or(100.0);

      if (data.buses.contains(Buses::bus))
      {
        bus_id_ = data.buses.at(Buses::bus);
      }

      setDerivedParameters(p);
    }

    /**
     * @brief Compute the saturation curve, the reactance ratios and the stator admittance
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void Genrou<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
    {
      ScalarT* d = p + Utilities::enum_size<GenrouParameters>();

      const ScalarT Ra   = p[static_cast<size_t>(GenrouParameters::Ra)];
      const ScalarT Xd   = p[static_cast<size_t>(GenrouParameters::Xd)];
      const ScalarT Xdp  = p[static_cast<size_t>(GenrouParameters::Xdp)];
      const ScalarT Xdpp = p[static_cast<size_t>(GenrouParameters::Xdpp)];
      const ScalarT Xq   = p[static_cast<size_t>(GenrouParameters::Xq)];
      const ScalarT Xqp  = p[static_cast<size_t>(GenrouParameters::Xqp)];
      const ScalarT Xqpp = p[static_cast<size_t>(GenrouParameters::Xqpp)];
      const ScalarT Xl   = p[static_cast<size_t>(GenrouParameters::Xl)];
      const ScalarT S10  = p[static_cast<size_t>(GenrouParameters::S10)];
      const ScalarT S12  = p[static_cast<size_t>(GenrouParameters::S12)];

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
      const ScalarT Xq2 = Xqp - Xl;

      d[static_cast<size_t>(GenrouDerivedParameters::SA)]  = SA;
      d[static_cast<size_t>(GenrouDerivedParameters::SB)]  = SB;
      d[static_cast<size_t>(GenrouDerivedParameters::Xd1)] = Xd - Xdp;
      d[static_cast<size_t>(GenrouDerivedParameters::Xd2)] = Xd2;
      d[static_cast<size_t>(GenrouDerivedParameters::Xd3)] = (Xdp - Xdpp) / (Xd2 * Xd2);
      d[static_cast<size_t>(GenrouDerivedParameters::Xd4)] = (Xdp - Xdpp) / Xd2;
      d[static_cast<size_t>(GenrouDerivedParameters::Xd5)] = (Xdpp - Xl) / Xd2;
      d[static_cast<size_t>(GenrouDerivedParameters::Xq1)] = Xq - Xqp;
      d[static_cast<size_t>(GenrouDerivedParameters::Xq2)] = Xq2;
      d[static_cast<size_t>(GenrouDerivedParameters::Xq3)] = (Xqp - Xqpp) / (Xq2 * Xq2);
      d[static_cast<size_t>(GenrouDerivedParameters::Xq4)] = (Xqp - Xqpp) / Xq2;
      d[static_cast<size_t>(GenrouDerivedParameters::Xq5)] = (Xqpp - Xl) / Xq2;
      d[static_cast<size_t>(GenrouDerivedParameters::Xqd)] = (Xq - Xl) / (Xd - Xl);
      d[static_cast<size_t>(GenrouDerivedParameters::G)]   = Ra / (Ra * Ra + Xqpp * Xqpp);
      d[static_cast<size_t>(GenrouDerivedParameters::B)]   = -Xqpp / (Ra * Ra + Xqpp * Xqpp);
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
      // Convert monitored terminal values to system base.
      monitor_->set(Variable::ir, [this]
                    { return this->toSystemBase(y_.getData()[15], mva()); });
      monitor_->set(Variable::ii, [this]
                    { return this->toSystemBase(y_.getData()[16], mva()); });
      monitor_->set(Variable::p, [this]
                    { return this->toSystemBase(Vr() * y_.getData()[15] + Vi() * y_.getData()[16], mva()); });
      monitor_->set(Variable::q, [this]
                    { return this->toSystemBase(Vi() * y_.getData()[15] - Vr() * y_.getData()[16], mva()); });
      monitor_->set(Variable::delta, [this]
                    { return y_.getData()[0]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[1]; });
      monitor_->set(Variable::speed, [this]
                    { return 1.0 + y_.getData()[1]; });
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
      if (auto speed_port = ports_.out.template get<GenrouSignalOutputs::speed>())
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
    Model::ConfigurationChecks Genrou<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Genrou");

      bus_ports_.verify(checks);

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

    /**
     * Initialization of the branch model
     *
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::initialize()
    {
      const ScalarT* p = p_.getData();
      const ScalarT* d = p + Utilities::enum_size<GenrouParameters>();

      const RealT Ra   = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::Ra)]);
      const RealT Xdp  = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::Xdp)]);
      const RealT Xdpp = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::Xdpp)]);
      const RealT Xq   = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::Xq)]);
      const RealT Xqp  = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::Xqp)]);
      const RealT Xqpp = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::Xqpp)]);
      const RealT Xl   = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::Xl)]);
      const RealT mva  = static_cast<RealT>(p[static_cast<size_t>(GenrouParameters::mva)]);

      const RealT SA  = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::SA)]);
      const RealT SB  = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::SB)]);
      const RealT Xd1 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xd1)]);
      const RealT Xd2 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xd2)]);
      const RealT Xd3 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xd3)]);
      const RealT Xd4 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xd4)]);
      const RealT Xd5 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xd5)]);
      const RealT Xq1 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xq1)]);
      const RealT Xq2 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xq2)]);
      const RealT Xq4 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xq4)]);
      const RealT Xq5 = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xq5)]);
      const RealT Xqd = static_cast<RealT>(d[static_cast<size_t>(GenrouDerivedParameters::Xqd)]);

      // Network Frame Terminal Values
      ScalarT vr = Vr();
      ScalarT vi = Vi();
      ScalarT ir = this->toComponentBase(static_cast<ScalarT>(ir_), mva);
      ScalarT ii = this->toComponentBase(static_cast<ScalarT>(ii_), mva);

      // The subtransient-flux magnitude is invariant under the rotor-frame
      // rotation, so saturation is available directly from network quantities.
      const ScalarT Vint_r = vr + Ra * ir - Xqpp * ii;
      const ScalarT Vint_i = vi + Ra * ii + Xqpp * ir;
      ScalarT       psipp  = std::sqrt(Vint_r * Vint_r + Vint_i * Vint_i);
      ScalarT       ksat   = SB * Math::qramp(psipp - SA);

      const ScalarT ksat_prime = ONE<RealT> + Xqd * ksat;
      const ScalarT xsat_delta = ksat_prime * Xdpp + Xq - Xqpp;

      ScalarT delta = std::atan2((vi + Ra * ii) * ksat_prime + xsat_delta * ir,
                                 (vr + Ra * ir) * ksat_prime - xsat_delta * ii);
      ScalarT id    = ir * std::sin(delta) - ii * std::cos(delta);
      ScalarT iq    = ir * std::cos(delta) + ii * std::sin(delta);
      ScalarT vq    = vr * std::cos(delta) + vi * std::sin(delta) + id * Xqpp + iq * Ra;
      ScalarT Edp   = (Xq1 - Xqd * (Xqp - Xqpp) * ksat) * iq / ksat_prime;
      ScalarT psiqp = Edp + Xq2 * iq;
      ScalarT psidp = vq - (Xdpp - Xl) * id;
      ScalarT Eqp   = psidp + (Xdp - Xl) * id;

      ScalarT omega(0.0);
      auto*   y  = y_.getData();
      auto*   yp = yp_.getData();

      y[0]           = delta;
      y[1]           = omega;
      y[2]           = Eqp;
      y[3]           = psidp;
      y[4]           = psiqp;
      y[5]           = Edp;
      ScalarT psiqpp = -psiqp * Xq4 - Edp * Xq5;
      ScalarT psidpp = psidp * Xd4 + Eqp * Xd5;
      y[6]           = psiqpp;
      y[7]           = psidpp;
      y[8] = psipp = std::sqrt(psiqpp * psiqpp + psidpp * psidpp);
      y[9] = ksat = SB * Math::qramp(psipp - SA);
      ScalarT vd  = -psiqpp * (ONE<RealT> + omega);
      vq          = psidpp * (ONE<RealT> + omega);
      y[10]       = vd;
      y[11]       = vq;
      y[12]       = (psidpp - id * Xdpp) * iq - (psiqpp - iq * Xdpp) * id;
      y[13]       = id;
      y[14]       = iq;
      y[15]       = ir;
      y[16]       = ii;

      // TODO: Writing to an input signal seems very wrong. Check to see if this
      //       could be handled differently

      // Convert Te to system base for governor PM signal.
      ScalarT Te = y[12];
      pmech_set_ = static_cast<RealT>(this->toSystemBase(Te, mva));
      if (auto pmech_port = ports_.in.template get<GenrouSignalInputs::pmech>())
      {
        pmech_port.writeValue(pmech_set_);
      }

      efd_set_ = static_cast<RealT>(Eqp + Xd1 * (id + Xd3 * (Eqp - psidp - Xd2 * id)) + psidpp * ksat);
      if (auto efd_port = ports_.in.template get<GenrouSignalInputs::efd>())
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
    int Genrou<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT i = 0; i < size_; ++i)
      {
        tag_[static_cast<size_t>(i)] = i < 6;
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
        const ScalarT* wb,
        const ScalarT* ws,
        const ScalarT* p,
        ScalarT*       f) const
    {
      const ScalarT* d = p + Utilities::enum_size<GenrouParameters>();

      const ScalarT H     = p[static_cast<size_t>(GenrouParameters::H)];
      const ScalarT D     = p[static_cast<size_t>(GenrouParameters::D)];
      const ScalarT Tdop  = p[static_cast<size_t>(GenrouParameters::Tdop)];
      const ScalarT Tdopp = p[static_cast<size_t>(GenrouParameters::Tdopp)];
      const ScalarT Tqop  = p[static_cast<size_t>(GenrouParameters::Tqop)];
      const ScalarT Tqopp = p[static_cast<size_t>(GenrouParameters::Tqopp)];
      const ScalarT Xdpp  = p[static_cast<size_t>(GenrouParameters::Xdpp)];
      const ScalarT mva   = p[static_cast<size_t>(GenrouParameters::mva)];

      const ScalarT SA  = d[static_cast<size_t>(GenrouDerivedParameters::SA)];
      const ScalarT SB  = d[static_cast<size_t>(GenrouDerivedParameters::SB)];
      const ScalarT Xd1 = d[static_cast<size_t>(GenrouDerivedParameters::Xd1)];
      const ScalarT Xd2 = d[static_cast<size_t>(GenrouDerivedParameters::Xd2)];
      const ScalarT Xd3 = d[static_cast<size_t>(GenrouDerivedParameters::Xd3)];
      const ScalarT Xd4 = d[static_cast<size_t>(GenrouDerivedParameters::Xd4)];
      const ScalarT Xd5 = d[static_cast<size_t>(GenrouDerivedParameters::Xd5)];
      const ScalarT Xq1 = d[static_cast<size_t>(GenrouDerivedParameters::Xq1)];
      const ScalarT Xq2 = d[static_cast<size_t>(GenrouDerivedParameters::Xq2)];
      const ScalarT Xq3 = d[static_cast<size_t>(GenrouDerivedParameters::Xq3)];
      const ScalarT Xq4 = d[static_cast<size_t>(GenrouDerivedParameters::Xq4)];
      const ScalarT Xq5 = d[static_cast<size_t>(GenrouDerivedParameters::Xq5)];
      const ScalarT Xqd = d[static_cast<size_t>(GenrouDerivedParameters::Xqd)];
      const ScalarT G   = d[static_cast<size_t>(GenrouDerivedParameters::G)];
      const ScalarT B   = d[static_cast<size_t>(GenrouDerivedParameters::B)];

      /* Read variables */
      ScalarT delta  = y[0];
      ScalarT omega  = y[1];
      ScalarT Eqp    = y[2];
      ScalarT psidp  = y[3];
      ScalarT psiqp  = y[4];
      ScalarT Edp    = y[5];
      ScalarT psiqpp = y[6];
      ScalarT psidpp = y[7];
      ScalarT psipp  = y[8];
      ScalarT ksat   = y[9];
      ScalarT vd     = y[10];
      ScalarT vq     = y[11];
      ScalarT telec  = y[12];
      ScalarT id     = y[13];
      ScalarT iq     = y[14];
      ScalarT ir     = y[15];
      ScalarT ii     = y[16];

      /* Read derivatives */
      ScalarT delta_dot = yp[0];
      ScalarT omega_dot = yp[1];
      ScalarT Eqp_dot   = yp[2];
      ScalarT psidp_dot = yp[3];
      ScalarT psiqp_dot = yp[4];
      ScalarT Edp_dot   = yp[5];

      // Set coupling variable aliases
      ScalarT vr = wb[0];
      ScalarT vi = wb[1];

      // Set signal variable aliases
      ScalarT pmech = this->toComponentBase(ws[0], mva);
      ScalarT efd   = ws[1];

      static constexpr auto pi = std::numbers::pi_v<RealT>;

      /* 6 Genrou differential equations */
      f[0] = delta_dot - omega * (TWO<RealT> * pi * freq_system_base_);
      f[1] = omega_dot - (ONE<RealT> / (TWO<RealT> * H)) * ((pmech - D * omega) / (ONE<RealT> + omega) - telec);
      f[2] = Eqp_dot - (ONE<RealT> / Tdop) * (efd - (Eqp + Xd1 * (id + Xd3 * (Eqp - psidp - Xd2 * id)) + psidpp * ksat));
      f[3] = psidp_dot - (ONE<RealT> / Tdopp) * (Eqp - psidp - Xd2 * id);
      f[4] = psiqp_dot - (ONE<RealT> / Tqopp) * (Edp - psiqp + Xq2 * iq);
      f[5] = Edp_dot - (ONE<RealT> / Tqop) * (-Edp + Xqd * psiqpp * ksat + Xq1 * (iq - Xq3 * (Edp + iq * Xq2 - psiqp)));

      /* 11 Genrou algebraic equations */
      f[6]  = psiqpp - (-psiqp * Xq4 - Edp * Xq5);
      f[7]  = psidpp - (psidp * Xd4 + Eqp * Xd5);
      f[8]  = psipp - std::sqrt((psidpp * psidpp) + (psiqpp * psiqpp));
      f[9]  = ksat - SB * Math::qramp(psipp - SA);
      f[10] = vd + psiqpp * (ONE<RealT> + omega);
      f[11] = vq - psidpp * (ONE<RealT> + omega);
      f[12] = telec - ((psidpp - id * Xdpp) * iq - (psiqpp - iq * Xdpp) * id);
      f[13] = id - (ir * std::sin(delta) - ii * std::cos(delta));
      f[14] = iq - (ir * std::cos(delta) + ii * std::sin(delta));
      f[15] = ir - (G * (std::sin(delta) * vd + std::cos(delta) * vq - vr) - B * (-std::cos(delta) * vd + std::sin(delta) * vq - vi));
      f[16] = ii - (B * (std::sin(delta) * vd + std::cos(delta) * vq - vr) + G * (-std::cos(delta) * vd + std::sin(delta) * vq - vi));

      return 0;
    }

    /**
     * @brief Bus residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Genrou<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        const ScalarT*                  p,
        ScalarT*                        h) const
    {
      const ScalarT mva = p[static_cast<size_t>(GenrouParameters::mva)];

      ScalarT ir = y[15];
      ScalarT ii = y[16];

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
    int Genrou<scalar_type, index_type>::setSignalIndices()
    {
      ws_indices_[0] = INVALID_INDEX<IdxT>;
      if (auto pmech_port = ports_.in.template get<GenrouSignalInputs::pmech>())
      {
        ws_indices_[0] = pmech_port.signalVariableIndex();
      }

      ws_indices_[1] = INVALID_INDEX<IdxT>;
      if (auto efd_port = ports_.in.template get<GenrouSignalInputs::efd>())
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
    int Genrou<scalar_type, index_type>::evaluateResidual()
    {
      auto* ws = ws_.getData();

      // Mechanical Power
      ws[0] = pmech_set_;
      if (auto pmech_port = ports_.in.template get<GenrouSignalInputs::pmech>())
      {
        ws[0] = pmech_port.readSignal();
      }

      // Exciter Efield
      ws[1] = efd_set_;
      if (auto efd_port = ports_.in.template get<GenrouSignalInputs::efd>())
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

      // Genrou contribution to bus algebraic equations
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
