/**
 * @file GenClassicalImpl.hpp
 * @author Abdourahman Barry (abdourahman@vt.edu)
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Definition of a classical generator model.
 *
 */

#pragma once

#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Constructor for a classical generator model
     */
    template <typename scalar_type, typename index_type>
    GenClassical<scalar_type, index_type>::GenClassical(const ModelDataT& data)
      : ComponentT(std::type_identity<GenClassical>{}),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    GenClassical<scalar_type, index_type>::~GenClassical()
    {
    }

    /// Read model parameters and initial values from the data structure
    template <typename scalar_type, typename index_type>
    void GenClassical<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::ParameterReader    parameters(data, "GenClassical");
      const Model::InitialValueReader initial_values(data, "GenClassical");

      ir_ = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_ = initial_values.readReal(InitialValue::ii).value_or(ii_);

      ScalarT* p = p_.getData();

      p[static_cast<size_t>(Parameter::H)]   = parameters.readReal(Parameter::H).value_or(3.0);
      p[static_cast<size_t>(Parameter::D)]   = parameters.readReal(Parameter::D).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Ra)]  = parameters.readReal(Parameter::Ra).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Xdp)] = parameters.readReal(Parameter::Xdp).value_or(0.2);
      p[static_cast<size_t>(Parameter::mva)] = parameters.readReal(Parameter::mva).value_or(100.0);

      setDerivedParameters(p);
    }

    /**
     * @brief Compute the stator admittance
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void GenClassical<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
    {
      ScalarT* d = p + Utilities::enum_size<GenClassicalParameters>();

      const ScalarT Ra  = p[static_cast<size_t>(GenClassicalParameters::Ra)];
      const ScalarT Xdp = p[static_cast<size_t>(GenClassicalParameters::Xdp)];

      d[static_cast<size_t>(GenClassicalDerivedParameters::G)] = Ra / (Ra * Ra + Xdp * Xdp);
      d[static_cast<size_t>(GenClassicalDerivedParameters::B)] = -Xdp / (Ra * Ra + Xdp * Xdp);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* GenClassical<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void GenClassical<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;
      // Convert monitored terminal values to system base.
      monitor_->set(Variable::ir, [this]
                    { return this->toSystemBase(y_.getData()[3], mva()); });
      monitor_->set(Variable::ii, [this]
                    { return this->toSystemBase(y_.getData()[4], mva()); });
      monitor_->set(Variable::p, [this]
                    { return this->toSystemBase(Vr() * y_.getData()[3] + Vi() * y_.getData()[4], mva()); });
      monitor_->set(Variable::q, [this]
                    { return this->toSystemBase(Vi() * y_.getData()[3] - Vr() * y_.getData()[4], mva()); });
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
    int GenClassical<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief allocate method computes sparsity pattern of the Jacobian.
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::allocate()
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
      if (auto speed_port = ports_.out.template get<GenClassicalSignalOutputs::speed>())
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
    Model::ConfigurationChecks GenClassical<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("GenClassical");

      bus_ports_.verify(checks);

      auto pmech_port = ports_.in.template get<GenClassicalSignalInputs::pmech>();
      if (pmech_port.connected() && !pmech_port.linked())
      {
        checks.fail("pmech signal attached with no linked governor");
      }

      auto efd_port = ports_.in.template get<GenClassicalSignalInputs::efd>();
      if (efd_port.connected() && !efd_port.linked())
      {
        checks.fail("efd signal attached with no linked exciter");
      }

      return checks;
    }

    /**
     * Initialization of the generator model
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::initialize()
    {
      const ScalarT* p = p_.getData();
      const ScalarT* d = p + Utilities::enum_size<GenClassicalParameters>();

      const RealT Ra  = static_cast<RealT>(p[static_cast<size_t>(GenClassicalParameters::Ra)]);
      const RealT Xdp = static_cast<RealT>(p[static_cast<size_t>(GenClassicalParameters::Xdp)]);
      const RealT mva = static_cast<RealT>(p[static_cast<size_t>(GenClassicalParameters::mva)]);

      const RealT G = static_cast<RealT>(d[static_cast<size_t>(GenClassicalDerivedParameters::G)]);
      const RealT B = static_cast<RealT>(d[static_cast<size_t>(GenClassicalDerivedParameters::B)]);

      // Network frame terminal values
      ScalarT vr = Vr();
      ScalarT vi = Vi();
      ScalarT ir = this->toComponentBase(static_cast<ScalarT>(ir_), mva);
      ScalarT ii = this->toComponentBase(static_cast<ScalarT>(ii_), mva);

      ScalarT Er    = vr + Ra * ir - Xdp * ii;
      ScalarT Ei    = vi + Ra * ii + Xdp * ir;
      ScalarT delta = std::atan2(Ei, Er);
      ScalarT omega = static_cast<ScalarT>(0.0);

      ScalarT efd = std::sqrt(Er * Er + Ei * Ei);
      ScalarT Te  = G * efd * efd - efd * ((G * vr - B * vi) * std::cos(delta) + (B * vr + G * vi) * std::sin(delta));

      auto* y  = y_.getData();
      auto* yp = yp_.getData();

      y[0] = delta;
      y[1] = omega;
      y[2] = Te;
      y[3] = ir;
      y[4] = ii;

      // Convert Te to system base for governor PM signal.
      pmech_set_ = static_cast<RealT>(this->toSystemBase(Te, mva));
      if (auto pmech_port = ports_.in.template get<GenClassicalSignalInputs::pmech>())
      {
        pmech_port.writeValue(pmech_set_);
      }

      efd_set_ = static_cast<RealT>(efd);
      if (auto efd_port = ports_.in.template get<GenClassicalSignalInputs::efd>())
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
    int GenClassical<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT i = 0; i < size_; ++i)
      {
        tag_[static_cast<size_t>(i)] = i < 2;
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
    int GenClassical<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Internal residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int GenClassical<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        const ScalarT* p,
        ScalarT*       f) const
    {
      const ScalarT* d = p + Utilities::enum_size<GenClassicalParameters>();

      const ScalarT H   = p[static_cast<size_t>(GenClassicalParameters::H)];
      const ScalarT D   = p[static_cast<size_t>(GenClassicalParameters::D)];
      const ScalarT mva = p[static_cast<size_t>(GenClassicalParameters::mva)];

      const ScalarT G = d[static_cast<size_t>(GenClassicalDerivedParameters::G)];
      const ScalarT B = d[static_cast<size_t>(GenClassicalDerivedParameters::B)];

      // Set variable aliases for better readability.
      const ScalarT delta = y[0];
      const ScalarT omega = y[1];
      const ScalarT telec = y[2];
      const ScalarT ir    = y[3];
      const ScalarT ii    = y[4];

      // Set derivative aliases for better readability
      const ScalarT delta_dot = yp[0];
      const ScalarT omega_dot = yp[1];

      // Set coupling variable aliases
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      // Set signal variable aliases
      const ScalarT pmech = this->toComponentBase(ws[0], mva);
      const ScalarT efd   = ws[1];

      static constexpr auto pi = std::numbers::pi_v<RealT>;

      // GenClassical differential equations
      f[0] = delta_dot - omega * (TWO<RealT> * pi * freq_system_base_);
      f[1] = omega_dot - (ONE<RealT> / (TWO<RealT> * H)) * ((pmech - D * omega) / (ONE<RealT> + omega) - telec);

      // GenClassical algebraic equations
      f[2] = telec - (G * efd * efd - efd * ((G * vr - B * vi) * std::cos(delta) + (B * vr + G * vi) * std::sin(delta)));
      f[3] = ir - (efd * (G * std::cos(delta) - B * std::sin(delta)) - G * vr + B * vi);
      f[4] = ii - (efd * (B * std::cos(delta) + G * std::sin(delta)) - B * vr - G * vi);

      return 0;
    }

    /**
     * @brief Bus residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int GenClassical<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        const ScalarT*                  p,
        ScalarT*                        h) const
    {
      const ScalarT mva = p[static_cast<size_t>(GenClassicalParameters::mva)];

      const ScalarT ir = y[3];
      const ScalarT ii = y[4];
      h[0]             = this->toSystemBase(ir, mva);
      h[1]             = this->toSystemBase(ii, mva);

      return 0;
    }

    /**
     * \brief Set the system variable indices of the connected signal inputs
     *
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::setSignalIndices()
    {
      ws_indices_[0] = INVALID_INDEX<IdxT>;
      if (auto pmech_port = ports_.in.template get<GenClassicalSignalInputs::pmech>())
      {
        ws_indices_[0] = pmech_port.signalVariableIndex();
      }

      ws_indices_[1] = INVALID_INDEX<IdxT>;
      if (auto efd_port = ports_.in.template get<GenClassicalSignalInputs::efd>())
      {
        ws_indices_[1] = efd_port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * \brief Residual for the generator model.
     *
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::evaluateResidual()
    {
      auto* ws = ws_.getData();

      ws[0] = pmech_set_;
      if (auto pmech_port = ports_.in.template get<GenClassicalSignalInputs::pmech>())
      {
        ws[0] = pmech_port.readSignal();
      }

      ws[1] = efd_set_;
      if (auto efd_port = ports_.in.template get<GenClassicalSignalInputs::efd>())
      {
        ws[1] = efd_port.readSignal();
      }

      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();
      auto*       h  = h_.getData();
      evaluateInternalResidual(y, yp, wb, ws, p_.getData(), f);
      evaluateBusResidual(y, yp, wb, p_.getData(), h);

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
