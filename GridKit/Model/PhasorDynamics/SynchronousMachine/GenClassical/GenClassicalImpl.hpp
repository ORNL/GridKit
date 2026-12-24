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
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<GenClassicalInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<GenClassicalExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<GenClassicalCouplingTerms>());

      initializeParameters(data);
      setDerivedParams();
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
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      pmech_      = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
      efd_        = initial_values.readReal(InitialValue::efd).value_or(efd_);
      speed_      = initial_values.readReal(InitialValue::speed).value_or(speed_);

      ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
      H_        = parameters.readReal(Parameter::H).value_or(H_);
      D_        = parameters.readReal(Parameter::D).value_or(D_);
      Ra_       = parameters.readReal(Parameter::Ra).value_or(Ra_);
      Xdp_      = parameters.readReal(Parameter::Xdp).value_or(Xdp_);
      mva_base_ = parameters.readReal(Parameter::mva).value_or(mva_base_);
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
      this->allocateVectors();

      auto* y         = y_.getData();
      auto* y_indices = y_indices_.getData();

      if (auto port = ports_.out.template get<GenClassicalSignalOutputs::speed>())
      {
        port.link(&y[OMEGA], &y_indices[OMEGA]);
      }

      return 0;
    }

    /**
     * @brief verify method checks that attached signals are also linked
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks GenClassical<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("GenClassical");

      bus_ports_.verify(checks, this->parent_);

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

    /// Initialize from this device's operating point and bus voltages.
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      // Network frame terminal values
      ScalarT vr = bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      ScalarT vi = bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      ScalarT ir = this->toComponentBase(static_cast<ScalarT>(ir_));
      ScalarT ii = this->toComponentBase(static_cast<ScalarT>(ii_));

      ScalarT       Er    = vr + Ra_ * ir - Xdp_ * ii;
      ScalarT       Ei    = vi + Ra_ * ii + Xdp_ * ir;
      ScalarT       delta = std::atan2(Ei, Er);
      const ScalarT omega{speed_};
      ScalarT       Te = vr * ir + vi * ii + Ra_ * (ir * ir + ii * ii);

      auto* y  = y_.getData();
      auto* h  = h_.getData();
      auto* yp = yp_.getData();

      y[DELTA] = delta;
      y[OMEGA] = omega;
      y[TE]    = Te;
      h[IR]    = ir_;
      h[II]    = ii_;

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
    int GenClassical<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT i = 0; i < size_; ++i)
      {
        tag_[static_cast<size_t>(i)] = in_service_ && i < 2;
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
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      // Set variable aliases for better readability.
      const ScalarT delta = y[DELTA];
      const ScalarT omega = y[OMEGA];
      const ScalarT telec = y[TE];

      // Set derivative aliases for better readability
      const ScalarT delta_dot = yp[DELTA];
      const ScalarT omega_dot = yp[OMEGA];

      // External inputs
      const ScalarT vr    = w[VR];
      const ScalarT vi    = w[VI];
      const ScalarT pmech = this->toComponentBase(w[PM]);
      const ScalarT efd   = w[EFD];

      static constexpr auto pi = std::numbers::pi_v<RealT>;

      // GenClassical differential equations
      f[DELTA] = delta_dot - omega * (TWO<RealT> * pi * freq_system_base_);
      f[OMEGA] = omega_dot - (ONE<RealT> / (TWO<RealT> * H_)) * ((pmech - D_ * omega) / (ONE<RealT> + omega) - telec);

      // GenClassical algebraic equations
      f[TE] = telec - (G_ * efd * efd - efd * ((G_ * vr - B_ * vi) * std::cos(delta) + (B_ * vr + G_ * vi) * std::sin(delta)));

      return 0;
    }

    /**
     * @brief Coupling residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int GenClassical<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        h)
    {
      if (!in_service_)
      {
        h[IR] = ScalarT{0};
        h[II] = ScalarT{0};
        return 0;
      }

      const ScalarT delta = y[DELTA];
      const ScalarT vr    = w[VR];
      const ScalarT vi    = w[VI];
      const ScalarT efd   = w[EFD];

      h[IR] = this->toSystemBase(efd * (G_ * std::cos(delta) - B_ * std::sin(delta)) - G_ * vr + B_ * vi);
      h[II] = this->toSystemBase(efd * (B_ * std::cos(delta) + G_ * std::sin(delta)) - B_ * vr - G_ * vi);

      return 0;
    }

    /**
     * \brief Map external variables and coupling terms to system indices
     *
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::setIndices()
    {
      w_indices_.setToConst(INVALID_INDEX<IdxT>);
      h_indices_.setToConst(INVALID_INDEX<IdxT>);

      auto* w_indices = w_indices_.getData();
      auto* h_indices = h_indices_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[IR], &h_.getData()[IR]);

      if (auto pmech_port = ports_.in.template get<GenClassicalSignalInputs::pmech>())
      {
        w_indices[PM] = pmech_port.signalVariableIndex();
      }

      if (auto efd_port = ports_.in.template get<GenClassicalSignalInputs::efd>())
      {
        w_indices[EFD] = efd_port.signalVariableIndex();
      }

      w_indices_.setDataUpdated();
      h_indices_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void GenClassical<scalar_type, index_type>::gather()
    {
      auto* w = w_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      w[VR] = bus->Vr();
      w[VI] = bus->Vi();

      if (auto pmech_port = ports_.in.template get<GenClassicalSignalInputs::pmech>())
      {
        w[PM] = pmech_port.readSignal();
      }

      if (auto efd_port = ports_.in.template get<GenClassicalSignalInputs::efd>())
      {
        w[EFD] = efd_port.readSignal();
      }

      w_.setDataUpdated();
    }

    /**
     * \brief Residual for the generator model.
     *
     */
    template <typename scalar_type, typename index_type>
    int GenClassical<scalar_type, index_type>::evaluateResidual()
    {
      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      const auto* w  = w_.getData();
      auto*       f  = f_.getData();
      auto*       h  = h_.getData();

      if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
      {
        return status;
      }

      if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
      {
        return status;
      }

      f_.setDataUpdated();
      h_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void GenClassical<scalar_type, index_type>::scatter()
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
    void GenClassical<scalar_type, index_type>::setDerivedParams()
    {
      G_ = Ra_ / (Ra_ * Ra_ + Xdp_ * Xdp_);
      B_ = -Xdp_ / (Ra_ * Ra_ + Xdp_ * Xdp_);
      this->setComponentBase(mva_base_ * static_cast<RealT>(1.0e6));
    }

  } // namespace PhasorDynamics
} // namespace GridKit
