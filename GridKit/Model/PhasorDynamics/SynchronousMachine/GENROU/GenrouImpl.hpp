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
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();

      size_         = 6;
      current_size_ = bus_ports_.sizeCurrents();
      setDerivedParams();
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
      // Terminal quantities are evaluated from the states, not read back from
      // them, and are converted to system base for reporting.
      monitor_->set(Variable::ir, [this]
                    { return this->toSystemBase(algebraicState().ir); });
      monitor_->set(Variable::ii, [this]
                    { return this->toSystemBase(algebraicState().ii); });
      monitor_->set(Variable::p,
                    [this]
                    {
                      const AlgebraicState s = algebraicState();
                      return this->toSystemBase(Vr() * s.ir + Vi() * s.ii);
                    });
      monitor_->set(Variable::q,
                    [this]
                    {
                      const AlgebraicState s = algebraicState();
                      return this->toSystemBase(Vi() * s.ir - Vr() * s.ii);
                    });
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
      bus_ports_.connectCurrents(current_offset_);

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
      // Network Frame Terminal Values
      ScalarT vr = Vr();
      ScalarT vi = Vi();
      ScalarT ir = this->toComponentBase(static_cast<ScalarT>(ir_));
      ScalarT ii = this->toComponentBase(static_cast<ScalarT>(ii_));

      // The subtransient-flux magnitude is invariant under the rotor-frame
      // rotation, so saturation is available directly from network quantities.
      const ScalarT Vint_r = vr + Ra_ * ir - Xqpp_ * ii;
      const ScalarT Vint_i = vi + Ra_ * ii + Xqpp_ * ir;
      const ScalarT psipp  = std::sqrt(Vint_r * Vint_r + Vint_i * Vint_i);
      const ScalarT ksat   = SB_ * Math::qramp(psipp - SA_);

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

      ScalarT omega(0.0);
      auto*   y  = y_.getData();
      auto*   yp = yp_.getData();

      y[0] = delta;
      y[1] = omega;
      y[2] = Eqp;
      y[3] = psidp;
      y[4] = psiqp;
      y[5] = Edp;

      // Use runtime flux and saturation, but retain the power-flow currents
      // for initial torque to avoid roundoff crossing a governor dispatch limit.
      const ScalarT        wb[2] = {vr, vi};
      const AlgebraicState s     = evaluateAlgebraicState(y, wb);

      // TODO: Writing to an input signal seems very wrong. Check to see if this
      //       could be handled differently

      // Convert Te to system base for governor PM signal.
      const ScalarT torque = (s.psidpp - id * Xdpp_) * iq - (s.psiqpp - iq * Xdpp_) * id;
      pmech_set_           = static_cast<RealT>(this->toSystemBase(torque));
      if (auto pmech_port = ports_.in.template get<GenrouSignalInputs::pmech>())
      {
        pmech_port.writeValue(pmech_set_);
      }

      efd_set_ = static_cast<RealT>(Eqp + Xd1_ * (s.id + Xd3_ * (Eqp - psidp - Xd2_ * s.id)) + s.psidpp * s.ksat);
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
     *
     * Every unknown the machine carries is a differential state; its algebraic
     * quantities are evaluated inline rather than solved for.
     */
    template <typename scalar_type, typename index_type>
    int Genrou<scalar_type, index_type>::tagDifferentiable()
    {
      tag_.assign(static_cast<size_t>(size_), true);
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
     * @brief Evaluate the machine's algebraic quantities.
     *
     * Subtransient flux, saturation, terminal current, rotor-frame current and
     * electrical torque are an explicit feed-forward chain over the six states
     * and the terminal voltage, with no algebraic loop anywhere in it. They are
     * therefore evaluated here rather than carried as unknowns and solved for.
     *
     * Both residuals and the variable monitor go through this function, so the
     * chain has exactly one definition for Enzyme to differentiate.
     *
     * @param[in] y  - Internal variables
     * @param[in] wb - Bus variables
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline typename Genrou<scalar_type, index_type>::AlgebraicState
    Genrou<scalar_type, index_type>::evaluateAlgebraicState(const ScalarT* y, const ScalarT* wb) const
    {
      /* Read variables */
      const ScalarT delta = y[0];
      const ScalarT omega = y[1];
      const ScalarT Eqp   = y[2];
      const ScalarT psidp = y[3];
      const ScalarT psiqp = y[4];
      const ScalarT Edp   = y[5];

      // Set coupling variable aliases
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      // Set Rotor Angle commputation
      const ScalarT sin_delta = std::sin(delta);
      const ScalarT cos_delta = std::cos(delta);

      AlgebraicState s;

      // Subtransient flux linkages
      s.psiqpp = -psiqp * Xq4_ - Edp * Xq5_;
      s.psidpp = psidp * Xd4_ + Eqp * Xd5_;

      // Saturation on the subtransient flux magnitude
      const ScalarT psipp = std::sqrt((s.psidpp * s.psidpp) + (s.psiqpp * s.psiqpp));
      s.ksat              = SB_ * Math::qramp(psipp - SA_);

      // Internal Voltage
      const ScalarT Vint_r = (-sin_delta * s.psiqpp + cos_delta * s.psidpp) * (ONE<RealT> + omega);
      const ScalarT Vint_i = (cos_delta * s.psiqpp + sin_delta * s.psidpp) * (ONE<RealT> + omega);

      // Norton current injection at the terminal
      s.ir = G_ * (Vint_r - vr) - B_ * (Vint_i - vi);
      s.ii = B_ * (Vint_r - vr) + G_ * (Vint_i - vi);

      // Rotor-frame currents and the electrical torque they develop
      s.id    = s.ir * sin_delta - s.ii * cos_delta;
      s.iq    = s.ir * cos_delta + s.ii * sin_delta;
      s.telec = (s.psidpp - s.id * Xdpp_) * s.iq - (s.psiqpp - s.iq * Xdpp_) * s.id;

      return s;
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
        ScalarT*       f)
    {
      /* Read variables */
      ScalarT omega = y[1];
      ScalarT Eqp   = y[2];
      ScalarT psidp = y[3];
      ScalarT psiqp = y[4];
      ScalarT Edp   = y[5];

      /* Read derivatives */
      ScalarT delta_dot = yp[0];
      ScalarT omega_dot = yp[1];
      ScalarT Eqp_dot   = yp[2];
      ScalarT psidp_dot = yp[3];
      ScalarT psiqp_dot = yp[4];
      ScalarT Edp_dot   = yp[5];

      // Set signal variable aliases
      ScalarT pmech = this->toComponentBase(ws[0]);
      ScalarT efd   = ws[1];

      static constexpr auto pi = std::numbers::pi_v<RealT>;

      // Algebraic quantities, evaluated rather than solved for
      const AlgebraicState s = evaluateAlgebraicState(y, wb);

      /* 6 Genrou differential equations */
      f[0] = delta_dot - omega * (TWO<RealT> * pi * freq_system_base_);
      f[1] = omega_dot - (ONE<RealT> / (TWO<RealT> * H_)) * ((pmech - D_ * omega) / (ONE<RealT> + omega) - s.telec);
      f[2] = Eqp_dot - (ONE<RealT> / Tdop_) * (efd - (Eqp + Xd1_ * (s.id + Xd3_ * (Eqp - psidp - Xd2_ * s.id)) + s.psidpp * s.ksat));
      f[3] = psidp_dot - (ONE<RealT> / Tdopp_) * (Eqp - psidp - Xd2_ * s.id);
      f[4] = psiqp_dot - (ONE<RealT> / Tqopp_) * (Edp - psiqp + Xq2_ * s.iq);
      f[5] = Edp_dot - (ONE<RealT> / Tqop_) * (-Edp + Xqd_ * s.psiqpp * s.ksat + Xq1_ * (s.iq - Xq3_ * (Edp + s.iq * Xq2_ - psiqp)));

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
        const ScalarT*                  wb,
        ScalarT*                        h)
    {
      const AlgebraicState s = evaluateAlgebraicState(y, wb);

      // Convert current injection to system base for the network.
      h[0] = this->toSystemBase(s.ir);
      h[1] = this->toSystemBase(s.ii);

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
      evaluateInternalResidual(y, yp, wb, ws, f);
      evaluateBusResidual(y, yp, wb, h);
      f_.setDataUpdated();

      return 0;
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
