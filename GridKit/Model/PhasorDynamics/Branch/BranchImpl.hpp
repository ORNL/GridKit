/**
 * @file BranchImpl.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Definition of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */

#include <algorithm>
#include <format>
#include <stdexcept>
#include <type_traits>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Constructor for a line or off-nominal transformer branch
     *
     * Model size:
     * - Number of equations = 0
     * - Number of internal variables = 0
     *
     * @param[in] data - branch parameters and monitored-variable selections
     */
    template <typename scalar_type, typename index_type>
    Branch<scalar_type, index_type>::Branch(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();

      size_ = 0;
      setDerivedParams();
    }

    /**
     * @brief Destroy the Branch
     *
     */
    template <typename scalar_type, typename index_type>
    Branch<scalar_type, index_type>::~Branch()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /*!
     * @brief Compute open-end admittances and bind the requested current outputs.
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<std::size_t>(size_);

      variable_indices_.resize(size);
      residual_indices_.resize(size);

      // Only switched branches need open-end admittances after wiring.
      if (hasTripInputs())
      {
        setDerivedParams();
      }

      for (const auto output : Utilities::enum_values<BranchSignalOutputs>())
      {
        if (auto& port = ports_.out[output])
        {
          if (!currents_[output])
          {
            currents_[output] = std::make_unique<CurrentOutput>(*this, output);
          }
          port.linkComputed(*currents_[output]);
        }
      }

      allocated_ = true;
      return 0;
    }

    /**
     * Initialization of the branch model
     *
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::initialize()
    {
      return 0;
    }

    /**
     * \brief Identify differential variables.
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Branch<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Branch");

      bus_ports_.verify(checks);

      checks.check(std::isfinite(R_), "R must be finite");
      checks.check(std::isfinite(X_), "X must be finite");
      checks.check(std::isfinite(G_), "G must be finite");
      checks.check(std::isfinite(B_), "B must be finite");
      checks.check(std::isfinite(Gmag_), "Gmag must be finite");
      checks.check(std::isfinite(Bmag_), "Bmag must be finite");
      checks.check(std::isfinite(tap_), "tap must be finite");
      checks.check(std::isfinite(phase_), "phase must be finite");
      checks.check(R_ * R_ + X_ * X_ > RealT{0.0}, "R and X cannot both be zero");
      checks.check(tap_ > RealT{0.0}, "tap must be positive");

      for (auto input : Utilities::enum_values<BranchSignalInputs>())
      {
        const auto& port = ports_.in[input];
        checks.check(!port.connected() || port.linked(),
                     std::format("{} has no linked source", Utilities::enum_name(input)));
      }
      for (const auto output : Utilities::enum_values<BranchSignalOutputs>())
      {
        const auto& port = ports_.out[output];
        checks.check(!port.connected() || port.linked(),
                     std::format("{} must be connected before allocation", Utilities::enum_name(output)));
      }
      checks.check(!ports_.in[BranchSignalInputs::trip1] || valid_y11_, "trip1 requires nonzero Y11");
      checks.check(!ports_.in[BranchSignalInputs::trip2] || valid_y22_, "trip2 requires nonzero Y22");
      return checks;
    }

    /// Put the branch in or out of service; out of service, it injects no current.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setInService(bool in_service)
    {
      in_service_ = ZERO<RealT>;
      if (in_service)
      {
        in_service_ = ONE<RealT>;
      }
      setDerivedParams();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void Branch<scalar_type, index_type>::evaluateAdmittanceBlock(
        const RealT    G,
        const RealT    B,
        const ScalarT* wb,
        ScalarT*       h)
    {
      const ScalarT Vr = wb[0];
      const ScalarT Vi = wb[1];

      h[0] = G * Vr - B * Vi;
      h[1] = B * Vr + G * Vi;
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
    int Branch<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*, const ScalarT*, const ScalarT* w, ScalarT* h)
    {
      // Enzyme's sparse output requires one store per residual.
      ScalarT ir1, ii1, ir2, ii2;
      terminalCurrent(BranchBuses::bus1, w, ir1, ii1);
      terminalCurrent(BranchBuses::bus2, w, ir2, ii2);
      h[IR1] = ir1;
      h[II1] = ii1;
      h[IR2] = ir2;
      h[II2] = ii2;
      return 0;
    }

    /**
     * @brief Bus 1 residual contribution from bus 1 variables
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateBusResidual11(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        ScalarT*                        h)
    {
      evaluateAdmittanceBlock(g11_, b11_, wb, h);

      return 0;
    }

    /**
     * @brief Bus 1 residual contribution from bus 2 variables
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateBusResidual12(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        ScalarT*                        h)
    {
      evaluateAdmittanceBlock(g12_, b12_, wb, h);

      return 0;
    }

    /**
     * @brief Bus 2 residual contribution from bus 1 variables
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int Branch<scalar_type, index_type>::evaluateBusResidual21(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        ScalarT*                        h)
    {
      evaluateAdmittanceBlock(g21_, b21_, wb, h);

      return 0;
    }

    /**
     * @brief Bus 2 residual contribution from bus 2 variables
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int Branch<scalar_type, index_type>::evaluateBusResidual22(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        ScalarT*                        h)
    {
      evaluateAdmittanceBlock(g22_, b22_, wb, h);

      return 0;
    }

    /**
     * @brief Residual contribution of the branch is computed and pushed to the terminal buses.
     *
     * Out-of-service branches retain bus voltages but contribute no current.
     * Empty isolated buses and floating series-only islands can make the
     * system Jacobian singular; generator-supported islands need not do so.
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateResidual()
    {
      const auto w = terminalInputs();
      ScalarT    h[NUM_CURRENTS];
      if (hasTripInputs())
      {
        evaluateBusResidual(nullptr, nullptr, w.data(), h);
      }
      else
      {
        closedCurrent(BranchBuses::bus1, w.data(), h[IR1], h[II1]);
        closedCurrent(BranchBuses::bus2, w.data(), h[IR2], h[II2]);
      }

      Ir1() += h[IR1];
      Ii1() += h[II1];
      Ir2() += h[IR2];
      Ii2() += h[II2];

      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus1>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus2>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    /// Terminal current with both breakers closed.
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void Branch<scalar_type, index_type>::closedCurrent(
        BranchBuses terminal, const ScalarT* w, ScalarT& Ir, ScalarT& Ii) const
    {
      const bool  first = terminal == BranchBuses::bus1;
      const RealT G1    = first ? g11_ : g21_;
      const RealT B1    = first ? b11_ : b21_;
      const RealT G2    = first ? g12_ : g22_;
      const RealT B2    = first ? b12_ : b22_;

      Ir = (G1 * w[VR1] - B1 * w[VI1]) + (G2 * w[VR2] - B2 * w[VI2]);
      Ii = (B1 * w[VR1] + G1 * w[VI1]) + (B2 * w[VR2] + G2 * w[VI2]);
    }

    /// Current into the selected bus, including charging when the far end opens.
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void Branch<scalar_type, index_type>::terminalCurrent(
        BranchBuses terminal, const ScalarT* w, ScalarT& Ir, ScalarT& Ii) const
    {
      closedCurrent(terminal, w, Ir, Ii);

      const bool    first = terminal == BranchBuses::bus1;
      const ScalarT u1    = Math::below(w[TRIP1], HALF<RealT>);
      const ScalarT u2    = Math::below(w[TRIP2], HALF<RealT>);
      const ScalarT uo    = first ? u1 * (ONE<RealT> - u2) : u2 * (ONE<RealT> - u1);
      const RealT   Go    = first ? g1o_ : g2o_;
      const RealT   Bo    = first ? b1o_ : b2o_;
      const ScalarT Vr    = first ? w[VR1] : w[VR2];
      const ScalarT Vi    = first ? w[VI1] : w[VI2];

      Ir = u1 * u2 * Ir + uo * (Go * Vr - Bo * Vi);
      Ii = u1 * u2 * Ii + uo * (Bo * Vr + Go * Vi);
    }

    /// Evaluate an outlet at the current iterate, independently of residual order.
    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::evaluateOutput(SignalOutputsT output) const -> ScalarT
    {
      const bool first = output == SignalOutputsT::ir1 || output == SignalOutputsT::ii1;
      ScalarT    Ir, Ii;
      terminalCurrent(first ? BranchBuses::bus1 : BranchBuses::bus2, terminalInputs().data(), Ir, Ii);
      return output == SignalOutputsT::ir1 || output == SignalOutputsT::ir2 ? Ir : Ii;
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::CurrentOutput::read() const -> const ScalarT&
    {
      value_ = branch_.evaluateOutput(output_);
      return value_;
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::CurrentOutput::derivatives() const -> std::span<const DerivativeT>
    {
#ifdef GRIDKIT_ENABLE_ENZYME
      if constexpr (std::is_same_v<ScalarT, RealT>)
      {
        branch_.evaluateOutputJacobian(output_, derivatives_);
        return derivatives_;
      }
#endif
      throw std::logic_error("Branch current derivatives require Enzyme");
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::terminalInputs() const -> std::array<ScalarT, NUM_TERMINAL_INPUTS>
    {
      const auto& bus1  = bus_ports_[BranchBuses::bus1];
      const auto& bus2  = bus_ports_[BranchBuses::bus2];
      const auto& trip1 = ports_.in[BranchSignalInputs::trip1];
      const auto& trip2 = ports_.in[BranchSignalInputs::trip2];
      return {
          bus1->Vr(),
          bus1->Vi(),
          bus2->Vr(),
          bus2->Vi(),
          trip1 ? trip1.readSignal() : ScalarT{0.0},
          trip2 ? trip2.readSignal() : ScalarT{0.0},
      };
    }

    template <typename scalar_type, typename index_type>
    bool Branch<scalar_type, index_type>::hasSignalInputs() const
    {
      return hasTripInputs()
             || bus_ports_[BranchBuses::bus1]->BusType() == BusT::BusTypeT::SIGNAL_VOLTAGE_IN
             || bus_ports_[BranchBuses::bus2]->BusType() == BusT::BusTypeT::SIGNAL_VOLTAGE_IN;
    }

    /// Map the terminal inputs after all voltage and trip sources have indices.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setSignalIndices()
    {
      if (!hasSignalInputs() && std::ranges::none_of(Utilities::enum_values<SignalOutputsT>(), [this](auto output)
                                                     { return ports_.out[output].connected(); }))
      {
        return 0;
      }

      const auto& bus1      = bus_ports_[BranchBuses::bus1];
      const auto& bus2      = bus_ports_[BranchBuses::bus2];
      const auto& trip1     = ports_.in[BranchSignalInputs::trip1];
      const auto& trip2     = ports_.in[BranchSignalInputs::trip2];
      const auto [vr1, vi1] = bus1->voltageIndices();
      const auto [vr2, vi2] = bus2->voltageIndices();
      ws_indices_           = {
          vr1,
          vi1,
          vr2,
          vi2,
          trip1 ? trip1.signalVariableIndex() : INVALID_INDEX<IdxT>,
          trip2 ? trip2.signalVariableIndex() : INVALID_INDEX<IdxT>,
      };
      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;
      using Buses        = typename ModelDataT::Buses;

      const Model::ParameterReader    parameters(data, "Branch");
      const Model::InitialValueReader initial_values(data, "Branch");

      R_     = parameters.readReal(Parameter::R).value_or(R_);
      X_     = parameters.readReal(Parameter::X).value_or(X_);
      G_     = parameters.readReal(Parameter::G).value_or(G_);
      B_     = parameters.readReal(Parameter::B).value_or(B_);
      Gmag_  = parameters.readReal(Parameter::Gmag).value_or(Gmag_);
      Bmag_  = parameters.readReal(Parameter::Bmag).value_or(Bmag_);
      tap_   = initial_values.readReal(InitialValue::tap).value_or(tap_);
      phase_ = initial_values.readReal(InitialValue::phase).value_or(phase_);

      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true) ? ONE<RealT> : ZERO<RealT>;

      if (data.buses.contains(Buses::bus1))
      {
        bus1_id_ = data.buses.at(Buses::bus1);
      }

      if (data.buses.contains(Buses::bus2))
      {
        bus2_id_ = data.buses.at(Buses::bus2);
      }
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Branch<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;
      monitor_->set(Variable::ir1, [this]
                    { return evaluateOutput(SignalOutputsT::ir1); });
      monitor_->set(Variable::ii1, [this]
                    { return evaluateOutput(SignalOutputsT::ii1); });
      monitor_->set(Variable::im1, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(BranchBuses::bus1, terminalInputs().data(), Ir, Ii);
                      return std::sqrt(Ir * Ir + Ii * Ii); });
      monitor_->set(Variable::p1, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(BranchBuses::bus1, terminalInputs().data(), Ir, Ii);
                      return Vr1() * Ir + Vi1() * Ii; });
      monitor_->set(Variable::q1, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(BranchBuses::bus1, terminalInputs().data(), Ir, Ii);
                      return Vi1() * Ir - Vr1() * Ii; });
      monitor_->set(Variable::ir2, [this]
                    { return evaluateOutput(SignalOutputsT::ir2); });
      monitor_->set(Variable::ii2, [this]
                    { return evaluateOutput(SignalOutputsT::ii2); });
      monitor_->set(Variable::im2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(BranchBuses::bus2, terminalInputs().data(), Ir, Ii);
                      return std::sqrt(Ir * Ir + Ii * Ii); });
      monitor_->set(Variable::p2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(BranchBuses::bus2, terminalInputs().data(), Ir, Ii);
                      return Vr2() * Ir + Vi2() * Ii; });
      monitor_->set(Variable::q2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(BranchBuses::bus2, terminalInputs().data(), Ir, Ii);
                      return Vi2() * Ir - Vr2() * Ii; });
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::setDerivedParams()
    {
      const bool trip1 = ports_.in[BranchSignalInputs::trip1].connected();
      const bool trip2 = ports_.in[BranchSignalInputs::trip2].connected();

      g1o_ = ZERO<RealT>;
      b1o_ = ZERO<RealT>;
      g2o_ = ZERO<RealT>;
      b2o_ = ZERO<RealT>;
      g11_ = RealT{0.0};
      b11_ = RealT{0.0};
      g12_ = RealT{0.0};
      b12_ = RealT{0.0};
      g21_ = RealT{0.0};
      b21_ = RealT{0.0};
      g22_ = RealT{0.0};
      b22_ = RealT{0.0};

      const RealT denom = R_ * R_ + X_ * X_;
      if (denom == RealT{0.0} || tap_ == RealT{0.0})
      {
        return;
      }

      const RealT g_br    = R_ / denom;
      const RealT b_br    = -X_ / denom;
      const RealT inv_tap = RealT{1.0} / tap_;
      const RealT cos_ph  = std::cos(phase_);
      const RealT sin_ph  = std::sin(phase_);

      const RealT g_diag = -g_br;
      const RealT b_diag = -b_br;

      g11_ = g_diag * inv_tap * inv_tap - RealT{0.5} * G_ - Gmag_;
      b11_ = b_diag * inv_tap * inv_tap - RealT{0.5} * B_ - Bmag_;

      g12_ = (g_br * cos_ph - b_br * sin_ph) * inv_tap;
      b12_ = (b_br * cos_ph + g_br * sin_ph) * inv_tap;

      g21_ = (g_br * cos_ph + b_br * sin_ph) * inv_tap;
      b21_ = (b_br * cos_ph - g_br * sin_ph) * inv_tap;

      g22_ = g_diag - RealT{0.5} * G_;
      b22_ = b_diag - RealT{0.5} * B_;

      if (trip1 || trip2)
      {
        // Check the in-service diagonals even when the branch starts out of service.
        valid_y11_     = g11_ != ZERO<RealT> || b11_ != ZERO<RealT>;
        valid_y22_     = g22_ != ZERO<RealT> || b22_ != ZERO<RealT>;
        // Real and imaginary parts of Y12 Y21 for the open-end reduction.
        const RealT Gr = g12_ * g21_ - b12_ * b21_;
        const RealT Br = b12_ * g21_ + g12_ * b21_;
        if (trip2 && valid_y22_ && in_service_ != ZERO<RealT>)
        {
          const RealT d = g22_ * g22_ + b22_ * b22_;
          g1o_          = g11_ - (Gr * g22_ + Br * b22_) / d;
          b1o_          = b11_ - (Br * g22_ - Gr * b22_) / d;
        }
        if (trip1 && valid_y11_ && in_service_ != ZERO<RealT>)
        {
          const RealT d = g11_ * g11_ + b11_ * b11_;
          g2o_          = g22_ - (Gr * g11_ + Br * b11_) / d;
          b2o_          = b22_ - (Br * g11_ - Gr * b11_) / d;
        }
      }

      // An out-of-service branch has zero admittance
      g11_ *= in_service_;
      b11_ *= in_service_;
      g12_ *= in_service_;
      b12_ *= in_service_;
      g21_ *= in_service_;
      b21_ *= in_service_;
      g22_ *= in_service_;
      b22_ *= in_service_;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
