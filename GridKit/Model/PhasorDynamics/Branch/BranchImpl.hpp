/**
 * @file BranchImpl.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Definition of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */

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
     * @param bus1 - pointer to bus-1
     * @param bus2 - pointer to bus-2
     * @param data - branch parameters and monitored-variable selections
     */
    template <typename scalar_type, typename index_type>
    Branch<scalar_type, index_type>::Branch(BusT* bus1, BusT* bus2, const ModelDataT& data)
      : bus1_(bus1),
        bus2_(bus2),
        monitor_(std::make_unique<MonitorT>(data))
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
     * @brief allocate method computes sparsity pattern of the Jacobian.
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

      this->ws_indices_.assign(Utilities::enum_size<BranchSignalInputs>(), INVALID_INDEX<IdxT>);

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
    Model::ConfigurationChecks Branch<scalar_type, index_type>::verifyParameters() const
    {
      Model::ConfigurationChecks checks("Branch");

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
      return checks;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Branch<scalar_type, index_type>::verify() const
    {
      auto checks = verifyParameters();
      checks.check(bus1_ != nullptr, "bus1 pointer is null");
      checks.check(bus2_ != nullptr, "bus2 pointer is null");
      for (auto key : Utilities::enum_values<BranchSignalInputs>())
        if (ports_.in[key].connected() && !ports_.in[key].linked())
          checks.fail(std::string(Utilities::enum_name(key)) + " signal attached with no linked source");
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
      evaluateAdmittanceBlock(fixed_.g11, fixed_.b11, wb, h);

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
      evaluateAdmittanceBlock(fixed_.g12, fixed_.b12, wb, h);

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
      evaluateAdmittanceBlock(fixed_.g21, fixed_.b21, wb, h);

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
      evaluateAdmittanceBlock(fixed_.g22, fixed_.b22, wb, h);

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
      const auto [ir1, ii1, ir2, ii2] = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());

      Ir1() += ir1;
      Ii1() += ii1;
      Ir2() += ir2;
      Ii2() += ii2;

      if (bus1_->size() > 0)
      {
        bus1_->getResidual().setDataUpdated();
      }
      if (bus2_->size() > 0)
      {
        bus2_->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::terminalCurrents(ScalarT vr1, ScalarT vi1, ScalarT vr2, ScalarT vi2) const
        -> std::array<ScalarT, 4>
    {
      if (controlled())
      {
        const auto ws = signalValues();
        return terminalCurrents(vr1, vi1, vr2, vi2, admittance(ws[0], ws[1]));
      }
      return terminalCurrents(vr1, vi1, vr2, vi2, fixed_);
    }

    template <typename scalar_type, typename index_type>
    template <class ValueT>
    [[gnu::always_inline]] inline auto Branch<scalar_type, index_type>::terminalCurrents(
        ScalarT vr1, ScalarT vi1, ScalarT vr2, ScalarT vi2, const Admittance<ValueT>& Y) -> std::array<ScalarT, 4>
    {
      return {Y.g11 * vr1 - Y.b11 * vi1 + Y.g12 * vr2 - Y.b12 * vi2,
              Y.b11 * vr1 + Y.g11 * vi1 + Y.b12 * vr2 + Y.g12 * vi2,
              Y.g21 * vr1 - Y.b21 * vi1 + Y.g22 * vr2 - Y.b22 * vi2,
              Y.b21 * vr1 + Y.g21 * vi1 + Y.b22 * vr2 + Y.g22 * vi2};
    }

    template <typename scalar_type, typename index_type>
    bool Branch<scalar_type, index_type>::controlled() const
    {
      return ports_.in[BranchSignalInputs::tap].connected() || ports_.in[BranchSignalInputs::phase].connected();
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::signalValues() const -> std::array<ScalarT, 2>
    {
      const auto& tap   = ports_.in[BranchSignalInputs::tap];
      const auto& phase = ports_.in[BranchSignalInputs::phase];
      return {tap.connected() ? tap.readSignal() : ScalarT{tap_},
              phase.connected() ? phase.readSignal() : ScalarT{phase_}};
    }

    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setSignalIndices()
    {
      for (auto key : Utilities::enum_values<BranchSignalInputs>())
      {
        const auto& port                            = ports_.in[key];
        this->ws_indices_[static_cast<size_t>(key)] = port.connected() ? port.signalVariableIndex() : INVALID_INDEX<IdxT>;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] inline int Branch<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*, const ScalarT*, const ScalarT* wb, const ScalarT* ws, ScalarT* h)
    {
      const auto Y = admittance(ws[static_cast<size_t>(BranchSignalInputs::tap)], ws[static_cast<size_t>(BranchSignalInputs::phase)]);
      const auto I = terminalCurrents(wb[0], wb[1], wb[2], wb[3], Y);
      h[0]         = I[0];
      h[1]         = I[1];
      h[2]         = I[2];
      h[3]         = I[3];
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

      R_          = parameters.readReal(Parameter::R).value_or(R_);
      X_          = parameters.readReal(Parameter::X).value_or(X_);
      G_          = parameters.readReal(Parameter::G).value_or(G_);
      B_          = parameters.readReal(Parameter::B).value_or(B_);
      Gmag_       = parameters.readReal(Parameter::Gmag).value_or(Gmag_);
      Bmag_       = parameters.readReal(Parameter::Bmag).value_or(Bmag_);
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true) ? ONE<RealT> : ZERO<RealT>;
      tap_        = initial_values.readReal(InitialValue::tap).value_or(tap_);
      phase_      = initial_values.readReal(InitialValue::phase).value_or(phase_);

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
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return I[0]; });
      monitor_->set(Variable::ii1, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return I[1]; });
      monitor_->set(Variable::im1, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return std::sqrt(I[0] * I[0] + I[1] * I[1]); });
      monitor_->set(Variable::p1, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return Vr1() * I[0] + Vi1() * I[1]; });
      monitor_->set(Variable::q1, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return Vi1() * I[0] - Vr1() * I[1]; });
      monitor_->set(Variable::ir2, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return I[2]; });
      monitor_->set(Variable::ii2, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return I[3]; });
      monitor_->set(Variable::im2, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return std::sqrt(I[2] * I[2] + I[3] * I[3]); });
      monitor_->set(Variable::p2, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return Vr2() * I[2] + Vi2() * I[3]; });
      monitor_->set(Variable::q2, [this]
                    {
                      const auto I = terminalCurrents(Vr1(), Vi1(), Vr2(), Vi2());
                      return Vi2() * I[2] - Vr2() * I[3]; });
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::setDerivedParams()
    {
      const RealT denom = R_ * R_ + X_ * X_;
      if (denom == ZERO<RealT> || tap_ <= ZERO<RealT>)
      {
        fixed_ = {};
        return;
      }
      g_br_  = R_ / denom;
      b_br_  = -X_ / denom;
      fixed_ = admittance(tap_, phase_);
    }

    template <typename scalar_type, typename index_type>
    template <class ValueT>
    [[gnu::always_inline]] inline auto Branch<scalar_type, index_type>::admittance(ValueT tap, ValueT phase) const -> Admittance<ValueT>
    {
      if (in_service_ == ZERO<RealT>)
        return {};
      const auto inv_tap = tap > ZERO<RealT> ? ONE<RealT> / tap : ValueT{std::numeric_limits<RealT>::quiet_NaN()};
      const auto cos_ph  = std::cos(phase);
      const auto sin_ph  = std::sin(phase);
      return {-g_br_ * inv_tap * inv_tap - HALF<RealT> * G_ - Gmag_,
              -b_br_ * inv_tap * inv_tap - HALF<RealT> * B_ - Bmag_,
              (g_br_ * cos_ph - b_br_ * sin_ph) * inv_tap,
              (b_br_ * cos_ph + g_br_ * sin_ph) * inv_tap,
              (g_br_ * cos_ph + b_br_ * sin_ph) * inv_tap,
              (b_br_ * cos_ph - g_br_ * sin_ph) * inv_tap,
              ValueT{-g_br_ - HALF<RealT> * G_},
              ValueT{-b_br_ - HALF<RealT> * B_}};
    }
  } // namespace PhasorDynamics
} // namespace GridKit
