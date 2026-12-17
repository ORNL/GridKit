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
     * @param[in] data - branch parameters and monitored-variable selections
     */
    template <typename scalar_type, typename index_type>
    Branch<scalar_type, index_type>::Branch(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      setInitialValues(data);
      initializeMonitor();

      size_ = 0;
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

      wb_.resize(2);
      h_.resize(2);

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
      if (!this->has_initial_values_)
      {
        return 0;
      }
      if (!this->allocated_ || !this->verifyAndLog())
      {
        return 1;
      }
      const auto left  = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto right = bus_ports_.template get<ModelDataT::Buses::bus2>();
      ScalarT    ir1{}, ii1{}, ir2{}, ii2{};
      addAdmittanceContribution(g11_, b11_, left->initialVr(), left->initialVi(), ir1, ii1);
      addAdmittanceContribution(g12_, b12_, right->initialVr(), right->initialVi(), ir1, ii1);
      addAdmittanceContribution(g21_, b21_, left->initialVr(), left->initialVi(), ir2, ii2);
      addAdmittanceContribution(g22_, b22_, right->initialVr(), right->initialVi(), ir2, ii2);
      if (!(std::abs(static_cast<RealT>(ir1) - ir1_) <= INITIAL_STATE_TOLERANCE<RealT>
            && std::abs(static_cast<RealT>(ii1) - ii1_) <= INITIAL_STATE_TOLERANCE<RealT>
            && std::abs(static_cast<RealT>(ir2) - ir2_) <= INITIAL_STATE_TOLERANCE<RealT>
            && std::abs(static_cast<RealT>(ii2) - ii2_) <= INITIAL_STATE_TOLERANCE<RealT>) )
      {
        Log::error() << "Branch: currents inconsistent with terminal voltages and admittance\n";
        return 1;
      }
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
      checks.check(R_ * R_ + X_ * X_ > RealT{0.0}, "R and X cannot both be zero");

      checks.check(std::isfinite(tap_) && tap_ > ZERO<RealT>, "initial tap must be finite and positive");
      checks.check(std::isfinite(phase_), "initial phase must be finite");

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
    __attribute__((always_inline)) inline void Branch<scalar_type, index_type>::addAdmittanceContribution(
        const RealT   G,
        const RealT   B,
        const ScalarT Vr,
        const ScalarT Vi,
        ScalarT&      Ir,
        ScalarT&      Ii)
    {
      Ir += G * Vr - B * Vi;
      Ii += B * Vr + G * Vi;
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
      ScalarT ir1{0.0};
      ScalarT ii1{0.0};
      ScalarT ir2{0.0};
      ScalarT ii2{0.0};

      terminalCurrent1(ir1, ii1);
      terminalCurrent2(ir2, ii2);

      Ir1() += ir1;
      Ii1() += ii1;
      Ir2() += ir2;
      Ii2() += ii2;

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

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::terminalCurrent1(ScalarT& Ir, ScalarT& Ii)
    {
      Ir = ScalarT{0.0};
      Ii = ScalarT{0.0};

      addAdmittanceContribution(g11_, b11_, Vr1(), Vi1(), Ir, Ii);
      addAdmittanceContribution(g12_, b12_, Vr2(), Vi2(), Ir, Ii);
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::terminalCurrent2(ScalarT& Ir, ScalarT& Ii)
    {
      Ir = ScalarT{0.0};
      Ii = ScalarT{0.0};

      addAdmittanceContribution(g21_, b21_, Vr1(), Vi1(), Ir, Ii);
      addAdmittanceContribution(g22_, b22_, Vr2(), Vi2(), Ir, Ii);
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValue = typename ModelDataT::InitialValues;
      const Model::InitialValueReader initial_values(data, "Branch");

      this->has_initial_values_ = false;
      in_service_               = initial_values.readBool(InitialValue::in_service).value_or(true) ? ONE<RealT> : ZERO<RealT>;
      tap_                      = initial_values.readReal(InitialValue::tap).value_or(ONE<RealT>);
      phase_                    = initial_values.readReal(InitialValue::phase).value_or(ZERO<RealT>);
      if (data.initial_values.contains(InitialValue::ir1) || data.initial_values.contains(InitialValue::ii1)
          || data.initial_values.contains(InitialValue::ir2) || data.initial_values.contains(InitialValue::ii2))
      {
        ir1_                      = initial_values.requireReal(InitialValue::ir1);
        ii1_                      = initial_values.requireReal(InitialValue::ii1);
        ir2_                      = initial_values.requireReal(InitialValue::ir2);
        ii2_                      = initial_values.requireReal(InitialValue::ii2);
        this->has_initial_values_ = true;
      }
      setDerivedParams();
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter = typename ModelDataT::Parameters;
      using Buses     = typename ModelDataT::Buses;
      const Model::ParameterReader parameters(data, "Branch");

      R_    = parameters.readReal(Parameter::R).value_or(R_);
      X_    = parameters.readReal(Parameter::X).value_or(X_);
      G_    = parameters.readReal(Parameter::G).value_or(G_);
      B_    = parameters.readReal(Parameter::B).value_or(B_);
      Gmag_ = parameters.readReal(Parameter::Gmag).value_or(Gmag_);
      Bmag_ = parameters.readReal(Parameter::Bmag).value_or(Bmag_);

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
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent1(Ir, Ii);
                      return Ir; });
      monitor_->set(Variable::ii1, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent1(Ir, Ii);
                      return Ii; });
      monitor_->set(Variable::im1, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent1(Ir, Ii);
                      return std::sqrt(Ir * Ir + Ii * Ii); });
      monitor_->set(Variable::p1, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent1(Ir, Ii);
                      return Vr1() * Ir + Vi1() * Ii; });
      monitor_->set(Variable::q1, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent1(Ir, Ii);
                      return Vi1() * Ir - Vr1() * Ii; });
      monitor_->set(Variable::ir2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent2(Ir, Ii);
                      return Ir; });
      monitor_->set(Variable::ii2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent2(Ir, Ii);
                      return Ii; });
      monitor_->set(Variable::im2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent2(Ir, Ii);
                      return std::sqrt(Ir * Ir + Ii * Ii); });
      monitor_->set(Variable::p2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent2(Ir, Ii);
                      return Vr2() * Ir + Vi2() * Ii; });
      monitor_->set(Variable::q2, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent2(Ir, Ii);
                      return Vi2() * Ir - Vr2() * Ii; });
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::setDerivedParams()
    {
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
