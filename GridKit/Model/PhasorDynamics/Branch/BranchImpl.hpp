/**
 * @file BranchImpl.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Definition of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */

#include <complex>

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

      const auto& trip1 = ports_.in[BranchSignalInputs::trip1];
      const auto& trip2 = ports_.in[BranchSignalInputs::trip2];

      checks.check(!trip1 || trip1.linked(), "trip1 signal attached with no linked source");
      checks.check(!trip2 || trip2.linked(), "trip2 signal attached with no linked source");
      checks.check(trip1_ == 0.0 || trip1_ == 1.0, "initial trip1 must be zero or one");
      checks.check(trip2_ == 0.0 || trip2_ == 1.0, "initial trip2 must be zero or one");
      if (in_service_ != 0.0 && (trip1 || trip1_ != 0.0))
      {
        checks.check(g11_ != 0.0 || b11_ != 0.0, "trip1 requires nonzero Y11");
      }
      if (in_service_ != 0.0 && (trip2 || trip2_ != 0.0))
      {
        checks.check(g22_ != 0.0 || b22_ != 0.0, "trip2 requires nonzero Y22");
      }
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
    auto Branch<scalar_type, index_type>::terminalInputs() -> std::array<ScalarT, 6>
    {
      const auto& trip1 = ports_.in[BranchSignalInputs::trip1];
      const auto& trip2 = ports_.in[BranchSignalInputs::trip2];
      return {Vr1(), Vi1(), Vr2(), Vi2(), trip1 ? trip1.readSignal() : ScalarT{trip1_}, trip2 ? trip2.readSignal() : ScalarT{trip2_}};
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::closedCurrents(const ScalarT* w) const -> std::array<ScalarT, 4>
    {
      return {(g11_ * w[VR1] - b11_ * w[VI1]) + (g12_ * w[VR2] - b12_ * w[VI2]),
              (b11_ * w[VR1] + g11_ * w[VI1]) + (b12_ * w[VR2] + g12_ * w[VI2]),
              (g21_ * w[VR1] - b21_ * w[VI1]) + (g22_ * w[VR2] - b22_ * w[VI2]),
              (b21_ * w[VR1] + g21_ * w[VI1]) + (b22_ * w[VR2] + g22_ * w[VI2])};
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::terminalCurrents() -> std::array<ScalarT, 4>
    {
      const auto w = terminalInputs();
      if (!ports_.in[BranchSignalInputs::trip1] && !ports_.in[BranchSignalInputs::trip2] && trip1_ == 0.0 && trip2_ == 0.0)
      {
        return closedCurrents(w.data());
      }

      std::array<ScalarT, 4> h;
      evaluateBusResidual(nullptr, nullptr, w.data(), h.data());
      return h;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*, const ScalarT*, const ScalarT* w, ScalarT* h)
    {
      const ScalarT u1  = ONE<RealT> - w[TRIP1];
      const ScalarT u2  = ONE<RealT> - w[TRIP2];
      const ScalarT u12 = u1 * u2;
      const ScalarT u1o = u1 * w[TRIP2];
      const ScalarT u2o = u2 * w[TRIP1];

      const auto [ir1, ii1, ir2, ii2] = closedCurrents(w);

      h[IR1] = u12 * ir1 + u1o * (g1o_ * w[VR1] - b1o_ * w[VI1]);
      h[II1] = u12 * ii1 + u1o * (b1o_ * w[VR1] + g1o_ * w[VI1]);
      h[IR2] = u12 * ir2 + u2o * (g2o_ * w[VR2] - b2o_ * w[VI2]);
      h[II2] = u12 * ii2 + u2o * (b2o_ * w[VR2] + g2o_ * w[VI2]);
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
      const auto [ir1, ii1, ir2, ii2] = terminalCurrents();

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
      const auto h = terminalCurrents();
      Ir           = h[IR1];
      Ii           = h[II1];
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::terminalCurrent2(ScalarT& Ir, ScalarT& Ii)
    {
      const auto h = terminalCurrents();
      Ir           = h[IR2];
      Ii           = h[II2];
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
      trip1_ = initial_values.readReal(InitialValue::trip1).value_or(0.0);
      trip2_ = initial_values.readReal(InitialValue::trip2).value_or(0.0);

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
      this->resetJacobian();
      const RealT denom = R_ * R_ + X_ * X_;
      if (in_service_ == 0.0 || denom == 0.0 || tap_ <= 0.0)
      {
        g11_ = b11_ = g12_ = b12_ = 0.0;
        g21_ = b21_ = g22_ = b22_ = 0.0;
        g1o_ = b1o_ = g2o_ = b2o_ = 0.0;
        return;
      }

      using ComplexT = std::complex<RealT>;

      const RealT    a = ONE<RealT> / tap_;
      const ComplexT y{R_ / denom, -X_ / denom};
      const ComplexT sh2{HALF<RealT> * G_, HALF<RealT> * B_};
      const ComplexT sh1 = sh2 + ComplexT{Gmag_, Bmag_};
      const ComplexT shift{std::cos(phase_), std::sin(phase_)};

      const auto y11 = -y * a * a - sh1;
      const auto y12 = y * shift * a;
      const auto y21 = y * std::conj(shift) * a;
      const auto y22 = -y - sh2;

      // Expand det(Y) to cancel the series-only terms exactly.
      const auto det = y * (sh1 + sh2 * a * a) + sh1 * sh2;
      const auto y1o = y22 == ComplexT{} ? ComplexT{} : det / y22;
      const auto y2o = y11 == ComplexT{} ? ComplexT{} : det / y11;

      g11_ = y11.real();
      b11_ = y11.imag();
      g12_ = y12.real();
      b12_ = y12.imag();
      g21_ = y21.real();
      b21_ = y21.imag();
      g22_ = y22.real();
      b22_ = y22.imag();
      g1o_ = y1o.real();
      b1o_ = y1o.imag();
      g2o_ = y2o.real();
      b2o_ = y2o.imag();
    }

  } // namespace PhasorDynamics
} // namespace GridKit
