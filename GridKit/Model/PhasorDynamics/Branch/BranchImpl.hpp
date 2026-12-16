/**
 * @file BranchImpl.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Definition of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */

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

      // Trip inputs are connected after construction.
      if (ports_.in.template get<BranchSignalInputs::trip1>() || ports_.in.template get<BranchSignalInputs::trip2>())
      {
        setDerivedParams();
      }

      auto link_output = [&]<BranchSignalOutputs output>()
      {
        if (auto& port = ports_.out.template get<output>())
        {
          auto& current = currents_.template get<output>();
          if (!current)
          {
            current = std::make_unique<CurrentOutput>(*this, output);
          }
          port.link(*current);
        }
      };

      link_output.template operator()<BranchSignalOutputs::ir1>();
      link_output.template operator()<BranchSignalOutputs::ii1>();
      link_output.template operator()<BranchSignalOutputs::ir2>();
      link_output.template operator()<BranchSignalOutputs::ii2>();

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

      const auto& trip1_port = ports_.in.template get<BranchSignalInputs::trip1>();
      if (trip1_port.connected())
      {
        checks.check(trip1_port.linked(), "trip1 signal attached with no linked source");
        checks.check(g11_ != ZERO<RealT> || b11_ != ZERO<RealT>, "trip1 requires nonzero Y11");
      }

      const auto& trip2_port = ports_.in.template get<BranchSignalInputs::trip2>();
      if (trip2_port.connected())
      {
        checks.check(trip2_port.linked(), "trip2 signal attached with no linked source");
        checks.check(g22_ != ZERO<RealT> || b22_ != ZERO<RealT>, "trip2 requires nonzero Y22");
      }

      auto check_output = [&]<BranchSignalOutputs output>(const char* name)
      {
        const auto& port = ports_.out.template get<output>();
        if (port.connected() && !port.linked())
        {
          checks.fail(std::format("{} signal attached but not linked, connect signal ports before allocate()", name));
        }
      };

      check_output.template operator()<BranchSignalOutputs::ir1>("ir1");
      check_output.template operator()<BranchSignalOutputs::ii1>("ii1");
      check_output.template operator()<BranchSignalOutputs::ir2>("ir2");
      check_output.template operator()<BranchSignalOutputs::ii2>("ii2");

      return checks;
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::CurrentOutput::evaluateJacobian(
        [[maybe_unused]] IdxT* cols, [[maybe_unused]] RealT* vals) const -> IdxT
    {
#ifdef GRIDKIT_ENABLE_ENZYME
      if constexpr (std::is_same_v<ScalarT, RealT>)
      {
        // Select the terminal current even if the bus has no residual rows.
        std::array<IdxT, NUM_CURRENTS> rows;
        rows.fill(INVALID_INDEX<IdxT>);
        rows[row_] = 0;

        std::array<IdxT, NUM_INPUTS> row_indices;
        return branch_.currentJacobian(rows, row_indices.data(), cols, vals);
      }
#endif
      throw std::logic_error("Explicit branch current derivatives require Enzyme");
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

    /// Terminal currents oriented into the connected buses.
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*, const ScalarT*, const ScalarT* wb, ScalarT* h)
    {
      const ScalarT vr1 = wb[VR1];
      const ScalarT vi1 = wb[VI1];
      const ScalarT vr2 = wb[VR2];
      const ScalarT vi2 = wb[VI2];

      const ScalarT ir1 = (g11_ * vr1 - b11_ * vi1) + (g12_ * vr2 - b12_ * vi2);
      const ScalarT ii1 = (b11_ * vr1 + g11_ * vi1) + (b12_ * vr2 + g12_ * vi2);
      const ScalarT ir2 = (g21_ * vr1 - b21_ * vi1) + (g22_ * vr2 - b22_ * vi2);
      const ScalarT ii2 = (b21_ * vr1 + g21_ * vi1) + (b22_ * vr2 + g22_ * vi2);

      const ScalarT u1  = Math::below(wb[TRIP1], HALF<RealT>);
      const ScalarT u2  = Math::below(wb[TRIP2], HALF<RealT>);
      const ScalarT u12 = u1 * u2;
      const ScalarT u1o = u1 * (ONE<RealT> - u2);
      const ScalarT u2o = u2 * (ONE<RealT> - u1);

      h[IR1] = in_service_ * (u12 * ir1 + u1o * (g1o_ * vr1 - b1o_ * vi1));
      h[II1] = in_service_ * (u12 * ii1 + u1o * (b1o_ * vr1 + g1o_ * vi1));
      h[IR2] = in_service_ * (u12 * ir2 + u2o * (g2o_ * vr2 - b2o_ * vi2));
      h[II2] = in_service_ * (u12 * ii2 + u2o * (b2o_ * vr2 + g2o_ * vi2));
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
      g1o_ = RealT{0.0};
      b1o_ = RealT{0.0};
      g2o_ = RealT{0.0};
      b2o_ = RealT{0.0};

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

      const auto& trip1_port = ports_.in.template get<BranchSignalInputs::trip1>();
      const auto& trip2_port = ports_.in.template get<BranchSignalInputs::trip2>();
      if (in_service_ == ZERO<RealT> || (!trip1_port && !trip2_port))
      {
        return;
      }

      // Eliminate the open terminal using Y1o = Y11 - Y12 Y21 / Y22 and vice versa.
      const RealT product_r = g12_ * g21_ - b12_ * b21_;
      const RealT product_i = b12_ * g21_ + g12_ * b21_;
      const RealT denom22   = g22_ * g22_ + b22_ * b22_;
      const RealT denom11   = g11_ * g11_ + b11_ * b11_;

      if (trip2_port && denom22 > ZERO<RealT>)
      {
        g1o_ = g11_ - (product_r * g22_ + product_i * b22_) / denom22;
        b1o_ = b11_ - (product_i * g22_ - product_r * b22_) / denom22;
      }
      if (trip1_port && denom11 > ZERO<RealT>)
      {
        g2o_ = g22_ - (product_r * g11_ + product_i * b11_) / denom11;
        b2o_ = b22_ - (product_i * g11_ - product_r * b11_) / denom11;
      }
    }

  } // namespace PhasorDynamics
} // namespace GridKit
