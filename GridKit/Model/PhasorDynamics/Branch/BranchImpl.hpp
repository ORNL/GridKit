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
     * @brief Allocate the terminal voltage inputs and their global indices.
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

      const auto w_size = Utilities::enum_size<BranchExternalVariables>();
      ws_.resize(static_cast<IdxT>(w_size));
      ws_indices_.assign(w_size, INVALID_INDEX<IdxT>);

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

    /// Map terminal voltages to their source variables.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setExternalVariableIndices()
    {
      const auto& bus1      = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2      = bus_ports_.template get<ModelDataT::Buses::bus2>();
      const auto [vr1, vi1] = bus1->getVoltageIndices();
      const auto [vr2, vi2] = bus2->getVoltageIndices();
      ws_indices_[VR1]      = vr1;
      ws_indices_[VI1]      = vi1;
      ws_indices_[VR2]      = vr2;
      ws_indices_[VI2]      = vi2;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::gather()
    {
      auto* ws = ws_.getData();
      ws[VR1]  = Vr1();
      ws[VI1]  = Vi1();
      ws[VR2]  = Vr2();
      ws[VI2]  = Vi2();

      ws_.setDataUpdated();
    }

    /// Compute the current entering each bus from the four terminal voltages.
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*, const ScalarT*, const ScalarT* ws, ScalarT* h)
    {
      const ScalarT vr1 = ws[VR1];
      const ScalarT vi1 = ws[VI1];
      const ScalarT vr2 = ws[VR2];
      const ScalarT vi2 = ws[VI2];

      h[IR1] = (g11_ * vr1 - b11_ * vi1) + (g12_ * vr2 - b12_ * vi2);
      h[II1] = (b11_ * vr1 + g11_ * vi1) + (b12_ * vr2 + g12_ * vi2);
      h[IR2] = (g21_ * vr1 - b21_ * vi1) + (g22_ * vr2 - b22_ * vi2);
      h[II2] = (b21_ * vr1 + g21_ * vi1) + (b22_ * vr2 + g22_ * vi2);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    auto Branch<scalar_type, index_type>::terminalCurrents() -> CurrentsT
    {
      gather();
      CurrentsT h;
      evaluateBusResidual(nullptr, nullptr, ws_.getData(), h.data());
      return h;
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
      const auto h  = terminalCurrents();
      Ir1()        += h[IR1];
      Ii1()        += h[II1];
      Ir2()        += h[IR2];
      Ii2()        += h[II2];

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
                    { return terminalCurrents()[IR1]; });
      monitor_->set(Variable::ii1, [this]
                    { return terminalCurrents()[II1]; });
      monitor_->set(Variable::im1, [this]
                    {
                      const auto h = terminalCurrents();
                      return std::sqrt(h[IR1] * h[IR1] + h[II1] * h[II1]); });
      monitor_->set(Variable::p1, [this]
                    {
                      const auto h = terminalCurrents();
                      return Vr1() * h[IR1] + Vi1() * h[II1]; });
      monitor_->set(Variable::q1, [this]
                    {
                      const auto h = terminalCurrents();
                      return Vi1() * h[IR1] - Vr1() * h[II1]; });
      monitor_->set(Variable::ir2, [this]
                    { return terminalCurrents()[IR2]; });
      monitor_->set(Variable::ii2, [this]
                    { return terminalCurrents()[II2]; });
      monitor_->set(Variable::im2, [this]
                    {
                      const auto h = terminalCurrents();
                      return std::sqrt(h[IR2] * h[IR2] + h[II2] * h[II2]); });
      monitor_->set(Variable::p2, [this]
                    {
                      const auto h = terminalCurrents();
                      return Vr2() * h[IR2] + Vi2() * h[II2]; });
      monitor_->set(Variable::q2, [this]
                    {
                      const auto h = terminalCurrents();
                      return Vi2() * h[IR2] - Vr2() * h[II2]; });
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
