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
      : ComponentT(std::type_identity<Branch>{}),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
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

      wb_.resize(4);
      h_.resize(4);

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

      const ScalarT* p = p_.getData();

      const RealT R    = static_cast<RealT>(p[static_cast<size_t>(BranchParameters::R)]);
      const RealT X    = static_cast<RealT>(p[static_cast<size_t>(BranchParameters::X)]);
      const RealT G    = static_cast<RealT>(p[static_cast<size_t>(BranchParameters::G)]);
      const RealT B    = static_cast<RealT>(p[static_cast<size_t>(BranchParameters::B)]);
      const RealT Gmag = static_cast<RealT>(p[static_cast<size_t>(BranchParameters::Gmag)]);
      const RealT Bmag = static_cast<RealT>(p[static_cast<size_t>(BranchParameters::Bmag)]);

      checks.check(std::isfinite(R), "R must be finite");
      checks.check(std::isfinite(X), "X must be finite");
      checks.check(std::isfinite(G), "G must be finite");
      checks.check(std::isfinite(B), "B must be finite");
      checks.check(std::isfinite(Gmag), "Gmag must be finite");
      checks.check(std::isfinite(Bmag), "Bmag must be finite");
      checks.check(std::isfinite(tap_), "tap must be finite");
      checks.check(std::isfinite(phase_), "phase must be finite");
      checks.check(R * R + X * X > RealT{0.0}, "R and X cannot both be zero");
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
      this->applyParameters();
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

    /**
     * @brief Currents into the buses
     *
     * @param[in] wb - Voltages of bus 1, then of bus 2
     * @param[out] h - Current into bus 1, then into bus 2
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateBusResidual(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        const ScalarT*                  p,
        ScalarT*                        h) const
    {
      const ScalarT* d = p + Utilities::enum_size<BranchParameters>();

      const ScalarT g11 = d[static_cast<size_t>(BranchDerivedParameters::g11)];
      const ScalarT b11 = d[static_cast<size_t>(BranchDerivedParameters::b11)];
      const ScalarT g12 = d[static_cast<size_t>(BranchDerivedParameters::g12)];
      const ScalarT b12 = d[static_cast<size_t>(BranchDerivedParameters::b12)];
      const ScalarT g21 = d[static_cast<size_t>(BranchDerivedParameters::g21)];
      const ScalarT b21 = d[static_cast<size_t>(BranchDerivedParameters::b21)];
      const ScalarT g22 = d[static_cast<size_t>(BranchDerivedParameters::g22)];
      const ScalarT b22 = d[static_cast<size_t>(BranchDerivedParameters::b22)];

      const ScalarT vr1 = wb[0];
      const ScalarT vi1 = wb[1];
      const ScalarT vr2 = wb[2];
      const ScalarT vi2 = wb[3];

      h[0] = g11 * vr1 - b11 * vi1 + g12 * vr2 - b12 * vi2;
      h[1] = b11 * vr1 + g11 * vi1 + b12 * vr2 + g12 * vi2;
      h[2] = g21 * vr1 - b21 * vi1 + g22 * vr2 - b22 * vi2;
      h[3] = b21 * vr1 + g21 * vi1 + b22 * vr2 + g22 * vi2;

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
      const ScalarT* h = terminalCurrents();

      Ir1() += h[0];
      Ii1() += h[1];
      Ir2() += h[2];
      Ii2() += h[3];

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
    const scalar_type* Branch<scalar_type, index_type>::terminalCurrents()
    {
      auto* wb = wb_.getData();
      auto* h  = h_.getData();

      wb[0] = Vr1();
      wb[1] = Vi1();
      wb[2] = Vr2();
      wb[3] = Vi2();

      evaluateBusResidual(y_.getData(), yp_.getData(), wb, p_.getData(), h);
      return h;
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;
      using Buses        = typename ModelDataT::Buses;

      const Model::ParameterReader    parameters(data, "Branch");
      const Model::InitialValueReader initial_values(data, "Branch");

      ScalarT* p = p_.getData();

      p[static_cast<size_t>(Parameter::R)]    = parameters.readReal(Parameter::R).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::X)]    = parameters.readReal(Parameter::X).value_or(0.01);
      p[static_cast<size_t>(Parameter::G)]    = parameters.readReal(Parameter::G).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::B)]    = parameters.readReal(Parameter::B).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Gmag)] = parameters.readReal(Parameter::Gmag).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::Bmag)] = parameters.readReal(Parameter::Bmag).value_or(ZERO<RealT>);
      tap_                                    = initial_values.readReal(InitialValue::tap).value_or(tap_);
      phase_                                  = initial_values.readReal(InitialValue::phase).value_or(phase_);

      if (data.buses.contains(Buses::bus1))
      {
        bus1_id_ = data.buses.at(Buses::bus1);
      }

      if (data.buses.contains(Buses::bus2))
      {
        bus2_id_ = data.buses.at(Buses::bus2);
      }

      setDerivedParameters(p);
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
                    { return terminalCurrents()[0]; });
      monitor_->set(Variable::ii1, [this]
                    { return terminalCurrents()[1]; });
      monitor_->set(Variable::im1, [this]
                    {
                      const ScalarT* h = terminalCurrents();
                      return std::sqrt(h[0] * h[0] + h[1] * h[1]); });
      monitor_->set(Variable::p1, [this]
                    {
                      const ScalarT* h = terminalCurrents();
                      return Vr1() * h[0] + Vi1() * h[1]; });
      monitor_->set(Variable::q1, [this]
                    {
                      const ScalarT* h = terminalCurrents();
                      return Vi1() * h[0] - Vr1() * h[1]; });
      monitor_->set(Variable::ir2, [this]
                    { return terminalCurrents()[2]; });
      monitor_->set(Variable::ii2, [this]
                    { return terminalCurrents()[3]; });
      monitor_->set(Variable::im2, [this]
                    {
                      const ScalarT* h = terminalCurrents();
                      return std::sqrt(h[2] * h[2] + h[3] * h[3]); });
      monitor_->set(Variable::p2, [this]
                    {
                      const ScalarT* h = terminalCurrents();
                      return Vr2() * h[2] + Vi2() * h[3]; });
      monitor_->set(Variable::q2, [this]
                    {
                      const ScalarT* h = terminalCurrents();
                      return Vi2() * h[2] - Vr2() * h[3]; });
    }

    /**
     * @brief Compute the admittances, which are zero for a branch out of service
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void Branch<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
    {
      ScalarT* d = p + Utilities::enum_size<BranchParameters>();

      const ScalarT R    = p[static_cast<size_t>(BranchParameters::R)];
      const ScalarT X    = p[static_cast<size_t>(BranchParameters::X)];
      const ScalarT G    = p[static_cast<size_t>(BranchParameters::G)];
      const ScalarT B    = p[static_cast<size_t>(BranchParameters::B)];
      const ScalarT Gmag = p[static_cast<size_t>(BranchParameters::Gmag)];
      const ScalarT Bmag = p[static_cast<size_t>(BranchParameters::Bmag)];

      const ScalarT g      = R / (R * R + X * X);
      const ScalarT b      = -X / (R * R + X * X);
      const RealT   cos_ph = std::cos(phase_) / tap_;
      const RealT   sin_ph = std::sin(phase_) / tap_;

      d[static_cast<size_t>(BranchDerivedParameters::g11)] = in_service_ * (-g / (tap_ * tap_) - HALF<RealT> * G - Gmag);
      d[static_cast<size_t>(BranchDerivedParameters::b11)] = in_service_ * (-b / (tap_ * tap_) - HALF<RealT> * B - Bmag);
      d[static_cast<size_t>(BranchDerivedParameters::g12)] = in_service_ * (g * cos_ph - b * sin_ph);
      d[static_cast<size_t>(BranchDerivedParameters::b12)] = in_service_ * (b * cos_ph + g * sin_ph);
      d[static_cast<size_t>(BranchDerivedParameters::g21)] = in_service_ * (g * cos_ph + b * sin_ph);
      d[static_cast<size_t>(BranchDerivedParameters::b21)] = in_service_ * (b * cos_ph - g * sin_ph);
      d[static_cast<size_t>(BranchDerivedParameters::g22)] = in_service_ * (-g - HALF<RealT> * G);
      d[static_cast<size_t>(BranchDerivedParameters::b22)] = in_service_ * (-b - HALF<RealT> * B);
    }

  } // namespace PhasorDynamics
} // namespace GridKit
