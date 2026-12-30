/**
 * @file BranchImpl.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Definition of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */

#include <array>
#include <cmath>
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
      size_   = static_cast<IdxT>(Utilities::enum_size<BranchInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<BranchExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<BranchCouplingTerms>());

      initializeParameters(data);
      setDerivedParameters();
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

    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();

      auto* h         = h_.getData();
      auto* h_indices = h_indices_.getData();

      for (auto output : Utilities::enum_values<BranchSignalOutputs>())
      {
        if (auto port = ports_.out[output])
        {
          const auto i = static_cast<size_t>(output);
          port.link(&h[i], &h_indices[i]);
        }
      }

      return 0;
    }

    /// Consumers can read the initial currents before the first system residual.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        return 1;
      }

      // Use the branch's own operating point before the signal sources initialize.
      readTerminalInputs(w_.getData());
      w_.setDataUpdated();
      return evaluateResidual();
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

      bus_ports_.verify(checks, this->parent_);
      this->verifySignalInputs(ports_, checks);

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

      if (ports_.in[BranchSignalInputs::trip1] || trip1_ != ZERO<RealT>)
      {
        checks.check(!in_service_ || g11_ != ZERO<RealT> || b11_ != ZERO<RealT>, "trip1 requires nonzero Y11");
      }
      if (ports_.in[BranchSignalInputs::trip2] || trip2_ != ZERO<RealT>)
      {
        checks.check(!in_service_ || g22_ != ZERO<RealT> || b22_ != ZERO<RealT>, "trip2 requires nonzero Y22");
      }

      return checks;
    }

    /// Taking the branch out of service disconnects both terminals.
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setInService(bool in_service)
    {
      in_service_ = in_service;
      setDerivedParameters();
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

    /// Currents at bus 1 and bus 2, in port order.
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Branch<scalar_type, index_type>::evaluateCouplingResidual(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        h)
    {
      const ScalarT Vr1 = w[VR1];
      const ScalarT Vi1 = w[VI1];
      const ScalarT Vr2 = w[VR2];
      const ScalarT Vi2 = w[VI2];

      const ScalarT ir1 = (g11_ * Vr1 - b11_ * Vi1) + (g12_ * Vr2 - b12_ * Vi2);
      const ScalarT ii1 = (b11_ * Vr1 + g11_ * Vi1) + (b12_ * Vr2 + g12_ * Vi2);
      const ScalarT ir2 = (g21_ * Vr1 - b21_ * Vi1) + (g22_ * Vr2 - b22_ * Vi2);
      const ScalarT ii2 = (b21_ * Vr1 + g21_ * Vi1) + (b22_ * Vr2 + g22_ * Vi2);

      const ScalarT u1  = Math::below(w[TRIP1], HALF<RealT>);
      const ScalarT u2  = Math::below(w[TRIP2], HALF<RealT>);
      const ScalarT u12 = u1 * u2;
      const ScalarT u1o = u1 * (ONE<RealT> - u2);
      const ScalarT u2o = u2 * (ONE<RealT> - u1);

      h[IR1] = u12 * ir1 + u1o * (g1o_ * Vr1 - b1o_ * Vi1);
      h[II1] = u12 * ii1 + u1o * (b1o_ * Vr1 + g1o_ * Vi1);
      h[IR2] = u12 * ir2 + u2o * (g2o_ * Vr2 - b2o_ * Vi2);
      h[II2] = u12 * ii2 + u2o * (b2o_ * Vr2 + g2o_ * Vi2);

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);

      auto* w_indices = w_indices_.getData();
      auto* h_indices = h_indices_.getData();

      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      bus1.setVoltageIndices(&w_indices[VR1]);
      bus2.setVoltageIndices(&w_indices[VR2]);

      const auto* h = h_.getData();
      using Output  = BranchSignalOutputs;
      bus1.setCurrentIndices(&h_indices[IR1], &h[IR1], ports_.out[Output::ir1], ports_.out[Output::ii1]);
      bus2.setCurrentIndices(&h_indices[IR2], &h[IR2], ports_.out[Output::ir2], ports_.out[Output::ii2]);

      w_indices_.setDataUpdated();
      h_indices_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::readTerminalInputs(ScalarT* w) const
    {
      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      w[TRIP1] = trip1_;
      w[TRIP2] = trip2_;
      w[VR1]   = bus1->Vr();
      w[VI1]   = bus1->Vi();
      w[VR2]   = bus2->Vr();
      w[VI2]   = bus2->Vi();
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::gather()
    {
      readTerminalInputs(w_.getData());
      this->gatherInputs(ports_);
      w_.setDataUpdated();
    }

    /**
     * @brief Evaluate the currents at both buses.
     *
     * Out-of-service branches retain bus voltages but contribute no current.
     * Empty isolated buses and floating series-only islands can make the
     * system Jacobian singular; generator-supported islands need not do so.
     */
    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::evaluateResidual()
    {
      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      const auto* w  = w_.getData();
      auto*       h  = h_.getData();

      if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
      {
        return status;
      }

      h_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::scatter()
    {
      const auto* h = h_.getData();

      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      if (bus1.canScatter())
      {
        bus1->Ir() += h[IR1];
        bus1->Ii() += h[II1];
      }

      if (bus2.canScatter())
      {
        bus2->Ir() += h[IR2];
        bus2->Ii() += h[II2];
      }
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
      tap_        = initial_values.readReal(InitialValue::tap).value_or(tap_);
      phase_      = initial_values.readReal(InitialValue::phase).value_or(phase_);
      trip1_      = initial_values.readReal(InitialValue::trip1).value_or(trip1_);
      trip2_      = initial_values.readReal(InitialValue::trip2).value_or(trip2_);
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);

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

      // Sample live voltages and trips without modifying the gathered inputs or outlets.
      auto currents = [this]()
      {
        std::array<ScalarT, Utilities::enum_size<BranchExternalVariables>()> w;
        std::array<ScalarT, Utilities::enum_size<BranchCouplingTerms>()>     h;
        readTerminalInputs(w.data());
        this->gatherInputs(ports_, w.data());
        evaluateCouplingResidual(y_.getData(), yp_.getData(), w.data(), h.data());
        return h;
      };

      monitor_->set(
          Variable::ir1,
          [currents]
          {
            return currents()[IR1];
          });
      monitor_->set(
          Variable::ii1,
          [currents]
          {
            return currents()[II1];
          });
      monitor_->set(
          Variable::im1,
          [currents]
          {
            const auto h = currents();
            return std::sqrt(h[IR1] * h[IR1] + h[II1] * h[II1]);
          });
      monitor_->set(
          Variable::p1,
          [this, currents]
          {
            const auto  h    = currents();
            const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
            const auto& vr1  = bus1->Vr();
            const auto& vi1  = bus1->Vi();
            return vr1 * h[IR1] + vi1 * h[II1];
          });
      monitor_->set(
          Variable::q1,
          [this, currents]
          {
            const auto  h    = currents();
            const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
            const auto& vr1  = bus1->Vr();
            const auto& vi1  = bus1->Vi();
            return vi1 * h[IR1] - vr1 * h[II1];
          });
      monitor_->set(
          Variable::ir2,
          [currents]
          {
            return currents()[IR2];
          });
      monitor_->set(
          Variable::ii2,
          [currents]
          {
            return currents()[II2];
          });
      monitor_->set(
          Variable::im2,
          [currents]
          {
            const auto h = currents();
            return std::sqrt(h[IR2] * h[IR2] + h[II2] * h[II2]);
          });
      monitor_->set(
          Variable::p2,
          [this, currents]
          {
            const auto  h    = currents();
            const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
            const auto& vr2  = bus2->Vr();
            const auto& vi2  = bus2->Vi();
            return vr2 * h[IR2] + vi2 * h[II2];
          });
      monitor_->set(
          Variable::q2,
          [this, currents]
          {
            const auto  h    = currents();
            const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
            const auto& vr2  = bus2->Vr();
            const auto& vi2  = bus2->Vi();
            return vi2 * h[IR2] - vr2 * h[II2];
          });
    }

    /// Cache the two-terminal and open-circuit admittances for the current tap and service status.
    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::setDerivedParameters()
    {
      const RealT denom = R_ * R_ + X_ * X_;
      if (!in_service_ || denom == ZERO<RealT> || tap_ <= ZERO<RealT>)
      {
        g11_ = b11_ = ZERO<RealT>;
        g12_ = b12_ = ZERO<RealT>;
        g21_ = b21_ = ZERO<RealT>;
        g22_ = b22_ = ZERO<RealT>;
        g1o_ = b1o_ = ZERO<RealT>;
        g2o_ = b2o_ = ZERO<RealT>;
        return;
      }

      using ComplexT = std::complex<RealT>;

      const RealT    inv_tap = ONE<RealT> / tap_;
      const ComplexT Ybr{R_ / denom, -X_ / denom};
      const ComplexT Ysh2{HALF<RealT> * G_, HALF<RealT> * B_};
      const ComplexT Ysh1 = Ysh2 + ComplexT{Gmag_, Bmag_};
      const ComplexT shift{std::cos(phase_), std::sin(phase_)};

      const auto Y11 = -Ybr * inv_tap * inv_tap - Ysh1;
      const auto Y12 = Ybr * shift * inv_tap;
      const auto Y21 = Ybr * std::conj(shift) * inv_tap;
      const auto Y22 = -Ybr - Ysh2;

      // Eliminate the open terminal at zero current. Expand det(Y) so the
      // series terms cancel exactly, even for a line with very small shunts.
      const auto det = Ybr * (Ysh1 + Ysh2 * inv_tap * inv_tap) + Ysh1 * Ysh2;
      const auto Y1o = Y22 == ZERO<RealT> ? ComplexT{} : det / Y22;
      const auto Y2o = Y11 == ZERO<RealT> ? ComplexT{} : det / Y11;

      g11_ = Y11.real();
      b11_ = Y11.imag();
      g12_ = Y12.real();
      b12_ = Y12.imag();
      g21_ = Y21.real();
      b21_ = Y21.imag();
      g22_ = Y22.real();
      b22_ = Y22.imag();
      g1o_ = Y1o.real();
      b1o_ = Y1o.imag();
      g2o_ = Y2o.real();
      b2o_ = Y2o.imag();
    }

  } // namespace PhasorDynamics
} // namespace GridKit
