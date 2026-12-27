/**
 * @file BranchImpl.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Definition of a phasor dynamics branch model.
 *
 * The model uses Cartesian coordinates.
 *
 */

#include <array>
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
      setDerivedParams();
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
      if (ports_.in.template get<BranchSignalInputs::trip1>() || ports_.in.template get<BranchSignalInputs::trip2>())
      {
        setDerivedParams();
      }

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

      bus_ports_.verify(checks, this->parent_);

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

      if (auto port = ports_.in.template get<BranchSignalInputs::trip1>())
      {
        checks.check(port.linked(), "trip1 requires a linked source");
        checks.check(in_service_ == 0 || g11_ != 0 || b11_ != 0, "trip1 requires nonzero Y11");
      }
      if (auto port = ports_.in.template get<BranchSignalInputs::trip2>())
      {
        checks.check(port.linked(), "trip2 requires a linked source");
        checks.check(in_service_ == 0 || g22_ != 0 || b22_ != 0, "trip2 requires nonzero Y22");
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

      h[IR1] = u12 * ir1 + u1 * (ONE<RealT> - u2) * (g1o_ * Vr1 - b1o_ * Vi1);
      h[II1] = u12 * ii1 + u1 * (ONE<RealT> - u2) * (b1o_ * Vr1 + g1o_ * Vi1);
      h[IR2] = u12 * ir2 + u2 * (ONE<RealT> - u1) * (g2o_ * Vr2 - b2o_ * Vi2);
      h[II2] = u12 * ii2 + u2 * (ONE<RealT> - u1) * (b2o_ * Vr2 + g2o_ * Vi2);

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Branch<scalar_type, index_type>::setSignalIndices()
    {
      w_indices_.setToConst(INVALID_INDEX<IdxT>);

      auto* w_indices = w_indices_.getData();
      auto* h_indices = h_indices_.getData();

      const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
      const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();

      bus1.setVoltageIndices(&w_indices[VR1]);
      bus2.setVoltageIndices(&w_indices[VR2]);

      if (auto port = ports_.in.template get<BranchSignalInputs::trip1>())
      {
        w_indices[TRIP1] = port.getSignalIndex();
      }
      if (auto port = ports_.in.template get<BranchSignalInputs::trip2>())
      {
        w_indices[TRIP2] = port.getSignalIndex();
      }

      // Published currents retain their own signal indices, even at a shared bus.
      for (auto output : Utilities::enum_values<BranchSignalOutputs>())
      {
        if (!ports_.out[output])
        {
          const auto  i   = static_cast<size_t>(output);
          const auto& bus = i < IR2 ? bus1 : bus2;
          h_indices[i]    = bus->size() == 0 ? INVALID_INDEX<IdxT> : bus->getResidualIndex(static_cast<IdxT>(i % 2));
        }
      }

      w_indices_.setDataUpdated();
      h_indices_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Branch<scalar_type, index_type>::gather()
    {
      auto* w = w_.getData();

      const auto [vr1, vi1] = bus_ports_.template get<ModelDataT::Buses::bus1>()->getVoltage();
      const auto [vr2, vi2] = bus_ports_.template get<ModelDataT::Buses::bus2>()->getVoltage();

      w[VR1]   = vr1;
      w[VI1]   = vi1;
      w[VR2]   = vr2;
      w[VI2]   = vi2;
      w[TRIP1] = 0;
      w[TRIP2] = 0;

      if (auto port = ports_.in.template get<BranchSignalInputs::trip1>())
      {
        w[TRIP1] = port.readSignal();
      }
      if (auto port = ports_.in.template get<BranchSignalInputs::trip2>())
      {
        w[TRIP2] = port.readSignal();
      }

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

      evaluateCouplingResidual(y, yp, w, h);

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

      R_     = parameters.readReal(Parameter::R).value_or(R_);
      X_     = parameters.readReal(Parameter::X).value_or(X_);
      G_     = parameters.readReal(Parameter::G).value_or(G_);
      B_     = parameters.readReal(Parameter::B).value_or(B_);
      Gmag_  = parameters.readReal(Parameter::Gmag).value_or(Gmag_);
      Bmag_  = parameters.readReal(Parameter::Bmag).value_or(Bmag_);
      tap_   = initial_values.readReal(InitialValue::tap).value_or(tap_);
      phase_ = initial_values.readReal(InitialValue::phase).value_or(phase_);

      if (!initial_values.readBool(InitialValue::in_service).value_or(true))
      {
        in_service_ = ZERO<RealT>;
      }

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

      // Monitors can sample a new voltage before the next residual evaluation.
      auto currents = [this]()
      {
        const auto [vr1, vi1] = bus_ports_.template get<ModelDataT::Buses::bus1>()->getVoltage();
        const auto [vr2, vi2] = bus_ports_.template get<ModelDataT::Buses::bus2>()->getVoltage();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();

        std::array<ScalarT, Utilities::enum_size<BranchExternalVariables>()> w = {vr1, vi1, vr2, vi2};
        if (auto port = ports_.in.template get<BranchSignalInputs::trip1>())
        {
          w[TRIP1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BranchSignalInputs::trip2>())
        {
          w[TRIP2] = port.readSignal();
        }

        std::array<ScalarT, Utilities::enum_size<BranchCouplingTerms>()> h;

        evaluateCouplingResidual(y, yp, w.data(), h.data());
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
            const auto h          = currents();
            const auto [vr1, vi1] = bus_ports_.template get<ModelDataT::Buses::bus1>()->getVoltage();
            return vr1 * h[IR1] + vi1 * h[II1];
          });
      monitor_->set(
          Variable::q1,
          [this, currents]
          {
            const auto h          = currents();
            const auto [vr1, vi1] = bus_ports_.template get<ModelDataT::Buses::bus1>()->getVoltage();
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
            const auto h          = currents();
            const auto [vr2, vi2] = bus_ports_.template get<ModelDataT::Buses::bus2>()->getVoltage();
            return vr2 * h[IR2] + vi2 * h[II2];
          });
      monitor_->set(
          Variable::q2,
          [this, currents]
          {
            const auto h          = currents();
            const auto [vr2, vi2] = bus_ports_.template get<ModelDataT::Buses::bus2>()->getVoltage();
            return vi2 * h[IR2] - vr2 * h[II2];
          });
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

      // An out-of-service branch has zero admittance
      g11_ *= in_service_;
      b11_ *= in_service_;
      g12_ *= in_service_;
      b12_ *= in_service_;
      g21_ *= in_service_;
      b21_ *= in_service_;
      g22_ *= in_service_;
      b22_ *= in_service_;

      // Eliminate the open end at zero current, retaining the connected shunts.
      const std::complex<RealT> Y11{g11_, b11_};
      const std::complex<RealT> Y12{g12_, b12_};
      const std::complex<RealT> Y21{g21_, b21_};
      const std::complex<RealT> Y22{g22_, b22_};
      if (ports_.in.template get<BranchSignalInputs::trip2>() && Y22 != ZERO<RealT>)
      {
        const auto Y1o = Y11 - Y12 * Y21 / Y22;
        g1o_           = Y1o.real();
        b1o_           = Y1o.imag();
      }
      if (ports_.in.template get<BranchSignalInputs::trip1>() && Y11 != ZERO<RealT>)
      {
        const auto Y2o = Y22 - Y21 * Y12 / Y11;
        g2o_           = Y2o.real();
        b2o_           = Y2o.imag();
      }
    }

  } // namespace PhasorDynamics
} // namespace GridKit
