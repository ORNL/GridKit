
#include <cmath>
#include <iostream>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    BusBase<scalar_type, index_type>::~BusBase() = default;

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* BusBase<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /*!
     * @brief Constructor for a phasor dynamics bus.
     *
     * The model is using current balance in Cartesian coordinates.
     *
     * @todo Arguments that should be passed to ModelEvaluatorImpl constructor:
     * - Number of equations = 2 (size_)
     * - Number of variables = 2 (size_)
     * - Number of quadratures = 0
     * - Number of optimization parameters = 0
     */
    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::Bus()
      : Vr_(0.0), Vi_(0.0)
    {
      size_ = 2;
    }

    /*!
     * @brief Bus constructor.
     *
     * This constructor sets initial values for active and reactive voltage.
     *
     * @todo Arguments that should be passed to ModelEvaluatorImpl constructor:
     * - Number of equations = 2 (size_)
     * - Number of variables = 2 (size_)
     * - Number of quadratures = 0
     * - Number of optimization parameters = 0
     */
    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::Bus(ScalarT Vr, ScalarT Vi)
      : Vr_(Vr), Vi_(Vi)
    {
      size_ = 2;
    }

    /**
     * @brief Construct a new Bus
     *
     * @param[in] data - structure with bus data
     */
    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::Bus(const ModelDataT& data)
    {
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Bus");

      Vr_ = initial_values.readReal(InitialValue::Vr).value_or(ONE<RealT>);
      Vi_ = initial_values.readReal(InitialValue::Vi).value_or(ZERO<RealT>);

      bus_id_        = data.bus_id;
      size_          = 2;
      monitor_       = std::make_unique<MonitorT>("Bus", data.name, data.monitored_variables);
      using Variable = typename ModelDataT::MonitorableVariables;
      monitor_->set(Variable::Vr, [this]
                    { return Vr(); });
      monitor_->set(Variable::Vi, [this]
                    { return Vi(); });
      monitor_->set(Variable::Vm, [this]
                    { return std::sqrt(Vr() * Vr() + Vi() * Vi()); });
      monitor_->set(Variable::Va, [this]
                    { return std::atan2(Vi(), Vr()); });
    }

    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::~Bus()
    {
      if (J_rows_buffer_ != nullptr)
      {
        delete[] J_rows_buffer_;
        delete[] J_cols_buffer_;
        delete[] J_vals_buffer_;
        J_rows_buffer_ = nullptr;
        J_cols_buffer_ = nullptr;
        J_vals_buffer_ = nullptr;
      }

      if (coo_jac_ != nullptr)
      {
        delete coo_jac_;
        coo_jac_ = nullptr;
      }
    }

    /*!
     * @brief Allocate bus storage and index maps.
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      size_t size = static_cast<size_t>(size_);

      tag_.resize(size);

      variable_indices_.resize(size);
      residual_indices_.resize(size);

      // Default variable and residual index mapping to local index
      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Set the bus ID
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::setBusID(IdxT bus_id)
    {
      bus_id_ = bus_id;
      return 0;
    }

    /**
     * @brief Schedule applying or clearing a fault to ground
     *
     * @param[in] status - true applies the fault, false clears it
     * @param[in] R - fault resistance [p.u.]
     * @param[in] X - fault reactance [p.u.]
     * @param[in] time - center of the change, no earlier than the previous event [s]
     * @param[in] transition_time - 10-90% rise time or 90-10% fall time [s]
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::setFault(bool status, RealT R, RealT X, RealT time, RealT transition_time)
    {
      if (status && !(ZERO<RealT> < R * R + X * X))
      {
        Log::error() << "Bus: fault impedance R + jX must be nonzero\n";
        return 1;
      }

      if (!(ZERO<RealT> < transition_time))
      {
        Log::error() << "Bus: fault transition time must be positive\n";
        return 1;
      }

      FaultEvent event{};
      event.time = time;
      // The sigmoid takes 2 ln(9) / MU to go from 10% to 90%
      event.rate = 2.0 * std::log(9.0) / (Math::MU<RealT> * transition_time);
      if (status)
      {
        event.g = R / (X * X + R * R);
        event.b = -X / (X * X + R * R);
      }
      fault_events_.push_back(event);
      return 0;
    }

    /**
     * @brief Evaluate the fault admittance at time `t`
     *
     * Each event moves the admittance from its present value toward its own, so
     * overlapping events never overshoot.
     */
    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::updateTime(RealT t, RealT /* a */)
    {
      fault_g_ = 0.0;
      fault_b_ = 0.0;
      for (const auto& event : fault_events_)
      {
        const RealT fraction  = Math::sigmoid(event.rate * (t - event.time));
        fault_g_             += fraction * (event.g - fault_g_);
        fault_b_             += fraction * (event.b - fault_b_);
      }
    }

    /*!
     * @brief Bus variables are algebraic.
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::tagDifferentiable()
    {
      tag_[0] = false;
      tag_[1] = false;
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
    int Bus<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /*!
     * @brief initialize method sets bus variables to stored initial values.
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::initialize()
    {
      auto* y  = y_.getData();
      auto* yp = yp_.getData();

      y[0]  = Vr_;
      y[1]  = Vi_;
      yp[0] = 0.0;
      yp[1] = 0.0;

      y_.setDataUpdated();
      yp_.setDataUpdated();

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }

      return 0;
    }

    /*!
     * @brief Reset the current balance to the fault current.
     *
     * @warning This implementation assumes bus residuals are always evaluated
     * _before_ component model residuals.
     *
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateResidual()
    {
      auto* f = f_.getData();

      f[0] = -(fault_g_ * Vr() - fault_b_ * Vi());
      f[1] = -(fault_b_ * Vr() + fault_g_ * Vi());
      f_.setDataUpdated();
      return 0;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
