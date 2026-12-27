
#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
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
     * @brief Constructor for an infinite (slack) bus.
     *
     * The model is using current balance in Cartesian coordinates.
     *
     * Arguments to be passed to BusBase:
     * - Number of equations = 0 (size_)
     * - Number of variables = 0 (size_)
     */
    template <typename scalar_type, typename index_type>
    BusInfinite<scalar_type, index_type>::BusInfinite()
    {
      size_ = 0;
    }

    /*!
     * @brief BusInfinite constructor.
     *
     * This constructor sets initial values for active and reactive voltage.
     *
     * Arguments to be passed to BusBase:
     * - Number of equations = 0 (size_)
     * - Number of variables = 0 (size_)
     */
    template <typename scalar_type, typename index_type>
    BusInfinite<scalar_type, index_type>::BusInfinite(ScalarT Vr, ScalarT Vi)
      : Vr_(Vr), Vi_(Vi)
    {
      size_ = 0;
    }

    /**
     * @brief Construct a new BusInfinite
     *
     * Arguments to be set in BusBase:
     * - Number of equations = 0 (size_)
     * - Number of variables = 0 (size_)

     * @param[in] data - structure with bus data
     */
    template <typename scalar_type, typename index_type>
    BusInfinite<scalar_type, index_type>::BusInfinite(const ModelDataT& data)
    {
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "BusInfinite");

      Vr_ = initial_values.readReal(InitialValue::Vr).value_or(ONE<RealT>);
      Vi_ = initial_values.readReal(InitialValue::Vi).value_or(ZERO<RealT>);

      bus_id_        = data.bus_id;
      size_          = 0;
      monitor_       = std::make_unique<MonitorT>("Bus", data.name, data.monitored_variables);
      using Variable = typename ModelDataT::MonitorableVariables;
      monitor_->set(Variable::Vr, [this]
                    { return this->getVoltage().first; });
      monitor_->set(Variable::Vi, [this]
                    { return this->getVoltage().second; });
      monitor_->set(Variable::Vm, [this]
                    {
                      const auto [vr, vi] = this->getVoltage();
                      return std::sqrt(vr * vr + vi * vi); });
      monitor_->set(Variable::Va, [this]
                    {
                      const auto [vr, vi] = this->getVoltage();
                      return std::atan2(vi, vr); });
    }

    template <typename scalar_type, typename index_type>
    BusInfinite<scalar_type, index_type>::~BusInfinite()
    {
      if (coo_jac_ != nullptr)
      {
        delete coo_jac_;
        coo_jac_ = nullptr;
      }
    }

    /**
     * @brief Set the bus ID
     */
    template <typename scalar_type, typename index_type>
    int BusInfinite<scalar_type, index_type>::setBusID(IdxT bus_id)
    {
      bus_id_ = bus_id;
      return 0;
    }

    /*!
     * @brief Allocate bus storage and index maps.
     */
    template <typename scalar_type, typename index_type>
    int BusInfinite<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();

      h_[0] = 0.0;
      h_[1] = 0.0;
      return 0;
    }

    /**
     * @brief Tag differentiable variables
     */
    template <typename scalar_type, typename index_type>
    int BusInfinite<scalar_type, index_type>::tagDifferentiable()
    {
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
    int BusInfinite<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    /*!
     * @brief initialize method sets bus variables to stored initial values.
     */
    template <typename scalar_type, typename index_type>
    int BusInfinite<scalar_type, index_type>::initialize()
    {
      h_[0] = 0.0;
      h_[1] = 0.0;
      return 0;
    }

    /// This bus has no local equations.
    template <typename scalar_type, typename index_type>
    int BusInfinite<scalar_type, index_type>::evaluateResidual()
    {
      return 0;
    }

    /**
     * @brief There is no Jacobian for slack variables
     *
     * @return int - error code
     */
    template <typename scalar_type, typename index_type>
    int BusInfinite<scalar_type, index_type>::evaluateJacobian()
    {
      if (coo_jac_ == nullptr)
      {
        nnz_     = 0;
        coo_jac_ = new CooMatrixT(0, 0, 0);
      }
      return 0;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
