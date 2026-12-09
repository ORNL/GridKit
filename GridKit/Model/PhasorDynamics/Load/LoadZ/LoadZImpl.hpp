#pragma once

#include <algorithm>
#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Constructor for a constant-impedance load
     *
     * Model size:
     * - Number of equations = 0
     * - Number of internal variables = 0
     */
    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::LoadZ(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      using Parameter = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "LoadZ");

      R_ = reader.readReal(Parameter::R).value_or(R_);
      X_ = reader.readReal(Parameter::X).value_or(X_);

      size_         = 0;
      current_size_ = bus_ports_.sizeCurrents();
      setDerivedParams();
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::~LoadZ()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /*!
     * @brief allocate method computes sparsity pattern of the Jacobian.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }

      auto size = static_cast<size_t>(size_); // avoid compiler warnings

      variable_indices_.resize(size);
      residual_indices_.resize(size);

      wb_.resize(2);
      bus_ports_.connectCurrents(current_offset_);

      allocated_ = true;
      return 0;
    }

    /**
     * Initialization of the load model
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::initialize()
    {
      return 0;
    }

    /**
     * \brief Identify differential variables.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    /**
     * @brief The load has no variables, so no tolerances.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    /**
     * @brief Bus residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZ<scalar_type, index_type>::evaluateBusResidual(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        ScalarT*                        h)
    {
      const ScalarT Vr = wb[0];
      const ScalarT Vi = wb[1];
      h[0]             = -(g_ * Vr - b_ * Vi);
      h[1]             = -(b_ * Vr + g_ * Vi);

      return 0;
    }

    /**
     * @brief Residual contribution of the load to the bus.
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      evaluateBusResidual(y_.getData(), yp_.getData(), wb, h_.getData());

      return 0;
    }

    /// A constant-impedance load drawing current from a bus with a residual row.
    template <typename scalar_type, typename index_type>
    bool LoadZ<scalar_type, index_type>::admittanceStamps(
        std::vector<typename Component<ScalarT, IdxT>::StampT>& stamps)
    {
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      if (bus->size() == 0)
      {
        return false;
      }

      stamps.push_back({bus->getResidualIndices()[0], bus->getVariableIndices()[0], -g_, -b_});
      return true;
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::setDerivedParams()
    {
      this->markAdmittanceChanged();

      b_ = -X_ / (R_ * R_ + X_ * X_);
      g_ = R_ / (R_ * R_ + X_ * X_);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LoadZ<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::p, [this]
                    { return -g_ * (Vr() * Vr() + Vi() * Vi()); });
      monitor_->set(Variable::q, [this]
                    { return b_ * (Vr() * Vr() + Vi() * Vi()); });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
