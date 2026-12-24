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
     * System sizes:
     * - Number of equations = 2
     * - Number of independent variables = 2
     */
    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::LoadZ(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<LoadZInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<LoadZExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<LoadZCouplingTerms>());

      initializeParameters(data);
      setDerivedParams();
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;
      const Model::InitialValueReader initial_values(data, "LoadZ");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);

      const Model::ParameterReader reader(data, "LoadZ");

      R_ = reader.readReal(Parameter::R).value_or(R_);
      X_ = reader.readReal(Parameter::X).value_or(X_);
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

    /**
     * Initialization of the load model
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::initialize()
    {
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      const auto& vr  = bus->Vr();
      const auto& vi  = bus->Vi();
      ScalarT     ir  = -(g_ * vr - b_ * vi);
      ScalarT     ii  = -(b_ * vr + g_ * vi);

      auto* y  = y_.getData();
      auto* yp = yp_.getData();

      y[Y_IR]  = ir;
      y[Y_II]  = ii;
      yp[Y_IR] = 0.0;
      yp[Y_II] = 0.0;

      y_.setDataUpdated();
      yp_.setDataUpdated();

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }

      return 0;
    }

    /**
     * \brief Identify differential variables.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::tagDifferentiable()
    {
      tag_[Y_IR] = false;
      tag_[Y_II] = false;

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
    int LoadZ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Coupling residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZ<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* w,
        ScalarT*                        h)
    {
      h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
      h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
      return 0;
    }

    /**
     * @brief Internal residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZ<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT Vr = w[VR];
      const ScalarT Vi = w[VI];
      const ScalarT Ir = y[Y_IR];
      const ScalarT Ii = y[Y_II];

      f[Y_IR] = Ir + g_ * Vr - b_ * Vi;
      f[Y_II] = Ii + b_ * Vr + g_ * Vi;

      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::setIndices()
    {
      h_indices_.setToConst(INVALID_INDEX<IdxT>);

      auto* w_indices = w_indices_.getData();
      auto* h_indices = h_indices_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);

      w_indices_.setDataUpdated();
      h_indices_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::gather()
    {
      auto* w = w_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      w[VR] = bus->Vr();
      w[VI] = bus->Vi();

      w_.setDataUpdated();
    }

    /**
     * @brief Evaluate the load equations and the bus current.
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::evaluateResidual()
    {
      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      const auto* w  = w_.getData();
      auto*       f  = f_.getData();
      auto*       h  = h_.getData();

      if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
      {
        return status;
      }

      if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
      {
        return status;
      }

      f_.setDataUpdated();
      h_.setDataUpdated();

      return 0;
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::scatter()
    {
      const auto* h = h_.getData();

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      if (bus.canScatter())
      {
        bus->Ir() += h[H_IR];
        bus->Ii() += h[H_II];
      }
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::setDerivedParams()
    {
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

      monitor_->set(
          Variable::p,
          [this]
          {
            const auto* y   = y_.getData();
            const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
            const auto& vr  = bus->Vr();
            const auto& vi  = bus->Vi();
            return vr * y[Y_IR] + vi * y[Y_II];
          });
      monitor_->set(
          Variable::q,
          [this]
          {
            const auto* y   = y_.getData();
            const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
            const auto& vr  = bus->Vr();
            const auto& vi  = bus->Vi();
            return vi * y[Y_IR] - vr * y[Y_II];
          });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
