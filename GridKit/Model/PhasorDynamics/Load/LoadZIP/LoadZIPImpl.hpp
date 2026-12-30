#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIP.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Constructor for a zip load
     *
     * System sizes:
     * - Number of equations = 2
     * - Number of independent variables = 2
     */
    template <typename scalar_type, typename index_type>
    LoadZIP<scalar_type, index_type>::LoadZIP(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<LoadZIPInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<LoadZIPExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<LoadZIPCouplingTerms>());

      initializeParameters(data);
      setDerivedParams();
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    LoadZIP<scalar_type, index_type>::~LoadZIP()
    {
    }

    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter    = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::ParameterReader    parameters(data, "LoadZIP");
      const Model::InitialValueReader initial_values(data, "LoadZIP");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      shed_       = initial_values.readReal(InitialValue::shed).value_or(shed_);

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      alphaI_ = parameters.readReal(Parameter::alphaI).value_or(alphaI_);
      alphaP_ = parameters.readReal(Parameter::alphaP).value_or(alphaP_);
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * Initialization of the load model
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::initialize()
    {
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      const auto& vr  = bus->Vr();
      const auto& vi  = bus->Vi();

      const RealT vm0 = static_cast<RealT>(std::sqrt(vr * vr + vi * vi));
      if (!(vm0 > RealT{0}) || !std::isfinite(vm0))
      {
        return 1;
      }
      Vnom_ = vm0;

      G_ = -(static_cast<RealT>(vr) * ir_ + static_cast<RealT>(vi) * ii_) / (Vnom_ * Vnom_);
      B_ = (static_cast<RealT>(vi) * ir_ - static_cast<RealT>(vr) * ii_) / (Vnom_ * Vnom_);

      auto* y  = y_.getData();
      auto* yp = yp_.getData();

      w_.getData()[SHED] = shed_;
      w_.setDataUpdated();

      y[Y_IR]  = ir_;
      y[Y_II]  = ii_;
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
    int LoadZIP<scalar_type, index_type>::tagDifferentiable()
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
    int LoadZIP<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Coupling residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZIP<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  w,
        ScalarT*                        h)
    {
      const ScalarT connected = ONE<RealT> - w[SHED];

      h[H_IR] = connected * y[Y_IR];
      h[H_II] = connected * y[Y_II];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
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
    void LoadZIP<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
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
    int LoadZIP<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::scatter()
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
     * @brief Internal residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZIP<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* w,
        ScalarT*       f)
    {
      const ScalarT Vr    = w[VR];
      const ScalarT Vi    = w[VI];
      const ScalarT Ir    = y[Y_IR];
      const ScalarT Ii    = y[Y_II];
      const RealT   Vnom2 = Vnom_ * Vnom_;
      const ScalarT V2    = Vr * Vr + Vi * Vi;
      const ScalarT V     = std::sqrt(V2);
      const ScalarT zip   = alphaZ_ + alphaI_ * Vnom_ / V + alphaP_ * Vnom2 / V2;

      f[Y_IR] = Ir + (G_ * Vr - B_ * Vi) * zip;
      f[Y_II] = Ii + (G_ * Vi + B_ * Vr) * zip;

      return 0;
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::setDerivedParams()
    {
      alphaZ_ = ONE<RealT> - alphaI_ - alphaP_;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LoadZIP<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(
          Variable::ir,
          [this]
          {
            const auto*   y         = y_.getData();
            const ScalarT connected = ONE<RealT> - w_.getData()[SHED];
            return connected * y[Y_IR];
          });
      monitor_->set(
          Variable::ii,
          [this]
          {
            const auto*   y         = y_.getData();
            const ScalarT connected = ONE<RealT> - w_.getData()[SHED];
            return connected * y[Y_II];
          });
      monitor_->set(
          Variable::im,
          [this]
          {
            const auto*   y         = y_.getData();
            const ScalarT connected = ONE<RealT> - w_.getData()[SHED];
            return connected * std::sqrt(y[Y_IR] * y[Y_IR] + y[Y_II] * y[Y_II]);
          });
      monitor_->set(
          Variable::p,
          [this]
          {
            const auto*   y         = y_.getData();
            const ScalarT connected = ONE<RealT> - w_.getData()[SHED];
            const auto&   bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
            const auto&   vr        = bus->Vr();
            const auto&   vi        = bus->Vi();
            return connected * (vr * y[Y_IR] + vi * y[Y_II]);
          });
      monitor_->set(
          Variable::q,
          [this]
          {
            const auto*   y         = y_.getData();
            const ScalarT connected = ONE<RealT> - w_.getData()[SHED];
            const auto&   bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
            const auto&   vr        = bus->Vr();
            const auto&   vi        = bus->Vi();
            return connected * (vi * y[Y_IR] - vr * y[Y_II]);
          });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
