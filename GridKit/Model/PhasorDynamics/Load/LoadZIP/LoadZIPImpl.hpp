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
     * Model size:
     * - Number of equations = 0
     * - Number of internal variables = 0
     */
    template <typename scalar_type, typename index_type>
    LoadZIP<scalar_type, index_type>::LoadZIP(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_         = 0;
      current_size_ = bus_ports_.sizeCurrents();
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

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      alphaI_ = parameters.readReal(Parameter::alphaI).value_or(alphaI_);
      alphaP_ = parameters.readReal(Parameter::alphaP).value_or(alphaP_);

      setDerivedParams();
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

    /*!
     * @brief allocate method computes sparsity pattern of the Jacobian.
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::allocate()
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
    int LoadZIP<scalar_type, index_type>::initialize()
    {
      const ScalarT vr = Vr();
      const ScalarT vi = Vi();

      const RealT vm0 = static_cast<RealT>(std::sqrt(vr * vr + vi * vi));
      if (!(vm0 > RealT{0}) || !std::isfinite(vm0))
      {
        return 1;
      }
      Vnom_ = vm0;

      G_ = -(static_cast<RealT>(vr) * ir_ + static_cast<RealT>(vi) * ii_) / (Vnom_ * Vnom_);
      B_ = (static_cast<RealT>(vi) * ir_ - static_cast<RealT>(vr) * ii_) / (Vnom_ * Vnom_);
      this->markAdmittanceChanged();

      return 0;
    }

    /**
     * \brief Identify differential variables.
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    /**
     * @brief The load has no variables, so no tolerances.
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    /**
     * @brief Bus residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZIP<scalar_type, index_type>::evaluateBusResidual(
        [[maybe_unused]] const ScalarT* y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        ScalarT*                        h)
    {
      const ScalarT Vr    = wb[0];
      const ScalarT Vi    = wb[1];
      const RealT   Vnom2 = Vnom_ * Vnom_;
      const ScalarT V2    = Vr * Vr + Vi * Vi;
      const ScalarT V     = std::sqrt(V2);
      const ScalarT zip   = alphaZ_ + alphaI_ * Vnom_ / V + alphaP_ * Vnom2 / V2;

      h[0] = -(G_ * Vr - B_ * Vi) * zip;
      h[1] = -(G_ * Vi + B_ * Vr) * zip;

      return 0;
    }

    /**
     * @brief Residual contribution of the load to the bus.
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      evaluateBusResidual(y_.getData(), yp_.getData(), wb, h_.getData());

      return 0;
    }

    /// Current into the bus at the present bus voltage.
    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::terminalCurrent(ScalarT& Ir, ScalarT& Ii)
    {
      const ScalarT wb[2] = {Vr(), Vi()};
      ScalarT       h[2];
      evaluateBusResidual(y_.getData(), yp_.getData(), wb, h);
      Ir = h[0];
      Ii = h[1];
    }

    /// A pure constant-impedance ZIP load drawing current from a bus with a residual row.
    template <typename scalar_type, typename index_type>
    bool LoadZIP<scalar_type, index_type>::admittanceStamps(
        std::vector<typename Component<ScalarT, IdxT>::StampT>& stamps)
    {
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

      if (alphaI_ != ZERO<RealT> || alphaP_ != ZERO<RealT> || bus->size() == 0)
      {
        return false;
      }

      stamps.push_back({bus->getResidualIndices()[0], bus->getVariableIndices()[0], -G_, -B_});
      return true;
    }

    /**
     * @brief Derived parameters
     *
     */
    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::setDerivedParams()
    {
      alphaZ_ = ONE<RealT> - alphaI_ - alphaP_;
      this->markAdmittanceChanged();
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

      monitor_->set(Variable::ir, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(Ir, Ii);
                      return Ir; });
      monitor_->set(Variable::ii, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(Ir, Ii);
                      return Ii; });
      monitor_->set(Variable::im, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(Ir, Ii);
                      return std::sqrt(Ir * Ir + Ii * Ii); });
      monitor_->set(Variable::p, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(Ir, Ii);
                      return Vr() * Ir + Vi() * Ii; });
      monitor_->set(Variable::q, [this]
                    {
                      ScalarT Ir;
                      ScalarT Ii;
                      terminalCurrent(Ir, Ii);
                      return Vi() * Ir - Vr() * Ii; });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
