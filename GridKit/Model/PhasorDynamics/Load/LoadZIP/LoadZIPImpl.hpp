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
      : ComponentT(std::type_identity<LoadZIP>{}),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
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

      ir_ = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_ = initial_values.readReal(InitialValue::ii).value_or(ii_);

      ScalarT* p = p_.getData();

      p[static_cast<size_t>(Parameter::alphaI)] = parameters.readReal(Parameter::alphaI).value_or(ZERO<RealT>);
      p[static_cast<size_t>(Parameter::alphaP)] = parameters.readReal(Parameter::alphaP).value_or(ZERO<RealT>);

      setDerivedParameters(p);
    }

    /**
     * @brief Compute the constant-impedance fraction
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline void LoadZIP<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
    {
      ScalarT* d = p + Utilities::enum_size<LoadZIPParameters>();

      d[static_cast<size_t>(LoadZIPDerivedParameters::alphaZ)] = ONE<RealT> - p[static_cast<size_t>(LoadZIPParameters::alphaI)] - p[static_cast<size_t>(LoadZIPParameters::alphaP)];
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

      tag_.resize(size);

      variable_indices_.resize(size);
      residual_indices_.resize(size);

      // Default variable and residual index mapping to local index
      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      // Resize coupling data
      wb_.resize(2);
      h_.resize(2);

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

      auto* y  = y_.getData();
      auto* yp = yp_.getData();

      y[0]  = ir_;
      y[1]  = ii_;
      yp[0] = 0.0;
      yp[1] = 0.0;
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
    int LoadZIP<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Bus residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZIP<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        [[maybe_unused]] const ScalarT* p,
        ScalarT*                        h) const
    {
      const ScalarT Ir = y[0];
      const ScalarT Ii = y[1];
      h[0]             = Ir;
      h[1]             = Ii;

      return 0;
    }

    /**
     * @brief Residual contribution of the load is pushed to the bus.
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();
      auto*       h  = h_.getData();
      evaluateInternalResidual(y, yp, wb, nullptr, p_.getData(), f);
      evaluateBusResidual(y, yp, wb, p_.getData(), h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }
      f_.setDataUpdated();

      return 0;
    }

    /**
     * @brief Internal residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZIP<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        [[maybe_unused]] const ScalarT* ws,
        const ScalarT*                  p,
        ScalarT*                        f) const
    {
      const ScalarT* d = p + Utilities::enum_size<LoadZIPParameters>();

      const ScalarT alphaI = p[static_cast<size_t>(LoadZIPParameters::alphaI)];
      const ScalarT alphaP = p[static_cast<size_t>(LoadZIPParameters::alphaP)];

      const ScalarT alphaZ = d[static_cast<size_t>(LoadZIPDerivedParameters::alphaZ)];

      const ScalarT Vr    = wb[0];
      const ScalarT Vi    = wb[1];
      const ScalarT Ir    = y[0];
      const ScalarT Ii    = y[1];
      const RealT   Vnom2 = Vnom_ * Vnom_;
      const ScalarT V2    = Vr * Vr + Vi * Vi;
      const ScalarT V     = std::sqrt(V2);
      const ScalarT zip   = alphaZ + alphaI * Vnom_ / V + alphaP * Vnom2 / V2;

      f[0] = Ir + (G_ * Vr - B_ * Vi) * zip;
      f[1] = Ii + (G_ * Vi + B_ * Vr) * zip;

      return 0;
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
                    { return y_.getData()[0]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[1]; });
      monitor_->set(Variable::im, [this]
                    { return std::sqrt(y_.getData()[0] * y_.getData()[0] + y_.getData()[1] * y_.getData()[1]); });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[0] + Vi() * y_.getData()[1]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[0] - Vr() * y_.getData()[1]; });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
