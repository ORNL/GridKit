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
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
      using Parameter = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "LoadZ");

      R_ = reader.readReal(Parameter::R).value_or(R_);
      X_ = reader.readReal(Parameter::X).value_or(X_);

      size_ = 2;
      setDerivedParams();
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValue = typename ModelDataT::InitialValues;
      const Model::InitialValueReader initial_values(data, "LoadZ");

      this->has_initial_values_ = false;
      ir_                       = initial_values.requireReal(InitialValue::ir);
      ii_                       = initial_values.requireReal(InitialValue::ii);
      this->has_initial_values_ = true;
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

    /// Solve the internal steady state at the supplied boundary values.
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::initialize()
    {
      if (!this->allocated_ || !this->verifyAndLog())
      {
        return 1;
      }

      const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
      const ScalarT vr   = bus->initialVr();
      const ScalarT vi   = bus->initialVi();
      const ScalarT wb[] = {vr, vi};

      const ScalarT ir  = this->has_initial_values_ ? ScalarT{ir_} : -(g_ * vr - b_ * vi);
      const ScalarT ii  = this->has_initial_values_ ? ScalarT{ii_} : -(b_ * vr + g_ * vi);
      const ScalarT y[] = {ScalarT{ir}, ScalarT{ii}};

      return this->finishInitialization(*this, y, wb, nullptr);
    }

    template <typename scalar_type, typename index_type>
    template <class State>
    void LoadZ<scalar_type, index_type>::steadyState(State& state) const
    {
      using V       = typename ModelDataT::InitialValues;
      const auto& t = state.terminal(0, V::ir, V::ii);
      state.add("ir", [this](double ir, double vr, double vi)
                { return ir + g_ * vr - b_ * vi; },
                V::ir,
                t.vr,
                t.vi);
      state.add("ii", [this](double ii, double vr, double vi)
                { return ii + b_ * vr + g_ * vi; },
                V::ii,
                t.vr,
                t.vi);
    }

    /**
     * \brief Identify differential variables.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::tagDifferentiable()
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
    int LoadZ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Bus residual
     *
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) int LoadZ<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const ScalarT Ir = y[0];
      const ScalarT Ii = y[1];
      h[0]             = Ir;
      h[1]             = Ii;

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
        const ScalarT*                  wb,
        ScalarT*                        f)
    {
      const ScalarT Vr = wb[0];
      const ScalarT Vi = wb[1];
      const ScalarT Ir = y[0];
      const ScalarT Ii = y[1];
      f[0]             = Ir + g_ * Vr - b_ * Vi;
      f[1]             = Ii + b_ * Vr + g_ * Vi;

      return 0;
    }

    /**
     * @brief Residual contribution of the load is pushed to the bus.
     *
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();
      auto*       h  = h_.getData();
      evaluateInternalResidual(y, yp, wb, f);
      evaluateBusResidual(y, yp, wb, h);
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

      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[0] + Vi() * y_.getData()[1]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[0] - Vr() * y_.getData()[1]; });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
