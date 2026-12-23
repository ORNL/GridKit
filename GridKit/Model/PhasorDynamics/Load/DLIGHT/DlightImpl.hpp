/**
 * @file DlightImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DLIGHT load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/DLIGHT/Dlight.hpp>
#include <GridKit/Model/PhasorDynamics/Load/DLIGHT/DlightData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a DLIGHT load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Dlight<scalar_type, index_type>::Dlight(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<DlightInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Dlight<scalar_type, index_type>::~Dlight()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<size_t>(size_);

      tag_.assign(size, false);
      variable_indices_.resize(size);
      residual_indices_.resize(size);

      wb_.resize(2);
      wb_.setToZero();
      h_.resize(2);
      h_.setToZero();

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the DLIGHT configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Dlight<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Dlight");

      bus_ports_.verify(checks);

      checks.check(ZERO<RealT> <= Vext_ && Vext_ < Vbreak_, "Vext must be non-negative and less than Vbreak");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::initialize()
    {
      const auto LIT = static_cast<size_t>(DlightInternalVariables::LIT);
      const auto IR  = static_cast<size_t>(DlightInternalVariables::IR);
      const auto II  = static_cast<size_t>(DlightInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Dlight: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
      if (!ret)
      {
        Log::error() << "Dlight: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Dlight: initial bus voltage must be nonzero\n";
        return 1;
      }

      ret = ec > Vbreak_;
      if (!ret)
      {
        Log::error() << "Dlight: initial voltage must be above Vbreak\n";
        return 1;
      }

      const RealT lit = Math::linseg(ec, Vext_, Vbreak_, ONE<RealT>);
      Pload_          = -(vr * ir + vi * ii) / (lit * std::pow(ec, Pcoeff_));
      Qload_          = -(vi * ir - vr * ii) / (lit * std::pow(ec, Qcoeff_));

      y[LIT] = lit;
      y[IR]  = ir;
      y[II]  = ii;

      y_.setDataUpdated();
      yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }

      return 0;
    }

    /**
     * @brief Identify the differential variables
     */
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::tagDifferentiable()
    {
      const auto LIT = static_cast<size_t>(DlightInternalVariables::LIT);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[LIT] = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, f);
      f_.setDataUpdated();

      auto* h = h_.getData();
      evaluateBusResidual(y, yp, wb, h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Dlight<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /**
     * @brief Evaluate the internal residual
     *
     * The body is free of branches so sparse automatic differentiation sees a fixed structure.
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Dlight<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto LIT = static_cast<size_t>(DlightInternalVariables::LIT);
      const auto IR  = static_cast<size_t>(DlightInternalVariables::IR);
      const auto II  = static_cast<size_t>(DlightInternalVariables::II);

      const ScalarT lit = y[LIT];
      const ScalarT ir  = y[IR];
      const ScalarT ii  = y[II];

      const ScalarT lit_dot = yp[LIT];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT v2 = vr * vr + vi * vi;
      const ScalarT p  = Pload_ * lit * std::exp(HALF<RealT> * Pcoeff_ * std::log(v2));
      const ScalarT q  = Qload_ * lit * std::exp(HALF<RealT> * Qcoeff_ * std::log(v2));

      f[LIT] = -lit_dot + (Math::linseg(std::sqrt(v2), Vext_, Vbreak_, ONE<RealT>) - lit) / Tlit_;
      f[IR]  = -ir - (vr * p + vi * q) / v2;
      f[II]  = -ii - (vi * p - vr * q) / v2;

      return 0;
    }

    /**
     * @brief Evaluate the terminal-current contribution to the bus
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] h Bus-current contributions on system base.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Dlight<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(DlightInternalVariables::IR);
      const auto II = static_cast<size_t>(DlightInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Dlight<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Dlight");
      const Model::ParameterReader    reader(data, "Dlight");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      Pcoeff_ = reader.readNonNegative(Params::Pcoeff).value_or(Pcoeff_);
      Qcoeff_ = reader.readNonNegative(Params::Qcoeff).value_or(Qcoeff_);
      Vbreak_ = reader.readReal(Params::Vbreak).value_or(Vbreak_);
      Vext_   = reader.readReal(Params::Vext).value_or(Vext_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Dlight<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(DlightInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(DlightInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(DlightInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(DlightInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(DlightInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(DlightInternalVariables::II)]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Dlight<scalar_type, index_type>::setDerivedParameters()
    {
      Tlit_ = static_cast<RealT>(1.0e-3);
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Dlight<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Dlight<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Dlight<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Dlight<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
