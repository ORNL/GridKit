/**
 * @file LdelecImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LDELEC load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDELEC/Ldelec.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDELEC/LdelecData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a LDELEC load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Ldelec<scalar_type, index_type>::Ldelec(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<LdelecInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Ldelec<scalar_type, index_type>::~Ldelec()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::allocate()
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
     * @brief Validate the LDELEC configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ldelec<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ldelec");

      bus_ports_.verify(checks);

      checks.check(ZERO<RealT> < Vd2_ && Vd2_ < Vd1_, "Vd2 must be positive and less than Vd1");
      checks.check(Frcel_ == ONE<RealT>, "Frcel must be 1; partial recovery is not modeled");
      checks.check(std::abs(pfel_) <= ONE<RealT>, "pfel must be between -1 and 1");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::initialize()
    {
      const auto G  = static_cast<size_t>(LdelecInternalVariables::G);
      const auto IR = static_cast<size_t>(LdelecInternalVariables::IR);
      const auto II = static_cast<size_t>(LdelecInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Ldelec: cannot initialize with invalid configuration\n";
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
        Log::error() << "Ldelec: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldelec: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);
      const RealT q = -(vi * ir - vr * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldelec: initial active power must be drawn from the bus\n";
        return 1;
      }

      ret = ec > Vd1_;
      if (!ret)
      {
        Log::error() << "Ldelec: initial voltage must be above Vd1\n";
        return 1;
      }

      kq_ = q / p;
      if (pfel_ != ZERO<RealT>)
      {
        kq_ = std::copysign(std::sqrt(ONE<RealT> - pfel_ * pfel_), pfel_) / std::abs(pfel_);
      }
      Bsh_          = (q - kq_ * p) / (ec * ec);
      Pel0_         = p / Math::linseg(ec, Vd2_, Vd1_, ONE<RealT>);
      const RealT g = p / (ec * ec);

      y[G]  = g;
      y[IR] = ir;
      y[II] = ii;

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
    int Ldelec<scalar_type, index_type>::tagDifferentiable()
    {
      const auto G = static_cast<size_t>(LdelecInternalVariables::G);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[G] = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::evaluateResidual()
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
    const Model::VariableMonitorBase* Ldelec<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Ldelec<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto G  = static_cast<size_t>(LdelecInternalVariables::G);
      const auto IR = static_cast<size_t>(LdelecInternalVariables::IR);
      const auto II = static_cast<size_t>(LdelecInternalVariables::II);

      const ScalarT g  = y[G];
      const ScalarT ir = y[IR];
      const ScalarT ii = y[II];

      const ScalarT g_dot = yp[G];

      const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT fvl = Math::linseg(ec, Vd2_, Vd1_, ONE<RealT>);
      const ScalarT b   = kq_ * g + Bsh_;

      f[G]  = -g_dot + (fvl * Pel0_ / (ec * ec) - g) / Tg_;
      f[IR] = -ir - g * vr - b * vi;
      f[II] = -ii - g * vi + b * vr;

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
    __attribute__((always_inline)) inline int Ldelec<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(LdelecInternalVariables::IR);
      const auto II = static_cast<size_t>(LdelecInternalVariables::II);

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
    void Ldelec<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ldelec");
      const Model::ParameterReader    reader(data, "Ldelec");

      ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
      Vd1_   = reader.readReal(Params::Vd1).value_or(Vd1_);
      Vd2_   = reader.readReal(Params::Vd2).value_or(Vd2_);
      Frcel_ = reader.readReal(Params::Frcel).value_or(Frcel_);
      pfel_  = reader.readReal(Params::pfel).value_or(pfel_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Ldelec<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(LdelecInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(LdelecInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(LdelecInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(LdelecInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(LdelecInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(LdelecInternalVariables::II)]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Ldelec<scalar_type, index_type>::setDerivedParameters()
    {
      Tg_ = static_cast<RealT>(1.0e-3);
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldelec<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldelec<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldelec<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldelec<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
