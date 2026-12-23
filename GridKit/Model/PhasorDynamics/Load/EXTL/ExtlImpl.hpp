/**
 * @file ExtlImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXTL load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/EXTL/Extl.hpp>
#include <GridKit/Model/PhasorDynamics/Load/EXTL/ExtlData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a EXTL load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Extl<scalar_type, index_type>::Extl(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<ExtlInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Extl<scalar_type, index_type>::~Extl()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::allocate()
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
     * @brief Validate the EXTL configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Extl<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Extl");

      bus_ports_.verify(checks);

      checks.check(Pmltmn_ < ONE<RealT> && ONE<RealT> < Pmltmx_, "Pmltmn and Pmltmx must bracket 1");
      checks.check(Qmltmn_ < ONE<RealT> && ONE<RealT> < Qmltmx_, "Qmltmn and Qmltmx must bracket 1");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::initialize()
    {
      const auto PMULT = static_cast<size_t>(ExtlInternalVariables::PMULT);
      const auto QMULT = static_cast<size_t>(ExtlInternalVariables::QMULT);
      const auto IR    = static_cast<size_t>(ExtlInternalVariables::IR);
      const auto II    = static_cast<size_t>(ExtlInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Extl: cannot initialize with invalid configuration\n";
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
        Log::error() << "Extl: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Extl: initial bus voltage must be nonzero\n";
        return 1;
      }

      Vinit_            = ec;
      Gload_            = -(vr * ir + vi * ii) / (ec * ec);
      Bload_            = -(vi * ir - vr * ii) / (ec * ec);
      const RealT pmult = ONE<RealT>;
      const RealT qmult = ONE<RealT>;

      y[PMULT] = pmult;
      y[QMULT] = qmult;
      y[IR]    = ir;
      y[II]    = ii;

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
    int Extl<scalar_type, index_type>::tagDifferentiable()
    {
      const auto PMULT = static_cast<size_t>(ExtlInternalVariables::PMULT);
      const auto QMULT = static_cast<size_t>(ExtlInternalVariables::QMULT);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[PMULT] = true;
      tag_[QMULT] = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::evaluateResidual()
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
    const Model::VariableMonitorBase* Extl<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Extl<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto PMULT = static_cast<size_t>(ExtlInternalVariables::PMULT);
      const auto QMULT = static_cast<size_t>(ExtlInternalVariables::QMULT);
      const auto IR    = static_cast<size_t>(ExtlInternalVariables::IR);
      const auto II    = static_cast<size_t>(ExtlInternalVariables::II);

      const ScalarT pmult = y[PMULT];
      const ScalarT qmult = y[QMULT];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT pmult_dot = yp[PMULT];
      const ScalarT qmult_dot = yp[QMULT];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT v2 = (vr * vr + vi * vi) / (Vinit_ * Vinit_);

      f[PMULT] = -pmult_dot + Math::antiwindup(pmult, Kp_ * (ONE<RealT> - v2 * pmult), Pmltmn_, Pmltmx_);
      f[QMULT] = -qmult_dot + Math::antiwindup(qmult, Kq_ * (ONE<RealT> - v2 * qmult), Qmltmn_, Qmltmx_);
      f[IR]    = -ir - (Gload_ * pmult * vr + Bload_ * qmult * vi);
      f[II]    = -ii - (Gload_ * pmult * vi - Bload_ * qmult * vr);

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
    __attribute__((always_inline)) inline int Extl<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(ExtlInternalVariables::IR);
      const auto II = static_cast<size_t>(ExtlInternalVariables::II);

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
    void Extl<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Extl");
      const Model::ParameterReader    reader(data, "Extl");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
      Pmltmx_ = reader.readReal(Params::Pmltmx).value_or(Pmltmx_);
      Pmltmn_ = reader.readReal(Params::Pmltmn).value_or(Pmltmn_);
      Kq_     = reader.readNonNegative(Params::Kq).value_or(Kq_);
      Qmltmx_ = reader.readReal(Params::Qmltmx).value_or(Qmltmx_);
      Qmltmn_ = reader.readReal(Params::Qmltmn).value_or(Qmltmn_);
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Extl<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::pmult, [this]
                    { return y_.getData()[static_cast<size_t>(ExtlInternalVariables::PMULT)]; });
      monitor_->set(Variable::qmult, [this]
                    { return y_.getData()[static_cast<size_t>(ExtlInternalVariables::QMULT)]; });
      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(ExtlInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(ExtlInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(ExtlInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(ExtlInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(ExtlInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(ExtlInternalVariables::II)]; });
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Extl<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Extl<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Extl<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Extl<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
