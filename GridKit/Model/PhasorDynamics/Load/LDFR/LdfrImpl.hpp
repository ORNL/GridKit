/**
 * @file LdfrImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LDFR load model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDFR/Ldfr.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDFR/LdfrData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a LDFR load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Ldfr<scalar_type, index_type>::Ldfr(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<LdfrInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Ldfr<scalar_type, index_type>::~Ldfr()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::allocate()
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

      const auto signal_size = Utilities::enum_size<LdfrExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the LDFR configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ldfr<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ldfr");

      bus_ports_.verify(checks);

      checks.check(alphaI_ <= ONE<RealT>, "alphaI must be at most 1");

      auto check_attached_signal = [&]<LdfrSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<LdfrSignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::initialize()
    {
      const auto IR = static_cast<size_t>(LdfrInternalVariables::IR);
      const auto II = static_cast<size_t>(LdfrInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Ldfr: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      if (auto port = ports_.in.template get<LdfrSignalInputs::freq>())
      {
        freq_set_ = static_cast<RealT>(port.readSignal());
      }

      const RealT freq = static_cast<RealT>(freq_set_);

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
      if (!ret)
      {
        Log::error() << "Ldfr: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldfr: initial bus voltage must be nonzero\n";
        return 1;
      }

      ret = freq > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldfr: initial frequency must be positive\n";
        return 1;
      }

      const RealT p      = -(vr * ir + vi * ii);
      const RealT q      = -(vi * ir - vr * ii);
      const RealT alphap = ONE<RealT> - alphaI_;
      Po_                = alphap * p / std::pow(freq, Ple_);
      Qo_                = alphap * q / std::pow(freq, Qle_);
      Ipo_               = alphaI_ * p / (ec * std::pow(freq, Iple_));
      Iqo_               = alphaI_ * q / (ec * std::pow(freq, Iqle_));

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
    int Ldfr<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(LdfrExternalVariables::FREQ);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<LdfrSignalInputs::freq>())
      {
        ws_indices_[FREQ] = port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Ldfr<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(LdfrExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = freq_set_;

      if (auto port = ports_.in.template get<LdfrSignalInputs::freq>())
      {
        ws[FREQ] = port.readSignal();
      }

      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, ws, f);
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
    const Model::VariableMonitorBase* Ldfr<scalar_type, index_type>::getMonitor() const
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
     * @param[in] ws Signal values.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldfr<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        const ScalarT*                  wb,
        const ScalarT*                  ws,
        ScalarT*                        f)
    {
      const auto IR = static_cast<size_t>(LdfrInternalVariables::IR);
      const auto II = static_cast<size_t>(LdfrInternalVariables::II);

      const auto FREQ = static_cast<size_t>(LdfrExternalVariables::FREQ);

      const ScalarT ir = y[IR];
      const ScalarT ii = y[II];

      const ScalarT freq = ws[FREQ];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT v2   = vr * vr + vi * vi;
      const ScalarT v    = std::sqrt(v2);
      const ScalarT logf = std::log(freq);
      const ScalarT p    = Po_ * std::exp(Ple_ * logf) + v * Ipo_ * std::exp(Iple_ * logf);
      const ScalarT q    = Qo_ * std::exp(Qle_ * logf) + v * Iqo_ * std::exp(Iqle_ * logf);

      f[IR] = -ir - (vr * p + vi * q) / v2;
      f[II] = -ii - (vi * p - vr * q) / v2;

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
    __attribute__((always_inline)) inline int Ldfr<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(LdfrInternalVariables::IR);
      const auto II = static_cast<size_t>(LdfrInternalVariables::II);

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
    void Ldfr<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ldfr");
      const Model::ParameterReader    reader(data, "Ldfr");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      Ple_    = reader.readReal(Params::Ple).value_or(Ple_);
      Qle_    = reader.readReal(Params::Qle).value_or(Qle_);
      Iple_   = reader.readReal(Params::Iple).value_or(Iple_);
      Iqle_   = reader.readReal(Params::Iqle).value_or(Iqle_);
      alphaI_ = reader.readNonNegative(Params::alphaI).value_or(alphaI_);
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Ldfr<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(LdfrInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(LdfrInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(LdfrInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(LdfrInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(LdfrInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(LdfrInternalVariables::II)]; });
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldfr<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldfr<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldfr<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldfr<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
