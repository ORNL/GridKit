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
      size_   = static_cast<IdxT>(Utilities::enum_size<DlightInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<DlightExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<DlightCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Dlight<scalar_type, index_type>::~Dlight() = default;

    /**
     * @brief Validate the DLIGHT configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Dlight<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Dlight");

      bus_ports_.verify(checks, this->parent_);

      checks.check(ZERO<RealT> <= Vext_ && Vext_ < Vbreak_, "Vext must be non-negative and less than Vbreak");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Dlight: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto*       y   = y_.getData();
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ec = std::sqrt(vr * vr + vi * vi);
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};

      const ScalarT v2  = vr * vr + vi * vi;
      const ScalarT lit = Math::linseg(std::sqrt(v2), Vext_, Vbreak_, ONE<RealT>);
      Pload_            = static_cast<RealT>(-(vr * ir + vi * ii) / (lit * std::pow(static_cast<RealT>(ec), Pcoeff_)));
      Qload_            = static_cast<RealT>(-(vi * ir - vr * ii) / (lit * std::pow(static_cast<RealT>(ec), Qcoeff_)));

      y[LIT]  = lit;
      y[Y_IR] = ir_;
      y[Y_II] = ii_;

      auto* h = h_.getData();
      h[H_IR] = y[Y_IR];
      h[H_II] = y[Y_II];
      h_.setDataUpdated();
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
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[LIT] = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::setIndices()
    {
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Dlight<scalar_type, index_type>::gather()
    {
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Dlight<scalar_type, index_type>::scatter()
    {
      const auto* h   = h_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      if (bus.canScatter())
      {
        bus->Ir() += h[H_IR];
        bus->Ii() += h[H_II];
      }
    }

    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Dlight<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Dlight<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT lit = y[LIT];
      const ScalarT ir  = y[Y_IR];
      const ScalarT ii  = y[Y_II];

      const ScalarT lit_dot = yp[LIT];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT v2 = vr * vr + vi * vi;
      const ScalarT p  = Pload_ * lit * std::exp(HALF<RealT> * Pcoeff_ * std::log(v2));
      const ScalarT q  = Qload_ * lit * std::exp(HALF<RealT> * Qcoeff_ * std::log(v2));

      f[LIT]  = -lit_dot + (Math::linseg(std::sqrt(v2), Vext_, Vbreak_, ONE<RealT>) - lit) / Tlit_;
      f[Y_IR] = -ir - (vr * p + vi * q) / v2;
      f[Y_II] = -ii - (vi * p - vr * q) / v2;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Dlight<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT* y,
        const ScalarT*,
        const ScalarT*,
        ScalarT* h)
    {
      h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
      h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. The operating point supplies the required values.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Dlight<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Dlight");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Dlight");

      ir_ = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_ = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;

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
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Dlight<scalar_type, index_type>::setDerivedParameters()
    {
      Tlit_ = static_cast<RealT>(1.0e-3);
    }

  } // namespace PhasorDynamics
} // namespace GridKit
