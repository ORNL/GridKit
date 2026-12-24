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
      size_   = static_cast<IdxT>(Utilities::enum_size<ExtlInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<ExtlExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<ExtlCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Extl<scalar_type, index_type>::~Extl() = default;

    /**
     * @brief Validate the EXTL configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Extl<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Extl");

      bus_ports_.verify(checks, this->parent_);

      checks.check(Pmltmn_ < ONE<RealT> && ONE<RealT> < Pmltmx_, "Pmltmn and Pmltmx must bracket 1");
      checks.check(Qmltmn_ < ONE<RealT> && ONE<RealT> < Qmltmx_, "Qmltmn and Qmltmx must bracket 1");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Extl: cannot initialize with invalid configuration\n";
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

      Bload_ = static_cast<RealT>(-(vi * ir - vr * ii) / (ec * ec));
      Gload_ = static_cast<RealT>(-(vr * ir + vi * ii) / (ec * ec));
      Vinit_ = static_cast<RealT>(ec);

      y[PMULT] = ONE<RealT>;
      y[QMULT] = ONE<RealT>;
      y[Y_IR]  = ir_;
      y[Y_II]  = ii_;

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
    int Extl<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[PMULT] = in_service_;
      tag_[QMULT] = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Extl<scalar_type, index_type>::setIndices()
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
    void Extl<scalar_type, index_type>::gather()
    {
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Extl<scalar_type, index_type>::scatter()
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
    int Extl<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Extl<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Extl<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT pmult = y[PMULT];
      const ScalarT qmult = y[QMULT];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];

      const ScalarT pmult_dot = yp[PMULT];
      const ScalarT qmult_dot = yp[QMULT];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT v2 = (vr * vr + vi * vi) / (Vinit_ * Vinit_);

      f[PMULT] = -pmult_dot + Math::antiwindup(pmult, Kp_ * (ONE<RealT> - v2 * pmult), Pmltmn_, Pmltmx_);
      f[QMULT] = -qmult_dot + Math::antiwindup(qmult, Kq_ * (ONE<RealT> - v2 * qmult), Qmltmn_, Qmltmx_);
      f[Y_IR]  = -ir - (Gload_ * pmult * vr + Bload_ * qmult * vi);
      f[Y_II]  = -ii - (Gload_ * pmult * vi - Bload_ * qmult * vr);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Extl<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Extl<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Extl");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Extl");

      ir_ = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_ = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;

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
                    { return y_.getData()[PMULT]; });
      monitor_->set(Variable::qmult, [this]
                    { return y_.getData()[QMULT]; });
      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
    }

  } // namespace PhasorDynamics
} // namespace GridKit
