/**
 * @file IeelImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEL load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/IEEL/Ieel.hpp>
#include <GridKit/Model/PhasorDynamics/Load/IEEL/IeelData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a IEEL load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Ieel<scalar_type, index_type>::Ieel(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<IeelInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<IeelExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<IeelCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Ieel<scalar_type, index_type>::~Ieel() = default;

    /**
     * @brief Validate the IEEL configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ieel<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ieel");

      bus_ports_.verify(checks, this->parent_);

      this->verifySignalInputs(ports_, checks);

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Ieel<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Ieel: cannot initialize with invalid configuration\n";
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

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ec = std::sqrt(vr * vr + vi * vi);
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT freq{freq_};

      const ScalarT dfreq = freq - ONE<RealT>;
      const ScalarT kp{(a1_ * std::pow(static_cast<RealT>(ec), n1_) + a2_ * std::pow(static_cast<RealT>(ec), n2_) + a3_ * std::pow(static_cast<RealT>(ec), n3_)) * (ONE<RealT> + a7_ * dfreq)};
      Pload_ = static_cast<RealT>(-(vr * ir + vi * ii) / kp);
      const ScalarT kq{(a4_ * std::pow(static_cast<RealT>(ec), n4_) + a5_ * std::pow(static_cast<RealT>(ec), n5_) + a6_ * std::pow(static_cast<RealT>(ec), n6_)) * (ONE<RealT> + a8_ * dfreq)};
      Qload_ = static_cast<RealT>(-(vi * ir - vr * ii) / kq);

      y[Y_IR] = ir_;
      y[Y_II] = ii_;

      w[FREQ] = ScalarT{freq_};

      w_.setDataUpdated();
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
    int Ieel<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Ieel<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Ieel<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Ieel<scalar_type, index_type>::scatter()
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
    int Ieel<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ieel<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ieel<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT*,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT ir = y[Y_IR];
      const ScalarT ii = y[Y_II];

      const ScalarT freq = w[FREQ];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT v2    = vr * vr + vi * vi;
      const ScalarT logv  = HALF<RealT> * std::log(v2);
      const ScalarT dfreq = freq - ONE<RealT>;
      const ScalarT p     = Pload_ * (a1_ * std::exp(n1_ * logv) + a2_ * std::exp(n2_ * logv) + a3_ * std::exp(n3_ * logv)) * (ONE<RealT> + a7_ * dfreq);
      const ScalarT q     = Qload_ * (a4_ * std::exp(n4_ * logv) + a5_ * std::exp(n5_ * logv) + a6_ * std::exp(n6_ * logv)) * (ONE<RealT> + a8_ * dfreq);

      f[Y_IR] = -ir - (vr * p + vi * q) / v2;
      f[Y_II] = -ii - (vi * p - vr * q) / v2;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ieel<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Ieel<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ieel");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Ieel");

      ir_   = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_   = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

      a1_ = reader.readReal(Params::a1).value_or(a1_);
      a2_ = reader.readReal(Params::a2).value_or(a2_);
      a3_ = reader.readReal(Params::a3).value_or(a3_);
      a4_ = reader.readReal(Params::a4).value_or(a4_);
      a5_ = reader.readReal(Params::a5).value_or(a5_);
      a6_ = reader.readReal(Params::a6).value_or(a6_);
      a7_ = reader.readReal(Params::a7).value_or(a7_);
      a8_ = reader.readReal(Params::a8).value_or(a8_);
      n1_ = reader.readNonNegative(Params::n1).value_or(n1_);
      n2_ = reader.readNonNegative(Params::n2).value_or(n2_);
      n3_ = reader.readNonNegative(Params::n3).value_or(n3_);
      n4_ = reader.readNonNegative(Params::n4).value_or(n4_);
      n5_ = reader.readNonNegative(Params::n5).value_or(n5_);
      n6_ = reader.readNonNegative(Params::n6).value_or(n6_);
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Ieel<scalar_type, index_type>::initializeMonitor()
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

  } // namespace PhasorDynamics
} // namespace GridKit
