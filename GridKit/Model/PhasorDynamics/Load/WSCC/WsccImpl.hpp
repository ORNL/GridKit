/**
 * @file WsccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WSCC load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/WSCC/Wscc.hpp>
#include <GridKit/Model/PhasorDynamics/Load/WSCC/WsccData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a WSCC load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Wscc<scalar_type, index_type>::Wscc(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<WsccInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<WsccExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<WsccCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Wscc<scalar_type, index_type>::~Wscc() = default;

    /**
     * @brief Validate the WSCC configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Wscc<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Wscc");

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
    int Wscc<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Wscc: cannot initialize with invalid configuration\n";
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

      const ScalarT fp = lpd_ * (freq - ONE<RealT>);
      const ScalarT kp = (p1_ * ec * ec + p2_ * ec + p3_) * (ONE<RealT> + whole_ * fp) + p4_ * (ONE<RealT> + fp);
      Pload_           = static_cast<RealT>(-(vr * ir + vi * ii) / kp);
      const ScalarT fq = lqd_ * (freq - ONE<RealT>);
      const ScalarT kq = (q1_ * ec * ec + q2_ * ec + q3_) * (ONE<RealT> + whole_ * fq) + q4_ * (ONE<RealT> + fq);
      Qload_           = static_cast<RealT>(-(vi * ir - vr * ii) / kq);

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
    int Wscc<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Wscc<scalar_type, index_type>::setIndices()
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
    void Wscc<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Wscc<scalar_type, index_type>::scatter()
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
    int Wscc<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Wscc<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Wscc<scalar_type, index_type>::evaluateInternalResidual(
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

      const ScalarT v2 = vr * vr + vi * vi;
      const ScalarT v  = std::sqrt(v2);
      const ScalarT fp = lpd_ * (freq - ONE<RealT>);
      const ScalarT fq = lqd_ * (freq - ONE<RealT>);
      const ScalarT p  = Pload_ * ((p1_ * v2 + p2_ * v + p3_) * (ONE<RealT> + whole_ * fp) + p4_ * (ONE<RealT> + fp));
      const ScalarT q  = Qload_ * ((q1_ * v2 + q2_ * v + q3_) * (ONE<RealT> + whole_ * fq) + q4_ * (ONE<RealT> + fq));

      f[Y_IR] = -ir - (vr * p + vi * q) / v2;
      f[Y_II] = -ii - (vi * p - vr * q) / v2;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Wscc<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Wscc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Wscc");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Wscc");

      ir_   = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_   = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

      p1_  = reader.readReal(Params::p1).value_or(p1_);
      q1_  = reader.readReal(Params::q1).value_or(q1_);
      p2_  = reader.readReal(Params::p2).value_or(p2_);
      q2_  = reader.readReal(Params::q2).value_or(q2_);
      p3_  = reader.readReal(Params::p3).value_or(p3_);
      q3_  = reader.readReal(Params::q3).value_or(q3_);
      p4_  = reader.readReal(Params::p4).value_or(p4_);
      q4_  = reader.readReal(Params::q4).value_or(q4_);
      lpd_ = reader.readReal(Params::lpd).value_or(lpd_);
      lqd_ = reader.readReal(Params::lqd).value_or(lqd_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Wscc<scalar_type, index_type>::initializeMonitor()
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
    void Wscc<scalar_type, index_type>::setDerivedParameters()
    {
      if (p4_ == ZERO<RealT> && q4_ == ZERO<RealT>)
      {
        whole_ = ONE<RealT>;
      }
    }

  } // namespace PhasorDynamics
} // namespace GridKit
