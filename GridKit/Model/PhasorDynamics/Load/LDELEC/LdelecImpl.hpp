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
      size_   = static_cast<IdxT>(Utilities::enum_size<LdelecInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<LdelecExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<LdelecCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Ldelec<scalar_type, index_type>::~Ldelec() = default;

    /**
     * @brief Validate the LDELEC configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ldelec<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ldelec");

      bus_ports_.verify(checks, this->parent_);

      checks.check(ZERO<RealT> < Vd2_ && Vd2_ < Vd1_, "Vd2 must be positive and less than Vd1");
      checks.check(Frcel_ == ONE<RealT>, "Frcel must be 1; partial recovery is not modeled");
      checks.check(std::abs(pfel_) <= ONE<RealT>, "pfel must be between -1 and 1");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Ldelec: cannot initialize with invalid configuration\n";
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

      const ScalarT p = -(vr * ir + vi * ii);
      const ScalarT q = -(vi * ir - vr * ii);

      kq_ = static_cast<RealT>(q / p);
      if (pfel_ != ZERO<RealT>)
      {
        kq_ = std::copysign(std::sqrt(ONE<RealT> - pfel_ * pfel_), pfel_) / std::abs(pfel_);
      }
      Bsh_  = static_cast<RealT>((q - kq_ * p) / (ec * ec));
      Pel0_ = static_cast<RealT>(p / Math::linseg(ec, Vd2_, Vd1_, ONE<RealT>));

      const ScalarT fvl = Math::linseg(ec, Vd2_, Vd1_, ONE<RealT>);

      y[G]    = fvl * Pel0_ / (ec * ec);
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
    int Ldelec<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[G] = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::setIndices()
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
    void Ldelec<scalar_type, index_type>::gather()
    {
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Ldelec<scalar_type, index_type>::scatter()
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
    int Ldelec<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ldelec<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldelec<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT g  = y[G];
      const ScalarT ir = y[Y_IR];
      const ScalarT ii = y[Y_II];

      const ScalarT g_dot = yp[G];

      const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT fvl = Math::linseg(ec, Vd2_, Vd1_, ONE<RealT>);
      const ScalarT b   = kq_ * g + Bsh_;

      f[G]    = -g_dot + (fvl * Pel0_ / (ec * ec) - g) / Tg_;
      f[Y_IR] = -ir - g * vr - b * vi;
      f[Y_II] = -ii - g * vi + b * vr;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldelec<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Ldelec<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ldelec");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Ldelec");

      ir_ = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_ = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;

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
    void Ldelec<scalar_type, index_type>::setDerivedParameters()
    {
      Tg_ = static_cast<RealT>(1.0e-3);
    }

  } // namespace PhasorDynamics
} // namespace GridKit
