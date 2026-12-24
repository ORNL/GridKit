/**
 * @file BpainductionmotoriImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAINDUCTIONMOTORI load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPAINDUCTIONMOTORI/Bpainductionmotori.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPAINDUCTIONMOTORI/BpainductionmotoriData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a BPAINDUCTIONMOTORI load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Bpainductionmotori<scalar_type, index_type>::Bpainductionmotori(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<BpainductionmotoriInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<BpainductionmotoriExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<BpainductionmotoriCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Bpainductionmotori<scalar_type, index_type>::~Bpainductionmotori() = default;

    /**
     * @brief Validate the BPAINDUCTIONMOTORI configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bpainductionmotori<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bpainductionmotori");

      bus_ports_.verify(checks, this->parent_);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(Xs_ > ZERO<RealT> && Xm_ > ZERO<RealT> && Xr_ > ZERO<RealT> && Rr_ > ZERO<RealT>, "Xs, Xm, Xr, and Rr must be positive");
      checks.check(Emws_ > ZERO<RealT>, "Emws must be positive");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Bpainductionmotori: cannot initialize with invalid configuration\n";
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
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT omega{speed_};

      const ScalarT mii = -bsh_ * vr - this->toComponentBase(ii);
      const ScalarT mir = bsh_ * vi - this->toComponentBase(ir);
      const ScalarT wr  = ONE<RealT> + omega;
      C_                = static_cast<RealT>(ONE<RealT> - (A_ * wr * wr + B_ * wr));
      const ScalarT ei  = vi - Rs_ * mii - Xs_ * mir;
      const ScalarT er  = vr - Rs_ * mir + Xs_ * mii;
      const ScalarT iri = mii + er / Xm_;
      const ScalarT irr = mir - ei / Xm_;
      const ScalarT te  = er * irr + ei * iri;
      Tload_            = static_cast<RealT>(te);

      y[OMEGA] = speed_;
      y[MIR]   = mir;
      y[MII]   = mii;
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
    int Bpainductionmotori<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::setIndices()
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
    void Bpainductionmotori<scalar_type, index_type>::gather()
    {
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Bpainductionmotori<scalar_type, index_type>::scatter()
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
    int Bpainductionmotori<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Bpainductionmotori<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Bpainductionmotori<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT omega = y[OMEGA];
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];

      const ScalarT omega_dot = yp[OMEGA];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT wr  = ONE<RealT> + omega;
      const ScalarT er  = vr - Rs_ * mir + Xs_ * mii;
      const ScalarT ei  = vi - Rs_ * mii - Xs_ * mir;
      const ScalarT irr = mir - ei / Xm_;
      const ScalarT iri = mii + er / Xm_;
      const ScalarT te  = er * irr + ei * iri;
      const ScalarT tm  = Tload_ * (A_ * wr * wr + B_ * wr + C_);

      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[MIR]   = omega * er + Rr_ * irr + omega * Xr_ * iri;
      f[MII]   = omega * ei + Rr_ * iri - omega * Xr_ * irr;
      f[Y_IR]  = -this->toComponentBase(ir) - mir + bsh_ * vi;
      f[Y_II]  = -this->toComponentBase(ii) - mii - bsh_ * vr;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Bpainductionmotori<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Bpainductionmotori<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Bpainductionmotori");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Bpainductionmotori");

      ir_    = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_    = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      speed_ = initial_values.requireReal(InitialValue::speed);
      bsh_   = initial_values.requireReal(InitialValue::bsh);

      mva_  = reader.readReal(Params::mva).value_or(mva_);
      Rs_   = reader.readNonNegative(Params::Rs).value_or(Rs_);
      Xs_   = reader.readReal(Params::Xs).value_or(Xs_);
      Xm_   = reader.readReal(Params::Xm).value_or(Xm_);
      Rr_   = reader.readReal(Params::Rr).value_or(Rr_);
      Xr_   = reader.readReal(Params::Xr).value_or(Xr_);
      Emws_ = reader.readReal(Params::Emws).value_or(Emws_);
      A_    = reader.readReal(Params::A).value_or(A_);
      B_    = reader.readReal(Params::B).value_or(B_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Bpainductionmotori<scalar_type, index_type>::initializeMonitor()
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
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[OMEGA]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Bpainductionmotori<scalar_type, index_type>::setDerivedParameters()
    {
      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

      H_ = Emws_ / mva_;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
