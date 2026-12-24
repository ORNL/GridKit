/**
 * @file LdvfdaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LDVFDA load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDVFDA/Ldvfda.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDVFDA/LdvfdaData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a LDVFDA load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Ldvfda<scalar_type, index_type>::Ldvfda(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<LdvfdaInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<LdvfdaExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<LdvfdaCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Ldvfda<scalar_type, index_type>::~Ldvfda() = default;

    /**
     * @brief Validate the LDVFDA configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ldvfda<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ldvfda");

      bus_ports_.verify(checks, this->parent_);

      checks.check(Pmax_ > ONE<RealT> && Qmax_ > ONE<RealT>, "Pmax and Qmax must exceed 1");
      checks.check(ZERO<RealT> < V0_ && V0_ < V1_, "V0 must be positive and less than V1");
      checks.check(Vrfrac_ == ONE<RealT>, "Vrfrac must be 1; partial recovery is not modeled");
      checks.check(Pfinit_ <= ONE<RealT>, "Pfinit must not exceed 1");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Ldvfda: cannot initialize with invalid configuration\n";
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

      // The load base is the initial apparent power
      const ScalarT pinit = -(vr * ir + vi * ii);
      const ScalarT qtot  = -(vi * ir - vr * ii);
      ScalarT       qinit = qtot;
      if (Pfinit_ > ZERO<RealT>)
      {
        qinit = pinit * std::sqrt(ONE<RealT> - Pfinit_ * Pfinit_) / Pfinit_;
      }
      if (pinit <= ZERO<RealT>)
      {
        Log::error() << "Ldvfda: the load base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(std::hypot(static_cast<RealT>(pinit), static_cast<RealT>(qinit)) * va_system_base_));
      const ScalarT pload = this->toComponentBase(pinit);
      const ScalarT qload = this->toComponentBase(qinit);

      const ScalarT mult = Math::linseg(ec, V0_, V1_, ONE<RealT>);
      Phi_               = static_cast<RealT>(Pmax_ * pload);
      Pref_              = static_cast<RealT>(pload / mult);
      const ScalarT p    = mult * Math::clamp(Pref_, ZERO<RealT>, Phi_);
      const ScalarT vg   = Math::max(ec, V0_);
      Qhi_               = static_cast<RealT>(Qmax_ * qload);
      Qref_              = static_cast<RealT>(qload / mult);
      const ScalarT q    = mult * Math::clamp(Qref_, ZERO<RealT>, Qhi_);
      Bsh_               = static_cast<RealT>(this->toComponentBase(qtot - qinit) / (ec * ec));

      y[XP]   = ec;
      y[XQ]   = ec;
      y[MULT] = mult;
      y[G]    = p / (vg * vg);
      y[B]    = q / (vg * vg);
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
    int Ldvfda<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[XP]   = in_service_;
      tag_[XQ]   = in_service_;
      tag_[MULT] = in_service_;
      tag_[G]    = in_service_;
      tag_[B]    = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::setIndices()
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
    void Ldvfda<scalar_type, index_type>::gather()
    {
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Ldvfda<scalar_type, index_type>::scatter()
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
    int Ldvfda<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Ldvfda<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldvfda<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT xp   = y[XP];
      const ScalarT xq   = y[XQ];
      const ScalarT mult = y[MULT];
      const ScalarT g    = y[G];
      const ScalarT b    = y[B];
      const ScalarT ir   = y[Y_IR];
      const ScalarT ii   = y[Y_II];

      const ScalarT xp_dot   = yp[XP];
      const ScalarT xq_dot   = yp[XQ];
      const ScalarT mult_dot = yp[MULT];
      const ScalarT g_dot    = yp[G];
      const ScalarT b_dot    = yp[B];

      const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT p  = mult * Math::clamp(K1_ / T1_ * (ec - xp) + Pref_, ZERO<RealT>, Phi_);
      const ScalarT q  = mult * Math::clamp(K2_ / T2_ * (ec - xq) + Qref_, ZERO<RealT>, Qhi_);
      const ScalarT vg = Math::max(ec, V0_);
      const ScalarT bt = b + Bsh_;

      f[XP]   = -xp_dot + (ec - xp) / T1_;
      f[XQ]   = -xq_dot + (ec - xq) / T2_;
      f[MULT] = -mult_dot + (Math::linseg(ec, V0_, V1_, ONE<RealT>) - mult) / Tv_;
      f[G]    = -g_dot + (p / (vg * vg) - g) / Tg_;
      f[B]    = -b_dot + (q / (vg * vg) - b) / Tg_;
      f[Y_IR] = -this->toComponentBase(ir) - g * vr - bt * vi;
      f[Y_II] = -this->toComponentBase(ii) - g * vi + bt * vr;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Ldvfda<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Ldvfda<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ldvfda");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Ldvfda");

      ir_ = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_ = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;

      K1_     = reader.readReal(Params::K1).value_or(K1_);
      T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
      K2_     = reader.readReal(Params::K2).value_or(K2_);
      T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
      Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
      Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
      V0_     = reader.readReal(Params::V0).value_or(V0_);
      V1_     = reader.readReal(Params::V1).value_or(V1_);
      Vrfrac_ = reader.readReal(Params::Vrfrac).value_or(Vrfrac_);
      Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
      Pfinit_ = reader.readNonNegative(Params::Pfinit).value_or(Pfinit_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Ldvfda<scalar_type, index_type>::initializeMonitor()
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
      monitor_->set(Variable::mult, [this]
                    { return y_.getData()[MULT]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Ldvfda<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<LDVFDA_MANIFEST>({&T1_, &T2_, &Tv_});

      Tg_ = static_cast<RealT>(1.0e-3);
    }

  } // namespace PhasorDynamics
} // namespace GridKit
