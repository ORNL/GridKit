/**
 * @file WehgovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WEHGOV governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WEHGOV/Wehgov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WEHGOV/WehgovData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WEHGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wehgov<scalar_type, index_type>::Wehgov(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WehgovInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WehgovExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WehgovCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wehgov<scalar_type, index_type>::~Wehgov() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WehgovSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the WEHGOV configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wehgov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wehgov");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Feedback_ == 0 || Feedback_ == 1, "Feedback must be 0 or 1");
        checks.check(Feedback_ != 0 || RpermPE_ == ZERO<RealT> || ports_.in.template get<WehgovSignalInputs::pelec>().connected(), "pelec signal is required when Feedback is 0 and RpermPE is nonzero");
        checks.check(GTMXCL_ < ZERO<RealT> && ZERO<RealT> < GTMXOP_, "GTMXCL must be negative and GTMXOP positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(Gate1_ < Gate2_ && Gate2_ < Gate3_ && Gate3_ < Gate4_ && Gate4_ < Gate5_, "Gate points must be strictly increasing");
        checks.check(ZERO<RealT> <= FlowG1_ && FlowG1_ <= FlowG2_ && FlowG2_ <= FlowG3_ && FlowG3_ <= FlowG4_ && FlowG4_ <= FlowG5_, "FlowG points must be non-negative and non-decreasing");
        checks.check(Gate1_ <= Gmin_ && Gmax_ <= Gate5_, "Gmin and Gmax must be within the Gate points");
        checks.check(FlowP1_ < FlowP2_ && FlowP2_ < FlowP3_ && FlowP3_ < FlowP4_ && FlowP4_ < FlowP5_ && FlowP5_ < FlowP6_ && FlowP6_ < FlowP7_ && FlowP7_ < FlowP8_ && FlowP8_ < FlowP9_ && FlowP9_ < FlowP10_, "FlowP points must be strictly increasing");
        checks.check(PMECH1_ <= PMECH2_ && PMECH2_ <= PMECH3_ && PMECH3_ <= PMECH4_ && PMECH4_ <= PMECH5_ && PMECH5_ <= PMECH6_ && PMECH6_ <= PMECH7_ && PMECH7_ <= PMECH8_ && PMECH8_ <= PMECH9_ && PMECH9_ <= PMECH10_, "PMECH points must be non-decreasing");
        checks.check(ports_.out.template get<WehgovSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wehgov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT g{gate_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT qss   = gateFlow(g);
        const ScalarT droop = RpermGate_ * g + (ONE<RealT> - output_on_) * RpermPE_ * pelec;
        const ScalarT err   = pref + paux - omega - droop;
        const ScalarT ed    = Math::deadband2(freq_system_base_ * err, -freq_system_base_ * SpeedDeadband_, freq_system_base_ * SpeedDeadband_) / freq_system_base_;

        y[XPV]   = g;
        y[V]     = ZERO<RealT>;
        y[G]     = gate_;
        y[Q]     = qss;
        y[XD]    = ed;
        y[XI]    = g;
        y[XE]    = pelec;
        y[U]     = g;
        y[QSS]   = qss;
        y[HEAD]  = ONE<RealT>;
        y[PMSS]  = flowPower(qss);
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[PREF]  = ScalarT{pref_};
        w[PAUX]  = ScalarT{paux_};

        w_.setDataUpdated();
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
      int Wehgov<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XPV] = true;
        tag_[V]   = true;
        tag_[G]   = true;
        tag_[Q]   = true;
        tag_[XD]  = true;
        tag_[XI]  = true;
        tag_[XE]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wehgov<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wehgov<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wehgov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xpv   = y[XPV];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT q     = y[Q];
        const ScalarT xd    = y[XD];
        const ScalarT xi    = y[XI];
        const ScalarT xe    = y[XE];
        const ScalarT u     = y[U];
        const ScalarT qss   = y[QSS];
        const ScalarT head  = y[HEAD];
        const ScalarT pmss  = y[PMSS];
        const ScalarT pmech = y[PMECH];

        const ScalarT xpv_dot = yp[XPV];
        const ScalarT v_dot   = yp[V];
        const ScalarT g_dot   = yp[G];
        const ScalarT q_dot   = yp[Q];
        const ScalarT xd_dot  = yp[XD];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xe_dot  = yp[XE];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT droop = RpermGate_ * (g + output_on_ * (u - g)) + (ONE<RealT> - output_on_) * RpermPE_ * xe;
        const ScalarT err   = pref + paux - omega - droop;
        const ScalarT ed    = Math::deadband2(freq_system_base_ * err, -freq_system_base_ * SpeedDeadband_, freq_system_base_ * SpeedDeadband_) / freq_system_base_;

        f[XPV]   = -xpv_dot + Math::antiwindup(xpv, (u - xpv) / Tp_, Gmin_ - DPV_, Gmax_ + DPV_);
        f[V]     = -v_dot + Math::antiwindup(v, ((xpv - g) / Tg_ - v) / Tdv_, GTMXCL_, GTMXOP_);
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, GTMXCL_, GTMXOP_), Gmin_, Gmax_);
        f[Q]     = -q_dot + (ONE<RealT> - head) / Tw_;
        f[XD]    = -xd_dot + (ed - xd) / Td_;
        f[XI]    = -xi_dot + Math::antiwindup(xi, Ki_ * ed, Gmin_ - DICN_, Gmax_ + DICN_);
        f[XE]    = -xe_dot + (pelec - xe) / Tpe_;
        f[U]     = -u + xi + Kp_ * ed + Kd_ / Td_ * (ed - xd);
        f[QSS]   = -qss + gateFlow(g);
        f[HEAD]  = -q * q + head * qss * qss;
        f[PMSS]  = -pmss + flowPower(q);
        f[PMECH] = -this->toComponentBase(pmech) + head * pmss - Dturb_ * omega * g;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the gate-to-flow curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] gate Gate position.
       * @return Steady-state flow at rated head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wehgov<scalar_type, index_type>::gateFlow(ScalarT gate) const
      {
        return FlowG1_
               + Math::linseg(gate, Gate1_, Gate2_, FlowG2_ - FlowG1_)
               + Math::linseg(gate, Gate2_, Gate3_, FlowG3_ - FlowG2_)
               + Math::linseg(gate, Gate3_, Gate4_, FlowG4_ - FlowG3_)
               + Math::linseg(gate, Gate4_, Gate5_, FlowG5_ - FlowG4_);
      }

      /**
       * @brief Evaluate the flow-to-power curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] flow Turbine flow.
       * @return Steady-state power at rated head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wehgov<scalar_type, index_type>::flowPower(ScalarT flow) const
      {
        return PMECH1_
               + Math::linseg(flow, FlowP1_, FlowP2_, PMECH2_ - PMECH1_)
               + Math::linseg(flow, FlowP2_, FlowP3_, PMECH3_ - PMECH2_)
               + Math::linseg(flow, FlowP3_, FlowP4_, PMECH4_ - PMECH3_)
               + Math::linseg(flow, FlowP4_, FlowP5_, PMECH5_ - PMECH4_)
               + Math::linseg(flow, FlowP5_, FlowP6_, PMECH6_ - PMECH5_)
               + Math::linseg(flow, FlowP6_, FlowP7_, PMECH7_ - PMECH6_)
               + Math::linseg(flow, FlowP7_, FlowP8_, PMECH8_ - PMECH7_)
               + Math::linseg(flow, FlowP8_, FlowP9_, PMECH9_ - PMECH8_)
               + Math::linseg(flow, FlowP9_, FlowP10_, PMECH10_ - PMECH9_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wehgov");
        const Model::ParameterReader    reader(data, "Wehgov");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        gate_  = initial_values.requireReal(InitialValue::gate);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Feedback_      = reader.readInteger(Params::Feedback).value_or(Feedback_);
        RpermGate_     = reader.readReal(Params::RpermGate).value_or(RpermGate_);
        RpermPE_       = reader.readReal(Params::RpermPE).value_or(RpermPE_);
        Tpe_           = reader.readNonNegative(Params::Tpe).value_or(Tpe_);
        Kp_            = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_            = reader.readReal(Params::Ki).value_or(Ki_);
        Kd_            = reader.readReal(Params::Kd).value_or(Kd_);
        Td_            = reader.readNonNegative(Params::Td).value_or(Td_);
        Tp_            = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tdv_           = reader.readNonNegative(Params::Tdv).value_or(Tdv_);
        Tg_            = reader.readNonNegative(Params::Tg).value_or(Tg_);
        GTMXOP_        = reader.readReal(Params::GTMXOP).value_or(GTMXOP_);
        GTMXCL_        = reader.readReal(Params::GTMXCL).value_or(GTMXCL_);
        Gmax_          = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_          = reader.readReal(Params::Gmin).value_or(Gmin_);
        Dturb_         = reader.readReal(Params::Dturb).value_or(Dturb_);
        Tw_            = reader.readNonNegative(Params::Tw).value_or(Tw_);
        SpeedDeadband_ = reader.readNonNegative(Params::SpeedDeadband).value_or(SpeedDeadband_);
        DPV_           = reader.readNonNegative(Params::DPV).value_or(DPV_);
        DICN_          = reader.readNonNegative(Params::DICN).value_or(DICN_);
        Gate1_         = reader.readReal(Params::Gate1).value_or(Gate1_);
        Gate2_         = reader.readReal(Params::Gate2).value_or(Gate2_);
        Gate3_         = reader.readReal(Params::Gate3).value_or(Gate3_);
        Gate4_         = reader.readReal(Params::Gate4).value_or(Gate4_);
        Gate5_         = reader.readReal(Params::Gate5).value_or(Gate5_);
        FlowG1_        = reader.readReal(Params::FlowG1).value_or(FlowG1_);
        FlowG2_        = reader.readReal(Params::FlowG2).value_or(FlowG2_);
        FlowG3_        = reader.readReal(Params::FlowG3).value_or(FlowG3_);
        FlowG4_        = reader.readReal(Params::FlowG4).value_or(FlowG4_);
        FlowG5_        = reader.readReal(Params::FlowG5).value_or(FlowG5_);
        FlowP1_        = reader.readReal(Params::FlowP1).value_or(FlowP1_);
        FlowP2_        = reader.readReal(Params::FlowP2).value_or(FlowP2_);
        FlowP3_        = reader.readReal(Params::FlowP3).value_or(FlowP3_);
        FlowP4_        = reader.readReal(Params::FlowP4).value_or(FlowP4_);
        FlowP5_        = reader.readReal(Params::FlowP5).value_or(FlowP5_);
        FlowP6_        = reader.readReal(Params::FlowP6).value_or(FlowP6_);
        FlowP7_        = reader.readReal(Params::FlowP7).value_or(FlowP7_);
        FlowP8_        = reader.readReal(Params::FlowP8).value_or(FlowP8_);
        FlowP9_        = reader.readReal(Params::FlowP9).value_or(FlowP9_);
        FlowP10_       = reader.readReal(Params::FlowP10).value_or(FlowP10_);
        PMECH1_        = reader.readReal(Params::PMECH1).value_or(PMECH1_);
        PMECH2_        = reader.readReal(Params::PMECH2).value_or(PMECH2_);
        PMECH3_        = reader.readReal(Params::PMECH3).value_or(PMECH3_);
        PMECH4_        = reader.readReal(Params::PMECH4).value_or(PMECH4_);
        PMECH5_        = reader.readReal(Params::PMECH5).value_or(PMECH5_);
        PMECH6_        = reader.readReal(Params::PMECH6).value_or(PMECH6_);
        PMECH7_        = reader.readReal(Params::PMECH7).value_or(PMECH7_);
        PMECH8_        = reader.readReal(Params::PMECH8).value_or(PMECH8_);
        PMECH9_        = reader.readReal(Params::PMECH9).value_or(PMECH9_);
        PMECH10_       = reader.readReal(Params::PMECH10).value_or(PMECH10_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::governoroutput, [this]
                      { return y_.getData()[U]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[Q]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[HEAD]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wehgov<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WEHGOV_MANIFEST>({&Tpe_, &Td_, &Tp_, &Tdv_, &Tg_, &Tw_});

        if (Feedback_ == 1)
        {
          output_on_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
