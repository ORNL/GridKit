/**
 * @file PidgovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PIDGOV governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/PIDGOV/Pidgov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/PIDGOV/PidgovData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
       * @brief Construct a PIDGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pidgov<scalar_type, index_type>::Pidgov(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<PidgovInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pidgov<scalar_type, index_type>::~Pidgov()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(PidgovInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<PidgovExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<PidgovSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PIDGOV configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pidgov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pidgov");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Feedback_ == 0 || Feedback_ == 1, "Feedback must be 0 or 1");
        checks.check(Feedback_ != 0 || ports_.in.template get<PidgovSignalInputs::pelec>().connected(), "pelec signal is required when Feedback is 0");
        checks.check(Rperm_ > ZERO<RealT>, "Rperm must be positive");
        checks.check(Atw_ > ZERO<RealT>, "Atw must be positive");
        checks.check(Velmin_ < ZERO<RealT> && Velmax_ > ZERO<RealT>, "Velmin must be negative and Velmax positive");
        checks.check(Gmin_ < Gmax_ && Gmax_ <= ONE<RealT>, "Gmin must be less than Gmax and Gmax at most one");
        checks.check(G0_ < G1_ && G1_ < G2_ && G2_ < ONE<RealT>, "G0, G1, and G2 must be strictly increasing and below one");
        checks.check(ZERO<RealT> <= P1_ && P1_ <= P2_ && P2_ <= P3_, "P1, P2, and P3 must be non-negative and non-decreasing");
        checks.check(ports_.out.template get<PidgovSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<PidgovSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<PidgovSignalInputs::speed>("speed");
        check_attached_signal.template operator()<PidgovSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<PidgovSignalInputs::pref>("pref");
        check_attached_signal.template operator()<PidgovSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(PidgovInternalVariables::XT);
        const auto XREG  = static_cast<size_t>(PidgovInternalVariables::XREG);
        const auto XI    = static_cast<size_t>(PidgovInternalVariables::XI);
        const auto X1    = static_cast<size_t>(PidgovInternalVariables::X1);
        const auto XD    = static_cast<size_t>(PidgovInternalVariables::XD);
        const auto X2    = static_cast<size_t>(PidgovInternalVariables::X2);
        const auto G     = static_cast<size_t>(PidgovInternalVariables::G);
        const auto PGV   = static_cast<size_t>(PidgovInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(PidgovInternalVariables::PMECH);

        if (!this->verifyAndLog())
        {
          Log::error() << "Pidgov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT g{gate_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT pgv  = gatePower(g);
        const ScalarT pfb  = pelec + gate_on_ * (g - pelec);
        const ScalarT xreg = Rperm_ * (pref + paux - pfb);
        const ScalarT err  = xreg - omega;

        y[XT]    = pgv;
        y[XREG]  = xreg;
        y[XI]    = g;
        y[X1]    = g;
        y[XD]    = err;
        y[X2]    = g;
        y[G]     = gate_;
        y[PGV]   = pgv;
        y[PMECH] = pmech_;

        ports_.in.template get<PidgovSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<PidgovSignalInputs::pelec>().writeValue(ScalarT{pelec_});
        ports_.in.template get<PidgovSignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<PidgovSignalInputs::paux>().writeValue(ScalarT{paux_});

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
      int Pidgov<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT   = static_cast<size_t>(PidgovInternalVariables::XT);
        const auto XREG = static_cast<size_t>(PidgovInternalVariables::XREG);
        const auto XI   = static_cast<size_t>(PidgovInternalVariables::XI);
        const auto X1   = static_cast<size_t>(PidgovInternalVariables::X1);
        const auto XD   = static_cast<size_t>(PidgovInternalVariables::XD);
        const auto X2   = static_cast<size_t>(PidgovInternalVariables::X2);
        const auto G    = static_cast<size_t>(PidgovInternalVariables::G);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]   = true;
        tag_[XREG] = true;
        tag_[XI]   = true;
        tag_[X1]   = true;
        tag_[XD]   = true;
        tag_[X2]   = true;
        tag_[G]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(PidgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(PidgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(PidgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(PidgovExternalVariables::PAUX);

        ws_indices_[OMEGA] = ports_.in.template get<PidgovSignalInputs::speed>().signalVariableIndex();
        ws_indices_[PELEC] = ports_.in.template get<PidgovSignalInputs::pelec>().signalVariableIndex();
        ws_indices_[PREF]  = ports_.in.template get<PidgovSignalInputs::pref>().signalVariableIndex();
        ws_indices_[PAUX]  = ports_.in.template get<PidgovSignalInputs::paux>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(PidgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(PidgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(PidgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(PidgovExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<PidgovSignalInputs::speed>().readSignal();
        ws[PELEC] = ports_.in.template get<PidgovSignalInputs::pelec>().readSignal();
        ws[PREF]  = ports_.in.template get<PidgovSignalInputs::pref>().readSignal();
        ws[PAUX]  = ports_.in.template get<PidgovSignalInputs::paux>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pidgov<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pidgov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(PidgovInternalVariables::XT);
        const auto XREG  = static_cast<size_t>(PidgovInternalVariables::XREG);
        const auto XI    = static_cast<size_t>(PidgovInternalVariables::XI);
        const auto X1    = static_cast<size_t>(PidgovInternalVariables::X1);
        const auto XD    = static_cast<size_t>(PidgovInternalVariables::XD);
        const auto X2    = static_cast<size_t>(PidgovInternalVariables::X2);
        const auto G     = static_cast<size_t>(PidgovInternalVariables::G);
        const auto PGV   = static_cast<size_t>(PidgovInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(PidgovInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(PidgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(PidgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(PidgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(PidgovExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT xreg  = y[XREG];
        const ScalarT xi    = y[XI];
        const ScalarT x1    = y[X1];
        const ScalarT xd    = y[XD];
        const ScalarT x2    = y[X2];
        const ScalarT g     = y[G];
        const ScalarT pgv   = y[PGV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot   = yp[XT];
        const ScalarT xreg_dot = yp[XREG];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT xd_dot   = yp[XD];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT g_dot    = yp[G];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT pfb = pelec + gate_on_ * (g - pelec);
        const ScalarT err = xreg - omega;

        f[XT]    = -xt_dot + TWO<RealT> * (pgv - xt) / Tz_;
        f[XREG]  = -xreg_dot + (Rperm_ * (pref + paux - pfb) - xreg) / Treg_;
        f[XI]    = -xi_dot + Ki_ * err;
        f[X1]    = -x1_dot + (Kp_ * err + xi - x1) / Ta_;
        f[XD]    = -xd_dot + (err - xd) / Ta_;
        f[X2]    = -x2_dot + (x1 + Kd_ / Ta_ * (err - xd) - x2) / Ta_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp((x2 - g) / Tb_, Velmin_, Velmax_), Gmin_, Gmax_);
        f[PGV]   = -pgv + gatePower(g);
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(pgv, xt, -Tz_, HALF<RealT> * Tz_) - Dturb_ * omega;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the gate-to-power curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] gate Gate position.
       * @return Steady turbine power on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Pidgov<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        return Math::linseg(gate, G0_, G1_, P1_)
               + Math::linseg(gate, G1_, G2_, P2_ - P1_)
               + Math::linseg(gate, G2_, ONE<RealT>, P3_ - P2_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Pidgov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pidgov");
        const Model::ParameterReader    reader(data, "Pidgov");

        pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        gate_  = initial_values.readReal(InitialValue::gate).value_or(gate_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Feedback_ = reader.readInteger(Params::Feedback).value_or(Feedback_);
        Rperm_    = reader.readReal(Params::Rperm).value_or(Rperm_);
        Treg_     = reader.readNonNegative(Params::Treg).value_or(Treg_);
        Kp_       = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_       = reader.readReal(Params::Ki).value_or(Ki_);
        Kd_       = reader.readReal(Params::Kd).value_or(Kd_);
        Ta_       = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_       = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Dturb_    = reader.readReal(Params::Dturb).value_or(Dturb_);
        G0_       = reader.readReal(Params::G0).value_or(G0_);
        G1_       = reader.readReal(Params::G1).value_or(G1_);
        P1_       = reader.readReal(Params::P1).value_or(P1_);
        G2_       = reader.readReal(Params::G2).value_or(G2_);
        P2_       = reader.readReal(Params::P2).value_or(P2_);
        P3_       = reader.readReal(Params::P3).value_or(P3_);
        Gmax_     = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_     = reader.readReal(Params::Gmin).value_or(Gmin_);
        Atw_      = reader.readReal(Params::Atw).value_or(Atw_);
        Tw_       = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Velmax_   = reader.readReal(Params::Velmax).value_or(Velmax_);
        Velmin_   = reader.readReal(Params::Velmin).value_or(Velmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pidgov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(PidgovInternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(PidgovInternalVariables::G)]; });
        monitor_->set(Variable::gatedemand, [this]
                      { return y_.getData()[static_cast<size_t>(PidgovInternalVariables::X2)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pidgov<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pidgov: Treg, Ta, Tb, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pidgov<scalar_type, index_type>::setDerivedParameters()
      {
        if (Treg_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Treg_ = std::max(Treg_, TIME_CONSTANT_MINIMUM);
        Ta_   = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tb_   = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tw_   = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        if (Feedback_ == 1)
        {
          gate_on_ = ONE<RealT>;
        }
        Tz_ = Atw_ * Tw_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
