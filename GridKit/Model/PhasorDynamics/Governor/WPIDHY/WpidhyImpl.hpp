/**
 * @file WpidhyImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WPIDHY governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHY/Wpidhy.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHY/WpidhyData.hpp>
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
       * @brief Construct a WPIDHY governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wpidhy<scalar_type, index_type>::Wpidhy(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WpidhyInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wpidhy<scalar_type, index_type>::~Wpidhy()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(WpidhyInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WpidhyExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WpidhySignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WPIDHY configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wpidhy<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wpidhy");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Reg_ != ZERO<RealT>, "Reg must be nonzero");
        checks.check(Velmin_ < ZERO<RealT> && Velmax_ > ZERO<RealT>, "Velmin must be negative and Velmax positive");
        checks.check(Gmin_ < Gmax_ && Gmax_ <= ONE<RealT>, "Gmin must be less than Gmax and Gmax at most one");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(G0_ < G1_ && G1_ < G2_ && G2_ < ONE<RealT>, "G0, G1, and G2 must be strictly increasing and below one");
        checks.check(ZERO<RealT> <= P1_ && P1_ <= P2_ && P2_ <= P3_, "P1, P2, and P3 must be non-negative and non-decreasing");
        checks.check(ports_.out.template get<WpidhySignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<WpidhySignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<WpidhySignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WpidhySignalInputs::speed>("speed");
        check_attached_signal.template operator()<WpidhySignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<WpidhySignalInputs::pref>("pref");
        check_attached_signal.template operator()<WpidhySignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(WpidhyInternalVariables::XT);
        const auto XREG  = static_cast<size_t>(WpidhyInternalVariables::XREG);
        const auto X1    = static_cast<size_t>(WpidhyInternalVariables::X1);
        const auto XI    = static_cast<size_t>(WpidhyInternalVariables::XI);
        const auto X2    = static_cast<size_t>(WpidhyInternalVariables::X2);
        const auto V     = static_cast<size_t>(WpidhyInternalVariables::V);
        const auto G     = static_cast<size_t>(WpidhyInternalVariables::G);
        const auto PGV   = static_cast<size_t>(WpidhyInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(WpidhyInternalVariables::PMECH);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wpidhy: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT g{gate_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT pgv  = gatePower(g);
        const ScalarT xreg = Reg_ * (pelec - pref + paux);
        const ScalarT err  = xreg - omega;

        y[XT]    = pgv;
        y[XREG]  = xreg;
        y[X1]    = err;
        y[XI]    = ZERO<RealT>;
        y[X2]    = ZERO<RealT>;
        y[V]     = ZERO<RealT>;
        y[G]     = gate_;
        y[PGV]   = pgv;
        y[PMECH] = pmech_;

        ports_.in.template get<WpidhySignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<WpidhySignalInputs::pelec>().writeValue(ScalarT{pelec_});
        ports_.in.template get<WpidhySignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<WpidhySignalInputs::paux>().writeValue(ScalarT{paux_});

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
      int Wpidhy<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT   = static_cast<size_t>(WpidhyInternalVariables::XT);
        const auto XREG = static_cast<size_t>(WpidhyInternalVariables::XREG);
        const auto X1   = static_cast<size_t>(WpidhyInternalVariables::X1);
        const auto XI   = static_cast<size_t>(WpidhyInternalVariables::XI);
        const auto X2   = static_cast<size_t>(WpidhyInternalVariables::X2);
        const auto V    = static_cast<size_t>(WpidhyInternalVariables::V);
        const auto G    = static_cast<size_t>(WpidhyInternalVariables::G);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]   = true;
        tag_[XREG] = true;
        tag_[X1]   = true;
        tag_[XI]   = true;
        tag_[X2]   = true;
        tag_[V]    = true;
        tag_[G]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(WpidhyExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WpidhyExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WpidhyExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WpidhyExternalVariables::PAUX);

        ws_indices_[OMEGA] = ports_.in.template get<WpidhySignalInputs::speed>().signalVariableIndex();
        ws_indices_[PELEC] = ports_.in.template get<WpidhySignalInputs::pelec>().signalVariableIndex();
        ws_indices_[PREF]  = ports_.in.template get<WpidhySignalInputs::pref>().signalVariableIndex();
        ws_indices_[PAUX]  = ports_.in.template get<WpidhySignalInputs::paux>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(WpidhyExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WpidhyExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WpidhyExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WpidhyExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<WpidhySignalInputs::speed>().readSignal();
        ws[PELEC] = ports_.in.template get<WpidhySignalInputs::pelec>().readSignal();
        ws[PREF]  = ports_.in.template get<WpidhySignalInputs::pref>().readSignal();
        ws[PAUX]  = ports_.in.template get<WpidhySignalInputs::paux>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wpidhy<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wpidhy<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(WpidhyInternalVariables::XT);
        const auto XREG  = static_cast<size_t>(WpidhyInternalVariables::XREG);
        const auto X1    = static_cast<size_t>(WpidhyInternalVariables::X1);
        const auto XI    = static_cast<size_t>(WpidhyInternalVariables::XI);
        const auto X2    = static_cast<size_t>(WpidhyInternalVariables::X2);
        const auto V     = static_cast<size_t>(WpidhyInternalVariables::V);
        const auto G     = static_cast<size_t>(WpidhyInternalVariables::G);
        const auto PGV   = static_cast<size_t>(WpidhyInternalVariables::PGV);
        const auto PMECH = static_cast<size_t>(WpidhyInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(WpidhyExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WpidhyExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WpidhyExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WpidhyExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT xreg  = y[XREG];
        const ScalarT x1    = y[X1];
        const ScalarT xi    = y[XI];
        const ScalarT x2    = y[X2];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT pgv   = y[PGV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot   = yp[XT];
        const ScalarT xreg_dot = yp[XREG];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT v_dot    = yp[V];
        const ScalarT g_dot    = yp[G];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT err = xreg - omega;

        f[XT]    = -xt_dot + TWO<RealT> * (pgv - xt) / Tw_;
        f[XREG]  = -xreg_dot + Reg_ / Treg_ * (pelec - pref) + (Reg_ * paux - xreg) / Treg_;
        f[X1]    = -x1_dot + (err - x1) / Ta_;
        f[XI]    = -xi_dot + Ki_ * x1;
        f[X2]    = -x2_dot + (Kp_ * x1 + Kd_ / Ta_ * (err - x1) + xi - x2) / Ta_;
        f[V]     = -v_dot + (x2 - v) / Tb_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, Velmin_, Velmax_), Gmin_, Gmax_);
        f[PGV]   = -pgv + gatePower(g);
        f[PMECH] = -this->toComponentBase(pmech) + Math::clamp(Math::leadlag(pgv, xt, -Tw_, HALF<RealT> * Tw_), Pmin_, Pmax_) - D_ * omega;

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
      __attribute__((always_inline)) inline scalar_type Wpidhy<scalar_type, index_type>::gatePower(ScalarT gate) const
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
      void Wpidhy<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wpidhy");
        const Model::ParameterReader    reader(data, "Wpidhy");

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
        Treg_   = reader.readNonNegative(Params::Treg).value_or(Treg_);
        Reg_    = reader.readReal(Params::Reg).value_or(Reg_);
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_     = reader.readReal(Params::Ki).value_or(Ki_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Velmax_ = reader.readReal(Params::Velmax).value_or(Velmax_);
        Velmin_ = reader.readReal(Params::Velmin).value_or(Velmin_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        D_      = reader.readReal(Params::D).value_or(D_);
        G0_     = reader.readReal(Params::G0).value_or(G0_);
        G1_     = reader.readReal(Params::G1).value_or(G1_);
        P1_     = reader.readReal(Params::P1).value_or(P1_);
        G2_     = reader.readReal(Params::G2).value_or(G2_);
        P2_     = reader.readReal(Params::P2).value_or(P2_);
        P3_     = reader.readReal(Params::P3).value_or(P3_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wpidhy<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(WpidhyInternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(WpidhyInternalVariables::G)]; });
        monitor_->set(Variable::velocity, [this]
                      { return y_.getData()[static_cast<size_t>(WpidhyInternalVariables::V)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wpidhy<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wpidhy: Treg, Ta, Tb, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wpidhy<scalar_type, index_type>::setDerivedParameters()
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
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
