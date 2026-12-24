/**
 * @file WtgtbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGTB drive-train model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTB/Wtgtb.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WTGTB/WtgtbData.hpp>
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
       * @brief Construct a WTGTB drive-train from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgtb<scalar_type, index_type>::Wtgtb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WtgtbInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wtgtb<scalar_type, index_type>::~Wtgtb()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wtgtb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgtb<scalar_type, index_type>::allocate()
      {
        const auto OMEGAT = static_cast<size_t>(WtgtbInternalVariables::OMEGAT);
        const auto OMEGAG = static_cast<size_t>(WtgtbInternalVariables::OMEGAG);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WtgtbExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WtgtbSignalOutputs::speedt>())
        {
          port.link(&y[OMEGAT], &(this->getVariableIndex(static_cast<IdxT>(OMEGAT))));
        }
        if (auto port = ports_.out.template get<WtgtbSignalOutputs::speedg>())
        {
          port.link(&y[OMEGAG], &(this->getVariableIndex(static_cast<IdxT>(OMEGAG))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WTGTB configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgtb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgtb");

        checks.check(va_component_base_ > ZERO<RealT>, "MWCap must be positive");
        checks.check(Ht_ > ZERO<RealT>, "Ht must be positive");
        checks.check(Hg_ == ZERO<RealT> || KShaft_ > ZERO<RealT>, "KShaft must be positive when Hg is positive");
        checks.check(W0_ > ZERO<RealT>, "W0 must be positive");
        checks.check(ports_.in.template get<WtgtbSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<WtgtbSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WtgtbSignalInputs::pmech>("pmech");
        check_attached_signal.template operator()<WtgtbSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wtgtb<scalar_type, index_type>::initialize()
      {
        const auto OMEGAT = static_cast<size_t>(WtgtbInternalVariables::OMEGAT);
        const auto TWIST  = static_cast<size_t>(WtgtbInternalVariables::TWIST);
        const auto OMEGAG = static_cast<size_t>(WtgtbInternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(WtgtbInternalVariables::DELTAG);
        const auto PF     = static_cast<size_t>(WtgtbInternalVariables::PF);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wtgtb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<WtgtbSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Wtgtb: initial values must be finite\n";
          return 1;
        }

        const RealT omegat = W0_;
        const RealT omegag = W0_;
        const RealT twist  = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * compliance_ * pelec / omegag;
        const RealT deltag = ZERO<RealT>;
        const RealT pf     = pelec;

        y[OMEGAT] = omegat;
        y[TWIST]  = twist;
        y[OMEGAG] = omegag;
        y[DELTAG] = deltag;
        y[PF]     = pf;

        pmech_set_ = this->toSystemBase(pelec);
        if (auto port = ports_.in.template get<WtgtbSignalInputs::pmech>())
        {
          port.writeValue(pmech_set_);
        }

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
      int Wtgtb<scalar_type, index_type>::tagDifferentiable()
      {
        const auto OMEGAT = static_cast<size_t>(WtgtbInternalVariables::OMEGAT);
        const auto TWIST  = static_cast<size_t>(WtgtbInternalVariables::TWIST);
        const auto OMEGAG = static_cast<size_t>(WtgtbInternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(WtgtbInternalVariables::DELTAG);
        const auto PF     = static_cast<size_t>(WtgtbInternalVariables::PF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OMEGAT] = true;
        tag_[TWIST]  = true;
        tag_[OMEGAG] = true;
        tag_[DELTAG] = true;
        tag_[PF]     = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wtgtb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wtgtb<scalar_type, index_type>::setSignalIndices()
      {
        const auto PMECH = static_cast<size_t>(WtgtbExternalVariables::PMECH);
        const auto PELEC = static_cast<size_t>(WtgtbExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgtbSignalInputs::pmech>())
        {
          ws_indices_[PMECH] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WtgtbSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wtgtb<scalar_type, index_type>::evaluateResidual()
      {
        const auto PMECH = static_cast<size_t>(WtgtbExternalVariables::PMECH);
        const auto PELEC = static_cast<size_t>(WtgtbExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[PMECH] = pmech_set_;
        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<WtgtbSignalInputs::pmech>())
        {
          ws[PMECH] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WtgtbSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgtb<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wtgtb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto OMEGAT = static_cast<size_t>(WtgtbInternalVariables::OMEGAT);
        const auto TWIST  = static_cast<size_t>(WtgtbInternalVariables::TWIST);
        const auto OMEGAG = static_cast<size_t>(WtgtbInternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(WtgtbInternalVariables::DELTAG);
        const auto PF     = static_cast<size_t>(WtgtbInternalVariables::PF);

        const auto PMECH = static_cast<size_t>(WtgtbExternalVariables::PMECH);
        const auto PELEC = static_cast<size_t>(WtgtbExternalVariables::PELEC);

        const ScalarT omegat = y[OMEGAT];
        const ScalarT twist  = y[TWIST];
        const ScalarT omegag = y[OMEGAG];
        const ScalarT pf     = y[PF];

        const ScalarT omegat_dot = yp[OMEGAT];
        const ScalarT twist_dot  = yp[TWIST];
        const ScalarT omegag_dot = yp[OMEGAG];
        const ScalarT deltag_dot = yp[DELTAG];
        const ScalarT pf_dot     = yp[PF];

        const ScalarT pmech = this->toComponentBase(ws[PMECH]);
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT wbase  = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT pdrive = pmech_on_ * pmech + (ONE<RealT> - pmech_on_) * pf;
        const ScalarT tmech  = pdrive / omegat;
        const ScalarT tload  = pelec / omegag + Damp_ * (omegag - W0_);
        const ScalarT tshaft = KShaft_ / wbase * twist + DShaft_ * (omegat - omegag);
        const ScalarT accel  = (tmech - two_mass_ * tshaft - (ONE<RealT> - two_mass_) * tload) / (TWO<RealT> * Ht_);

        f[OMEGAT] = -omegat_dot + accel;
        f[TWIST]  = -twist_dot + wbase * (omegat - omegag);
        f[OMEGAG] = -omegag_dot + gain_gen_ * (tshaft - tload) + (ONE<RealT> - two_mass_) * accel;
        f[DELTAG] = -deltag_dot + wbase * (omegag - W0_);
        f[PF]     = -pf_dot + (pelec - pf) / Tp_;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wtgtb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wtgtb");

        Ht_     = reader.readReal(Params::Ht).value_or(Ht_);
        Hg_     = reader.readNonNegative(Params::Hg).value_or(Hg_);
        DShaft_ = reader.readNonNegative(Params::DShaft).value_or(DShaft_);
        KShaft_ = reader.readNonNegative(Params::KShaft).value_or(KShaft_);
        MWCap_  = reader.readReal(Params::MWCap).value_or(MWCap_);
        W0_     = reader.readReal(Params::W0).value_or(W0_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Damp_   = reader.readNonNegative(Params::Damp).value_or(Damp_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgtb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::speedt, [this]
                      { return y_.getData()[static_cast<size_t>(WtgtbInternalVariables::OMEGAT)]; });
        monitor_->set(Variable::speedg, [this]
                      { return y_.getData()[static_cast<size_t>(WtgtbInternalVariables::OMEGAG)]; });
        monitor_->set(Variable::twist, [this]
                      { return y_.getData()[static_cast<size_t>(WtgtbInternalVariables::TWIST)]; });
        monitor_->set(Variable::deltag, [this]
                      { return y_.getData()[static_cast<size_t>(WtgtbInternalVariables::DELTAG)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wtgtb<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wtgtb: Tp below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgtb<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(MWCap_ * static_cast<RealT>(1.0e6));

        if (Hg_ > ZERO<RealT>)
        {
          two_mass_ = ONE<RealT>;
        }
        if (Hg_ > ZERO<RealT>)
        {
          gain_gen_ = HALF<RealT> / Hg_;
        }
        if (Hg_ > ZERO<RealT> && KShaft_ > ZERO<RealT>)
        {
          compliance_ = ONE<RealT> / KShaft_;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
