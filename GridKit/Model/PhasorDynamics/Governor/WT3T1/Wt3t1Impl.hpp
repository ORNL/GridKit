/**
 * @file Wt3t1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3T1 drive-train model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T1/Wt3t1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T1/Wt3t1Data.hpp>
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
       * @brief Construct a WT3T1 drive-train from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3t1<scalar_type, index_type>::Wt3t1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt3t1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt3t1<scalar_type, index_type>::~Wt3t1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt3t1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3t1<scalar_type, index_type>::allocate()
      {
        const auto OMEGAT = static_cast<size_t>(Wt3t1InternalVariables::OMEGAT);
        const auto OMEGAG = static_cast<size_t>(Wt3t1InternalVariables::OMEGAG);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Wt3t1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt3t1SignalOutputs::speedg>())
        {
          port.link(&y[OMEGAG], &(this->getVariableIndex(static_cast<IdxT>(OMEGAG))));
        }
        if (auto port = ports_.out.template get<Wt3t1SignalOutputs::speedt>())
        {
          port.link(&y[OMEGAT], &(this->getVariableIndex(static_cast<IdxT>(OMEGAT))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT3T1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3t1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3t1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VW_ > ZERO<RealT>, "VW must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Htfrac_ < ONE<RealT>, "Htfrac must be less than 1");
        checks.check(Htfrac_ == ZERO<RealT> || Freq1_ > ZERO<RealT>, "Freq1 must be positive when Htfrac is positive");
        checks.check(ports_.out.template get<Wt3t1SignalOutputs::speedg>().connected(), "speedg output signal must be assigned");
        checks.check(ports_.in.template get<Wt3t1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Wt3t1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt3t1SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Wt3t1SignalInputs::theta>("theta");
        check_attached_signal.template operator()<Wt3t1SignalInputs::pm0>("pm0");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt3t1<scalar_type, index_type>::initialize()
      {
        const auto OMEGAT = static_cast<size_t>(Wt3t1InternalVariables::OMEGAT);
        const auto TTW    = static_cast<size_t>(Wt3t1InternalVariables::TTW);
        const auto OMEGAG = static_cast<size_t>(Wt3t1InternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(Wt3t1InternalVariables::DELTAG);
        const auto PMECH  = static_cast<size_t>(Wt3t1InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt3t1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT omegag = static_cast<RealT>(y[OMEGAG]);

        if (auto port = ports_.in.template get<Wt3t1SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(omegag) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Wt3t1: initial values must be finite\n";
          return 1;
        }

        ret = omegag > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt3t1: initial generator speed must be positive\n";
          return 1;
        }

        speed_             = omegag;
        const RealT omegat = omegag;
        const RealT deltag = ZERO<RealT>;
        const RealT tload  = pelec / omegag + Damp_ * (omegag - ONE<RealT>);
        const RealT ttw    = two_mass_ * tload;
        const RealT pmech  = this->toSystemBase(tload * omegat);

        y[OMEGAT] = omegat;
        y[TTW]    = ttw;
        y[DELTAG] = deltag;
        y[PMECH]  = pmech;

        theta_set_ = pitch_;
        if (auto port = ports_.in.template get<Wt3t1SignalInputs::theta>())
        {
          port.writeValue(theta_set_);
        }
        pm0_set_ = this->toSystemBase(tload * omegat);
        if (auto port = ports_.in.template get<Wt3t1SignalInputs::pm0>())
        {
          port.writeValue(pm0_set_);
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
      int Wt3t1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto OMEGAT = static_cast<size_t>(Wt3t1InternalVariables::OMEGAT);
        const auto TTW    = static_cast<size_t>(Wt3t1InternalVariables::TTW);
        const auto OMEGAG = static_cast<size_t>(Wt3t1InternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(Wt3t1InternalVariables::DELTAG);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OMEGAT] = true;
        tag_[TTW]    = true;
        tag_[OMEGAG] = true;
        tag_[DELTAG] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt3t1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt3t1<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC = static_cast<size_t>(Wt3t1ExternalVariables::PELEC);
        const auto THETA = static_cast<size_t>(Wt3t1ExternalVariables::THETA);
        const auto PM0   = static_cast<size_t>(Wt3t1ExternalVariables::PM0);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt3t1SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3t1SignalInputs::theta>())
        {
          ws_indices_[THETA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3t1SignalInputs::pm0>())
        {
          ws_indices_[PM0] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt3t1<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC = static_cast<size_t>(Wt3t1ExternalVariables::PELEC);
        const auto THETA = static_cast<size_t>(Wt3t1ExternalVariables::THETA);
        const auto PM0   = static_cast<size_t>(Wt3t1ExternalVariables::PM0);

        auto* ws = ws_.getData();

        ws[PELEC] = pelec_set_;
        ws[THETA] = theta_set_;
        ws[PM0]   = pm0_set_;

        if (auto port = ports_.in.template get<Wt3t1SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3t1SignalInputs::theta>())
        {
          ws[THETA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3t1SignalInputs::pm0>())
        {
          ws[PM0] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3t1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt3t1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto OMEGAT = static_cast<size_t>(Wt3t1InternalVariables::OMEGAT);
        const auto TTW    = static_cast<size_t>(Wt3t1InternalVariables::TTW);
        const auto OMEGAG = static_cast<size_t>(Wt3t1InternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(Wt3t1InternalVariables::DELTAG);
        const auto PMECH  = static_cast<size_t>(Wt3t1InternalVariables::PMECH);

        const auto PELEC = static_cast<size_t>(Wt3t1ExternalVariables::PELEC);
        const auto THETA = static_cast<size_t>(Wt3t1ExternalVariables::THETA);
        const auto PM0   = static_cast<size_t>(Wt3t1ExternalVariables::PM0);

        const ScalarT omegat = y[OMEGAT];
        const ScalarT ttw    = y[TTW];
        const ScalarT omegag = y[OMEGAG];
        const ScalarT pmech  = y[PMECH];

        const ScalarT omegat_dot = yp[OMEGAT];
        const ScalarT ttw_dot    = yp[TTW];
        const ScalarT omegag_dot = yp[OMEGAG];
        const ScalarT deltag_dot = yp[DELTAG];

        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT theta = ws[THETA];
        const ScalarT pm0   = this->toComponentBase(ws[PM0]);

        const ScalarT wbase  = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT tmech  = this->toComponentBase(pmech) / omegat;
        const ScalarT tload  = pelec / omegag + Damp_ * (omegag - ONE<RealT>);
        const ScalarT tshaft = ttw + DShaft_ * (omegat - omegag);
        const ScalarT accel  = (tmech - two_mass_ * tshaft - (ONE<RealT> - two_mass_) * tload) / (TWO<RealT> * Ht_);

        f[OMEGAT] = -omegat_dot + accel;
        f[TTW]    = -ttw_dot + stiffness_ * (omegat - omegag);
        f[OMEGAG] = -omegag_dot + gain_gen_ * (tshaft - tload) + (ONE<RealT> - two_mass_) * accel;
        f[DELTAG] = -deltag_dot + wbase * (omegag - speed_);
        f[PMECH]  = -this->toComponentBase(pmech) + pm0 - Kaero_ * theta * (theta - pitch_);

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
      void Wt3t1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wt3t1");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        VW_     = reader.readReal(Params::VW).value_or(VW_);
        H_      = reader.readReal(Params::H).value_or(H_);
        Damp_   = reader.readNonNegative(Params::Damp).value_or(Damp_);
        Kaero_  = reader.readNonNegative(Params::Kaero).value_or(Kaero_);
        Theta2_ = reader.readNonNegative(Params::Theta2).value_or(Theta2_);
        Htfrac_ = reader.readNonNegative(Params::Htfrac).value_or(Htfrac_);
        Freq1_  = reader.readNonNegative(Params::Freq1).value_or(Freq1_);
        DShaft_ = reader.readNonNegative(Params::DShaft).value_or(DShaft_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3t1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::speedt, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3t1InternalVariables::OMEGAT)]; });
        monitor_->set(Variable::speedg, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3t1InternalVariables::OMEGAG)]; });
        monitor_->set(Variable::twist, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3t1InternalVariables::TTW)]; });
        monitor_->set(Variable::deltag, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3t1InternalVariables::DELTAG)]; });
        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3t1InternalVariables::PMECH)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3t1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Htfrac_ > ZERO<RealT>)
        {
          two_mass_ = ONE<RealT>;
        }
        Ht_ = H_;
        if (Htfrac_ > ZERO<RealT>)
        {
          Ht_ = H_ * Htfrac_;
        }
        Hg_ = H_ - Ht_;
        if (Hg_ > ZERO<RealT>)
        {
          gain_gen_ = HALF<RealT> / Hg_;
        }
        const RealT resonance = TWO<RealT> * std::numbers::pi_v<RealT> * Freq1_;
        if (H_ > ZERO<RealT>)
        {
          stiffness_ = TWO<RealT> * Ht_ * Hg_ * resonance * resonance / H_;
        }
        if (VW_ > ONE<RealT>)
        {
          pitch_ = Theta2_ / static_cast<RealT>(0.75) * (ONE<RealT> - ONE<RealT> / (VW_ * VW_));
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
