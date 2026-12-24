/**
 * @file Wt3tImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3T drive-train model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T/Wt3t.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT3T/Wt3tData.hpp>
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
       * @brief Construct a WT3T drive-train from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3t<scalar_type, index_type>::Wt3t(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt3tInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3tExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3tCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt3t<scalar_type, index_type>::~Wt3t() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3t<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt3tSignalOutputs::speedg>())
        {
          port.link(&y[OMEGAG], &indices[OMEGAG]);
        }
        if (auto port = ports_.out.template get<Wt3tSignalOutputs::speedt>())
        {
          port.link(&y[OMEGAT], &indices[OMEGAT]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT3T configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3t<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3t");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VW_ > ZERO<RealT>, "VW must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Htfrac_ < ONE<RealT>, "Htfrac must be less than 1");
        checks.check(Htfrac_ == ZERO<RealT> || Freq1_ > ZERO<RealT>, "Freq1 must be positive when Htfrac is positive");
        checks.check(ports_.out.template get<Wt3tSignalOutputs::speedg>().connected(), "speedg output signal must be assigned");
        checks.check(ports_.in.template get<Wt3tSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt3t<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt3t: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omegag{speedg_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT theta{theta_};
        const ScalarT pm0{this->toComponentBase(pm0_)};

        speed_              = static_cast<RealT>(omegag);
        const ScalarT tload = (pelec + damping_ * (omegag - ONE<RealT>) ) / omegag;

        y[OMEGAT] = speedt_;
        y[TTW]    = two_mass_ * tload;
        y[OMEGAG] = speedg_;
        y[DELTAG] = ZERO<RealT>;
        y[PMECH]  = this->toSystemBase(pm0 - Kaero_ * theta * (theta - pitch_));

        w[PELEC] = ScalarT{pelec_};
        w[THETA] = ScalarT{theta_};
        w[PM0]   = ScalarT{pm0_};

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
      int Wt3t<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OMEGAT] = true;
        tag_[TTW]    = true;
        tag_[OMEGAG] = true;
        tag_[DELTAG] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt3t<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt3t<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt3t<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3t<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3t<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT omegat = y[OMEGAT];
        const ScalarT ttw    = y[TTW];
        const ScalarT omegag = y[OMEGAG];
        const ScalarT pmech  = y[PMECH];

        const ScalarT omegat_dot = yp[OMEGAT];
        const ScalarT ttw_dot    = yp[TTW];
        const ScalarT omegag_dot = yp[OMEGAG];
        const ScalarT deltag_dot = yp[DELTAG];

        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT theta = w[THETA];
        const ScalarT pm0   = this->toComponentBase(w[PM0]);

        const ScalarT wbase  = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT tmech  = this->toComponentBase(pmech) / omegat;
        const ScalarT tload  = (pelec + damping_ * (omegag - ONE<RealT>) ) / omegag;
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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt3t<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3t");
        const Model::ParameterReader    reader(data, "Wt3t");

        speedg_ = initial_values.requireReal(InitialValue::speedg);
        speedt_ = initial_values.requireReal(InitialValue::speedt);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        theta_  = initial_values.readReal(InitialValue::theta).value_or(theta_);
        pm0_    = initial_values.readReal(InitialValue::pm0).value_or(pm0_);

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
      void Wt3t<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::speedt, [this]
                      { return y_.getData()[OMEGAT]; });
        monitor_->set(Variable::speedg, [this]
                      { return y_.getData()[OMEGAG]; });
        monitor_->set(Variable::twist, [this]
                      { return y_.getData()[TTW]; });
        monitor_->set(Variable::deltag, [this]
                      { return y_.getData()[DELTAG]; });
        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3t<scalar_type, index_type>::setDerivedParameters()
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
        damping_ = (ONE<RealT> - two_mass_) * Damp_;
        if (VW_ > ONE<RealT>)
        {
          pitch_ = Theta2_ / static_cast<RealT>(0.75) * (ONE<RealT> - ONE<RealT> / (VW_ * VW_));
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
