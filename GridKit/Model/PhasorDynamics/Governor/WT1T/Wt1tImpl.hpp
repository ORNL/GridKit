/**
 * @file Wt1tImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT1T drive-train model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT1T/Wt1t.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT1T/Wt1tData.hpp>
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
       * @brief Construct a WT1T drive-train from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt1t<scalar_type, index_type>::Wt1t(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt1tInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt1tExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt1tCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt1t<scalar_type, index_type>::~Wt1t() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt1t<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt1tSignalOutputs::speedt>())
        {
          port.link(&y[OMEGAT], &indices[OMEGAT]);
        }
        if (auto port = ports_.out.template get<Wt1tSignalOutputs::speedg>())
        {
          port.link(&y[OMEGAG], &indices[OMEGAG]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT1T configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt1t<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt1t");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Htfrac_ < ONE<RealT>, "Htfrac must be less than 1");
        checks.check(Htfrac_ == ZERO<RealT> || Freq1_ > ZERO<RealT>, "Freq1 must be positive when Htfrac is positive");
        checks.check(ports_.in.template get<Wt1tSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt1t<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt1t: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omegag{speedg_};
        const ScalarT pelec{this->toComponentBase(pelec_)};

        speed_              = static_cast<RealT>(omegag);
        const ScalarT tload = (pelec + damping_ * omegag) / (ONE<RealT> + omegag);

        ScalarT twist{ZERO<RealT>};
        if (Kshaft_ > ZERO<RealT>)
        {
          twist = two_mass_ * TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * tload / Kshaft_;
        }

        y[OMEGAT] = speedt_;
        y[TWIST]  = twist;
        y[OMEGAG] = speedg_;
        y[DELTAG] = ZERO<RealT>;

        w[PMECH] = ScalarT{pmech_};
        w[PELEC] = ScalarT{pelec_};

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
      int Wt1t<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OMEGAT] = true;
        tag_[TWIST]  = true;
        tag_[OMEGAG] = true;
        tag_[DELTAG] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt1t<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt1t<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt1t<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt1t<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt1t<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT omegat = y[OMEGAT];
        const ScalarT twist  = y[TWIST];
        const ScalarT omegag = y[OMEGAG];

        const ScalarT omegat_dot = yp[OMEGAT];
        const ScalarT twist_dot  = yp[TWIST];
        const ScalarT omegag_dot = yp[OMEGAG];
        const ScalarT deltag_dot = yp[DELTAG];

        const ScalarT pmech = this->toComponentBase(w[PMECH]);
        const ScalarT pelec = this->toComponentBase(w[PELEC]);

        const ScalarT wbase  = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT tmech  = pmech / (ONE<RealT> + omegat);
        const ScalarT tload  = (pelec + damping_ * omegag) / (ONE<RealT> + omegag);
        const ScalarT tshaft = Kshaft_ / wbase * twist + DShaft_ * (omegat - omegag);
        const ScalarT accel  = (tmech - two_mass_ * tshaft - (ONE<RealT> - two_mass_) * tload) / (TWO<RealT> * Ht_);

        f[OMEGAT] = -omegat_dot + accel;
        f[TWIST]  = -twist_dot + wbase * (omegat - omegag);
        f[OMEGAG] = -omegag_dot + two_mass_ * (tshaft - tload) / (TWO<RealT> * Hg_) + (ONE<RealT> - two_mass_) * accel;
        f[DELTAG] = -deltag_dot + wbase * (omegag - speed_);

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
      void Wt1t<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt1t");
        const Model::ParameterReader    reader(data, "Wt1t");

        speedt_ = initial_values.requireReal(InitialValue::speedt);
        speedg_ = initial_values.requireReal(InitialValue::speedg);
        pmech_  = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        H_      = reader.readReal(Params::H).value_or(H_);
        Damp_   = reader.readNonNegative(Params::Damp).value_or(Damp_);
        Htfrac_ = reader.readNonNegative(Params::Htfrac).value_or(Htfrac_);
        Freq1_  = reader.readNonNegative(Params::Freq1).value_or(Freq1_);
        DShaft_ = reader.readNonNegative(Params::DShaft).value_or(DShaft_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt1t<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::speedt, [this]
                      { return y_.getData()[OMEGAT]; });
        monitor_->set(Variable::speedg, [this]
                      { return y_.getData()[OMEGAG]; });
        monitor_->set(Variable::twist, [this]
                      { return y_.getData()[TWIST]; });
        monitor_->set(Variable::deltag, [this]
                      { return y_.getData()[DELTAG]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt1t<scalar_type, index_type>::setDerivedParameters()
      {
        if (Htfrac_ > ZERO<RealT>)
        {
          two_mass_ = ONE<RealT>;
        }
        Ht_      = H_ * (Htfrac_ + ONE<RealT> - two_mass_);
        Hg_      = H_ * (ONE<RealT> - Htfrac_);
        Kshaft_  = TWO<RealT> * Ht_ * Hg_ / H_ * std::pow(TWO<RealT> * std::numbers::pi_v<RealT> * Freq1_, 2);
        damping_ = (ONE<RealT> - two_mass_) * Damp_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
