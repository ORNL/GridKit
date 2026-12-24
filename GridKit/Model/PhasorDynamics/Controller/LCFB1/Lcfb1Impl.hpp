/**
 * @file Lcfb1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LCFB1 turbine load model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1/Lcfb1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1/Lcfb1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a LCFB1 turbine load from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Lcfb1<scalar_type, index_type>::Lcfb1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Lcfb1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Lcfb1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Lcfb1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Lcfb1<scalar_type, index_type>::~Lcfb1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Lcfb1SignalOutputs::pref>())
        {
          port.link(&y[PREF], &indices[PREF]);
        }
        return 0;
      }

      /**
       * @brief Validate the LCFB1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Lcfb1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Lcfb1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Type_ == 0 || Type_ == 1, "Type must be 0 or 1");
        checks.check(emax_ > ZERO<RealT>, "emax must be positive");
        checks.check(Irmax_ > ZERO<RealT>, "Irmax must be positive");
        checks.check(!FrequencyBiasFlag_ || ports_.in.template get<Lcfb1SignalInputs::freq>().connected(), "freq signal is required when FrequencyBiasFlag is enabled");
        checks.check(ports_.out.template get<Lcfb1SignalOutputs::pref>().connected(), "pref output signal must be assigned");
        checks.check(ports_.in.template get<Lcfb1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Lcfb1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pref{pref_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT freq{freq_};
        const ScalarT pmwset{this->toComponentBase(pmwset_)};

        const ScalarT ep = power_on_ * (pmwset - bias_on_ * Fb_ * (ONE<RealT> - freq) - pelec);
        Pref0_           = static_cast<RealT>(this->toComponentBase(pref) / Kout_);

        y[PF]   = pelec;
        y[XI]   = ZERO<RealT>;
        y[ERR]  = emax_ * Math::clamp(Math::deadband2(ep / emax_, -db_ / emax_, db_ / emax_), -ONE<RealT>, ONE<RealT>);
        y[PREF] = pref_;

        w[PELEC]  = ScalarT{pelec_};
        w[FREQ]   = ScalarT{freq_};
        w[PMWSET] = ScalarT{pmwset_};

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
      int Lcfb1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PF] = true;
        tag_[XI] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Lcfb1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Lcfb1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Lcfb1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Lcfb1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Lcfb1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT pf   = y[PF];
        const ScalarT xi   = y[XI];
        const ScalarT err  = y[ERR];
        const ScalarT pref = y[PREF];

        const ScalarT pf_dot = yp[PF];
        const ScalarT xi_dot = yp[XI];

        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT freq   = w[FREQ];
        const ScalarT pmwset = this->toComponentBase(w[PMWSET]);

        const ScalarT ep = power_on_ * (pmwset - bias_on_ * Fb_ * (ONE<RealT> - freq) - pf);

        f[PF]   = -pf_dot + (pelec - pf) / Tpelec_;
        f[XI]   = -xi_dot + Ki_ * emax_ * Math::antiwindup(xi / Irmax_, err / emax_, -ONE<RealT>, ONE<RealT>);
        f[ERR]  = -err + emax_ * Math::clamp(Math::deadband2(ep / emax_, -db_ / emax_, db_ / emax_), -ONE<RealT>, ONE<RealT>);
        f[PREF] = -this->toComponentBase(pref) + Kout_ * (Pref0_ + Irmax_ * Math::clamp((xi + Kp_ * err) / Irmax_, -ONE<RealT>, ONE<RealT>));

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
      void Lcfb1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Lcfb1");
        const Model::ParameterReader    reader(data, "Lcfb1");

        pref_   = initial_values.requireReal(InitialValue::pref);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        freq_   = initial_values.readReal(InitialValue::freq).value_or(freq_);
        pmwset_ = initial_values.readReal(InitialValue::pmwset).value_or(pmwset_);

        mva_               = reader.readReal(Params::mva).value_or(mva_);
        Type_              = reader.readInteger(Params::Type).value_or(Type_);
        FrequencyBiasFlag_ = reader.readBool(Params::FrequencyBiasFlag).value_or(FrequencyBiasFlag_);
        PowerControlFlag_  = reader.readBool(Params::PowerControlFlag).value_or(PowerControlFlag_);
        db_                = reader.readNonNegative(Params::db).value_or(db_);
        emax_              = reader.readReal(Params::emax).value_or(emax_);
        Fb_                = reader.readReal(Params::Fb).value_or(Fb_);
        Kp_                = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_                = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Tpelec_            = reader.readNonNegative(Params::Tpelec).value_or(Tpelec_);
        Irmax_             = reader.readReal(Params::Irmax).value_or(Irmax_);
        Kdrp_              = reader.readReal(Params::Kdrp).value_or(Kdrp_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Lcfb1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pref, [this]
                      { return y_.getData()[PREF]; });
        monitor_->set(Variable::error, [this]
                      { return y_.getData()[ERR]; });
        monitor_->set(Variable::bias, [this]
                      { return y_.getData()[XI]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Lcfb1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<LCFB1_MANIFEST>({&Tpelec_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        bias_on_  = static_cast<RealT>(FrequencyBiasFlag_);
        power_on_ = static_cast<RealT>(PowerControlFlag_);
        Kout_     = ONE<RealT>;
        if (Type_ != 0)
        {
          Kout_ = Kdrp_;
          if (Kdrp_ <= ZERO<RealT>)
          {
            Kout_ = static_cast<RealT>(25.0);
          }
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
