/**
 * @file Wt3p1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3P1 pitch-control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3P1/Wt3p1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3P1/Wt3p1Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a WT3P1 pitch-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3p1<scalar_type, index_type>::Wt3p1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt3p1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3p1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3p1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt3p1<scalar_type, index_type>::~Wt3p1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt3p1SignalOutputs::theta>())
        {
          port.link(&y[THETA], &indices[THETA]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT3P1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3p1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3p1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(ThetaMin_ < ThetaMax_, "ThetaMin must be less than ThetaMax");
        checks.check(RThetaMax_ > ZERO<RealT>, "RThetaMax must be positive");
        checks.check(ports_.out.template get<Wt3p1SignalOutputs::theta>().connected(), "theta output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt3p1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT theta{theta_};
        const ScalarT omegat{speedt_};
        const ScalarT wref{wref_};
        const ScalarT pord{this->toComponentBase(pord_)};

        const ScalarT ew = omegat - wref;
        const ScalarT ep = pord - Pset_;

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};

        const ScalarT xc = -closed;
        const ScalarT xw{restingIntegral(static_cast<RealT>(theta), ThetaMin_, ThetaMax_) - Kpp_ * ew};

        y[THETA]    = theta_;
        y[XW]       = xw;
        y[XC]       = xc;
        y[EW]       = ew;
        y[EP]       = ep;
        y[THETAREF] = Math::clamp(xw + Kpp_ * ew, ThetaMin_, ThetaMax_) + Math::ramp(xc + Kpc_ * ep);

        w[OMEGAT] = ScalarT{speedt_};
        w[WREF]   = ScalarT{wref_};
        w[PORD]   = ScalarT{pord_};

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
      int Wt3p1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[THETA] = true;
        tag_[XW]    = true;
        tag_[XC]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt3p1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3p1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3p1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT theta    = y[THETA];
        const ScalarT xw       = y[XW];
        const ScalarT xc       = y[XC];
        const ScalarT ew       = y[EW];
        const ScalarT ep       = y[EP];
        const ScalarT thetaref = y[THETAREF];

        const ScalarT theta_dot = yp[THETA];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xc_dot    = yp[XC];

        const ScalarT omegat = w[OMEGAT];
        const ScalarT wref   = w[WREF];
        const ScalarT pord   = this->toComponentBase(w[PORD]);

        f[THETA]    = -theta_dot + Math::antiwindup(theta, Math::slew((thetaref - theta) / Tp_, RThetaMax_), ThetaMin_, ThetaMax_);
        f[XW]       = -xw_dot + Math::antiwindup(xw, Kip_ * ew, ThetaMin_, ThetaMax_);
        f[XC]       = -xc_dot + awmin<ScalarT>(xc, Kic_ * ep, ZERO<RealT>);
        f[EW]       = -ew + omegat - wref;
        f[EP]       = -ep + pord - Pset_;
        f[THETAREF] = -thetaref + Math::clamp(xw + Kpp_ * ew, ThetaMin_, ThetaMax_) + Math::ramp(xc + Kpc_ * ep);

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
      void Wt3p1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3p1");
        const Model::ParameterReader    reader(data, "Wt3p1");

        theta_  = initial_values.requireReal(InitialValue::theta);
        speedt_ = initial_values.readReal(InitialValue::speedt).value_or(speedt_);
        wref_   = initial_values.readReal(InitialValue::wref).value_or(wref_);
        pord_   = initial_values.readReal(InitialValue::pord).value_or(pord_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kpp_       = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_       = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kpc_       = reader.readNonNegative(Params::Kpc).value_or(Kpc_);
        Kic_       = reader.readNonNegative(Params::Kic).value_or(Kic_);
        ThetaMin_  = reader.readReal(Params::ThetaMin).value_or(ThetaMin_);
        ThetaMax_  = reader.readReal(Params::ThetaMax).value_or(ThetaMax_);
        RThetaMax_ = reader.readReal(Params::RThetaMax).value_or(RThetaMax_);
        Pset_      = reader.readReal(Params::Pset).value_or(Pset_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3p1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::theta, [this]
                      { return y_.getData()[THETA]; });
        monitor_->set(Variable::pitchcontrol, [this]
                      { return y_.getData()[XW]; });
        monitor_->set(Variable::pitchcomp, [this]
                      { return y_.getData()[XC]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3p1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT3P1_MANIFEST>({&Tp_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
