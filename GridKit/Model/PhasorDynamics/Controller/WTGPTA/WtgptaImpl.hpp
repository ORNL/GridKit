/**
 * @file WtgptaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGPTA pitch-control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTA/Wtgpta.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTA/WtgptaData.hpp>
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
       * @brief Construct a WTGPTA pitch-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgpta<scalar_type, index_type>::Wtgpta(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WtgptaInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WtgptaExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WtgptaCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wtgpta<scalar_type, index_type>::~Wtgpta() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WtgptaSignalOutputs::theta>())
        {
          port.link(&y[THETA], &indices[THETA]);
        }
        return 0;
      }

      /**
       * @brief Validate the WTGPTA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgpta<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgpta");

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(ThetaMin_ < ThetaMax_, "ThetaMin must be less than ThetaMax");
        checks.check(RThetaMin_ < ZERO<RealT> && RThetaMax_ > ZERO<RealT>, "RThetaMin must be negative and RThetaMax positive");
        checks.check(ports_.out.template get<WtgptaSignalOutputs::theta>().connected(), "theta output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wtgpta: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT theta{theta_};
        const ScalarT omegat{speedt_};
        const ScalarT wref{wref_};
        const ScalarT pord{this->toComponentBase(pord_)};
        const ScalarT pref{this->toComponentBase(pref_)};

        const ScalarT ep = pord - pref;
        const ScalarT ew = omegat - wref + Kcc_ * ep;
        const ScalarT yc{std::clamp(ZERO<RealT>, ThetaMin_, ThetaMax_)};
        const ScalarT xc{restingIntegral(static_cast<RealT>(yc), ThetaMin_, ThetaMax_) - Kpc_ * ep};
        const ScalarT xw{restingIntegral(static_cast<RealT>(theta - yc), ThetaMin_, ThetaMax_) - Kpp_ * ew};

        y[THETA]    = theta_;
        y[XW]       = xw;
        y[XC]       = xc;
        y[EP]       = ep;
        y[EW]       = ew;
        y[THETAREF] = Math::clamp(xw + Kpp_ * ew, ThetaMin_, ThetaMax_) + Math::clamp(xc + Kpc_ * ep, ThetaMin_, ThetaMax_);

        w[OMEGAT] = ScalarT{speedt_};
        w[WREF]   = ScalarT{wref_};
        w[PORD]   = ScalarT{pord_};
        w[PREF]   = ScalarT{pref_};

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
      int Wtgpta<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[THETA] = true;
        tag_[XW]    = true;
        tag_[XC]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wtgpta<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgpta<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wtgpta<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT theta    = y[THETA];
        const ScalarT xw       = y[XW];
        const ScalarT xc       = y[XC];
        const ScalarT ep       = y[EP];
        const ScalarT ew       = y[EW];
        const ScalarT thetaref = y[THETAREF];

        const ScalarT theta_dot = yp[THETA];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xc_dot    = yp[XC];

        const ScalarT omegat = w[OMEGAT];
        const ScalarT wref   = w[WREF];
        const ScalarT pord   = this->toComponentBase(w[PORD]);
        const ScalarT pref   = this->toComponentBase(w[PREF]);

        f[THETA]    = -theta_dot + Math::antiwindup(theta, Math::clamp((thetaref - theta) / Tp_, RThetaMin_, RThetaMax_), ThetaMin_, ThetaMax_);
        f[XW]       = -xw_dot + Math::antiwindup(xw, Kip_ * ew, ThetaMin_, ThetaMax_);
        f[XC]       = -xc_dot + Math::antiwindup(xc, Kic_ * ep, ThetaMin_, ThetaMax_);
        f[EP]       = -ep + pord - pref;
        f[EW]       = -ew + omegat - wref + Kcc_ * ep;
        f[THETAREF] = -thetaref + Math::clamp(xw + Kpp_ * ew, ThetaMin_, ThetaMax_) + Math::clamp(xc + Kpc_ * ep, ThetaMin_, ThetaMax_);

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
      void Wtgpta<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wtgpta");
        const Model::ParameterReader    reader(data, "Wtgpta");

        theta_  = initial_values.requireReal(InitialValue::theta);
        speedt_ = initial_values.readReal(InitialValue::speedt).value_or(speedt_);
        wref_   = initial_values.readReal(InitialValue::wref).value_or(wref_);
        pord_   = initial_values.readReal(InitialValue::pord).value_or(pord_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);

        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kpp_       = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_       = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kpc_       = reader.readNonNegative(Params::Kpc).value_or(Kpc_);
        Kic_       = reader.readNonNegative(Params::Kic).value_or(Kic_);
        ThetaMin_  = reader.readReal(Params::ThetaMin).value_or(ThetaMin_);
        ThetaMax_  = reader.readReal(Params::ThetaMax).value_or(ThetaMax_);
        RThetaMin_ = reader.readReal(Params::RThetaMin).value_or(RThetaMin_);
        RThetaMax_ = reader.readReal(Params::RThetaMax).value_or(RThetaMax_);
        Kcc_       = reader.readReal(Params::Kcc).value_or(Kcc_);
        MVABase_   = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgpta<scalar_type, index_type>::initializeMonitor()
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
      void Wtgpta<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WTGPTA_MANIFEST>({&Tp_});

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
