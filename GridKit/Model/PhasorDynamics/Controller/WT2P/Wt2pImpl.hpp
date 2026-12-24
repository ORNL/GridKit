/**
 * @file Wt2pImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT2P aerodynamic model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2P/Wt2p.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2P/Wt2pData.hpp>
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
       * @brief Construct a WT2P aerodynamic from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt2p<scalar_type, index_type>::Wt2p(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt2pInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt2pExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt2pCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt2p<scalar_type, index_type>::~Wt2p() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt2p<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt2pSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT2P configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt2p<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt2p");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pimin_ < Pimax_, "Pimin must be less than Pimax");
        checks.check(ports_.out.template get<Wt2pSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<Wt2pSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Wt2pSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt2p<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt2p: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT wref{wref_};
        const ScalarT pref{this->toComponentBase(pref_)};

        const ScalarT p1 = this->toComponentBase(pmech);

        y[PF]    = pelec;
        y[XI]    = p1;
        y[P1]    = p1;
        y[PMECH] = pmech_;
        y[ERR]   = Kw_ * (wref - omega) + Kdroop_ * (pref - pelec);
        y[PC]    = p1;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[WREF]  = ScalarT{wref_};
        w[PREF]  = ScalarT{pref_};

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
      int Wt2p<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PF]    = true;
        tag_[XI]    = true;
        tag_[P1]    = true;
        tag_[PMECH] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt2p<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt2p<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt2p<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt2p<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt2p<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT pf    = y[PF];
        const ScalarT xi    = y[XI];
        const ScalarT p1    = y[P1];
        const ScalarT pmech = y[PMECH];
        const ScalarT err   = y[ERR];
        const ScalarT pc    = y[PC];

        const ScalarT pf_dot    = yp[PF];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT p1_dot    = yp[P1];
        const ScalarT pmech_dot = yp[PMECH];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT wref  = w[WREF];
        const ScalarT pref  = this->toComponentBase(w[PREF]);

        f[PF]    = -pf_dot + (pelec - pf) / Tpe_;
        f[XI]    = -xi_dot + Math::antiwindup(Kp_ * err + xi, Ki_ * err, Pimin_, Pimax_);
        f[P1]    = -p1_dot + (pc - p1) / T1_;
        f[PMECH] = -pmech_dot + (this->toSystemBase(p1) - pmech) / T2_;
        f[ERR]   = -err + Kw_ * (wref - omega) + Kdroop_ * (pref - pf);
        f[PC]    = -pc + Math::clamp(Kp_ * err + xi, Pimin_, Pimax_);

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
      void Wt2p<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt2p");
        const Model::ParameterReader    reader(data, "Wt2p");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        wref_  = initial_values.readReal(InitialValue::wref).value_or(wref_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Kdroop_ = reader.readNonNegative(Params::Kdroop).value_or(Kdroop_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        Tpe_    = reader.readNonNegative(Params::Tpe).value_or(Tpe_);
        Pimax_  = reader.readReal(Params::Pimax).value_or(Pimax_);
        Pimin_  = reader.readReal(Params::Pimin).value_or(Pimin_);
        Kw_     = reader.readReal(Params::Kw).value_or(Kw_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt2p<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::pc, [this]
                      { return y_.getData()[PC]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt2p<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT2P_MANIFEST>({&T1_, &T2_, &Tpe_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
