/**
 * @file BpaghImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAGH governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGH/Bpagh.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGH/BpaghData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a BPAGH governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpagh<scalar_type, index_type>::Bpagh(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<BpaghInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<BpaghExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<BpaghCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Bpagh<scalar_type, index_type>::~Bpagh() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<BpaghSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the BPAGH configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpagh<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpagh");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Pdown_ < ZERO<RealT> && ZERO<RealT> < Pup_, "Pdown must be negative and Pup positive");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(ports_.out.template get<BpaghSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Bpagh: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT g   = this->toComponentBase(pmech);
        const ScalarT err = R_ * (pref + paux - g) - K1_ * omega;

        y[XT]    = g;
        y[G]     = g;
        y[V]     = std::clamp(static_cast<RealT>(err / Tg_), Pdown_, Pup_);
        y[XD]    = g;
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
        w[PREF]  = ScalarT{pref_};
        w[PAUX]  = ScalarT{paux_};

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
      int Bpagh<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[G]  = true;
        tag_[V]  = true;
        tag_[XD] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Bpagh<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Bpagh<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bpagh<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bpagh<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt    = y[XT];
        const ScalarT g     = y[G];
        const ScalarT v     = y[V];
        const ScalarT xd    = y[XD];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot = yp[XT];
        const ScalarT g_dot  = yp[G];
        const ScalarT v_dot  = yp[V];
        const ScalarT xd_dot = yp[XD];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT err = R_ * (pref + paux - g) - K1_ * omega - Dd_ * (g - xd);

        f[XT]    = -xt_dot + TWO<RealT> * (g - xt) / Tw_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, Pdown_, Pup_), ZERO<RealT>, Pmax_);
        f[V]     = -v_dot + Math::antiwindup(v, (err / Tg_ - v) / Tp_, Pdown_, Pup_);
        f[XD]    = -xd_dot + (g - xd) / Td_;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(g, xt, -Tw_, HALF<RealT> * Tw_);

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
      void Bpagh<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpagh");
        const Model::ParameterReader    reader(data, "Bpagh");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        K1_    = reader.readReal(Params::K1).value_or(K1_);
        R_     = reader.readReal(Params::R).value_or(R_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Pup_   = reader.readReal(Params::Pup).value_or(Pup_);
        Pdown_ = reader.readReal(Params::Pdown).value_or(Pdown_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Dd_    = reader.readReal(Params::Dd).value_or(Dd_);
        Td_    = reader.readNonNegative(Params::Td).value_or(Td_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpagh<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::velocity, [this]
                      { return y_.getData()[V]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpagh<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<BPAGH_MANIFEST>({&Tg_, &Tp_, &Td_, &Tw_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
