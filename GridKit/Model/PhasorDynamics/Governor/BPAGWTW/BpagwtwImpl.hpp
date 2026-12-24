/**
 * @file BpagwtwImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAGWTW governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGWTW/Bpagwtw.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGWTW/BpagwtwData.hpp>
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
       * @brief Construct a BPAGWTW governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpagwtw<scalar_type, index_type>::Bpagwtw(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<BpagwtwInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<BpagwtwExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<BpagwtwCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Bpagwtw<scalar_type, index_type>::~Bpagwtw() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<BpagwtwSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the BPAGWTW configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpagwtw<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpagwtw");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(ports_.out.template get<BpagwtwSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Bpagwtw: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT x1  = K_ * omega;
        const ScalarT pgv = Math::clamp(pref + paux - x1, Pmin_, Pmax_);

        y[XT]    = pgv;
        y[X1]    = x1;
        y[X2]    = x1;
        y[PGV]   = pgv;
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
      int Bpagwtw<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[X1] = true;
        tag_[X2] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Bpagwtw<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bpagwtw<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bpagwtw<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt    = y[XT];
        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT pgv   = y[PGV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot = yp[XT];
        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        f[XT]    = -xt_dot + TWO<RealT> * (pgv - xt) / Tw_;
        f[X1]    = -x1_dot + (K_ * omega - x1) / T1_;
        f[X2]    = -x2_dot + (Math::leadlag(K_ * omega, x1, T2_, T1_) - x2) / T3_;
        f[PGV]   = -pgv + Math::clamp(pref + paux - x2, Pmin_, Pmax_);
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(pgv, xt, -Tw_, HALF<RealT> * Tw_);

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
      void Bpagwtw<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpagwtw");
        const Model::ParameterReader    reader(data, "Bpagwtw");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        K_    = reader.readReal(Params::K).value_or(K_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_ = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tw_   = reader.readNonNegative(Params::Tw).value_or(Tw_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpagwtw<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gatepower, [this]
                      { return y_.getData()[PGV]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpagwtw<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<BPAGWTW_MANIFEST>({&T1_, &T3_, &Tw_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
