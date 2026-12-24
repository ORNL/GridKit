/**
 * @file BpaggImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAGG governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGG/Bpagg.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGG/BpaggData.hpp>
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
       * @brief Construct a BPAGG governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpagg<scalar_type, index_type>::Bpagg(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<BpaggInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<BpaggExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<BpaggCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Bpagg<scalar_type, index_type>::~Bpagg() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpagg<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<BpaggSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the BPAGG configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpagg<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpagg");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(ports_.out.template get<BpaggSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpagg<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Bpagg: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT xll = K1_ * omega;
        const ScalarT pv  = Math::clamp(pref + paux - xll, ZERO<RealT>, Pmax_);

        y[XT]    = pv;
        y[XLL]   = xll;
        y[P3]    = pv;
        y[P4]    = pv;
        y[PV]    = pv;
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
      int Bpagg<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]  = true;
        tag_[XLL] = true;
        tag_[P3]  = true;
        tag_[P4]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Bpagg<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Bpagg<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Bpagg<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bpagg<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bpagg<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt    = y[XT];
        const ScalarT xll   = y[XLL];
        const ScalarT p3    = y[P3];
        const ScalarT p4    = y[P4];
        const ScalarT pv    = y[PV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot  = yp[XT];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT p3_dot  = yp[P3];
        const ScalarT p4_dot  = yp[P4];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        f[XT]    = -xt_dot + (p4 - xt) / T5_;
        f[XLL]   = -xll_dot + (K1_ * omega - xll) / T1_;
        f[P3]    = -p3_dot + (pv - p3) / T3_;
        f[P4]    = -p4_dot + (p3 - p4) / T4_;
        f[PV]    = -pv + Math::clamp(pref + paux - Math::leadlag(K1_ * omega, xll, T2_, T1_), ZERO<RealT>, Pmax_);
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(p4, xt, F_ * T5_, T5_);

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
      void Bpagg<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpagg");
        const Model::ParameterReader    reader(data, "Bpagg");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        K1_   = reader.readNonNegative(Params::K1).value_or(K1_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_   = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_   = reader.readNonNegative(Params::T5).value_or(T5_);
        F_    = reader.readNonNegative(Params::F).value_or(F_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpagg<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[PV]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpagg<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<BPAGG_MANIFEST>({&T1_, &T3_, &T4_, &T5_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
