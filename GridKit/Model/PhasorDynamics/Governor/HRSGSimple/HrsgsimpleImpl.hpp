/**
 * @file HrsgsimpleImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HRSGSimple governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HRSGSimple/Hrsgsimple.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HRSGSimple/HrsgsimpleData.hpp>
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
       * @brief Construct a HRSGSimple governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hrsgsimple<scalar_type, index_type>::Hrsgsimple(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<HrsgsimpleInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<HrsgsimpleExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<HrsgsimpleCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Hrsgsimple<scalar_type, index_type>::~Hrsgsimple() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<HrsgsimpleSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the HRSGSimple configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hrsgsimple<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hrsgsimple");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(ports_.out.template get<HrsgsimpleSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Hrsgsimple: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT psource1{this->toComponentBase(psource1_)};
        const ScalarT psource2{this->toComponentBase(psource2_)};
        const ScalarT psource3{this->toComponentBase(psource3_)};
        const ScalarT psource4{this->toComponentBase(psource4_)};
        const ScalarT psource5{this->toComponentBase(psource5_)};
        const ScalarT psource6{this->toComponentBase(psource6_)};

        const ScalarT xp   = this->toComponentBase(pmech);
        const ScalarT psum = K1_ * psource1 + K2_ * psource2 + K3_ * psource3 + K4_ * psource4 + K5_ * psource5 + K6_ * psource6;
        mult_              = static_cast<RealT>(xp / psum);

        y[XP]    = xp;
        y[PMECH] = pmech_;

        w[PSOURCE1] = ScalarT{psource1_};
        w[PSOURCE2] = ScalarT{psource2_};
        w[PSOURCE3] = ScalarT{psource3_};
        w[PSOURCE4] = ScalarT{psource4_};
        w[PSOURCE5] = ScalarT{psource5_};
        w[PSOURCE6] = ScalarT{psource6_};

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
      int Hrsgsimple<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XP] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Hrsgsimple<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hrsgsimple<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Hrsgsimple<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xp    = y[XP];
        const ScalarT pmech = y[PMECH];

        const ScalarT xp_dot = yp[XP];

        const ScalarT psource1 = this->toComponentBase(w[PSOURCE1]);
        const ScalarT psource2 = this->toComponentBase(w[PSOURCE2]);
        const ScalarT psource3 = this->toComponentBase(w[PSOURCE3]);
        const ScalarT psource4 = this->toComponentBase(w[PSOURCE4]);
        const ScalarT psource5 = this->toComponentBase(w[PSOURCE5]);
        const ScalarT psource6 = this->toComponentBase(w[PSOURCE6]);

        const ScalarT psum = K1_ * psource1 + K2_ * psource2 + K3_ * psource3 + K4_ * psource4 + K5_ * psource5 + K6_ * psource6;

        f[XP]    = -xp_dot + Math::antiwindup(xp, mult_ * psum - xp, ZERO<RealT>, Pmax_) / T_;
        f[PMECH] = -this->toComponentBase(pmech) + xp;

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
      void Hrsgsimple<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Hrsgsimple");
        const Model::ParameterReader    reader(data, "Hrsgsimple");

        pmech_    = initial_values.requireReal(InitialValue::pmech);
        psource1_ = initial_values.readReal(InitialValue::psource1).value_or(psource1_);
        psource2_ = initial_values.readReal(InitialValue::psource2).value_or(psource2_);
        psource3_ = initial_values.readReal(InitialValue::psource3).value_or(psource3_);
        psource4_ = initial_values.readReal(InitialValue::psource4).value_or(psource4_);
        psource5_ = initial_values.readReal(InitialValue::psource5).value_or(psource5_);
        psource6_ = initial_values.readReal(InitialValue::psource6).value_or(psource6_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        K1_   = reader.readNonNegative(Params::K1).value_or(K1_);
        K2_   = reader.readNonNegative(Params::K2).value_or(K2_);
        K3_   = reader.readNonNegative(Params::K3).value_or(K3_);
        K4_   = reader.readNonNegative(Params::K4).value_or(K4_);
        K5_   = reader.readNonNegative(Params::K5).value_or(K5_);
        K6_   = reader.readNonNegative(Params::K6).value_or(K6_);
        T_    = reader.readNonNegative(Params::T).value_or(T_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hrsgsimple<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::multiplier, [this]
                      { return mult_; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hrsgsimple<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<HRSGSIMPLE_MANIFEST>({&T_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
