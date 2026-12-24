/**
 * @file Isogov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ISOGOV1 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1Data.hpp>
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
       * @brief Construct a ISOGOV1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Isogov1<scalar_type, index_type>::Isogov1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Isogov1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Isogov1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Isogov1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Isogov1<scalar_type, index_type>::~Isogov1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Isogov1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the ISOGOV1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Isogov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Isogov1");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(ports_.out.template get<Isogov1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Isogov1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};

        const ScalarT valve = this->toComponentBase(pmech) + Dt_ * omega;

        y[XT]    = valve;
        y[VALVE] = valve;
        y[XI]    = valve;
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
      int Isogov1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]    = true;
        tag_[VALVE] = true;
        tag_[XI]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Isogov1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Isogov1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Isogov1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Isogov1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt    = y[XT];
        const ScalarT valve = y[VALVE];
        const ScalarT xi    = y[XI];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot    = yp[XT];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xi_dot    = yp[XI];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT ew = pref + paux - omega;

        f[XT]    = -xt_dot + (valve - xt) / T3_;
        f[VALVE] = -valve_dot + Math::antiwindup(valve, (ew / R_ + xi - valve) / T1_, Vmin_, Vmax_);
        f[XI]    = -xi_dot + Ki_ * ew;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(valve, xt, T2_, T3_) - Dt_ * omega;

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
      void Isogov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Isogov1");
        const Model::ParameterReader    reader(data, "Isogov1");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        R_    = reader.readReal(Params::R).value_or(R_);
        Ki_   = reader.readNonNegative(Params::Ki).value_or(Ki_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        Vmax_ = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_ = reader.readReal(Params::Vmin).value_or(Vmin_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Dt_   = reader.readReal(Params::Dt).value_or(Dt_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Isogov1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[VALVE]; });
        monitor_->set(Variable::integral, [this]
                      { return y_.getData()[XI]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Isogov1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ISOGOV1_MANIFEST>({&T1_, &T3_});
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
