/**
 * @file WesgovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WESGOV governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WESGOV/Wesgov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WESGOV/WesgovData.hpp>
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
       * @brief Construct a WESGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wesgov<scalar_type, index_type>::Wesgov(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WesgovInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WesgovExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WesgovCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wesgov<scalar_type, index_type>::~Wesgov() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WesgovSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the WESGOV configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wesgov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wesgov");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(DeltaTC_ == ZERO<RealT> && DeltaTP_ == ZERO<RealT>, "sampling periods DeltaTC and DeltaTP are not supported");
        checks.check(Alim_ == ZERO<RealT>, "change limit Alim is not supported");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must not be positive and dbH must not be negative");
        checks.check(ports_.out.template get<WesgovSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<WesgovSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wesgov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT pt = this->toComponentBase(pmech);
        const ScalarT ku = Kp_ * (pref + paux - Droop_ * pelec) - Math::deadband2(Kp_ * omega, Kp_ * dbL_, Kp_ * dbH_);

        y[PMEAS] = pelec;
        y[XI]    = pt;
        y[VALVE] = ku + pt;
        y[PT]    = pt;
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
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
      int Wesgov<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PMEAS] = true;
        tag_[XI]    = true;
        tag_[VALVE] = true;
        tag_[PT]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wesgov<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wesgov<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wesgov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xi    = y[XI];
        const ScalarT valve = y[VALVE];
        const ScalarT pt    = y[PT];
        const ScalarT pmech = y[PMECH];

        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT pt_dot    = yp[PT];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT ku = Kp_ * (pref + paux - Droop_ * pmeas) - Math::deadband2(Kp_ * omega, Kp_ * dbL_, Kp_ * dbH_);

        f[PMEAS] = -pmeas_dot + (pelec - pmeas) / Tpe_;
        f[XI]    = -xi_dot + ku / (Kp_ * Ti_);
        f[VALVE] = -valve_dot + (ku + xi - valve) / T1_;
        f[PT]    = -pt_dot + (valve - pt) / T2_;
        f[PMECH] = -this->toComponentBase(pmech) + pt;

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
      void Wesgov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wesgov");
        const Model::ParameterReader    reader(data, "Wesgov");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        DeltaTC_ = reader.readReal(Params::DeltaTC).value_or(DeltaTC_);
        DeltaTP_ = reader.readReal(Params::DeltaTP).value_or(DeltaTP_);
        Droop_   = reader.readNonNegative(Params::Droop).value_or(Droop_);
        Kp_      = reader.readReal(Params::Kp).value_or(Kp_);
        Ti_      = reader.readNonNegative(Params::Ti).value_or(Ti_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        Alim_    = reader.readReal(Params::Alim).value_or(Alim_);
        Tpe_     = reader.readNonNegative(Params::Tpe).value_or(Tpe_);
        dbH_     = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_     = reader.readReal(Params::dbL).value_or(dbL_);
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
      void Wesgov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::integral, [this]
                      { return y_.getData()[XI]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PMEAS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wesgov<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WESGOV_MANIFEST>({&Ti_, &T1_, &T2_, &Tpe_});
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
