/**
 * @file Tgov1dImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV1D governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV1D/Tgov1d.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV1D/Tgov1dData.hpp>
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
       * @brief Construct a TGOV1D governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov1d<scalar_type, index_type>::Tgov1d(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Tgov1dInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov1dExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov1dCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Tgov1d<scalar_type, index_type>::~Tgov1d() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h       = h_.getData();
        auto* indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Tgov1dSignalOutputs::pmech>())
        {
          port.link(&h[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the TGOV1D configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1d<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov1d");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must be less than or equal to Pvmax");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<Tgov1dSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tgov1d: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const RealT wdb = Math::deadband2(freq_system_base_ * speed_, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const RealT pv  = std::clamp(this->toComponentBase(pmech_) + Dt_ * wdb, Pvmin_, Pvmax_);

        y[XTURB]            = pv;
        y[PV]               = pv;
        h_.getData()[PMECH] = pmech_;
        h_.setDataUpdated();

        w[OMEGA] = ScalarT{speed_};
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
      int Tgov1d<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XTURB] = true;
        tag_[PV]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Tgov1d<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tgov1d<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov1d<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xturb = y[XTURB];
        const ScalarT pv    = y[PV];

        const ScalarT xturb_dot = yp[XTURB];
        const ScalarT pv_dot    = yp[PV];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;

        f[XTURB] = -xturb_dot + (pv - xturb) / T3_;
        f[PV]    = -pv_dot + Math::antiwindup(pv, -pv + (pref - wdb) / R_, Pvmin_, Pvmax_) / T1_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov1d<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT* w,
          ScalarT*       h)
      {
        const ScalarT omega = w[OMEGA];
        const ScalarT wdb   = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        h[PMECH]            = this->toSystemBase(Math::leadlag(y[PV], y[XTURB], T2_, T3_) - Dt_ * wdb);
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
      void Tgov1d<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Tgov1d");
        const Model::ParameterReader    reader(data, "Tgov1d");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);

        Trate_ = reader.readReal(Params::Trate).value_or(Trate_);
        R_     = reader.readReal(Params::R).value_or(R_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readReal(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Pvmax_ = reader.readReal(Params::Pvmax).value_or(Pvmax_);
        Pvmin_ = reader.readReal(Params::Pvmin).value_or(Pvmin_);
        Dt_    = reader.readReal(Params::Dt).value_or(Dt_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov1d<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return h_.getData()[PMECH]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[PV]; });
        monitor_->set(Variable::turbine, [this]
                      { return y_.getData()[XTURB]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov1d<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TGOV1D_MANIFEST>({&T1_, &T3_});

        this->setComponentBase(Trate_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
