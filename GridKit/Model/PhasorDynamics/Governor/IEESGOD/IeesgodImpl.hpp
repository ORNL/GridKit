/**
 * @file IeesgodImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEESGOD governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGOD/Ieesgod.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGOD/IeesgodData.hpp>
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
       * @brief Construct a IEESGOD governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieesgod<scalar_type, index_type>::Ieesgod(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<IeesgodInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<IeesgodExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<IeesgodCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieesgod<scalar_type, index_type>::~Ieesgod() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<IeesgodSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the IEESGOD configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieesgod<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieesgod");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<IeesgodSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieesgod: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const ScalarT x1  = K1_ * wdb;
        const ScalarT pv  = Math::clamp(pref + paux - x1, Pmin_, Pmax_);
        const ScalarT p5  = K2_ * pv;

        y[X1]    = x1;
        y[X2]    = x1;
        y[P4]    = pv;
        y[P5]    = p5;
        y[P6]    = K3_ * p5;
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
      int Ieesgod<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[P4] = true;
        tag_[P5] = true;
        tag_[P6] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ieesgod<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieesgod<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieesgod<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT p4    = y[P4];
        const ScalarT p5    = y[P5];
        const ScalarT p6    = y[P6];
        const ScalarT pv    = y[PV];
        const ScalarT pmech = y[PMECH];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT p4_dot = yp[P4];
        const ScalarT p5_dot = yp[P5];
        const ScalarT p6_dot = yp[P6];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;

        f[X1]    = -x1_dot + (K1_ * wdb - x1) / T1_;
        f[X2]    = -x2_dot + (Math::leadlag(K1_ * wdb, x1, T2_, T1_) - x2) / T3_;
        f[P4]    = -p4_dot + (pv - p4) / T4_;
        f[P5]    = -p5_dot + (K2_ * p4 - p5) / T5_;
        f[P6]    = -p6_dot + (K3_ * p5 - p6) / T6_;
        f[PV]    = -pv + Math::clamp(pref + paux - x2, Pmin_, Pmax_);
        f[PMECH] = -this->toComponentBase(pmech) + (ONE<RealT> - K2_) * p4 + (ONE<RealT> - K3_) * p5 + p6;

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
      void Ieesgod<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieesgod");
        const Model::ParameterReader    reader(data, "Ieesgod");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_   = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_   = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_   = reader.readNonNegative(Params::T6).value_or(T6_);
        K1_   = reader.readReal(Params::K1).value_or(K1_);
        K2_   = reader.readReal(Params::K2).value_or(K2_);
        K3_   = reader.readReal(Params::K3).value_or(K3_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_ = reader.readReal(Params::Pmin).value_or(Pmin_);
        dbH_  = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_  = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieesgod<scalar_type, index_type>::initializeMonitor()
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
      void Ieesgod<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<IEESGOD_MANIFEST>({&T1_, &T3_, &T4_, &T5_, &T6_});
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
