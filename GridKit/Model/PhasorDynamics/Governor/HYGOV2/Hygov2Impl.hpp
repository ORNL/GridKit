/**
 * @file Hygov2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOV2 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV2/Hygov2.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV2/Hygov2Data.hpp>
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
       * @brief Construct a HYGOV2 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hygov2<scalar_type, index_type>::Hygov2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Hygov2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Hygov2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Hygov2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Hygov2<scalar_type, index_type>::~Hygov2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Hygov2SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the HYGOV2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygov2");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vgmax_ > ZERO<RealT>, "Vgmax must be positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<Hygov2SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Hygov2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT g   = this->toComponentBase(pmech) / Pmax_;
        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const ScalarT err = pref + paux - Kp_ * wdb - R_ * g;
        const ScalarT ua  = Ka_ * T1_ / T3_ * err;

        y[XI]    = ZERO<RealT>;
        y[XA]    = ZERO<RealT>;
        y[XV]    = ua;
        y[XR]    = g;
        y[XG]    = g;
        y[XT]    = g;
        y[G]     = g;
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
      int Hygov2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XI] = true;
        tag_[XA] = true;
        tag_[XV] = true;
        tag_[XR] = true;
        tag_[XG] = true;
        tag_[XT] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Hygov2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hygov2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Hygov2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xi    = y[XI];
        const ScalarT xa    = y[XA];
        const ScalarT xv    = y[XV];
        const ScalarT xr    = y[XR];
        const ScalarT xg    = y[XG];
        const ScalarT xt    = y[XT];
        const ScalarT g     = y[G];
        const ScalarT pmech = y[PMECH];

        const ScalarT xi_dot = yp[XI];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xv_dot = yp[XV];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xg_dot = yp[XG];
        const ScalarT xt_dot = yp[XT];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const ScalarT err = pref + paux - Kp_ * wdb - xi - R_ * g - Rtemp_ * (g - xr);
        const ScalarT ua  = xa + Ka_ * T1_ / T3_ * err;

        f[XI]    = -xi_dot + Ki_ * wdb;
        f[XA]    = -xa_dot + Ka_ / T3_ * err;
        f[XV]    = -xv_dot + (ua - xv) / T4_;
        f[XR]    = -xr_dot + (g - xr) / Tr_;
        f[XG]    = -xg_dot + Math::clamp(Math::leadlag(ua, xv, T2_, T4_), -Vgmax_, Vgmax_);
        f[XT]    = -xt_dot + (g - xt) / T6_;
        f[G]     = -g + Math::clamp(xg, Gmin_, Gmax_);
        f[PMECH] = -this->toComponentBase(pmech) + Pmax_ * Math::leadlag(g, xt, -T5_, T6_);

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
      void Hygov2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Hygov2");
        const Model::ParameterReader    reader(data, "Hygov2");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Kp_    = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_    = reader.readReal(Params::Ki).value_or(Ki_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_    = reader.readNonNegative(Params::T6).value_or(T6_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Rtemp_ = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        R_     = reader.readReal(Params::R).value_or(R_);
        Vgmax_ = reader.readReal(Params::Vgmax).value_or(Vgmax_);
        Gmax_  = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_  = reader.readReal(Params::Gmin).value_or(Gmin_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hygov2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hygov2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<HYGOV2_MANIFEST>({&T3_, &T4_, &T6_, &Tr_});
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
