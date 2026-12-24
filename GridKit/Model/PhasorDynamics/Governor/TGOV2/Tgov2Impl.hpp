/**
 * @file Tgov2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV2 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV2/Tgov2.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV2/Tgov2Data.hpp>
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
       * @brief Construct a TGOV2 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov2<scalar_type, index_type>::Tgov2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Tgov2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Tgov2<scalar_type, index_type>::~Tgov2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Tgov2SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the TGOV2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov2");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Vmin_ <= Vmax_, "Vmin must not exceed Vmax");
        checks.check(ports_.out.template get<Tgov2SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tgov2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT ivalve{ivalve_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT vt{std::clamp(static_cast<RealT>((pref + paux - omega) / R_), Vmin_, Vmax_)};
        const ScalarT prh = (ONE<RealT> - K_) * vt;

        y[VT]    = vt;
        y[PRH]   = prh;
        y[PIV]   = ivalve * prh;
        y[PMECH] = pmech_;

        w[OMEGA]  = ScalarT{speed_};
        w[IVALVE] = ScalarT{ivalve_};
        w[PREF]   = ScalarT{pref_};
        w[PAUX]   = ScalarT{paux_};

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
      int Tgov2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VT]  = true;
        tag_[PRH] = true;
        tag_[PIV] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Tgov2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tgov2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vt    = y[VT];
        const ScalarT prh   = y[PRH];
        const ScalarT piv   = y[PIV];
        const ScalarT pmech = y[PMECH];

        const ScalarT vt_dot  = yp[VT];
        const ScalarT prh_dot = yp[PRH];
        const ScalarT piv_dot = yp[PIV];

        const ScalarT omega  = w[OMEGA];
        const ScalarT ivalve = w[IVALVE];
        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT paux   = this->toComponentBase(w[PAUX]);

        f[VT]    = -vt_dot + Math::antiwindup(vt, ((pref + paux - omega) / R_ - vt) / T1_, Vmin_, Vmax_);
        f[PRH]   = -prh_dot + ((ONE<RealT> - K_) * vt - prh) / T3_;
        f[PIV]   = -piv_dot + (ivalve * prh - piv) / Tt_;
        f[PMECH] = -this->toComponentBase(pmech) + K_ * vt + piv - Dt_ * omega;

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
      void Tgov2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Tgov2");
        const Model::ParameterReader    reader(data, "Tgov2");

        pmech_  = initial_values.requireReal(InitialValue::pmech);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ivalve_ = initial_values.readReal(InitialValue::ivalve).value_or(ivalve_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_   = initial_values.readReal(InitialValue::paux).value_or(paux_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        R_    = reader.readReal(Params::R).value_or(R_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        Vmax_ = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_ = reader.readReal(Params::Vmin).value_or(Vmin_);
        K_    = reader.readReal(Params::K).value_or(K_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Dt_   = reader.readReal(Params::Dt).value_or(Dt_);
        Tt_   = reader.readNonNegative(Params::Tt).value_or(Tt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[VT]; });
        monitor_->set(Variable::reheat, [this]
                      { return y_.getData()[PRH]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TGOV2_MANIFEST>({&T1_, &T3_, &Tt_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
