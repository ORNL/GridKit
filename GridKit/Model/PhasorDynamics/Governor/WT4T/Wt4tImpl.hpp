/**
 * @file Wt4tImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT4T power-control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT4T/Wt4t.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT4T/Wt4tData.hpp>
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
       * @brief Construct a WT4T power-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt4t<scalar_type, index_type>::Wt4t(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt4tInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt4tExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt4tCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt4t<scalar_type, index_type>::~Wt4t() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt4tSignalOutputs::pord>())
        {
          port.link(&y[PORD], &indices[PORD]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT4T configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt4t<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt4t");

        checks.check(va_component_base_ > ZERO<RealT>, "MWCap must be positive");
        checks.check(dPmn_ < dPmx_, "dPmn must be less than dPmx");
        checks.check(ports_.out.template get<Wt4tSignalOutputs::pord>().connected(), "pord output signal must be assigned");
        checks.check(ports_.in.template get<Wt4tSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt4t: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pord{pord_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT reference = pelec + paux;
        const ScalarT dp        = reference - this->toComponentBase(pord);

        y[PF]   = pelec;
        y[XI]   = dp;
        y[XF]   = dp;
        y[DP]   = dp;
        y[PORD] = pord_;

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
      int Wt4t<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PF] = true;
        tag_[XI] = true;
        tag_[XF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt4t<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt4t<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt4t<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT pf   = y[PF];
        const ScalarT xi   = y[XI];
        const ScalarT xf   = y[XF];
        const ScalarT dp   = y[DP];
        const ScalarT pord = y[PORD];

        const ScalarT pf_dot = yp[PF];
        const ScalarT xi_dot = yp[XI];
        const ScalarT xf_dot = yp[XF];

        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT ep  = pf - pref + paux - Kf_ / Tf_ * (dp - xf);
        const ScalarT udp = Kpp_ * ep + xi;

        f[PF]   = -pf_dot + (pelec - pf) / Tpw_;
        f[XI]   = -xi_dot + Kip_ * Math::antiwindup(udp, ep, dPmn_, dPmx_);
        f[XF]   = -xf_dot + (dp - xf) / Tf_;
        f[DP]   = -dp + Math::clamp(udp, dPmn_, dPmx_);
        f[PORD] = -this->toComponentBase(pord) + pref - dp;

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
      void Wt4t<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt4t");
        const Model::ParameterReader    reader(data, "Wt4t");

        pord_  = initial_values.requireReal(InitialValue::pord);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        MWCap_ = reader.readReal(Params::MWCap).value_or(MWCap_);
        Tpw_   = reader.readNonNegative(Params::Tpw).value_or(Tpw_);
        Kpp_   = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_   = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kf_    = reader.readNonNegative(Params::Kf).value_or(Kf_);
        dPmx_  = reader.readReal(Params::dPmx).value_or(dPmx_);
        dPmn_  = reader.readReal(Params::dPmn).value_or(dPmn_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt4t<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[PORD]; });
        monitor_->set(Variable::dp, [this]
                      { return y_.getData()[DP]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt4t<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT4T_MANIFEST>({&Tpw_, &Tf_});

        this->setComponentBase(MWCap_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
