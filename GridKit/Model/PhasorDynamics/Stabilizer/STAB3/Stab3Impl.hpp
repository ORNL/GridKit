/**
 * @file Stab3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STAB3 stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB3/Stab3.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB3/Stab3Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a STAB3 stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Stab3<scalar_type, index_type>::Stab3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Stab3InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Stab3ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Stab3CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Stab3<scalar_type, index_type>::~Stab3() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stab3<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Stab3SignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the STAB3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stab3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stab3");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(ports_.in.template get<Stab3SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Stab3<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Stab3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pelec{this->toComponentBase(pelec_)};

        Pref_            = static_cast<RealT>(pelec);
        const ScalarT x2 = pelec - Pref_;

        y[X1]  = pelec;
        y[X2]  = x2;
        y[X3]  = x2;
        y[VSS] = output_;

        w[PELEC] = ScalarT{pelec_};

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
      int Stab3<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Stab3<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Stab3<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Stab3<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stab3<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Stab3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];

        const ScalarT pelec = this->toComponentBase(w[PELEC]);

        f[X1]  = -x1_dot + (pelec - x1) / Tt_;
        f[X2]  = -x2_dot + (x1 - Pref_ - x2) / Tx1_;
        f[X3]  = -x3_dot + (x2 - x3) / Tx2_;
        f[VSS] = -vss + Math::clamp(Kx_ / Tx2_ * (x3 - x2), -Vlim_, Vlim_);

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
      void Stab3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Stab3");
        const Model::ParameterReader    reader(data, "Stab3");

        output_ = initial_values.requireReal(InitialValue::output);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        Tt_   = reader.readNonNegative(Params::Tt).value_or(Tt_);
        Tx1_  = reader.readNonNegative(Params::Tx1).value_or(Tx1_);
        Tx2_  = reader.readNonNegative(Params::Tx2).value_or(Tx2_);
        Kx_   = reader.readReal(Params::Kx).value_or(Kx_);
        Vlim_ = reader.readNonNegative(Params::Vlim).value_or(Vlim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Stab3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stab3<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<STAB3_MANIFEST>({&Tt_, &Tx1_, &Tx2_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
