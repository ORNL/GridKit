/**
 * @file PssshImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSSSH stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSH/Psssh.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSH/PssshData.hpp>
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
       * @brief Construct a PSSSH stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Psssh<scalar_type, index_type>::Psssh(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<PssshInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<PssshExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<PssshCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Psssh<scalar_type, index_type>::~Psssh() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Psssh<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<PssshSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the PSSSH configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Psssh<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Psssh");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(T1_ > ZERO<RealT> && T2_ > ZERO<RealT> && T3_ > ZERO<RealT> && T4_ > ZERO<RealT>, "T1, T2, T3, and T4 must be positive");
        checks.check(Vsmin_ <= ZERO<RealT> && Vsmax_ >= ZERO<RealT>, "Vsmin must be nonpositive and Vsmax nonnegative");
        checks.check(ports_.in.template get<PssshSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Psssh<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Psssh: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pelec{this->toComponentBase(pelec_)};

        y[X1]  = pelec;
        y[X2]  = ZERO<RealT>;
        y[X3]  = ZERO<RealT>;
        y[X4]  = ZERO<RealT>;
        y[X5]  = ZERO<RealT>;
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
      int Psssh<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Psssh<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Psssh<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Psssh<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Psssh<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Psssh<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT x5  = y[X5];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];

        const ScalarT pelec = this->toComponentBase(w[PELEC]);

        const ScalarT v1 = x1 - pelec - x2 / T1_ - x3 / T2_ - x4 / T3_ - x5 / T4_;
        const ScalarT v2 = K_ * (K0_ * v1 + K1_ / T1_ * x2 + K2_ / T2_ * x3 + K3_ / T3_ * x4 + K4_ / T4_ * x5);

        f[X1]  = -x1_dot + (pelec - x1) / Td_;
        f[X2]  = -x2_dot + v1;
        f[X3]  = -x3_dot + x2 / T1_;
        f[X4]  = -x4_dot + x3 / T2_;
        f[X5]  = -x5_dot + x4 / T3_;
        f[VSS] = -vss + Math::clamp(v2, Vsmin_, Vsmax_);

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
      void Psssh<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Psssh");
        const Model::ParameterReader    reader(data, "Psssh");

        output_ = initial_values.requireReal(InitialValue::output);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        K_     = reader.readReal(Params::K).value_or(K_);
        K0_    = reader.readReal(Params::K0).value_or(K0_);
        K1_    = reader.readReal(Params::K1).value_or(K1_);
        K2_    = reader.readReal(Params::K2).value_or(K2_);
        K3_    = reader.readReal(Params::K3).value_or(K3_);
        K4_    = reader.readReal(Params::K4).value_or(K4_);
        Td_    = reader.readNonNegative(Params::Td).value_or(Td_);
        T1_    = reader.readReal(Params::T1).value_or(T1_);
        T2_    = reader.readReal(Params::T2).value_or(T2_);
        T3_    = reader.readReal(Params::T3).value_or(T3_);
        T4_    = reader.readReal(Params::T4).value_or(T4_);
        Vsmax_ = reader.readReal(Params::Vsmax).value_or(Vsmax_);
        Vsmin_ = reader.readReal(Params::Vsmin).value_or(Vsmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Psssh<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Psssh<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PSSSH_MANIFEST>({&Td_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
