/**
 * @file Stab4Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STAB4 stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB4/Stab4.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB4/Stab4Data.hpp>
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
       * @brief Construct a STAB4 stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Stab4<scalar_type, index_type>::Stab4(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Stab4InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Stab4ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Stab4CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Stab4<scalar_type, index_type>::~Stab4() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stab4<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Stab4SignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the STAB4 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stab4<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stab4");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(L1_ <= ZERO<RealT> && L2_ >= ZERO<RealT>, "L1 must be nonpositive and L2 nonnegative");
        checks.check(ports_.in.template get<Stab4SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Stab4<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Stab4: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pelec{this->toComponentBase(pelec_)};

        Pref_            = static_cast<RealT>(pelec);
        const ScalarT x2 = pelec - Pref_;
        const ScalarT v1 = Kx_ / Tx2_ * (pelec - Pref_ - x2);

        y[X1]  = pelec;
        y[X2]  = x2;
        y[X3]  = v1;
        y[X4]  = v1;
        y[X5]  = v1;
        y[X6]  = v1;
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
      int Stab4<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Stab4<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Stab4<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Stab4<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stab4<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Stab4<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT x6  = y[X6];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];
        const ScalarT x6_dot = yp[X6];

        const ScalarT pelec = this->toComponentBase(w[PELEC]);

        const ScalarT v1 = Kx_ / Tx2_ * (x1 - Pref_ - x2);
        const ScalarT v2 = Math::leadlag(v1, x3, Ta_, Tx1_);
        const ScalarT v3 = Math::leadlag(v2, x4, Tb_, Tc_);

        f[X1]  = -x1_dot + (pelec - x1) / Tt_;
        f[X2]  = -x2_dot + (x1 - Pref_ - x2) / Tx2_;
        f[X3]  = -x3_dot + (v1 - x3) / Tx1_;
        f[X4]  = -x4_dot + (v2 - x4) / Tc_;
        f[X5]  = -x5_dot + (v3 - x5) / Td_;
        f[X6]  = -x6_dot + (x5 - x6) / Te_;
        f[VSS] = -vss + Math::clamp(x6, L1_, L2_);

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
      void Stab4<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Stab4");
        const Model::ParameterReader    reader(data, "Stab4");

        output_ = initial_values.requireReal(InitialValue::output);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_ = reader.readReal(Params::mva).value_or(mva_);
        Kx_  = reader.readReal(Params::Kx).value_or(Kx_);
        Tt_  = reader.readNonNegative(Params::Tt).value_or(Tt_);
        Tx1_ = reader.readNonNegative(Params::Tx1).value_or(Tx1_);
        Tx2_ = reader.readNonNegative(Params::Tx2).value_or(Tx2_);
        Ta_  = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_  = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_  = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Td_  = reader.readNonNegative(Params::Td).value_or(Td_);
        Te_  = reader.readNonNegative(Params::Te).value_or(Te_);
        L1_  = reader.readReal(Params::L1).value_or(L1_);
        L2_  = reader.readReal(Params::L2).value_or(L2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Stab4<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stab4<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<STAB4_MANIFEST>({&Tt_, &Tx1_, &Tx2_, &Tc_, &Td_, &Te_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
