/**
 * @file IvostImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IVOST stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IVOST/Ivost.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IVOST/IvostData.hpp>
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
       * @brief Construct a IVOST stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ivost<scalar_type, index_type>::Ivost(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<IvostInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<IvostExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<IvostCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ivost<scalar_type, index_type>::~Ivost() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<IvostSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the IVOST configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ivost<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ivost");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(A2_ > ZERO<RealT> && A4_ > ZERO<RealT> && A6_ > ZERO<RealT>, "A2, A4, and A6 must be positive");
        checks.check(VMin1_ < VMax1_, "VMin1 must be less than VMax1");
        checks.check(VMin3_ < VMax3_, "VMin3 must be less than VMax3");
        checks.check(VMin5_ < VMax5_, "VMin5 must be less than VMax5");
        checks.check(ports_.in.template get<IvostSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ivost: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pelec{this->toComponentBase(pelec_)};

        const ScalarT u1 = K1_ * A1_ / A2_ * pelec;
        const ScalarT v1 = Math::clamp(u1, VMin1_, VMax1_);
        const ScalarT u3 = K3_ * A3_ / A4_ * v1;
        const ScalarT v3 = Math::clamp(u3, VMin3_, VMax3_);

        y[X1]  = u1 - K1_ * T1_ / T2_ * pelec;
        y[X2]  = u3 - K3_ * T3_ / T4_ * v1;
        y[X3]  = K5_ * (A5_ / A6_ - T5_ / T6_) * v3;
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
      int Ivost<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ivost<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ivost<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ivost<scalar_type, index_type>::evaluateInternalResidual(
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

        const ScalarT u1 = x1 + K1_ * T1_ / T2_ * pelec;
        const ScalarT v1 = Math::clamp(u1, VMin1_, VMax1_);
        const ScalarT u3 = x2 + K3_ * T3_ / T4_ * v1;
        const ScalarT v3 = Math::clamp(u3, VMin3_, VMax3_);

        f[X1]  = -x1_dot + Math::antiwindup(u1, (K1_ * (A1_ - A2_ * T1_ / T2_) * pelec - A2_ * x1) / T2_, VMin1_, VMax1_);
        f[X2]  = -x2_dot + Math::antiwindup(u3, (K3_ * (A3_ - A4_ * T3_ / T4_) * v1 - A4_ * x2) / T4_, VMin3_, VMax3_);
        f[X3]  = -x3_dot + (K5_ * (A5_ - A6_ * T5_ / T6_) * v3 - A6_ * x3) / T6_;
        f[VSS] = -vss + Math::clamp(x3 + K5_ * T5_ / T6_ * v3, VMin5_, VMax5_);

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
      void Ivost<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ivost");
        const Model::ParameterReader    reader(data, "Ivost");

        output_ = initial_values.requireReal(InitialValue::output);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        K1_    = reader.readReal(Params::K1).value_or(K1_);
        A1_    = reader.readReal(Params::A1).value_or(A1_);
        A2_    = reader.readReal(Params::A2).value_or(A2_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        VMax1_ = reader.readReal(Params::VMax1).value_or(VMax1_);
        VMin1_ = reader.readReal(Params::VMin1).value_or(VMin1_);
        K3_    = reader.readReal(Params::K3).value_or(K3_);
        A3_    = reader.readReal(Params::A3).value_or(A3_);
        A4_    = reader.readReal(Params::A4).value_or(A4_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        VMax3_ = reader.readReal(Params::VMax3).value_or(VMax3_);
        VMin3_ = reader.readReal(Params::VMin3).value_or(VMin3_);
        K5_    = reader.readReal(Params::K5).value_or(K5_);
        A5_    = reader.readReal(Params::A5).value_or(A5_);
        A6_    = reader.readReal(Params::A6).value_or(A6_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_    = reader.readNonNegative(Params::T6).value_or(T6_);
        VMax5_ = reader.readReal(Params::VMax5).value_or(VMax5_);
        VMin5_ = reader.readReal(Params::VMin5).value_or(VMin5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ivost<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ivost<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<IVOST_MANIFEST>({&T2_, &T4_, &T6_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
