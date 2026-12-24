/**
 * @file StbsvcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STBSVC stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STBSVC/Stbsvc.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STBSVC/StbsvcData.hpp>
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
       * @brief Construct a STBSVC stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Stbsvc<scalar_type, index_type>::Stbsvc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<StbsvcInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<StbsvcExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<StbsvcCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Stbsvc<scalar_type, index_type>::~Stbsvc() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<StbsvcSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the STBSVC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stbsvc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stbsvc");

        checks.check(ports_.in.template get<StbsvcSignalInputs::input1>().connected(), "input1 input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Stbsvc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT input1{input1_};
        const ScalarT input2{input2_};

        const ScalarT x1 = Ks1_ * input1;
        const ScalarT x3 = Ks2_ * input2;

        y[X1]  = x1;
        y[X2]  = x1;
        y[X3]  = x3;
        y[X4]  = x3;
        y[X5]  = x1 + x3;
        y[VSS] = output_;

        w[INPUT1] = ScalarT{input1_};
        w[INPUT2] = ScalarT{input2_};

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
      int Stbsvc<scalar_type, index_type>::tagDifferentiable()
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
      int Stbsvc<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Stbsvc<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stbsvc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Stbsvc<scalar_type, index_type>::evaluateInternalResidual(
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

        const ScalarT input1 = w[INPUT1];
        const ScalarT input2 = w[INPUT2];

        const ScalarT v1 = Math::leadlag(x1, x2, Ts8_, Ts9_);
        const ScalarT v2 = Math::leadlag(x3, x4, Ts11_, Ts12_);
        const ScalarT v3 = KW_ * (v1 + v2 - wo_on_ * x5);

        f[X1]  = -x1_dot + (Ks1_ * input1 - x1) / Ts7_;
        f[X2]  = -x2_dot + (x1 - x2) / Ts9_;
        f[X3]  = -x3_dot + (Ks2_ * input2 - x3) / Ts10_;
        f[X4]  = -x4_dot + (x3 - x4) / Ts12_;
        f[X5]  = -x5_dot + (v1 + v2 - x5) / Ts14_;
        f[VSS] = -vss + Math::clamp(Ks3_ * v3, -Vscs_, Vscs_);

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
      void Stbsvc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Stbsvc");
        const Model::ParameterReader    reader(data, "Stbsvc");

        output_ = initial_values.requireReal(InitialValue::output);
        input1_ = initial_values.readReal(InitialValue::input1).value_or(input1_);
        input2_ = initial_values.readReal(InitialValue::input2).value_or(input2_);

        Ks1_  = reader.readReal(Params::Ks1).value_or(Ks1_);
        Ts7_  = reader.readNonNegative(Params::Ts7).value_or(Ts7_);
        Ts8_  = reader.readNonNegative(Params::Ts8).value_or(Ts8_);
        Ts9_  = reader.readNonNegative(Params::Ts9).value_or(Ts9_);
        Ts13_ = reader.readNonNegative(Params::Ts13).value_or(Ts13_);
        Ts14_ = reader.readNonNegative(Params::Ts14).value_or(Ts14_);
        Ks3_  = reader.readReal(Params::Ks3).value_or(Ks3_);
        Vscs_ = reader.readNonNegative(Params::Vscs).value_or(Vscs_);
        Ks2_  = reader.readReal(Params::Ks2).value_or(Ks2_);
        Ts10_ = reader.readNonNegative(Params::Ts10).value_or(Ts10_);
        Ts11_ = reader.readNonNegative(Params::Ts11).value_or(Ts11_);
        Ts12_ = reader.readNonNegative(Params::Ts12).value_or(Ts12_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Stbsvc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stbsvc<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<STBSVC_MANIFEST>({&Ts7_, &Ts9_, &Ts14_, &Ts10_, &Ts12_});

        wo_on_ = static_cast<RealT>(Ts14_ > TIME_CONSTANT_MINIMUM<RealT>);
        KW_    = ONE<RealT> + wo_on_ * (Ts13_ / Ts14_ - ONE<RealT>);
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
