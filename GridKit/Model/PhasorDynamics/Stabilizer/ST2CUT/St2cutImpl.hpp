/**
 * @file St2cutImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST2CUT stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cut.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cutData.hpp>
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
       * @brief Construct a ST2CUT stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St2cut<scalar_type, index_type>::St2cut(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<St2cutInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<St2cutExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<St2cutCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      St2cut<scalar_type, index_type>::~St2cut() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<St2cutSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the ST2CUT configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St2cut<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St2cut");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Lsmin_ <= ZERO<RealT> && Lsmax_ >= ZERO<RealT>, "Lsmin must be nonpositive and Lsmax nonnegative");
        checks.check(Vcu_ == ZERO<RealT> || Vcl_ == ZERO<RealT> || Vcl_ < Vcu_, "Vcl must be less than Vcu");
        checks.check(ports_.in.template get<St2cutSignalInputs::input1>().connected(), "input1 input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "St2cut: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT input1{input1_};
        const ScalarT input2{input2_};

        const ScalarT v0 = K1_ * input1 + K2_ * input2;
        const ScalarT v1 = KW_ * (v0 - wo_on_ * v0);
        Vto_             = static_cast<RealT>(ec);

        y[X1]  = input1;
        y[X2]  = input2;
        y[X3]  = v0;
        y[X4]  = v1;
        y[X5]  = v1;
        y[X6]  = v1;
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
      int St2cut<scalar_type, index_type>::tagDifferentiable()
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
      int St2cut<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void St2cut<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* St2cut<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int St2cut<scalar_type, index_type>::evaluateInternalResidual(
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

        const ScalarT input1 = w[INPUT1];
        const ScalarT input2 = w[INPUT2];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT v0 = K1_ * x1 + K2_ * x2;
        const ScalarT v1 = KW_ * (v0 - wo_on_ * x3);
        const ScalarT v2 = Math::leadlag(v1, x4, T5_, T6_);
        const ScalarT v3 = Math::leadlag(v2, x5, T7_, T8_);
        const ScalarT v4 = Math::leadlag(v3, x6, T9_, T10_);
        const ScalarT cu = ONE<RealT> + cu_on_ * (Math::below(ec - Vto_, Vcu_) - ONE<RealT>);
        const ScalarT cl = ONE<RealT> + cl_on_ * (Math::above(ec - Vto_, Vcl_) - ONE<RealT>);

        f[X1]  = -x1_dot + (input1 - x1) / T1_;
        f[X2]  = -x2_dot + (input2 - x2) / T2_;
        f[X3]  = -x3_dot + (v0 - x3) / T4_;
        f[X4]  = -x4_dot + (v1 - x4) / T6_;
        f[X5]  = -x5_dot + (v2 - x5) / T8_;
        f[X6]  = -x6_dot + (v3 - x6) / T10_;
        f[VSS] = -vss + cu * cl * Math::clamp(v4, Lsmin_, Lsmax_);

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
      void St2cut<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St2cut");
        const Model::ParameterReader    reader(data, "St2cut");

        output_ = initial_values.requireReal(InitialValue::output);
        input1_ = initial_values.readReal(InitialValue::input1).value_or(input1_);
        input2_ = initial_values.readReal(InitialValue::input2).value_or(input2_);

        K1_    = reader.readReal(Params::K1).value_or(K1_);
        K2_    = reader.readReal(Params::K2).value_or(K2_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_    = reader.readNonNegative(Params::T6).value_or(T6_);
        T7_    = reader.readNonNegative(Params::T7).value_or(T7_);
        T8_    = reader.readNonNegative(Params::T8).value_or(T8_);
        T9_    = reader.readNonNegative(Params::T9).value_or(T9_);
        T10_   = reader.readNonNegative(Params::T10).value_or(T10_);
        Lsmax_ = reader.readReal(Params::Lsmax).value_or(Lsmax_);
        Lsmin_ = reader.readReal(Params::Lsmin).value_or(Lsmin_);
        Vcu_   = reader.readReal(Params::Vcu).value_or(Vcu_);
        Vcl_   = reader.readReal(Params::Vcl).value_or(Vcl_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St2cut<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St2cut<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ST2CUT_MANIFEST>({&T1_, &T2_, &T4_, &T6_, &T8_, &T10_});

        wo_on_ = static_cast<RealT>(T4_ > TIME_CONSTANT_MINIMUM<RealT>);
        KW_    = ONE<RealT> + wo_on_ * (T3_ / T4_ - ONE<RealT>);
        cu_on_ = static_cast<RealT>(Vcu_ != ZERO<RealT>);
        cl_on_ = static_cast<RealT>(Vcl_ != ZERO<RealT>);
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
