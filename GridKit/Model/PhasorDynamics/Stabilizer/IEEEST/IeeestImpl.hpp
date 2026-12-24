#pragma once

/**
 * @file IeeestImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEST Power System Stabilizer.
 */

#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/Ieeest.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IEEEST/IeeestData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      Ieeest<scalar_type, index_type>::Ieeest(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<IeeestInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<IeeestExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<IeeestCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieeest<scalar_type, index_type>::~Ieeest()
      {
      }

      template <typename scalar_type, typename index_type>
      void Ieeest<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "Ieeest");
        input_  = initial_values.readReal(InitialValue::input).value_or(input_);
        output_ = initial_values.readReal(InitialValue::output).value_or(output_);

        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeest");

        A1_     = reader.readReal(Parameter::A1).value_or(A1_);
        A2_     = reader.readReal(Parameter::A2).value_or(A2_);
        A3_     = reader.readReal(Parameter::A3).value_or(A3_);
        A4_     = reader.readReal(Parameter::A4).value_or(A4_);
        A5_     = reader.readReal(Parameter::A5).value_or(A5_);
        A6_     = reader.readReal(Parameter::A6).value_or(A6_);
        T1_     = reader.readReal(Parameter::T1).value_or(T1_);
        T2_     = reader.readReal(Parameter::T2).value_or(T2_);
        T3_     = reader.readReal(Parameter::T3).value_or(T3_);
        T4_     = reader.readReal(Parameter::T4).value_or(T4_);
        T5_     = reader.readReal(Parameter::T5).value_or(T5_);
        T6_     = reader.readReal(Parameter::T6).value_or(T6_);
        Ks_     = reader.readReal(Parameter::Ks).value_or(Ks_);
        Lsmin_  = reader.readReal(Parameter::Lsmin).value_or(Lsmin_);
        Lsmax_  = reader.readReal(Parameter::Lsmax).value_or(Lsmax_);
        Vcl_    = reader.readReal(Parameter::Vcl).value_or(Vcl_);
        Vcu_    = reader.readReal(Parameter::Vcu).value_or(Vcu_);
        Tdelay_ = reader.readReal(Parameter::Tdelay).value_or(Tdelay_);

        a0_ = 1;
        a1_ = A1_ + A3_;
        a2_ = A2_ + A4_ + A1_ * A3_;
        a3_ = A1_ * A4_ + A2_ * A3_;
        a4_ = A2_ * A4_;

        // Precompute masks and safe inverse coefficients so the residual stays branch-free.
        use_notch_    = static_cast<RealT>(a2_ != 0.0 || a3_ != 0.0 || a4_ != 0.0);
        bypass_notch_ = 1.0 - use_notch_;

        use_4th_order_ = static_cast<RealT>(a4_ != 0.0);
        use_3rd_order_ = static_cast<RealT>(a4_ == 0.0 && a3_ != 0.0);
        use_2nd_order_ = static_cast<RealT>(a4_ == 0.0 && a3_ == 0.0 && a2_ != 0.0);
        safe_inv_a4_   = use_4th_order_ / (a4_ + (1.0 - use_4th_order_));
        safe_inv_a3_   = use_3rd_order_ / (a3_ + (1.0 - use_3rd_order_));
        safe_inv_a2_   = use_2nd_order_ / (a2_ + (1.0 - use_2nd_order_));

        use_T2_block_    = static_cast<RealT>(T2_ != 0.0);
        bypass_T2_block_ = 1.0 - use_T2_block_;

        use_T4_block_    = static_cast<RealT>(T4_ != 0.0);
        bypass_T4_block_ = 1.0 - use_T4_block_;

        use_T6_block_    = static_cast<RealT>(T6_ != 0.0);
        bypass_T6_block_ = 1.0 - use_T6_block_;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<IeeestSignalOutputs::output>())
        {
          port.link(&h[VSS], &h_indices[VSS]);
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeest<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeest");

        auto input_port = ports_.in.template get<IeeestSignalInputs::input>();
        if (!input_port.connected())
        {
          checks.fail("required input signal U is not attached");
        }
        if (input_port.connected() && !input_port.linked())
        {
          checks.fail("input signal U attached with no linked source");
        }

        if (a4_ == 0 && a3_ == 0 && a2_ == 0 && a1_ != 0)
        {
          checks.fail("a2, a3, and a4 are all zero - no valid notch filter");
        }

        return checks;
      }

      /// Initialize from this device's operating point.
      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeest: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y  = y_.getData();
        auto* h  = h_.getData();
        auto* yp = yp_.getData();

        for (IdxT i = 0; i < size_; ++i)
        {
          y[static_cast<size_t>(i)]  = 0.0;
          yp[static_cast<size_t>(i)] = 0.0;
        }

        y[X1] = use_notch_ * input_;
        y[X5] = input_;
        y[X6] = input_;
        y[X7] = input_;
        y[V4] = input_;
        y[V5] = input_;
        y[V6] = input_;

        // Preserve the current T6 = 0 bypass behavior.
        y[V7]  = bypass_T6_block_ * Ks_ * input_;
        h[VSS] = output_;

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        auto* w = w_.getData();
        w[U]    = input_;
        w_.setDataUpdated();
        y_.setDataUpdated();
        h_.setDataUpdated();
        yp_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = (T2_ != 0.0);
        tag_[X6] = (T4_ != 0.0);
        tag_[X7] = (T6_ != 0.0);
        tag_[V4] = false;
        tag_[V5] = false;
        tag_[V6] = false;
        tag_[V7] = false;

        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * @param rel_tol The relative tolerance which can be used to pick the
       *        absolute tolerance.
       * @tparam scalar_type Scalar data type
       * @tparam index_type Index data type
       * @return int 0 if successful, non-zero otherwise.
       *
       * This represents a "noise" level close to zero for which pure relative
       * error cannot be used.
       */
      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeest<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        ScalarT x1 = y[X1];
        ScalarT x2 = y[X2];
        ScalarT x3 = y[X3];
        ScalarT x4 = y[X4];
        ScalarT x5 = y[X5];
        ScalarT x6 = y[X6];
        ScalarT x7 = y[X7];
        ScalarT v4 = y[V4];
        ScalarT v5 = y[V5];
        ScalarT v6 = y[V6];
        ScalarT v7 = y[V7];

        ScalarT x1_dot = yp[X1];
        ScalarT x2_dot = yp[X2];
        ScalarT x3_dot = yp[X3];
        ScalarT x4_dot = yp[X4];
        ScalarT x5_dot = yp[X5];
        ScalarT x6_dot = yp[X6];
        ScalarT x7_dot = yp[X7];

        const ScalarT input = w[U];

        const ScalarT x2_rhs = (use_4th_order_ + use_3rd_order_) * x3
                               + use_2nd_order_ * (-a0_ * x1 - a1_ * x2 + input) * safe_inv_a2_;

        const RealT t2 = T2_ + bypass_T2_block_;
        const RealT t4 = T4_ + bypass_T4_block_;

        f[X1] = -x1_dot + use_notch_ * x2;
        f[X2] = -x2_dot + x2_rhs;
        f[X3] = -x3_dot + use_4th_order_ * x4
                + use_3rd_order_ * (-a0_ * x1 - a1_ * x2 - a2_ * x3 + input) * safe_inv_a3_;
        f[X4] = -x4_dot + use_4th_order_ * (-a0_ * x1 - a1_ * x2 - a2_ * x3 - a3_ * x4 + input) * safe_inv_a4_;
        f[X5] = -use_T2_block_ * x5_dot + (v4 - x5) / t2;
        f[X6] = -use_T4_block_ * x6_dot + (v5 - x6) / t4;
        f[X7] = -T6_ * x7_dot - x7 + v6;
        f[V4] = -v4 + bypass_notch_ * input + use_notch_ * (x1 + A5_ * x2 + A6_ * x2_rhs);
        f[V5] = -v5 + use_T2_block_ * Math::leadlag(v4, x5, T1_, t2) + bypass_T2_block_ * v4;
        f[V6] = -v6 + use_T4_block_ * Math::leadlag(v5, x6, T3_, t4) + bypass_T4_block_ * v5;
        f[V7] = use_T6_block_ * (-T6_ * v7 + Ks_ * T5_ * (v6 - x7)) + bypass_T6_block_ * (Ks_ * v6 - v7);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeest<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[VSS] = Math::clamp(y[V7], Lsmin_, Lsmax_);

        return 0;
      }

      /**
       * @brief Set the system variable index of the connected input signal
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::setIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);

        auto* w_indices = w_indices_.getData();

        if (auto input_port = ports_.in.template get<IeeestSignalInputs::input>())
        {
          w_indices[U] = input_port.signalVariableIndex();
        }

        w_indices_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Ieeest<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        if (auto input_port = ports_.in.template get<IeeestSignalInputs::input>())
        {
          w[U] = input_port.readSignal();
        }

        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::evaluateResidual()
      {
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* w  = w_.getData();
        auto*       f  = f_.getData();
        auto*       h  = h_.getData();

        if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
        {
          return status;
        }

        if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
        {
          return status;
        }

        f_.setDataUpdated();
        h_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeest<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Ieeest<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::vss,
            [this]
            {
              const auto* h = h_.getData();
              return h[VSS];
            });
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
