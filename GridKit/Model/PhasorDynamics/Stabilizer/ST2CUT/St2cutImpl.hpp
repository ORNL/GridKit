/**
 * @file St2cutImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST2CUT stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cut.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/ST2CUT/St2cutData.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St2cutInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St2cut<scalar_type, index_type>::~St2cut()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(St2cutInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<St2cutExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St2cutSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST2CUT configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St2cut<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St2cut");

        bus_ports_.verify(checks);

        checks.check(Lsmin_ <= ZERO<RealT> && Lsmax_ >= ZERO<RealT>, "Lsmin must be nonpositive and Lsmax nonnegative");
        checks.check(Vcu_ == ZERO<RealT> || Vcl_ == ZERO<RealT> || Vcl_ < Vcu_, "Vcl must be less than Vcu");
        checks.check(ports_.in.template get<St2cutSignalInputs::input1>().connected(), "input1 input signal must be assigned");

        auto check_attached_signal = [&]<St2cutSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St2cutSignalInputs::input1>("input1");
        check_attached_signal.template operator()<St2cutSignalInputs::input2>("input2");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(St2cutInternalVariables::X1);
        const auto X2  = static_cast<size_t>(St2cutInternalVariables::X2);
        const auto X3  = static_cast<size_t>(St2cutInternalVariables::X3);
        const auto X4  = static_cast<size_t>(St2cutInternalVariables::X4);
        const auto X5  = static_cast<size_t>(St2cutInternalVariables::X5);
        const auto X6  = static_cast<size_t>(St2cutInternalVariables::X6);
        const auto VSS = static_cast<size_t>(St2cutInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "St2cut: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT ec = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<St2cutSignalInputs::input1>())
        {
          input1_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St2cutSignalInputs::input2>())
        {
          input2_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT input1 = static_cast<RealT>(input1_set_);
        const RealT input2 = static_cast<RealT>(input2_set_);

        ret = std::isfinite(ec) && std::isfinite(input1) && std::isfinite(input2);
        if (!ret)
        {
          Log::error() << "St2cut: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "St2cut: initial bus voltage must be nonzero\n";
          return 1;
        }

        Vto_            = ec;
        const RealT x1  = input1;
        const RealT x2  = input2;
        const RealT x3  = K1_ * x1 + K2_ * x2;
        const RealT x4  = KW_ * (x3 - wo_on_ * x3);
        const RealT x5  = x4;
        const RealT x6  = x4;
        const RealT cu  = ONE<RealT> + cu_on_ * (Math::below(ZERO<RealT>, Vcu_) - ONE<RealT>);
        const RealT cl  = ONE<RealT> + cl_on_ * (Math::above(ZERO<RealT>, Vcl_) - ONE<RealT>);
        const RealT vss = cu * cl * Math::clamp(x6, Lsmin_, Lsmax_);

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x3;
        y[X4]  = x4;
        y[X5]  = x5;
        y[X6]  = x6;
        y[VSS] = vss;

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
        const auto X1 = static_cast<size_t>(St2cutInternalVariables::X1);
        const auto X2 = static_cast<size_t>(St2cutInternalVariables::X2);
        const auto X3 = static_cast<size_t>(St2cutInternalVariables::X3);
        const auto X4 = static_cast<size_t>(St2cutInternalVariables::X4);
        const auto X5 = static_cast<size_t>(St2cutInternalVariables::X5);
        const auto X6 = static_cast<size_t>(St2cutInternalVariables::X6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::setSignalIndices()
      {
        const auto INPUT1 = static_cast<size_t>(St2cutExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(St2cutExternalVariables::INPUT2);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<St2cutSignalInputs::input1>())
        {
          ws_indices_[INPUT1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St2cutSignalInputs::input2>())
        {
          ws_indices_[INPUT2] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St2cut<scalar_type, index_type>::evaluateResidual()
      {
        const auto INPUT1 = static_cast<size_t>(St2cutExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(St2cutExternalVariables::INPUT2);

        auto* ws = ws_.getData();

        ws[INPUT1] = input1_set_;
        ws[INPUT2] = input2_set_;

        if (auto port = ports_.in.template get<St2cutSignalInputs::input1>())
        {
          ws[INPUT1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St2cutSignalInputs::input2>())
        {
          ws[INPUT2] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* St2cut<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int St2cut<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1  = static_cast<size_t>(St2cutInternalVariables::X1);
        const auto X2  = static_cast<size_t>(St2cutInternalVariables::X2);
        const auto X3  = static_cast<size_t>(St2cutInternalVariables::X3);
        const auto X4  = static_cast<size_t>(St2cutInternalVariables::X4);
        const auto X5  = static_cast<size_t>(St2cutInternalVariables::X5);
        const auto X6  = static_cast<size_t>(St2cutInternalVariables::X6);
        const auto VSS = static_cast<size_t>(St2cutInternalVariables::VSS);

        const auto INPUT1 = static_cast<size_t>(St2cutExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(St2cutExternalVariables::INPUT2);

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

        const ScalarT input1 = ws[INPUT1];
        const ScalarT input2 = ws[INPUT2];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void St2cut<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "St2cut");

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
                      { return y_.getData()[static_cast<size_t>(St2cutInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St2cut<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St2cut: T1, T2, T4, T6, T8, and T10 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St2cut<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM || T8_ < TIME_CONSTANT_MINIMUM || T10_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_  = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T2_  = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_  = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T6_  = std::max(T6_, TIME_CONSTANT_MINIMUM);
        T8_  = std::max(T8_, TIME_CONSTANT_MINIMUM);
        T10_ = std::max(T10_, TIME_CONSTANT_MINIMUM);

        wo_on_ = static_cast<RealT>(T4_ > TIME_CONSTANT_MINIMUM);
        KW_    = ONE<RealT> + wo_on_ * (T3_ / T4_ - ONE<RealT>);
        cu_on_ = static_cast<RealT>(Vcu_ != ZERO<RealT>);
        cl_on_ = static_cast<RealT>(Vcl_ != ZERO<RealT>);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St2cut<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St2cut<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
