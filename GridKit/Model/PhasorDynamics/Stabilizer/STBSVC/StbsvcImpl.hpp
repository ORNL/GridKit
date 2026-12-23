/**
 * @file StbsvcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STBSVC stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STBSVC/Stbsvc.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STBSVC/StbsvcData.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<StbsvcInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Stbsvc<scalar_type, index_type>::~Stbsvc()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(StbsvcInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<StbsvcExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<StbsvcSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the STBSVC configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stbsvc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stbsvc");

        checks.check(ports_.in.template get<StbsvcSignalInputs::input1>().connected(), "input1 input signal must be assigned");

        auto check_attached_signal = [&]<StbsvcSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<StbsvcSignalInputs::input1>("input1");
        check_attached_signal.template operator()<StbsvcSignalInputs::input2>("input2");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(StbsvcInternalVariables::X1);
        const auto X2  = static_cast<size_t>(StbsvcInternalVariables::X2);
        const auto X3  = static_cast<size_t>(StbsvcInternalVariables::X3);
        const auto X4  = static_cast<size_t>(StbsvcInternalVariables::X4);
        const auto X5  = static_cast<size_t>(StbsvcInternalVariables::X5);
        const auto VSS = static_cast<size_t>(StbsvcInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Stbsvc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<StbsvcSignalInputs::input1>())
        {
          input1_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<StbsvcSignalInputs::input2>())
        {
          input2_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT input1 = static_cast<RealT>(input1_set_);
        const RealT input2 = static_cast<RealT>(input2_set_);

        ret = std::isfinite(input1) && std::isfinite(input2);
        if (!ret)
        {
          Log::error() << "Stbsvc: initial values must be finite\n";
          return 1;
        }

        const RealT x1  = Ks1_ * input1;
        const RealT x2  = x1;
        const RealT x3  = Ks2_ * input2;
        const RealT x4  = x3;
        const RealT x5  = x2 + x4;
        const RealT vss = Math::clamp(Ks3_ * KW_ * (x5 - wo_on_ * x5), -Vscs_, Vscs_);

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x3;
        y[X4]  = x4;
        y[X5]  = x5;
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
      int Stbsvc<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(StbsvcInternalVariables::X1);
        const auto X2 = static_cast<size_t>(StbsvcInternalVariables::X2);
        const auto X3 = static_cast<size_t>(StbsvcInternalVariables::X3);
        const auto X4 = static_cast<size_t>(StbsvcInternalVariables::X4);
        const auto X5 = static_cast<size_t>(StbsvcInternalVariables::X5);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::setSignalIndices()
      {
        const auto INPUT1 = static_cast<size_t>(StbsvcExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(StbsvcExternalVariables::INPUT2);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<StbsvcSignalInputs::input1>())
        {
          ws_indices_[INPUT1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<StbsvcSignalInputs::input2>())
        {
          ws_indices_[INPUT2] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::evaluateResidual()
      {
        const auto INPUT1 = static_cast<size_t>(StbsvcExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(StbsvcExternalVariables::INPUT2);

        auto* ws = ws_.getData();

        ws[INPUT1] = input1_set_;
        ws[INPUT2] = input2_set_;

        if (auto port = ports_.in.template get<StbsvcSignalInputs::input1>())
        {
          ws[INPUT1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<StbsvcSignalInputs::input2>())
        {
          ws[INPUT2] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stbsvc<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Stbsvc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(StbsvcInternalVariables::X1);
        const auto X2  = static_cast<size_t>(StbsvcInternalVariables::X2);
        const auto X3  = static_cast<size_t>(StbsvcInternalVariables::X3);
        const auto X4  = static_cast<size_t>(StbsvcInternalVariables::X4);
        const auto X5  = static_cast<size_t>(StbsvcInternalVariables::X5);
        const auto VSS = static_cast<size_t>(StbsvcInternalVariables::VSS);

        const auto INPUT1 = static_cast<size_t>(StbsvcExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(StbsvcExternalVariables::INPUT2);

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

        const ScalarT input1 = ws[INPUT1];
        const ScalarT input2 = ws[INPUT2];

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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Stbsvc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Stbsvc");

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
                      { return y_.getData()[static_cast<size_t>(StbsvcInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Stbsvc<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Stbsvc: Ts7, Ts9, Ts14, Ts10, and Ts12 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stbsvc<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ts7_ < TIME_CONSTANT_MINIMUM || Ts9_ < TIME_CONSTANT_MINIMUM || Ts14_ < TIME_CONSTANT_MINIMUM || Ts10_ < TIME_CONSTANT_MINIMUM || Ts12_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ts7_  = std::max(Ts7_, TIME_CONSTANT_MINIMUM);
        Ts9_  = std::max(Ts9_, TIME_CONSTANT_MINIMUM);
        Ts14_ = std::max(Ts14_, TIME_CONSTANT_MINIMUM);
        Ts10_ = std::max(Ts10_, TIME_CONSTANT_MINIMUM);
        Ts12_ = std::max(Ts12_, TIME_CONSTANT_MINIMUM);

        wo_on_ = static_cast<RealT>(Ts14_ > TIME_CONSTANT_MINIMUM);
        KW_    = ONE<RealT> + wo_on_ * (Ts13_ / Ts14_ - ONE<RealT>);
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
