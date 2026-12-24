/**
 * @file IvostImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IVOST stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IVOST/Ivost.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/IVOST/IvostData.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<IvostInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ivost<scalar_type, index_type>::~Ivost()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(IvostInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<IvostExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<IvostSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IVOST configuration
       *
       * Operating-point feasibility is checked by initialize().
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

        auto check_attached_signal = [&]<IvostSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<IvostSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(IvostInternalVariables::X1);
        const auto X2  = static_cast<size_t>(IvostInternalVariables::X2);
        const auto X3  = static_cast<size_t>(IvostInternalVariables::X3);
        const auto VSS = static_cast<size_t>(IvostInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ivost: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<IvostSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Ivost: initial values must be finite\n";
          return 1;
        }

        const RealT u1 = K1_ * A1_ / A2_ * pelec;

        ret = u1 > VMin1_ && u1 < VMax1_;
        if (!ret)
        {
          Log::error() << "Ivost: initial first stage output is outside the limits\n";
          return 1;
        }

        const RealT x1 = u1 - K1_ * T1_ / T2_ * pelec;
        const RealT v1 = Math::clamp(u1, VMin1_, VMax1_);
        const RealT u3 = K3_ * A3_ / A4_ * v1;

        ret = u3 > VMin3_ && u3 < VMax3_;
        if (!ret)
        {
          Log::error() << "Ivost: initial second stage output is outside the limits\n";
          return 1;
        }

        const RealT x2  = u3 - K3_ * T3_ / T4_ * v1;
        const RealT v3  = Math::clamp(u3, VMin3_, VMax3_);
        const RealT x3  = K5_ * (A5_ / A6_ - T5_ / T6_) * v3;
        const RealT vss = Math::clamp(K5_ * A5_ / A6_ * v3, VMin5_, VMax5_);

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x3;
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
      int Ivost<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(IvostInternalVariables::X1);
        const auto X2 = static_cast<size_t>(IvostInternalVariables::X2);
        const auto X3 = static_cast<size_t>(IvostInternalVariables::X3);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC = static_cast<size_t>(IvostExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<IvostSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC = static_cast<size_t>(IvostExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<IvostSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ivost<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ivost<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(IvostInternalVariables::X1);
        const auto X2  = static_cast<size_t>(IvostInternalVariables::X2);
        const auto X3  = static_cast<size_t>(IvostInternalVariables::X3);
        const auto VSS = static_cast<size_t>(IvostInternalVariables::VSS);

        const auto PELEC = static_cast<size_t>(IvostExternalVariables::PELEC);

        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];

        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ivost<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ivost");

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
                      { return y_.getData()[static_cast<size_t>(IvostInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ivost<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ivost: T2, T4, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ivost<scalar_type, index_type>::setDerivedParameters()
      {
        if (T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
