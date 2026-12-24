/**
 * @file IvoexImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IVOEX exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IVOEX/Ivoex.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IVOEX/IvoexData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a IVOEX exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ivoex<scalar_type, index_type>::Ivoex(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<IvoexInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ivoex<scalar_type, index_type>::~Ivoex()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(IvoexInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<IvoexExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<IvoexSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IVOEX configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ivoex<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ivoex");

        bus_ports_.verify(checks);

        checks.check(K1_ > ZERO<RealT> && K3_ > ZERO<RealT> && K5_ > ZERO<RealT>, "K1, K3, and K5 must be positive");
        checks.check(A1_ > ZERO<RealT> && A3_ > ZERO<RealT> && A5_ > ZERO<RealT>, "A1, A3, and A5 must be positive");
        checks.check(Min1_ < Max1_, "Min1 must be less than Max1");
        checks.check(Min3_ < Max3_, "Min3 must be less than Max3");
        checks.check(Min5_ < Max5_, "Min5 must be less than Max5");
        checks.check(ports_.out.template get<IvoexSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<IvoexSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<IvoexSignalInputs::vref>("vref");
        check_attached_signal.template operator()<IvoexSignalInputs::vs>("vs");
        check_attached_signal.template operator()<IvoexSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<IvoexSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(IvoexInternalVariables::X1);
        const auto X3  = static_cast<size_t>(IvoexInternalVariables::X3);
        const auto X5  = static_cast<size_t>(IvoexInternalVariables::X5);
        const auto EV  = static_cast<size_t>(IvoexInternalVariables::EV);
        const auto V1  = static_cast<size_t>(IvoexInternalVariables::V1);
        const auto V3  = static_cast<size_t>(IvoexInternalVariables::V3);
        const auto EFD = static_cast<size_t>(IvoexInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ivoex: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<IvoexSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<IvoexSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ev = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT v3 = A6_ / (A5_ * K5_) * efd;
        const ScalarT v1 = A4_ / (A3_ * K3_) * v3;

        y[X1]  = v1 - K1_ * T1_ / T2_ * ev;
        y[X3]  = v3 - K3_ * T3_ / T4_ * v1;
        y[X5]  = efd - K5_ * T5_ / T6_ * v3;
        y[EV]  = ev;
        y[V1]  = v1;
        y[V3]  = v3;
        y[EFD] = efd_;

        ports_.in.template get<IvoexSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<IvoexSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<IvoexSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<IvoexSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Ivoex<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(IvoexInternalVariables::X1);
        const auto X3 = static_cast<size_t>(IvoexInternalVariables::X3);
        const auto X5 = static_cast<size_t>(IvoexInternalVariables::X5);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X3] = true;
        tag_[X5] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(IvoexExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(IvoexExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(IvoexExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(IvoexExternalVariables::VOEL);

        ws_indices_[VREF] = ports_.in.template get<IvoexSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<IvoexSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<IvoexSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<IvoexSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(IvoexExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(IvoexExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(IvoexExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(IvoexExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<IvoexSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<IvoexSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<IvoexSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<IvoexSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Ivoex<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ivoex<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1  = static_cast<size_t>(IvoexInternalVariables::X1);
        const auto X3  = static_cast<size_t>(IvoexInternalVariables::X3);
        const auto X5  = static_cast<size_t>(IvoexInternalVariables::X5);
        const auto EV  = static_cast<size_t>(IvoexInternalVariables::EV);
        const auto V1  = static_cast<size_t>(IvoexInternalVariables::V1);
        const auto V3  = static_cast<size_t>(IvoexInternalVariables::V3);
        const auto EFD = static_cast<size_t>(IvoexInternalVariables::EFD);

        const auto VREF = static_cast<size_t>(IvoexExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(IvoexExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(IvoexExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(IvoexExternalVariables::VOEL);

        const ScalarT x1  = y[X1];
        const ScalarT x3  = y[X3];
        const ScalarT x5  = y[X5];
        const ScalarT ev  = y[EV];
        const ScalarT v1  = y[V1];
        const ScalarT v3  = y[V3];
        const ScalarT efd = y[EFD];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x5_dot = yp[X5];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT u1 = x1 + K1_ * T1_ / T2_ * ev;
        const ScalarT u3 = x3 + K3_ * T3_ / T4_ * v1;

        f[X1]  = -x1_dot + Math::antiwindup(u1, (K1_ * (A1_ - A2_ * T1_ / T2_) * ev - A2_ * x1) / T2_, Min1_, Max1_);
        f[X3]  = -x3_dot + Math::antiwindup(u3, (K3_ * (A3_ - A4_ * T3_ / T4_) * v1 - A4_ * x3) / T4_, Min3_, Max3_);
        f[X5]  = -x5_dot + (K5_ * (A5_ - A6_ * T5_ / T6_) * v3 - A6_ * x5) / T6_;
        f[EV]  = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        f[V1]  = -v1 + Math::clamp(u1, Min1_, Max1_);
        f[V3]  = -v3 + Math::clamp(u3, Min3_, Max3_);
        f[EFD] = -efd + Math::clamp(x5 + K5_ * T5_ / T6_ * v3, Min5_, Max5_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ivoex<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ivoex");
        const Model::ParameterReader    reader(data, "Ivoex");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        K1_   = reader.readReal(Params::K1).value_or(K1_);
        A1_   = reader.readReal(Params::A1).value_or(A1_);
        A2_   = reader.readNonNegative(Params::A2).value_or(A2_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        Max1_ = reader.readReal(Params::Max1).value_or(Max1_);
        Min1_ = reader.readReal(Params::Min1).value_or(Min1_);
        K3_   = reader.readReal(Params::K3).value_or(K3_);
        A3_   = reader.readReal(Params::A3).value_or(A3_);
        A4_   = reader.readNonNegative(Params::A4).value_or(A4_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_   = reader.readNonNegative(Params::T4).value_or(T4_);
        Max3_ = reader.readReal(Params::Max3).value_or(Max3_);
        Min3_ = reader.readReal(Params::Min3).value_or(Min3_);
        K5_   = reader.readReal(Params::K5).value_or(K5_);
        A5_   = reader.readReal(Params::A5).value_or(A5_);
        A6_   = reader.readNonNegative(Params::A6).value_or(A6_);
        T5_   = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_   = reader.readNonNegative(Params::T6).value_or(T6_);
        Max5_ = reader.readReal(Params::Max5).value_or(Max5_);
        Min5_ = reader.readReal(Params::Min5).value_or(Min5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ivoex<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(IvoexInternalVariables::EFD)]; });
        monitor_->set(Variable::v1, [this]
                      { return y_.getData()[static_cast<size_t>(IvoexInternalVariables::V1)]; });
        monitor_->set(Variable::v3, [this]
                      { return y_.getData()[static_cast<size_t>(IvoexInternalVariables::V3)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ivoex<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ivoex: T2, T4, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ivoex<scalar_type, index_type>::setDerivedParameters()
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
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ivoex<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ivoex<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
