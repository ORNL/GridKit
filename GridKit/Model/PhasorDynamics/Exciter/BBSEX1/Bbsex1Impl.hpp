/**
 * @file Bbsex1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BBSEX1 exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BBSEX1/Bbsex1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BBSEX1/Bbsex1Data.hpp>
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
       * @brief Construct a BBSEX1 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bbsex1<scalar_type, index_type>::Bbsex1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Bbsex1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bbsex1<scalar_type, index_type>::~Bbsex1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Bbsex1InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Bbsex1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Bbsex1SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BBSEX1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bbsex1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bbsex1");

        bus_ports_.verify(checks);

        checks.check(Switch_ == static_cast<IdxT>(0) || Switch_ == static_cast<IdxT>(1), "Switch must be 0 or 1");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Eefmin_ < Eefmax_, "Eefmin must be less than Eefmax");
        checks.check(ports_.out.template get<Bbsex1SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Bbsex1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Bbsex1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Bbsex1SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Bbsex1SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Bbsex1SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::initialize()
      {
        const auto VC  = static_cast<size_t>(Bbsex1InternalVariables::VC);
        const auto XLL = static_cast<size_t>(Bbsex1InternalVariables::XLL);
        const auto XB  = static_cast<size_t>(Bbsex1InternalVariables::XB);
        const auto EV  = static_cast<size_t>(Bbsex1InternalVariables::EV);
        const auto VR  = static_cast<size_t>(Bbsex1InternalVariables::VR);
        const auto EFD = static_cast<size_t>(Bbsex1InternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Bbsex1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Bbsex1SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Bbsex1SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ev = vref + (ONE<RealT> - sw_on_) * vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT vr = efd + sw_on_ * vs;

        y[VC]  = ec;
        y[XLL] = ev;
        y[XB]  = vr;
        y[EV]  = ev;
        y[VR]  = vr;
        y[EFD] = efd_;

        ports_.in.template get<Bbsex1SignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Bbsex1SignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Bbsex1SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Bbsex1SignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Bbsex1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VC  = static_cast<size_t>(Bbsex1InternalVariables::VC);
        const auto XLL = static_cast<size_t>(Bbsex1InternalVariables::XLL);
        const auto XB  = static_cast<size_t>(Bbsex1InternalVariables::XB);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VC]  = true;
        tag_[XLL] = true;
        tag_[XB]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Bbsex1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Bbsex1ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Bbsex1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Bbsex1ExternalVariables::VOEL);

        ws_indices_[VREF] = ports_.in.template get<Bbsex1SignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Bbsex1SignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Bbsex1SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Bbsex1SignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Bbsex1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Bbsex1ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Bbsex1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Bbsex1ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<Bbsex1SignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Bbsex1SignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Bbsex1SignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Bbsex1SignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Bbsex1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bbsex1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VC  = static_cast<size_t>(Bbsex1InternalVariables::VC);
        const auto XLL = static_cast<size_t>(Bbsex1InternalVariables::XLL);
        const auto XB  = static_cast<size_t>(Bbsex1InternalVariables::XB);
        const auto EV  = static_cast<size_t>(Bbsex1InternalVariables::EV);
        const auto VR  = static_cast<size_t>(Bbsex1InternalVariables::VR);
        const auto EFD = static_cast<size_t>(Bbsex1InternalVariables::EFD);

        const auto VREF = static_cast<size_t>(Bbsex1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Bbsex1ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Bbsex1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Bbsex1ExternalVariables::VOEL);

        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT xb  = y[XB];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xb_dot  = yp[XB];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vll     = Math::leadlag(ev, xll, T3_, T4_);
        const ScalarT vfb     = (T1_ / T2_ - ONE<RealT>) / K_ * xb;
        const ScalarT efd_min = ec * Eefmin_;
        const ScalarT efd_max = ec * Eefmax_;

        f[VC]  = -vc_dot + (ec - vc) / Tf_;
        f[XLL] = -xll_dot + (ev - xll) / T4_;
        f[XB]  = -xb_dot + (vr - xb) / T2_;
        f[EV]  = -ev + vref + (ONE<RealT> - sw_on_) * vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[VR]  = -vr + Math::clamp(Kt_ * (vll + vfb), Vrmin_, Vrmax_);
        f[EFD] = -efd + Math::clamp(vr - sw_on_ * vs, efd_min, efd_max);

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
      void Bbsex1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bbsex1");
        const Model::ParameterReader    reader(data, "Bbsex1");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        K_      = reader.readReal(Params::K).value_or(K_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_     = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Eefmax_ = reader.readReal(Params::Eefmax).value_or(Eefmax_);
        Eefmin_ = reader.readReal(Params::Eefmin).value_or(Eefmin_);
        Switch_ = reader.readInteger(Params::Switch).value_or(Switch_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bbsex1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Bbsex1InternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Bbsex1InternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bbsex1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bbsex1: Tf, T1, T2, and T4 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bbsex1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tf_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);

        if (Switch_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
        Kt_ = K_ * T2_ / T1_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bbsex1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bbsex1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
