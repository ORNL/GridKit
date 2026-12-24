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
       * Operating-point feasibility is checked by initialize().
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
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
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

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bbsex1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Bbsex1SignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Bbsex1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Bbsex1: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_min = ec * Eefmin_;
        const RealT efd_max = ec * Eefmax_;

        ret = efd > efd_min && efd < efd_max;
        if (!ret)
        {
          Log::error() << "Bbsex1: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT vr = inverseClamp(efd, efd_min, efd_max) + sw_on_ * vs;

        ret = vr > Vrmin_ && vr < Vrmax_;
        if (!ret)
        {
          Log::error() << "Bbsex1: initial regulator output is outside the limits\n";
          return 1;
        }

        const RealT xb  = vr;
        const RealT ev  = inverseClamp(vr, Vrmin_, Vrmax_) / Kt_ - (T1_ / T2_ - ONE<RealT>) / K_ * xb;
        const RealT xll = ev;
        const RealT vc  = ec;

        y[VC]  = vc;
        y[XLL] = xll;
        y[XB]  = xb;
        y[EV]  = ev;
        y[VR]  = vr;

        vref_set_ = ev + vc - (ONE<RealT> - sw_on_) * vs - vuel - voel;
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }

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
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Bbsex1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Bbsex1ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Bbsex1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Bbsex1ExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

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

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Bbsex1SignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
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
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Bbsex1<scalar_type, index_type>::RealT Bbsex1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Bbsex1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bbsex1");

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
