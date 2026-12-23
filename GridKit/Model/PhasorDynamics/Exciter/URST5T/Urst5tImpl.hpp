/**
 * @file Urst5tImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the URST5T exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/URST5T/Urst5t.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/URST5T/Urst5tData.hpp>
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
       * @brief Construct a URST5T exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Urst5t<scalar_type, index_type>::Urst5t(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Urst5tInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Urst5t<scalar_type, index_type>::~Urst5t()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Urst5tInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Urst5tExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Urst5tSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the URST5T configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Urst5t<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Urst5t");

        bus_ports_.verify(checks);

        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Urst5tSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<Urst5tSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Urst5tSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Urst5tSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Urst5tSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Urst5tSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Urst5tSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Urst5tSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::initialize()
      {
        const auto XE  = static_cast<size_t>(Urst5tInternalVariables::XE);
        const auto VC  = static_cast<size_t>(Urst5tInternalVariables::VC);
        const auto X1  = static_cast<size_t>(Urst5tInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Urst5tInternalVariables::X2);
        const auto ER  = static_cast<size_t>(Urst5tInternalVariables::ER);
        const auto VR  = static_cast<size_t>(Urst5tInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Urst5tInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Urst5t: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Urst5tSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Urst5tSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Urst5tSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Urst5tSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT ifd  = static_cast<RealT>(ifd_set_);
        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Urst5t: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Urst5t: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_min = ec * Vrmin_;
        const RealT efd_max = ec * Vrmax_;
        const RealT source  = efd + Kc_ * ifd;

        ret = source > efd_min && source < efd_max;
        if (!ret)
        {
          Log::error() << "Urst5t: initial firing circuit output is outside the limits\n";
          return 1;
        }

        const RealT xe = inverseClamp(source, efd_min, efd_max);
        const RealT vr = xe;

        ret = vr > Vrmin_ && vr < Vrmax_;
        if (!ret)
        {
          Log::error() << "Urst5t: initial regulator output is outside the limits\n";
          return 1;
        }

        const RealT x2 = inverseClamp(vr, Vrmin_, Vrmax_);

        ret = x2 > Vrmin_ && x2 < Vrmax_;
        if (!ret)
        {
          Log::error() << "Urst5t: initial lead-lag output is outside the limits\n";
          return 1;
        }

        const RealT er  = inverseClamp(x2, Vrmin_, Vrmax_);
        const RealT x1  = er;
        const RealT vlv = er - Kr_ * vs;

        ret = voel_on_ == ZERO<RealT> || vlv < Kr_ * voel;
        if (!ret)
        {
          Log::error() << "Urst5t: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv = inverseMin(vlv, Kr_ * voel, voel_on_);

        ret = vuel_on_ == ZERO<RealT> || vhv > Kr_ * vuel;
        if (!ret)
        {
          Log::error() << "Urst5t: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT ek = inverseMax(vhv, Kr_ * vuel, vuel_on_);
        const RealT vc = ec;

        y[XE] = xe;
        y[VC] = vc;
        y[X1] = x1;
        y[X2] = x2;
        y[ER] = er;
        y[VR] = vr;

        vref_set_ = ek / Kr_ + vc;
        if (auto port = ports_.in.template get<Urst5tSignalInputs::vref>())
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
      int Urst5t<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XE = static_cast<size_t>(Urst5tInternalVariables::XE);
        const auto VC = static_cast<size_t>(Urst5tInternalVariables::VC);
        const auto X1 = static_cast<size_t>(Urst5tInternalVariables::X1);
        const auto X2 = static_cast<size_t>(Urst5tInternalVariables::X2);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE] = true;
        tag_[VC] = true;
        tag_[X1] = true;
        tag_[X2] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Urst5tExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Urst5tExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Urst5tExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Urst5tExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Urst5tExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Urst5tSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Urst5tExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Urst5tExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Urst5tExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Urst5tExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Urst5tExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<Urst5tSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Urst5tSignalInputs::voel>())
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
      const Model::VariableMonitorBase* Urst5t<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Urst5t<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XE  = static_cast<size_t>(Urst5tInternalVariables::XE);
        const auto VC  = static_cast<size_t>(Urst5tInternalVariables::VC);
        const auto X1  = static_cast<size_t>(Urst5tInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Urst5tInternalVariables::X2);
        const auto ER  = static_cast<size_t>(Urst5tInternalVariables::ER);
        const auto VR  = static_cast<size_t>(Urst5tInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Urst5tInternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(Urst5tExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Urst5tExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Urst5tExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Urst5tExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Urst5tExternalVariables::VOEL);

        const ScalarT xe  = y[XE];
        const ScalarT vc  = y[VC];
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT er  = y[ER];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT xe_dot = yp[XE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ek      = Kr_ * (vref - vc);
        const ScalarT vhv     = ek + vuel_on_ * (Math::max(ek, Kr_ * vuel) - ek);
        const ScalarT v1      = Math::clamp(Math::leadlag(er, x1, Tc1_, Tb1_), Vrmin_, Vrmax_);
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT efd_max = ec * Vrmax_;

        f[XE]  = -xe_dot + antiwindupMoving(xe, (vr - xe) / T1_, efd_min, efd_max);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[X1]  = -x1_dot + Math::antiwindup(x1, (er - x1) / Tb1_, Vrmin_, Vrmax_);
        f[X2]  = -x2_dot + Math::antiwindup(x2, (v1 - x2) / Tb2_, Vrmin_, Vrmax_);
        f[ER]  = -er + vhv + voel_on_ * (Math::min(vhv, Kr_ * voel) - vhv) + Kr_ * vs;
        f[VR]  = -vr + Math::clamp(Math::leadlag(v1, x2, Tc2_, Tb2_), Vrmin_, Vrmax_);
        f[EFD] = -efd + Math::clamp(xe, efd_min, efd_max) - Kc_ * ifd;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * Same rule as Math::antiwindup(), for limits that depend on the solution.
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Urst5t<scalar_type, index_type>::antiwindupMoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::sigmoid(x - lower);
        const ScalarT below = Math::sigmoid(upper - x);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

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
      typename Urst5t<scalar_type, index_type>::RealT Urst5t<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Urst5t<scalar_type, index_type>::RealT Urst5t<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth high-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, above @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Urst5t<scalar_type, index_type>::RealT Urst5t<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other + inverseRamp(value - other);
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Urst5t<scalar_type, index_type>::RealT Urst5t<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Urst5t<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Urst5t");

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc2_   = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_   = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Kr_    = reader.readReal(Params::Kr).value_or(Kr_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Urst5t<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Urst5tInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Urst5tInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Urst5t<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Urst5t: Tr, Tb1, Tb2, and T1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Urst5t<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb1_ < TIME_CONSTANT_MINIMUM || Tb2_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        Tb2_ = std::max(Tb2_, TIME_CONSTANT_MINIMUM);
        T1_  = std::max(T1_, TIME_CONSTANT_MINIMUM);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Urst5t<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Urst5t<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
