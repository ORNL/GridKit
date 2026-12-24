/**
 * @file Wt3gImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3G converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G/Wt3g.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G/Wt3gData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT3G converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3g<scalar_type, index_type>::Wt3g(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt3gInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt3g<scalar_type, index_type>::~Wt3g()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Wt3gInternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt3gInternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt3gInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt3gInternalVariables::QBR);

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
        h_.resize(2);
        h_.setToZero();

        const auto signal_size = Utilities::enum_size<Wt3gExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt3gSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Wt3gSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Wt3gSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Wt3gSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT3G configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3g<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3g");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Lpp_ > ZERO<RealT>, "Lpp must be positive");
        checks.check(rrpwr_ > ZERO<RealT>, "rrpwr must be positive");
        checks.check(zerox_ < brkpt_, "zerox must be less than brkpt");
        checks.check(LVPnt0_ < LVPnt1_ && LVPnt1_ < VLim_, "LVPnt0, LVPnt1, and VLim must be increasing");

        auto check_attached_signal = [&]<Wt3gSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt3gSignalInputs::eqcmd>("eqcmd");
        check_attached_signal.template operator()<Wt3gSignalInputs::ipcmd>("ipcmd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::initialize()
      {
        const auto EQ  = static_cast<size_t>(Wt3gInternalVariables::EQ);
        const auto IP  = static_cast<size_t>(Wt3gInternalVariables::IP);
        const auto VM  = static_cast<size_t>(Wt3gInternalVariables::VM);
        const auto IQX = static_cast<size_t>(Wt3gInternalVariables::IQX);
        const auto IR  = static_cast<size_t>(Wt3gInternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt3gInternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt3gInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt3gInternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt3g: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
        if (!ret)
        {
          Log::error() << "Wt3g: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt3g: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = ec >= LVPnt1_ && ec < VLim_;
        if (!ret)
        {
          Log::error() << "Wt3g: initial terminal voltage must be between LVPnt1 and VLim\n";
          return 1;
        }

        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        const RealT vm  = ec;
        const RealT ip  = this->toComponentBase(pbr / ec) / Math::linseg(ec, LVPnt0_, LVPnt1_, ONE<RealT>);
        const RealT il  = Math::linseg(vm, zerox_, brkpt_, LVPL1_) + KL_ * Math::ramp(vm - brkpt_);

        ret = lvpl_on_ == ZERO<RealT> || ip < il;
        if (!ret)
        {
          Log::error() << "Wt3g: initial active current exceeds the low-voltage power logic limit\n";
          return 1;
        }

        const RealT fp  = inverseMin(ZERO<RealT>, (il - ip) / TIME_CONSTANT_MINIMUM, lvpl_on_);
        const RealT iqx = VLim_ - ec - inverseRamp(VLim_ - ec);
        const RealT eq  = ec + Lpp_ * (this->toComponentBase(qbr / ec) + iqx);

        y[EQ]  = eq;
        y[IP]  = ip;
        y[VM]  = vm;
        y[IQX] = iqx;
        y[IR]  = ir;
        y[II]  = ii;
        y[PBR] = pbr;
        y[QBR] = qbr;

        eqcmd_set_ = eq;
        if (auto port = ports_.in.template get<Wt3gSignalInputs::eqcmd>())
        {
          port.writeValue(eqcmd_set_);
        }
        ipcmd_set_ = this->toSystemBase(ip + Td_ * fp);
        if (auto port = ports_.in.template get<Wt3gSignalInputs::ipcmd>())
        {
          port.writeValue(ipcmd_set_);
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
      int Wt3g<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EQ = static_cast<size_t>(Wt3gInternalVariables::EQ);
        const auto IP = static_cast<size_t>(Wt3gInternalVariables::IP);
        const auto VM = static_cast<size_t>(Wt3gInternalVariables::VM);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EQ] = true;
        tag_[IP] = true;
        tag_[VM] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::setSignalIndices()
      {
        const auto EQCMD = static_cast<size_t>(Wt3gExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3gExternalVariables::IPCMD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt3gSignalInputs::eqcmd>())
        {
          ws_indices_[EQCMD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3gSignalInputs::ipcmd>())
        {
          ws_indices_[IPCMD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::evaluateResidual()
      {
        const auto EQCMD = static_cast<size_t>(Wt3gExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3gExternalVariables::IPCMD);

        auto* ws = ws_.getData();

        ws[EQCMD] = eqcmd_set_;
        ws[IPCMD] = ipcmd_set_;

        if (auto port = ports_.in.template get<Wt3gSignalInputs::eqcmd>())
        {
          ws[EQCMD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3gSignalInputs::ipcmd>())
        {
          ws[IPCMD] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3g<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt3g<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EQ  = static_cast<size_t>(Wt3gInternalVariables::EQ);
        const auto IP  = static_cast<size_t>(Wt3gInternalVariables::IP);
        const auto VM  = static_cast<size_t>(Wt3gInternalVariables::VM);
        const auto IQX = static_cast<size_t>(Wt3gInternalVariables::IQX);
        const auto IR  = static_cast<size_t>(Wt3gInternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt3gInternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt3gInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt3gInternalVariables::QBR);

        const auto EQCMD = static_cast<size_t>(Wt3gExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3gExternalVariables::IPCMD);

        const ScalarT eq  = y[EQ];
        const ScalarT ip  = y[IP];
        const ScalarT vm  = y[VM];
        const ScalarT iqx = y[IQX];
        const ScalarT ir  = y[IR];
        const ScalarT ii  = y[II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT eq_dot = yp[EQ];
        const ScalarT ip_dot = yp[IP];
        const ScalarT vm_dot = yp[VM];

        const ScalarT eqcmd = ws[EQCMD];
        const ScalarT ipcmd = this->toComponentBase(ws[IPCMD]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT il      = Math::linseg(vm, zerox_, brkpt_, LVPL1_) + KL_ * Math::ramp(vm - brkpt_);
        const ScalarT ip_rate = rrpwr(ip, (ipcmd - ip) / Td_, rrpwr_);
        const ScalarT ipnet   = ip * Math::linseg(ec, LVPnt0_, LVPnt1_, ONE<RealT>);
        const ScalarT iqnet   = (eq - ec) / Lpp_ - iqx;

        f[EQ]  = -eq_dot + (eqcmd - eq) / Td_;
        f[IP]  = -ip_dot + ip_rate + lvpl_on_ * (Math::min(ip_rate, (il - ip) / TIME_CONSTANT_MINIMUM) - ip_rate);
        f[VM]  = -vm_dot + (ec - vm) / T_LVPL_;
        f[IQX] = -Math::min(iqx, VLim_ - ec);
        f[IR]  = -this->toComponentBase(ec * ir) + vr * ipnet + vi * iqnet;
        f[II]  = -this->toComponentBase(ec * ii) + vi * ipnet - vr * iqnet;
        f[PBR] = -pbr + vr * ir + vi * ii;
        f[QBR] = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3g<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Wt3gInternalVariables::IR);
        const auto II = static_cast<size_t>(Wt3gInternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth rate limit in the direction that increases the magnitude
       *
       * @param[in] x State whose sign selects the limited direction.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] rate Positive rate limit.
       * @return Rate-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wt3g<scalar_type, index_type>::rrpwr(ScalarT x, ScalarT f, RealT rate)
      {
        const ScalarT t     = std::tanh(HALF<RealT> * Math::MU<RealT> * x);
        const ScalarT abs_t = std::abs(t);
        const ScalarT w_pos = HALF<RealT> * t * (t + abs_t);
        const ScalarT w_neg = HALF<RealT> * t * (t - abs_t);
        return f + (ONE<RealT> - w_pos) * Math::ramp(-f - rate) - (ONE<RealT> - w_neg) * Math::ramp(f - rate);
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
      typename Wt3g<scalar_type, index_type>::RealT Wt3g<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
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
      typename Wt3g<scalar_type, index_type>::RealT Wt3g<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Wt3g<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3g");
        const Model::ParameterReader    reader(data, "Wt3g");

        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Lpp_    = reader.readReal(Params::Lpp).value_or(Lpp_);
        LVPLSW_ = reader.readBool(Params::LVPLSW).value_or(LVPLSW_);
        rrpwr_  = reader.readReal(Params::rrpwr).value_or(rrpwr_);
        brkpt_  = reader.readReal(Params::brkpt).value_or(brkpt_);
        zerox_  = reader.readNonNegative(Params::zerox).value_or(zerox_);
        LVPL1_  = reader.readNonNegative(Params::LVPL1).value_or(LVPL1_);
        VLim_   = reader.readReal(Params::VLim).value_or(VLim_);
        LVPnt1_ = reader.readReal(Params::LVPnt1).value_or(LVPnt1_);
        LVPnt0_ = reader.readNonNegative(Params::LVPnt0).value_or(LVPnt0_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        T_LVPL_ = reader.readNonNegative(Params::T_LVPL).value_or(T_LVPL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3g<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3gInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3gInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3gInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3gInternalVariables::QBR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt3g<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt3g: Td and T_LVPL below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3g<scalar_type, index_type>::setDerivedParameters()
      {
        if (Td_ < TIME_CONSTANT_MINIMUM || T_LVPL_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Td_     = std::max(Td_, TIME_CONSTANT_MINIMUM);
        T_LVPL_ = std::max(T_LVPL_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        KL_ = static_cast<RealT>(100.0);
        if (LVPLSW_ && LVPL1_ > ZERO<RealT>)
        {
          lvpl_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
