/**
 * @file Wt3g2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3G2 converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G2/Wt3g2.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G2/Wt3g2Data.hpp>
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
       * @brief Construct a WT3G2 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3g2<scalar_type, index_type>::Wt3g2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt3g2InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt3g2<scalar_type, index_type>::~Wt3g2()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Wt3g2InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt3g2InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt3g2InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt3g2InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Wt3g2ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Wt3g2SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT3G2 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3g2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3g2");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xeq_ > ZERO<RealT>, "Xeq must be positive");
        checks.check(Pllmax_ > ZERO<RealT>, "Pllmax must be positive");
        checks.check(VLVPL1_ < VLVPL2_, "VLVPL1 must be less than VLVPL2");
        checks.check(VHVRCR_ > VA1_, "VHVRCR must exceed the low-voltage current logic breakpoint");
        checks.check(RIP_LVPL_ > ZERO<RealT>, "RIP_LVPL must be positive");

        auto check_attached_signal = [&]<Wt3g2SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt3g2SignalInputs::eqcmd>("eqcmd");
        check_attached_signal.template operator()<Wt3g2SignalInputs::ipcmd>("ipcmd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::initialize()
      {
        const auto EQ    = static_cast<size_t>(Wt3g2InternalVariables::EQ);
        const auto IP    = static_cast<size_t>(Wt3g2InternalVariables::IP);
        const auto VM    = static_cast<size_t>(Wt3g2InternalVariables::VM);
        const auto XPLL  = static_cast<size_t>(Wt3g2InternalVariables::XPLL);
        const auto DELTA = static_cast<size_t>(Wt3g2InternalVariables::DELTA);
        const auto IQX   = static_cast<size_t>(Wt3g2InternalVariables::IQX);
        const auto IR    = static_cast<size_t>(Wt3g2InternalVariables::IR);
        const auto II    = static_cast<size_t>(Wt3g2InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Wt3g2InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Wt3g2InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt3g2: cannot initialize with invalid configuration\n";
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
          Log::error() << "Wt3g2: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt3g2: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = ec >= VA1_ && ec < VHVRCR_;
        if (!ret)
        {
          Log::error() << "Wt3g2: initial terminal voltage must be at least 0.8 and below VHVRCR\n";
          return 1;
        }

        const RealT pbr   = vr * ir + vi * ii;
        const RealT qbr   = vi * ir - vr * ii;
        const RealT vm    = ec;
        const RealT delta = std::atan2(vi, vr);
        const RealT xpll  = ZERO<RealT>;
        const RealT ip    = this->toComponentBase(pbr / ec) / Math::linseg(ec, VA0_, VA1_, ONE<RealT>);
        const RealT il    = Math::linseg(vm, VLVPL1_, VLVPL2_, GLVPL_) + KL_ * Math::ramp(vm - VLVPL2_);

        ret = lvpl_on_ == ZERO<RealT> || ip < il;
        if (!ret)
        {
          Log::error() << "Wt3g2: initial active current exceeds the low-voltage power logic limit\n";
          return 1;
        }

        const RealT fp  = inverseMin(ZERO<RealT>, (il - ip) / TIME_CONSTANT_MINIMUM, lvpl_on_);
        const RealT iqx = bisect(ZERO<RealT>, CurHVRCR_, [this, ec](RealT x)
                                 { return x - Math::clamp(x + ec - VHVRCR_, ZERO<RealT>, CurHVRCR_); });
        const RealT eq  = ec + Xeq_ * (this->toComponentBase(qbr / ec) + iqx);

        y[EQ]    = eq;
        y[IP]    = ip;
        y[VM]    = vm;
        y[XPLL]  = xpll;
        y[DELTA] = delta;
        y[IQX]   = iqx;
        y[IR]    = ir;
        y[II]    = ii;
        y[PBR]   = pbr;
        y[QBR]   = qbr;

        eqcmd_set_ = eq;
        if (auto port = ports_.in.template get<Wt3g2SignalInputs::eqcmd>())
        {
          port.writeValue(eqcmd_set_);
        }
        ipcmd_set_ = this->toSystemBase(ip + Tipcmd_ * fp);
        if (auto port = ports_.in.template get<Wt3g2SignalInputs::ipcmd>())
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
      int Wt3g2<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EQ    = static_cast<size_t>(Wt3g2InternalVariables::EQ);
        const auto IP    = static_cast<size_t>(Wt3g2InternalVariables::IP);
        const auto VM    = static_cast<size_t>(Wt3g2InternalVariables::VM);
        const auto XPLL  = static_cast<size_t>(Wt3g2InternalVariables::XPLL);
        const auto DELTA = static_cast<size_t>(Wt3g2InternalVariables::DELTA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EQ]    = true;
        tag_[IP]    = true;
        tag_[VM]    = true;
        tag_[XPLL]  = true;
        tag_[DELTA] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::setSignalIndices()
      {
        const auto EQCMD = static_cast<size_t>(Wt3g2ExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3g2ExternalVariables::IPCMD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt3g2SignalInputs::eqcmd>())
        {
          ws_indices_[EQCMD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3g2SignalInputs::ipcmd>())
        {
          ws_indices_[IPCMD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::evaluateResidual()
      {
        const auto EQCMD = static_cast<size_t>(Wt3g2ExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3g2ExternalVariables::IPCMD);

        auto* ws = ws_.getData();

        ws[EQCMD] = eqcmd_set_;
        ws[IPCMD] = ipcmd_set_;

        if (auto port = ports_.in.template get<Wt3g2SignalInputs::eqcmd>())
        {
          ws[EQCMD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3g2SignalInputs::ipcmd>())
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
      const Model::VariableMonitorBase* Wt3g2<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt3g2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EQ    = static_cast<size_t>(Wt3g2InternalVariables::EQ);
        const auto IP    = static_cast<size_t>(Wt3g2InternalVariables::IP);
        const auto VM    = static_cast<size_t>(Wt3g2InternalVariables::VM);
        const auto XPLL  = static_cast<size_t>(Wt3g2InternalVariables::XPLL);
        const auto DELTA = static_cast<size_t>(Wt3g2InternalVariables::DELTA);
        const auto IQX   = static_cast<size_t>(Wt3g2InternalVariables::IQX);
        const auto IR    = static_cast<size_t>(Wt3g2InternalVariables::IR);
        const auto II    = static_cast<size_t>(Wt3g2InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Wt3g2InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Wt3g2InternalVariables::QBR);

        const auto EQCMD = static_cast<size_t>(Wt3g2ExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3g2ExternalVariables::IPCMD);

        const ScalarT eq    = y[EQ];
        const ScalarT ip    = y[IP];
        const ScalarT vm    = y[VM];
        const ScalarT xpll  = y[XPLL];
        const ScalarT delta = y[DELTA];
        const ScalarT iqx   = y[IQX];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT eq_dot    = yp[EQ];
        const ScalarT ip_dot    = yp[IP];
        const ScalarT vm_dot    = yp[VM];
        const ScalarT xpll_dot  = yp[XPLL];
        const ScalarT delta_dot = yp[DELTA];

        const ScalarT eqcmd = ws[EQCMD];
        const ScalarT ipcmd = this->toComponentBase(ws[IPCMD]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT wbase   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT cosd    = std::cos(delta);
        const ScalarT sind    = std::sin(delta);
        const ScalarT vy      = vi * cosd - vr * sind;
        const ScalarT epll    = Kpll_ / wbase * vy;
        const ScalarT il      = Math::linseg(vm, VLVPL1_, VLVPL2_, GLVPL_) + KL_ * Math::ramp(vm - VLVPL2_);
        const ScalarT ip_rate = rrpwr(ip, (ipcmd - ip) / Tipcmd_, RIP_LVPL_);
        const ScalarT ix      = ip * Math::linseg(ec, VA0_, VA1_, ONE<RealT>);
        const ScalarT iy      = iqx - eq / Xeq_;
        const ScalarT vn      = pll_on_ + (ONE<RealT> - pll_on_) * ec;
        const ScalarT ux      = pll_on_ * cosd + (ONE<RealT> - pll_on_) * vr;
        const ScalarT uy      = pll_on_ * sind + (ONE<RealT> - pll_on_) * vi;

        f[EQ]    = -eq_dot + (eqcmd - eq) / Tiqcmd_;
        f[IP]    = -ip_dot + ip_rate + lvpl_on_ * (Math::min(ip_rate, (il - ip) / TIME_CONSTANT_MINIMUM) - ip_rate);
        f[VM]    = -vm_dot + (ec - vm) / T_LVPL_;
        f[XPLL]  = -xpll_dot + Math::antiwindup(xpll, Kipll_ * epll, -Pllmax_, Pllmax_);
        f[DELTA] = -delta_dot + wbase * Math::clamp(epll + xpll, -Pllmax_, Pllmax_);
        f[IQX]   = -iqx + Math::clamp(iqx + ec - VHVRCR_, ZERO<RealT>, CurHVRCR_);
        f[IR]    = -this->toComponentBase(vn * ir) + ix * ux - iy * uy - vn * vi / Xeq_;
        f[II]    = -this->toComponentBase(vn * ii) + ix * uy + iy * ux + vn * vr / Xeq_;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Wt3g2<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Wt3g2InternalVariables::IR);
        const auto II = static_cast<size_t>(Wt3g2InternalVariables::II);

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
      __attribute__((always_inline)) inline scalar_type Wt3g2<scalar_type, index_type>::rrpwr(ScalarT x, ScalarT f, RealT rate)
      {
        const ScalarT t     = std::tanh(HALF<RealT> * Math::MU<RealT> * x);
        const ScalarT abs_t = std::abs(t);
        const ScalarT w_pos = HALF<RealT> * t * (t + abs_t);
        const ScalarT w_neg = HALF<RealT> * t * (t - abs_t);
        return f + (ONE<RealT> - w_pos) * Math::ramp(-f - rate) - (ONE<RealT> - w_neg) * Math::ramp(f - rate);
      }

      /**
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Wt3g2<scalar_type, index_type>::RealT Wt3g2<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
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
      typename Wt3g2<scalar_type, index_type>::RealT Wt3g2<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Wt3g2<scalar_type, index_type>::RealT Wt3g2<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Wt3g2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3g2");
        const Model::ParameterReader    reader(data, "Wt3g2");

        ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tiqcmd_   = reader.readNonNegative(Params::Tiqcmd).value_or(Tiqcmd_);
        Tipcmd_   = reader.readNonNegative(Params::Tipcmd).value_or(Tipcmd_);
        Kpll_     = reader.readNonNegative(Params::Kpll).value_or(Kpll_);
        Kipll_    = reader.readNonNegative(Params::Kipll).value_or(Kipll_);
        Pllmax_   = reader.readReal(Params::Pllmax).value_or(Pllmax_);
        VLVPL1_   = reader.readNonNegative(Params::VLVPL1).value_or(VLVPL1_);
        VLVPL2_   = reader.readReal(Params::VLVPL2).value_or(VLVPL2_);
        GLVPL_    = reader.readReal(Params::GLVPL).value_or(GLVPL_);
        VHVRCR_   = reader.readReal(Params::VHVRCR).value_or(VHVRCR_);
        CurHVRCR_ = reader.readNonNegative(Params::CurHVRCR).value_or(CurHVRCR_);
        RIP_LVPL_ = reader.readReal(Params::RIP_LVPL).value_or(RIP_LVPL_);
        T_LVPL_   = reader.readNonNegative(Params::T_LVPL).value_or(T_LVPL_);
        Xeq_      = reader.readReal(Params::Xeq).value_or(Xeq_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g2InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g2InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g2InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g2InternalVariables::QBR)]; });
        monitor_->set(Variable::eq, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g2InternalVariables::EQ)]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g2InternalVariables::DELTA)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt3g2: Tiqcmd, Tipcmd, and T_LVPL below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3g2<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tiqcmd_ < TIME_CONSTANT_MINIMUM || Tipcmd_ < TIME_CONSTANT_MINIMUM || T_LVPL_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tiqcmd_ = std::max(Tiqcmd_, TIME_CONSTANT_MINIMUM);
        Tipcmd_ = std::max(Tipcmd_, TIME_CONSTANT_MINIMUM);
        T_LVPL_ = std::max(T_LVPL_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (GLVPL_ > ZERO<RealT>)
        {
          lvpl_on_ = ONE<RealT>;
        }
        if (Kpll_ > ZERO<RealT> || Kipll_ > ZERO<RealT>)
        {
          pll_on_ = ONE<RealT>;
        }
        KL_  = static_cast<RealT>(100.0);
        VA0_ = static_cast<RealT>(0.4);
        VA1_ = static_cast<RealT>(0.8);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g2<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g2<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g2<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g2<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
