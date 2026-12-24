/**
 * @file RegcbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGCB converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/Regcb.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/RegcbData.hpp>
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
       * @brief Construct a REGCB converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regcb<scalar_type, index_type>::Regcb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<RegcbInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Regcb<scalar_type, index_type>::~Regcb()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(RegcbInternalVariables::IR);
        const auto II  = static_cast<size_t>(RegcbInternalVariables::II);
        const auto PBR = static_cast<size_t>(RegcbInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(RegcbInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<RegcbExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<RegcbSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REGCB configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regcb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regcb");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xe_ > ZERO<RealT>, "Xe must be positive");
        checks.check(rrpwr_ > ZERO<RealT>, "rrpwr must be positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");

        auto check_attached_signal = [&]<RegcbSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<RegcbSignalInputs::ipcmd>("ipcmd");
        check_attached_signal.template operator()<RegcbSignalInputs::iqcmd>("iqcmd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::initialize()
      {
        const auto IQ  = static_cast<size_t>(RegcbInternalVariables::IQ);
        const auto XP  = static_cast<size_t>(RegcbInternalVariables::XP);
        const auto VM  = static_cast<size_t>(RegcbInternalVariables::VM);
        const auto EQ  = static_cast<size_t>(RegcbInternalVariables::EQ);
        const auto ED  = static_cast<size_t>(RegcbInternalVariables::ED);
        const auto ITD = static_cast<size_t>(RegcbInternalVariables::ITD);
        const auto ITQ = static_cast<size_t>(RegcbInternalVariables::ITQ);
        const auto IR  = static_cast<size_t>(RegcbInternalVariables::IR);
        const auto II  = static_cast<size_t>(RegcbInternalVariables::II);
        const auto PBR = static_cast<size_t>(RegcbInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(RegcbInternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Regcb: cannot initialize with invalid configuration\n";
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
          Log::error() << "Regcb: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Regcb: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        rqmax_on_       = ZERO<RealT>;
        rqmin_on_       = ZERO<RealT>;
        if (qbr > std::numeric_limits<RealT>::epsilon() && Iqrmax_ > ZERO<RealT>)
        {
          rqmax_on_ = ONE<RealT>;
        }
        if (qbr < -std::numeric_limits<RealT>::epsilon() && Iqrmin_ < ZERO<RealT>)
        {
          rqmin_on_ = ONE<RealT>;
        }
        const RealT vm  = ec;
        const RealT idl = this->toComponentBase(pbr / ec);
        const RealT iql = -this->toComponentBase(qbr / ec);

        ret = idl * idl + iql * iql < Imax_ * Imax_;
        if (!ret)
        {
          Log::error() << "Regcb: initial terminal current exceeds Imax\n";
          return 1;
        }

        const RealT idmax = dprio_ * Imax_ + (ONE<RealT> - dprio_) * static_cast<RealT>(sqrtramp(static_cast<ScalarT>((Imax_ - iql) * (Imax_ + iql))));
        const RealT iqmax = (ONE<RealT> - dprio_) * Imax_ + dprio_ * static_cast<RealT>(sqrtramp(static_cast<ScalarT>((Imax_ - idl) * (Imax_ + idl))));

        ret = std::abs(idl) < idmax && std::abs(iql) < iqmax;
        if (!ret)
        {
          Log::error() << "Regcb: initial terminal current exceeds Imax\n";
          return 1;
        }

        const RealT itd  = inverseClamp(idl, -idmax, idmax);
        const RealT itq  = inverseClamp(iql, -iqmax, iqmax);
        const RealT ed   = ec + Re_ * itd - Xe_ * itq;
        const RealT eq   = Re_ * itq + Xe_ * itd;
        const RealT vdiv = ONE<RealT> + rate_on_ * (Math::max(vm, Vmmin_) - ONE<RealT>);
        const RealT xp   = vdiv * itd;
        const RealT iq   = -itq;

        y[IQ]  = iq;
        y[XP]  = xp;
        y[VM]  = vm;
        y[EQ]  = eq;
        y[ED]  = ed;
        y[ITD] = itd;
        y[ITQ] = itq;
        y[IR]  = ir;
        y[II]  = ii;
        y[PBR] = pbr;
        y[QBR] = qbr;

        ipcmd_set_ = this->toSystemBase(itd);
        if (auto port = ports_.in.template get<RegcbSignalInputs::ipcmd>())
        {
          port.writeValue(ipcmd_set_);
        }
        iqcmd_set_ = this->toSystemBase(iq);
        if (auto port = ports_.in.template get<RegcbSignalInputs::iqcmd>())
        {
          port.writeValue(iqcmd_set_);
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
      int Regcb<scalar_type, index_type>::tagDifferentiable()
      {
        const auto IQ = static_cast<size_t>(RegcbInternalVariables::IQ);
        const auto XP = static_cast<size_t>(RegcbInternalVariables::XP);
        const auto VM = static_cast<size_t>(RegcbInternalVariables::VM);
        const auto EQ = static_cast<size_t>(RegcbInternalVariables::EQ);
        const auto ED = static_cast<size_t>(RegcbInternalVariables::ED);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ] = true;
        tag_[XP] = true;
        tag_[VM] = true;
        tag_[EQ] = true;
        tag_[ED] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::setSignalIndices()
      {
        const auto IPCMD = static_cast<size_t>(RegcbExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(RegcbExternalVariables::IQCMD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<RegcbSignalInputs::ipcmd>())
        {
          ws_indices_[IPCMD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RegcbSignalInputs::iqcmd>())
        {
          ws_indices_[IQCMD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::evaluateResidual()
      {
        const auto IPCMD = static_cast<size_t>(RegcbExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(RegcbExternalVariables::IQCMD);

        auto* ws = ws_.getData();

        ws[IPCMD] = ipcmd_set_;
        ws[IQCMD] = iqcmd_set_;

        if (auto port = ports_.in.template get<RegcbSignalInputs::ipcmd>())
        {
          ws[IPCMD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RegcbSignalInputs::iqcmd>())
        {
          ws[IQCMD] = port.readSignal();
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
      const Model::VariableMonitorBase* Regcb<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Regcb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto IQ  = static_cast<size_t>(RegcbInternalVariables::IQ);
        const auto XP  = static_cast<size_t>(RegcbInternalVariables::XP);
        const auto VM  = static_cast<size_t>(RegcbInternalVariables::VM);
        const auto EQ  = static_cast<size_t>(RegcbInternalVariables::EQ);
        const auto ED  = static_cast<size_t>(RegcbInternalVariables::ED);
        const auto ITD = static_cast<size_t>(RegcbInternalVariables::ITD);
        const auto ITQ = static_cast<size_t>(RegcbInternalVariables::ITQ);
        const auto IR  = static_cast<size_t>(RegcbInternalVariables::IR);
        const auto II  = static_cast<size_t>(RegcbInternalVariables::II);
        const auto PBR = static_cast<size_t>(RegcbInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(RegcbInternalVariables::QBR);

        const auto IPCMD = static_cast<size_t>(RegcbExternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(RegcbExternalVariables::IQCMD);

        const ScalarT iq  = y[IQ];
        const ScalarT xp  = y[XP];
        const ScalarT vm  = y[VM];
        const ScalarT eq  = y[EQ];
        const ScalarT ed  = y[ED];
        const ScalarT itd = y[ITD];
        const ScalarT itq = y[ITQ];
        const ScalarT ir  = y[IR];
        const ScalarT ii  = y[II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT iq_dot = yp[IQ];
        const ScalarT xp_dot = yp[XP];
        const ScalarT vm_dot = yp[VM];
        const ScalarT eq_dot = yp[EQ];
        const ScalarT ed_dot = yp[ED];

        const ScalarT ipcmd = this->toComponentBase(ws[IPCMD]);
        const ScalarT iqcmd = this->toComponentBase(ws[IQCMD]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT vdiv  = ONE<RealT> + rate_on_ * (Math::max(vm, Vmmin_) - ONE<RealT>);
        const ScalarT ip    = xp / vdiv;
        const ScalarT fq    = (iqcmd - iq) / Tg_;
        const ScalarT fp    = (vdiv * ipcmd - xp) / Tg_;
        const ScalarT idc   = Math::clamp(itd, -Imax_, Imax_);
        const ScalarT iqc   = Math::clamp(itq, -Imax_, Imax_);
        const ScalarT idmax = dprio_ * Imax_ + (ONE<RealT> - dprio_) * sqrtramp((Imax_ - iqc) * (Imax_ + iqc));
        const ScalarT iqmax = (ONE<RealT> - dprio_) * Imax_ + dprio_ * sqrtramp((Imax_ - idc) * (Imax_ + idc));
        const ScalarT idl   = clampMoving(itd, -idmax, idmax);
        const ScalarT iql   = clampMoving(itq, -iqmax, iqmax);

        f[IQ]  = -iq_dot + fq + rqmax_on_ * (Math::min(fq, Iqrmax_) - fq) + rqmin_on_ * (Math::max(fq, Iqrmin_) - fq);
        f[XP]  = -xp_dot + rrpwr(xp, fp, rrpwr_);
        f[VM]  = -vm_dot + (ec - vm) / Tfltr_;
        f[EQ]  = -eq_dot + (Xe_ * ip - Re_ * iq - eq) / Te_;
        f[ED]  = -ed_dot + (ec + Re_ * ip + Xe_ * iq - ed) / Te_;
        f[ITD] = -itd + G_ * (ed - ec) - B_ * eq;
        f[ITQ] = -itq + B_ * (ed - ec) + G_ * eq;
        f[IR]  = -this->toComponentBase(ir) + (vr * idl - vi * iql) / ec;
        f[II]  = -this->toComponentBase(ii) + (vi * idl + vr * iql) / ec;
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
      __attribute__((always_inline)) inline int Regcb<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(RegcbInternalVariables::IR);
        const auto II = static_cast<size_t>(RegcbInternalVariables::II);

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
      __attribute__((always_inline)) inline scalar_type Regcb<scalar_type, index_type>::rrpwr(ScalarT x, ScalarT f, RealT rate)
      {
        const ScalarT t     = std::tanh(HALF<RealT> * Math::MU<RealT> * x);
        const ScalarT abs_t = std::abs(t);
        const ScalarT w_pos = HALF<RealT> * t * (t + abs_t);
        const ScalarT w_neg = HALF<RealT> * t * (t - abs_t);
        return f + (ONE<RealT> - w_pos) * Math::ramp(-f - rate) - (ONE<RealT> - w_neg) * Math::ramp(f - rate);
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
      typename Regcb<scalar_type, index_type>::RealT Regcb<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate at zero current.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Regcb<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Smooth nonnegative square root
       *
       * Differentiable where the current circle closes.
       *
       * @param[in] x Argument.
       * @return Square root of the positive part of @p x.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Regcb<scalar_type, index_type>::sqrtramp(ScalarT x)
      {
        const RealT   width  = ONE<RealT> / Math::MU<RealT>;
        const RealT   knee   = static_cast<RealT>(1.0e-6);
        const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
        return hinged / std::sqrt(hinged + width * width);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regcb");
        const Model::ParameterReader    reader(data, "Regcb");

        ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tfltr_    = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Tg_       = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        rrpwr_    = reader.readReal(Params::rrpwr).value_or(rrpwr_);
        Re_       = reader.readNonNegative(Params::Re).value_or(Re_);
        Xe_       = reader.readReal(Params::Xe).value_or(Xe_);
        Iqrmax_   = reader.readReal(Params::Iqrmax).value_or(Iqrmax_);
        Iqrmin_   = reader.readReal(Params::Iqrmin).value_or(Iqrmin_);
        Rateflag_ = reader.readBool(Params::Rateflag).value_or(Rateflag_);
        Imax_     = reader.readReal(Params::Imax).value_or(Imax_);
        DQFlag_   = reader.readBool(Params::DQFlag).value_or(DQFlag_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(RegcbInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(RegcbInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(RegcbInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(RegcbInternalVariables::QBR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Regcb: Tfltr, Tg, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfltr_ < TIME_CONSTANT_MINIMUM || Tg_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfltr_ = std::max(Tfltr_, TIME_CONSTANT_MINIMUM);
        Tg_    = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Te_    = std::max(Te_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        G_     = Re_ / (Re_ * Re_ + Xe_ * Xe_);
        B_     = -Xe_ / (Re_ * Re_ + Xe_ * Xe_);
        Vmmin_ = static_cast<RealT>(0.01);
        if (Rateflag_)
        {
          rate_on_ = ONE<RealT>;
        }
        if (DQFlag_)
        {
          dprio_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regcb<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regcb<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regcb<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regcb<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
