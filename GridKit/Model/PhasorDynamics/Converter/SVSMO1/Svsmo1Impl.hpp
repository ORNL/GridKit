/**
 * @file Svsmo1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVSMO1 converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO1/Svsmo1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO1/Svsmo1Data.hpp>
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
       * @brief Construct a SVSMO1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svsmo1<scalar_type, index_type>::Svsmo1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Svsmo1<scalar_type, index_type>::~Svsmo1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Svsmo1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Svsmo1InternalVariables::II);
        const auto QBR = static_cast<size_t>(Svsmo1InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Svsmo1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Svsmo1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Svsmo1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Svsmo1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the SVSMO1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svsmo1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svsmo1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!Flag1_, "Flag1 must be 0; mechanically switched shunts are not modeled");
        checks.check(Tshrt_ == ZERO<RealT>, "Tshrt must be zero; the short-term rating is not modeled");
        checks.check(Vdbd1_ == ZERO<RealT>, "Vdbd1 must be zero; the voltage deadband is not modeled");
        checks.check(PLLdelay_ == ZERO<RealT>, "PLLdelay must be zero; the PLL delay is not modeled");
        checks.check(Kiv_ > ZERO<RealT>, "Kiv must be positive");
        checks.check(Vlow_ < Vup_, "Vlow must be less than Vup");
        checks.check(Vemin_ < ZERO<RealT> && Vemax_ > ZERO<RealT>, "Vemin must be negative and Vemax positive");
        checks.check(Bmin_ < UVSBmax_ && UVSBmax_ <= Bmax_, "UVSBmax must be above Bmin and not above Bmax");
        checks.check(Vrmin_ < ZERO<RealT> && Vrmax_ > ZERO<RealT>, "Vrmin must be negative and Vrmax positive");
        checks.check(Bsis_ < Bscs_, "Bsis must be less than Bscs");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");

        auto check_attached_signal = [&]<Svsmo1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Svsmo1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Svsmo1SignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::initialize()
      {
        const auto X1    = static_cast<size_t>(Svsmo1InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Svsmo1InternalVariables::X2);
        const auto BSVC  = static_cast<size_t>(Svsmo1InternalVariables::BSVC);
        const auto X4    = static_cast<size_t>(Svsmo1InternalVariables::X4);
        const auto X5    = static_cast<size_t>(Svsmo1InternalVariables::X5);
        const auto VM    = static_cast<size_t>(Svsmo1InternalVariables::VM);
        const auto VCOMP = static_cast<size_t>(Svsmo1InternalVariables::VCOMP);
        const auto VREFC = static_cast<size_t>(Svsmo1InternalVariables::VREFC);
        const auto BLIM  = static_cast<size_t>(Svsmo1InternalVariables::BLIM);
        const auto BORD  = static_cast<size_t>(Svsmo1InternalVariables::BORD);
        const auto IR    = static_cast<size_t>(Svsmo1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Svsmo1InternalVariables::II);
        const auto QBR   = static_cast<size_t>(Svsmo1InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Svsmo1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<Svsmo1SignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Svsmo1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Svsmo1: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = std::abs(this->toComponentBase(vr * ir + vi * ii)) <= Ptol_;
        if (!ret)
        {
          Log::error() << "Svsmo1: initial active power must be zero\n";
          return 1;
        }

        const RealT qbr  = vi * ir - vr * ii;
        const RealT bsvc = this->toComponentBase(qbr) / (ec * ec);
        const RealT x1   = ec;
        const RealT vm   = x1;
        const RealT blim = UVSBmax_ + (Bmax_ - UVSBmax_) * Math::above(vm, UV1_);

        ret = bsvc > Bmin_ && bsvc < blim;
        if (!ret)
        {
          Log::error() << "Svsmo1: initial susceptance is outside the limits\n";
          return 1;
        }

        const RealT x2 = inverseClamp(bsvc, Bmin_, blim);

        ret = (Bmin_ - x2) / TIME_CONSTANT_MINIMUM < -ONE<RealT> && (blim - x2) / TIME_CONSTANT_MINIMUM > ONE<RealT>;
        if (!ret)
        {
          Log::error() << "Svsmo1: initial regulator state is outside the limits\n";
          return 1;
        }

        const RealT bord = bsvc;
        const RealT x5   = ZERO<RealT>;
        const RealT berr = -Math::deadband2(bsvc, blo_, bhi_);

        ret = slow_on_ * Kis_ * std::abs(berr) <= Rtol_;
        if (!ret)
        {
          Log::error() << "Svsmo1: initial susceptance is outside the band of the slow regulator\n";
          return 1;
        }

        const RealT x4    = ZERO<RealT>;
        const RealT vcomp = vm + vm * bsvc * (Xc1_ + nl_on_ * ((Xc3_ - Xc2_) * Math::below(vm, Vlow_) + (Xc2_ - Xc1_) * Math::below(vm, Vup_)));
        const RealT vrefc = inverseClamp(ZERO<RealT>, Vemin_, Vemax_) + vcomp - vs;

        ret = slow_on_ == ZERO<RealT> || (vrefc > Vrefmin_ && vrefc < Vrefmax_);
        if (!ret)
        {
          Log::error() << "Svsmo1: initial reference is outside Vrefmin and Vrefmax\n";
          return 1;
        }

        RealT reference = vrefc;
        if (slow_on_ > ZERO<RealT>)
        {
          reference = inverseClamp(vrefc, Vrefmin_, Vrefmax_) - Math::clamp(Kps_ * berr, Vrmin_, Vrmax_);
        }

        y[X1]    = x1;
        y[X2]    = x2;
        y[BSVC]  = bsvc;
        y[X4]    = x4;
        y[X5]    = x5;
        y[VM]    = vm;
        y[VCOMP] = vcomp;
        y[VREFC] = vrefc;
        y[BLIM]  = blim;
        y[BORD]  = bord;
        y[IR]    = ir;
        y[II]    = ii;
        y[QBR]   = qbr;

        vref_set_ = reference;
        if (auto port = ports_.in.template get<Svsmo1SignalInputs::vref>())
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
      int Svsmo1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1   = static_cast<size_t>(Svsmo1InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Svsmo1InternalVariables::X2);
        const auto BSVC = static_cast<size_t>(Svsmo1InternalVariables::BSVC);
        const auto X4   = static_cast<size_t>(Svsmo1InternalVariables::X4);
        const auto X5   = static_cast<size_t>(Svsmo1InternalVariables::X5);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = true;
        tag_[X2]   = true;
        tag_[BSVC] = true;
        tag_[X4]   = true;
        tag_[X5]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Svsmo1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Svsmo1ExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Svsmo1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Svsmo1SignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo1<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Svsmo1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Svsmo1ExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<Svsmo1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Svsmo1SignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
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
      const Model::VariableMonitorBase* Svsmo1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Svsmo1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1    = static_cast<size_t>(Svsmo1InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Svsmo1InternalVariables::X2);
        const auto BSVC  = static_cast<size_t>(Svsmo1InternalVariables::BSVC);
        const auto X4    = static_cast<size_t>(Svsmo1InternalVariables::X4);
        const auto X5    = static_cast<size_t>(Svsmo1InternalVariables::X5);
        const auto VM    = static_cast<size_t>(Svsmo1InternalVariables::VM);
        const auto VCOMP = static_cast<size_t>(Svsmo1InternalVariables::VCOMP);
        const auto VREFC = static_cast<size_t>(Svsmo1InternalVariables::VREFC);
        const auto BLIM  = static_cast<size_t>(Svsmo1InternalVariables::BLIM);
        const auto BORD  = static_cast<size_t>(Svsmo1InternalVariables::BORD);
        const auto IR    = static_cast<size_t>(Svsmo1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Svsmo1InternalVariables::II);
        const auto QBR   = static_cast<size_t>(Svsmo1InternalVariables::QBR);

        const auto VREF = static_cast<size_t>(Svsmo1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Svsmo1ExternalVariables::VS);

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT bsvc  = y[BSVC];
        const ScalarT x4    = y[X4];
        const ScalarT x5    = y[X5];
        const ScalarT vm    = y[VM];
        const ScalarT vcomp = y[VCOMP];
        const ScalarT vrefc = y[VREFC];
        const ScalarT blim  = y[BLIM];
        const ScalarT bord  = y[BORD];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT bsvc_dot = yp[BSVC];
        const ScalarT x4_dot   = yp[X4];
        const ScalarT x5_dot   = yp[X5];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT berr     = -Math::deadband2(bsvc, blo_, bhi_);
        const ScalarT verr     = Math::clamp(vrefc + vs - vcomp, Vemin_, Vemax_);
        const ScalarT y5       = Math::leadlag(verr, x5, Tc2_, Tb2_);
        const ScalarT rate_max = (blim - x2) / TIME_CONSTANT_MINIMUM;
        const ScalarT rate_min = (Bmin_ - x2) / TIME_CONSTANT_MINIMUM;

        f[X1]    = -x1_dot + (ec - x1) / Tb1_;
        f[X2]    = -x2_dot + Math::min(Math::max(Kiv_ * y5, rate_min), rate_max);
        f[BSVC]  = -bsvc_dot + (bord - bsvc) / T2_;
        f[X4]    = -x4_dot + slow_on_ * Math::antiwindup(x4, Kis_ * berr, Vrmin_, Vrmax_);
        f[X5]    = -x5_dot + (verr - x5) / Tb2_;
        f[VM]    = -vm + Math::leadlag(ec, x1, Tc1_, Tb1_);
        f[VCOMP] = -vcomp + vm + vm * bsvc * (Xc1_ + nl_on_ * ((Xc3_ - Xc2_) * Math::below(vm, Vlow_) + (Xc2_ - Xc1_) * Math::below(vm, Vup_)));
        f[VREFC] = -vrefc + vref + slow_on_ * (Math::clamp(vref + Math::clamp(Kps_ * berr + x4, Vrmin_, Vrmax_), Vrefmin_, Vrefmax_) - vref);
        f[BLIM]  = -blim + UVSBmax_ + (Bmax_ - UVSBmax_) * Math::above(vm, UV1_);
        f[BORD]  = -bord + clampMoving(Kpv_ * y5 + x2, static_cast<ScalarT>(Bmin_), blim);
        f[IR]    = -this->toComponentBase(ir) + vi * bsvc;
        f[II]    = -this->toComponentBase(ii) - vr * bsvc;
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
      __attribute__((always_inline)) inline int Svsmo1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Svsmo1InternalVariables::IR);
        const auto II = static_cast<size_t>(Svsmo1InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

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
      typename Svsmo1<scalar_type, index_type>::RealT Svsmo1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo1<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Svsmo1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svsmo1");
        const Model::ParameterReader    reader(data, "Svsmo1");

        ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_      = reader.readReal(Params::mva).value_or(mva_);
        UVSBmax_  = reader.readReal(Params::UVSBmax).value_or(UVSBmax_);
        UV1_      = reader.readNonNegative(Params::UV1).value_or(UV1_);
        Flag1_    = reader.readBool(Params::Flag1).value_or(Flag1_);
        Flag2_    = reader.readBool(Params::Flag2).value_or(Flag2_);
        Xc1_      = reader.readNonNegative(Params::Xc1).value_or(Xc1_);
        Xc2_      = reader.readNonNegative(Params::Xc2).value_or(Xc2_);
        Xc3_      = reader.readNonNegative(Params::Xc3).value_or(Xc3_);
        Vup_      = reader.readReal(Params::Vup).value_or(Vup_);
        Vlow_     = reader.readReal(Params::Vlow).value_or(Vlow_);
        Tc1_      = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_      = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc2_      = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_      = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Kpv_      = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_      = reader.readReal(Params::Kiv).value_or(Kiv_);
        Vemax_    = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_    = reader.readReal(Params::Vemin).value_or(Vemin_);
        T2_       = reader.readNonNegative(Params::T2).value_or(T2_);
        Bmax_     = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bmin_     = reader.readReal(Params::Bmin).value_or(Bmin_);
        Tshrt_    = reader.readNonNegative(Params::Tshrt).value_or(Tshrt_);
        Kps_      = reader.readNonNegative(Params::Kps).value_or(Kps_);
        Kis_      = reader.readNonNegative(Params::Kis).value_or(Kis_);
        Vrmax_    = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_    = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vdbd1_    = reader.readNonNegative(Params::Vdbd1).value_or(Vdbd1_);
        PLLdelay_ = reader.readNonNegative(Params::PLLdelay).value_or(PLLdelay_);
        Eps_      = reader.readNonNegative(Params::Eps).value_or(Eps_);
        Bscs_     = reader.readReal(Params::Bscs).value_or(Bscs_);
        Bsis_     = reader.readReal(Params::Bsis).value_or(Bsis_);
        Vrefmin_  = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Vrefmax_  = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svsmo1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(Svsmo1InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Svsmo1InternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo1InternalVariables::QBR)]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo1InternalVariables::BSVC)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Svsmo1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Svsmo1: Tb1, Tb2, and T2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Svsmo1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tb1_ < TIME_CONSTANT_MINIMUM || Tb2_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        Tb2_ = std::max(Tb2_, TIME_CONSTANT_MINIMUM);
        T2_  = std::max(T2_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        nl_on_   = static_cast<RealT>(Flag2_);
        slow_on_ = static_cast<RealT>(Kps_ > ZERO<RealT> || Kis_ > ZERO<RealT>);
        bhi_     = (Bscs_ + Eps_) / mva_;
        blo_     = (Bsis_ - Eps_) / mva_;
        Ptol_    = static_cast<RealT>(1.0e-6);
        Rtol_    = static_cast<RealT>(1.0e-6);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
