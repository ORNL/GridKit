/**
 * @file CstattImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CSTATT converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/Cstatt.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/CstattData.hpp>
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
       * @brief Construct a CSTATT converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Cstatt<scalar_type, index_type>::Cstatt(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<CstattInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Cstatt<scalar_type, index_type>::~Cstatt()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(CstattInternalVariables::IR);
        const auto II  = static_cast<size_t>(CstattInternalVariables::II);
        const auto QBR = static_cast<size_t>(CstattInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<CstattExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<CstattSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<CstattSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<CstattSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CSTATT configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Cstatt<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Cstatt");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Vmin_ < ZERO<RealT> && Vmax_ > ZERO<RealT>, "Vmin must be negative and Vmax positive");
        checks.check(ICMAX_ > ZERO<RealT> && ILMAX_ > ZERO<RealT>, "ICMAX and ILMAX must be positive");
        checks.check(VCutOff_ > ZERO<RealT>, "VCutOff must be positive");
        checks.check(Xt_ > ZERO<RealT>, "Xt must be positive");

        auto check_attached_signal = [&]<CstattSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<CstattSignalInputs::vref>("vref");
        check_attached_signal.template operator()<CstattSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(CstattInternalVariables::X1);
        const auto X2  = static_cast<size_t>(CstattInternalVariables::X2);
        const auto E   = static_cast<size_t>(CstattInternalVariables::E);
        const auto IQ  = static_cast<size_t>(CstattInternalVariables::IQ);
        const auto IR  = static_cast<size_t>(CstattInternalVariables::IR);
        const auto II  = static_cast<size_t>(CstattInternalVariables::II);
        const auto QBR = static_cast<size_t>(CstattInternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Cstatt: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<CstattSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Cstatt: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Cstatt: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = std::abs(this->toComponentBase(vr * ir + vi * ii)) <= Ptol_;
        if (!ret)
        {
          Log::error() << "Cstatt: initial active power must be zero\n";
          return 1;
        }

        const RealT qbr  = vi * ir - vr * ii;
        const RealT iq   = this->toComponentBase(qbr / ec);
        const RealT kv   = Math::min(ec / VCutOff_, ONE<RealT>);
        const RealT imax = Math::min(ICMAX_ * kv, (Elimit_ - ec) / Xt_);
        const RealT imin = -ILMAX_ * kv;

        ret = iq > imin && iq < imax;
        if (!ret)
        {
          Log::error() << "Cstatt: initial reactive current is outside the limits\n";
          return 1;
        }

        const RealT e        = ec + Xt_ * inverseMax(inverseMin(iq, imax, ONE<RealT>), imin, ONE<RealT>);
        const RealT rate_max = (ec + Xt_ * imax - e) / TIME_CONSTANT_MINIMUM;
        const RealT rate_min = (ec + Xt_ * imin - e) / TIME_CONSTANT_MINIMUM;

        ret = rate_min < ZERO<RealT> && rate_max > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Cstatt: initial internal voltage is outside the limits\n";
          return 1;
        }

        const RealT y2 = inverseMax(inverseMin(ZERO<RealT>, rate_max, ONE<RealT>), rate_min, ONE<RealT>) / K_;

        ret = y2 > Vmin_ && y2 < Vmax_;
        if (!ret)
        {
          Log::error() << "Cstatt: initial lead-lag output is outside the limits\n";
          return 1;
        }

        const RealT x1 = inverseClamp(y2, Vmin_, Vmax_);
        const RealT x2 = x1;

        y[X1]  = x1;
        y[X2]  = x2;
        y[E]   = e;
        y[IQ]  = iq;
        y[IR]  = ir;
        y[II]  = ii;
        y[QBR] = qbr;

        vref_set_ = x1 + ec + vs + DROOP_ * iq;
        if (auto port = ports_.in.template get<CstattSignalInputs::vref>())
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
      int Cstatt<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(CstattInternalVariables::X1);
        const auto X2 = static_cast<size_t>(CstattInternalVariables::X2);
        const auto E  = static_cast<size_t>(CstattInternalVariables::E);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[E]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(CstattExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CstattExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<CstattSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<CstattSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(CstattExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CstattExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<CstattSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<CstattSignalInputs::vs>())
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
      const Model::VariableMonitorBase* Cstatt<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Cstatt<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1  = static_cast<size_t>(CstattInternalVariables::X1);
        const auto X2  = static_cast<size_t>(CstattInternalVariables::X2);
        const auto E   = static_cast<size_t>(CstattInternalVariables::E);
        const auto IQ  = static_cast<size_t>(CstattInternalVariables::IQ);
        const auto IR  = static_cast<size_t>(CstattInternalVariables::IR);
        const auto II  = static_cast<size_t>(CstattInternalVariables::II);
        const auto QBR = static_cast<size_t>(CstattInternalVariables::QBR);

        const auto VREF = static_cast<size_t>(CstattExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CstattExternalVariables::VS);

        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT e   = y[E];
        const ScalarT iq  = y[IQ];
        const ScalarT ir  = y[IR];
        const ScalarT ii  = y[II];
        const ScalarT qbr = y[QBR];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT e_dot  = yp[E];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT kv       = Math::min(ec / VCutOff_, ONE<RealT>);
        const ScalarT imax     = Math::min(ICMAX_ * kv, (Elimit_ - ec) / Xt_);
        const ScalarT imin     = -ILMAX_ * kv;
        const ScalarT verr     = vref - ec - vs - DROOP_ * iq;
        const ScalarT y1       = Math::leadlag(verr, x1, T1_, T3_);
        const ScalarT y2       = Math::clamp(Math::leadlag(y1, x2, T2_, T4_), Vmin_, Vmax_);
        const ScalarT rate_max = (ec + Xt_ * imax - e) / TIME_CONSTANT_MINIMUM;
        const ScalarT rate_min = (ec + Xt_ * imin - e) / TIME_CONSTANT_MINIMUM;

        f[X1]  = -x1_dot + (verr - x1) / T3_;
        f[X2]  = -x2_dot + (y1 - x2) / T4_;
        f[E]   = -e_dot + Math::min(Math::max(K_ * y2, rate_min), rate_max);
        f[IQ]  = -iq + Math::min(Math::max((e - ec) / Xt_, imin), imax);
        f[IR]  = -this->toComponentBase(ec * ir) + vi * iq;
        f[II]  = -this->toComponentBase(ec * ii) - vr * iq;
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
      __attribute__((always_inline)) inline int Cstatt<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(CstattInternalVariables::IR);
        const auto II = static_cast<size_t>(CstattInternalVariables::II);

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
      typename Cstatt<scalar_type, index_type>::RealT Cstatt<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Cstatt<scalar_type, index_type>::RealT Cstatt<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Cstatt<scalar_type, index_type>::RealT Cstatt<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Cstatt<scalar_type, index_type>::RealT Cstatt<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Cstatt<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Cstatt");
        const Model::ParameterReader    reader(data, "Cstatt");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_     = reader.readReal(Params::mva).value_or(mva_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);
        K_       = reader.readReal(Params::K).value_or(K_);
        DROOP_   = reader.readNonNegative(Params::DROOP).value_or(DROOP_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        ICMAX_   = reader.readReal(Params::ICMAX).value_or(ICMAX_);
        ILMAX_   = reader.readReal(Params::ILMAX).value_or(ILMAX_);
        VCutOff_ = reader.readReal(Params::VCutOff).value_or(VCutOff_);
        Elimit_  = reader.readReal(Params::Elimit).value_or(Elimit_);
        Xt_      = reader.readReal(Params::Xt).value_or(Xt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Cstatt<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(CstattInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(CstattInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(CstattInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(CstattInternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(CstattInternalVariables::QBR)]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[static_cast<size_t>(CstattInternalVariables::E)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Cstatt<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Cstatt: T3 and T4 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Cstatt<scalar_type, index_type>::setDerivedParameters()
      {
        if (T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        Ptol_ = static_cast<RealT>(1.0e-6);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cstatt<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cstatt<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cstatt<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cstatt<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
