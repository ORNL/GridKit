/**
 * @file Csvgn6Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CSVGN6 converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN6/Csvgn6.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN6/Csvgn6Data.hpp>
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
       * @brief Construct a CSVGN6 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Csvgn6<scalar_type, index_type>::Csvgn6(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Csvgn6InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Csvgn6<scalar_type, index_type>::~Csvgn6()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Csvgn6<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Csvgn6<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Csvgn6InternalVariables::IR);
        const auto II  = static_cast<size_t>(Csvgn6InternalVariables::II);
        const auto QBR = static_cast<size_t>(Csvgn6InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Csvgn6ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Csvgn6SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Csvgn6SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Csvgn6SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CSVGN6 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Csvgn6<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Csvgn6");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ksvs_ > ZERO<RealT>, "Ksvs must be positive");
        checks.check(Bpmin_ < Bpmax_, "Bpmin must be less than Bpmax");
        checks.check(Bmin_ < Bmax_, "Bmin must be less than Bmax");
        checks.check(DV_ > ZERO<RealT> || (Bpmin_ < ZERO<RealT> && Bpmax_ > ZERO<RealT>), "DV = 0 needs a negative Bpmin and a positive Bpmax");
        checks.check(Vemin_ < Vemax_, "Vemin must be less than Vemax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Bshunt_ == ZERO<RealT>, "Bshunt must be zero; the switched shunt is not modeled");

        auto check_attached_signal = [&]<Csvgn6SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Csvgn6SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Csvgn6SignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Csvgn6<scalar_type, index_type>::initialize()
      {
        const auto X1   = static_cast<size_t>(Csvgn6InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Csvgn6InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Csvgn6InternalVariables::X3);
        const auto BSVS = static_cast<size_t>(Csvgn6InternalVariables::BSVS);
        const auto BR   = static_cast<size_t>(Csvgn6InternalVariables::BR);
        const auto IR   = static_cast<size_t>(Csvgn6InternalVariables::IR);
        const auto II   = static_cast<size_t>(Csvgn6InternalVariables::II);
        const auto QBR  = static_cast<size_t>(Csvgn6InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Csvgn6: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<Csvgn6SignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Csvgn6: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Csvgn6: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = std::abs(this->toComponentBase(vr * ir + vi * ii)) <= Ptol_;
        if (!ret)
        {
          Log::error() << "Csvgn6: initial active power must be zero\n";
          return 1;
        }

        const RealT qbr  = vi * ir - vr * ii;
        const RealT bsvs = this->toComponentBase(qbr) / (ec * ec) - Bias_;

        ret = bsvs > Bmin_ && bsvs < Bmax_;
        if (!ret)
        {
          Log::error() << "Csvgn6: initial susceptance is outside the limits\n";
          return 1;
        }

        const RealT x1          = ec;
        // First regulator output at rest for a given voltage error
        const auto  first_stage = [this, vs](RealT ev)
        {
          return Math::clamp(Ksvs_ * (ev + vs), Ksvs_ * Vmin_, Ksvs_ * Vmax_);
        };

        // Fast override output at rest for a given voltage error
        const auto mismatch = [&](RealT ev)
        {
          const RealT output = Math::clamp(first_stage(ev), Ksvs_ * Vemin_, Ksvs_ * Vemax_);
          const RealT high   = Math::sigmoid(Ksvs_ * (ev - dvhi_));
          const RealT low    = Math::sigmoid(Ksvs_ * (dvlo_ - ev));
          return output + high * (Bpmax_ + Ksd_ * (ev - DV_) - output) + low * (Bpmin_ - output) - bsvs;
        };
        ret = mismatch(dvlo_) < ZERO<RealT> && mismatch(dvhi_) > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Csvgn6: initial susceptance is outside the regulator range\n";
          return 1;
        }
        const RealT verr = bisect(dvlo_, dvhi_, mismatch);
        const RealT x2   = Ksvs_ * (verr + vs);
        const RealT x3   = first_stage(verr);
        const RealT br   = Math::clamp(first_stage(verr), Ksvs_ * Vemin_, Ksvs_ * Vemax_);

        y[X1]   = x1;
        y[X2]   = x2;
        y[X3]   = x3;
        y[BSVS] = bsvs;
        y[BR]   = br;
        y[IR]   = ir;
        y[II]   = ii;
        y[QBR]  = qbr;

        vref_set_ = verr + x1;
        if (auto port = ports_.in.template get<Csvgn6SignalInputs::vref>())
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
      int Csvgn6<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1   = static_cast<size_t>(Csvgn6InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Csvgn6InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Csvgn6InternalVariables::X3);
        const auto BSVS = static_cast<size_t>(Csvgn6InternalVariables::BSVS);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = true;
        tag_[X2]   = true;
        tag_[X3]   = true;
        tag_[BSVS] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Csvgn6<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Csvgn6<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Csvgn6ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Csvgn6ExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Csvgn6SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Csvgn6SignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Csvgn6<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Csvgn6ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Csvgn6ExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<Csvgn6SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Csvgn6SignalInputs::vs>())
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
      const Model::VariableMonitorBase* Csvgn6<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Csvgn6<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1   = static_cast<size_t>(Csvgn6InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Csvgn6InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Csvgn6InternalVariables::X3);
        const auto BSVS = static_cast<size_t>(Csvgn6InternalVariables::BSVS);
        const auto BR   = static_cast<size_t>(Csvgn6InternalVariables::BR);
        const auto IR   = static_cast<size_t>(Csvgn6InternalVariables::IR);
        const auto II   = static_cast<size_t>(Csvgn6InternalVariables::II);
        const auto QBR  = static_cast<size_t>(Csvgn6InternalVariables::QBR);

        const auto VREF = static_cast<size_t>(Csvgn6ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Csvgn6ExternalVariables::VS);

        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT bsvs = y[BSVS];
        const ScalarT br   = y[BR];
        const ScalarT ir   = y[IR];
        const ScalarT ii   = y[II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT x3_dot   = yp[X3];
        const ScalarT bsvs_dot = yp[BSVS];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT verr = vref - x1;
        const ScalarT ve   = Ksvs_ * (verr + vs);
        const ScalarT v1   = Math::clamp(Math::leadlag(ve, x2, Ts2_, Ts3_), Ksvs_ * Vmin_, Ksvs_ * Vmax_);
        const ScalarT smax = Math::sigmoid(Ksvs_ * (verr - dvhi_));
        const ScalarT smin = Math::sigmoid(Ksvs_ * (dvlo_ - verr));
        const ScalarT bo   = br + smax * (Bpmax_ + Ksd_ * (verr - DV_) - br) + smin * (Bpmin_ - br);

        f[X1]   = -x1_dot + (ec - x1) / Ts1_;
        f[X2]   = -x2_dot + Math::antiwindup(x2, (ve - x2) / Ts3_, Ksvs_ * Vmin_, Ksvs_ * Vmax_);
        f[X3]   = -x3_dot + Math::antiwindup(x3, (v1 - x3) / Ts5_, Ksvs_ * Vemin_, Ksvs_ * Vemax_);
        f[BSVS] = -bsvs_dot + Math::antiwindup(bsvs, (bo - bsvs) / Ts6_, Bmin_, Bmax_);
        f[BR]   = -br + Math::clamp(Math::leadlag(v1, x3, Ts4_, Ts5_), Ksvs_ * Vemin_, Ksvs_ * Vemax_);
        f[IR]   = -this->toComponentBase(ir) + vi * (bsvs + Bias_);
        f[II]   = -this->toComponentBase(ii) - vr * (bsvs + Bias_);
        f[QBR]  = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Csvgn6<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Csvgn6InternalVariables::IR);
        const auto II = static_cast<size_t>(Csvgn6InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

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
      typename Csvgn6<scalar_type, index_type>::RealT Csvgn6<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Csvgn6<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Csvgn6");
        const Model::ParameterReader    reader(data, "Csvgn6");

        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Ts1_    = reader.readNonNegative(Params::Ts1).value_or(Ts1_);
        Vemax_  = reader.readReal(Params::Vemax).value_or(Vemax_);
        Ts2_    = reader.readNonNegative(Params::Ts2).value_or(Ts2_);
        Ts3_    = reader.readNonNegative(Params::Ts3).value_or(Ts3_);
        Ts4_    = reader.readNonNegative(Params::Ts4).value_or(Ts4_);
        Ts5_    = reader.readNonNegative(Params::Ts5).value_or(Ts5_);
        Ksvs_   = reader.readReal(Params::Ksvs).value_or(Ksvs_);
        Ksd_    = reader.readReal(Params::Ksd).value_or(Ksd_);
        Bmax_   = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bpmax_  = reader.readReal(Params::Bpmax).value_or(Bpmax_);
        Bpmin_  = reader.readReal(Params::Bpmin).value_or(Bpmin_);
        Bmin_   = reader.readReal(Params::Bmin).value_or(Bmin_);
        Ts6_    = reader.readNonNegative(Params::Ts6).value_or(Ts6_);
        DV_     = reader.readNonNegative(Params::DV).value_or(DV_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Bias_   = reader.readReal(Params::Bias).value_or(Bias_);
        Bshunt_ = reader.readReal(Params::Bshunt).value_or(Bshunt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Csvgn6<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn6InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn6InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(Csvgn6InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Csvgn6InternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn6InternalVariables::QBR)]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn6InternalVariables::BSVS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Csvgn6<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Csvgn6: Ts1, Ts3, Ts5, and Ts6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Csvgn6<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ts1_ < TIME_CONSTANT_MINIMUM || Ts3_ < TIME_CONSTANT_MINIMUM || Ts5_ < TIME_CONSTANT_MINIMUM || Ts6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ts1_ = std::max(Ts1_, TIME_CONSTANT_MINIMUM);
        Ts3_ = std::max(Ts3_, TIME_CONSTANT_MINIMUM);
        Ts5_ = std::max(Ts5_, TIME_CONSTANT_MINIMUM);
        Ts6_ = std::max(Ts6_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dvhi_ = DV_;
        dvlo_ = -DV_;
        if (DV_ == ZERO<RealT>)
        {
          dvhi_ = Bpmax_ / Ksvs_;
          dvlo_ = Bpmin_ / Ksvs_;
        }
        Ptol_ = static_cast<RealT>(1.0e-6);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn6<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn6<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn6<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn6<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
