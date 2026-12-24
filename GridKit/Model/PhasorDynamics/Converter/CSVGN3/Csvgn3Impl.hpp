/**
 * @file Csvgn3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CSVGN3 converter model.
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
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN3/Csvgn3.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSVGN3/Csvgn3Data.hpp>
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
       * @brief Construct a CSVGN3 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Csvgn3<scalar_type, index_type>::Csvgn3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Csvgn3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Csvgn3<scalar_type, index_type>::~Csvgn3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Csvgn3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Csvgn3<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Csvgn3InternalVariables::IR);
        const auto II  = static_cast<size_t>(Csvgn3InternalVariables::II);
        const auto QBR = static_cast<size_t>(Csvgn3InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Csvgn3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Csvgn3SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Csvgn3SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Csvgn3SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CSVGN3 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Csvgn3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Csvgn3");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Rmin_ < mva_, "Rmin must be less than mva");
        checks.check(Vov_ > ZERO<RealT>, "Vov must be positive");

        auto check_attached_signal = [&]<Csvgn3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Csvgn3SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Csvgn3SignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Csvgn3<scalar_type, index_type>::initialize()
      {
        const auto X1   = static_cast<size_t>(Csvgn3InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Csvgn3InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Csvgn3InternalVariables::X3);
        const auto B    = static_cast<size_t>(Csvgn3InternalVariables::B);
        const auto VERR = static_cast<size_t>(Csvgn3InternalVariables::VERR);
        const auto IR   = static_cast<size_t>(Csvgn3InternalVariables::IR);
        const auto II   = static_cast<size_t>(Csvgn3InternalVariables::II);
        const auto QBR  = static_cast<size_t>(Csvgn3InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Csvgn3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<Csvgn3SignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Csvgn3: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Csvgn3: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = std::abs(this->toComponentBase(vr * ir + vi * ii)) <= Ptol_;
        if (!ret)
        {
          Log::error() << "Csvgn3: initial active power must be zero\n";
          return 1;
        }

        const RealT qbr = vi * ir - vr * ii;
        const RealT b   = this->toComponentBase(qbr) / (ec * ec);
        const RealT xr  = Bc_ - b;

        ret = xr > rmin_ && xr < ONE<RealT> && xr > Vmin_ && xr < Vmax_;
        if (!ret)
        {
          Log::error() << "Csvgn3: initial reactor susceptance is outside the limits\n";
          return 1;
        }

        // Reactor susceptance with override for a given voltage error
        const auto mismatch = [this, xr](RealT ev)
        {
          const RealT output = Math::clamp(K_ * ev, Vmin_, Vmax_);
          return output + Math::above(ev, Vov_) * (ONE<RealT> - output) + Math::below(ev, -Vov_) * (rmin_ - output) - xr;
        };
        ret = mismatch(-Vov_) < ZERO<RealT> && mismatch(Vov_) > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Csvgn3: initial voltage error is outside the override voltage\n";
          return 1;
        }
        const RealT verr = bisect(-Vov_, Vov_, mismatch);
        const RealT x1   = K_ * verr;
        const RealT x2   = x1;
        const RealT x3   = Math::clamp(x2, Vmin_, Vmax_);

        y[X1]   = x1;
        y[X2]   = x2;
        y[X3]   = x3;
        y[B]    = b;
        y[VERR] = verr;
        y[IR]   = ir;
        y[II]   = ii;
        y[QBR]  = qbr;

        vref_set_ = ec - vs - verr;
        if (auto port = ports_.in.template get<Csvgn3SignalInputs::vref>())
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
      int Csvgn3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(Csvgn3InternalVariables::X1);
        const auto X2 = static_cast<size_t>(Csvgn3InternalVariables::X2);
        const auto X3 = static_cast<size_t>(Csvgn3InternalVariables::X3);
        const auto B  = static_cast<size_t>(Csvgn3InternalVariables::B);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[B]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Csvgn3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Csvgn3<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Csvgn3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Csvgn3ExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Csvgn3SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Csvgn3SignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Csvgn3<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Csvgn3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Csvgn3ExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<Csvgn3SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Csvgn3SignalInputs::vs>())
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
      const Model::VariableMonitorBase* Csvgn3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Csvgn3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1   = static_cast<size_t>(Csvgn3InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Csvgn3InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Csvgn3InternalVariables::X3);
        const auto B    = static_cast<size_t>(Csvgn3InternalVariables::B);
        const auto VERR = static_cast<size_t>(Csvgn3InternalVariables::VERR);
        const auto IR   = static_cast<size_t>(Csvgn3InternalVariables::IR);
        const auto II   = static_cast<size_t>(Csvgn3InternalVariables::II);
        const auto QBR  = static_cast<size_t>(Csvgn3InternalVariables::QBR);

        const auto VREF = static_cast<size_t>(Csvgn3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Csvgn3ExternalVariables::VS);

        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT b    = y[B];
        const ScalarT verr = y[VERR];
        const ScalarT ir   = y[IR];
        const ScalarT ii   = y[II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT b_dot  = yp[B];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT y1    = Math::leadlag(K_ * verr, x1, T1_, T3_);
        const ScalarT y2    = Math::clamp(Math::leadlag(y1, x2, T2_, T4_), Vmin_, Vmax_);
        const ScalarT shigh = Math::above(verr, Vov_);
        const ScalarT slow  = Math::below(verr, -Vov_);
        const ScalarT xr    = x3 + shigh * (ONE<RealT> - x3) + slow * (rmin_ - x3);

        f[X1]   = -x1_dot + (K_ * verr - x1) / T3_;
        f[X2]   = -x2_dot + (y1 - x2) / T4_;
        f[X3]   = -x3_dot + Math::antiwindup(x3, (y2 - x3) / T5_, rmin_, ONE<RealT>);
        f[B]    = -b_dot + (Bc_ - xr - b) / TIME_CONSTANT_MINIMUM;
        f[VERR] = -verr + ec - vref - vs;
        f[IR]   = -this->toComponentBase(ir) + vi * b;
        f[II]   = -this->toComponentBase(ii) - vr * b;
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
      __attribute__((always_inline)) inline int Csvgn3<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Csvgn3InternalVariables::IR);
        const auto II = static_cast<size_t>(Csvgn3InternalVariables::II);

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
      typename Csvgn3<scalar_type, index_type>::RealT Csvgn3<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      void Csvgn3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Csvgn3");
        const Model::ParameterReader    reader(data, "Csvgn3");

        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_   = reader.readReal(Params::mva).value_or(mva_);
        K_     = reader.readReal(Params::K).value_or(K_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        Rmin_  = reader.readReal(Params::Rmin).value_or(Rmin_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        CBase_ = reader.readNonNegative(Params::CBase).value_or(CBase_);
        Vov_   = reader.readReal(Params::Vov).value_or(Vov_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Csvgn3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn3InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn3InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(Csvgn3InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Csvgn3InternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn3InternalVariables::QBR)]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[static_cast<size_t>(Csvgn3InternalVariables::B)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Csvgn3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Csvgn3: T3, T4, and T5 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Csvgn3<scalar_type, index_type>::setDerivedParameters()
      {
        if (T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        Bc_   = CBase_ / mva_;
        rmin_ = Rmin_ / mva_;
        Ptol_ = static_cast<RealT>(1.0e-6);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn3<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn3<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn3<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Csvgn3<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
