/**
 * @file Wt3g1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3G1 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G1/Wt3g1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G1/Wt3g1Data.hpp>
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
       * @brief Construct a WT3G1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3g1<scalar_type, index_type>::Wt3g1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt3g1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt3g1<scalar_type, index_type>::~Wt3g1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt3g1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g1<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Wt3g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt3g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt3g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt3g1InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Wt3g1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt3g1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Wt3g1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Wt3g1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Wt3g1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT3G1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3g1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3g1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Lpp_ > ZERO<RealT>, "Lpp must be positive");
        checks.check(Pllmax_ > ZERO<RealT>, "Pllmax must be positive");

        auto check_attached_signal = [&]<Wt3g1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt3g1SignalInputs::eqcmd>("eqcmd");
        check_attached_signal.template operator()<Wt3g1SignalInputs::ipcmd>("ipcmd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt3g1<scalar_type, index_type>::initialize()
      {
        const auto EQ    = static_cast<size_t>(Wt3g1InternalVariables::EQ);
        const auto IP    = static_cast<size_t>(Wt3g1InternalVariables::IP);
        const auto XPLL  = static_cast<size_t>(Wt3g1InternalVariables::XPLL);
        const auto DELTA = static_cast<size_t>(Wt3g1InternalVariables::DELTA);
        const auto IR    = static_cast<size_t>(Wt3g1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Wt3g1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Wt3g1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Wt3g1InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt3g1: cannot initialize with invalid configuration\n";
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
          Log::error() << "Wt3g1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt3g1: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT pbr   = vr * ir + vi * ii;
        const RealT qbr   = vi * ir - vr * ii;
        const RealT delta = std::atan2(vi, vr);
        const RealT xpll  = ZERO<RealT>;
        const RealT ip    = this->toComponentBase(pbr / ec);
        const RealT eq    = ec + Lpp_ * this->toComponentBase(qbr / ec);

        y[EQ]    = eq;
        y[IP]    = ip;
        y[XPLL]  = xpll;
        y[DELTA] = delta;
        y[IR]    = ir;
        y[II]    = ii;
        y[PBR]   = pbr;
        y[QBR]   = qbr;

        eqcmd_set_ = eq;
        if (auto port = ports_.in.template get<Wt3g1SignalInputs::eqcmd>())
        {
          port.writeValue(eqcmd_set_);
        }
        ipcmd_set_ = this->toSystemBase(ip);
        if (auto port = ports_.in.template get<Wt3g1SignalInputs::ipcmd>())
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
      int Wt3g1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EQ    = static_cast<size_t>(Wt3g1InternalVariables::EQ);
        const auto IP    = static_cast<size_t>(Wt3g1InternalVariables::IP);
        const auto XPLL  = static_cast<size_t>(Wt3g1InternalVariables::XPLL);
        const auto DELTA = static_cast<size_t>(Wt3g1InternalVariables::DELTA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EQ]    = true;
        tag_[IP]    = true;
        tag_[XPLL]  = true;
        tag_[DELTA] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt3g1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt3g1<scalar_type, index_type>::setSignalIndices()
      {
        const auto EQCMD = static_cast<size_t>(Wt3g1ExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3g1ExternalVariables::IPCMD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt3g1SignalInputs::eqcmd>())
        {
          ws_indices_[EQCMD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3g1SignalInputs::ipcmd>())
        {
          ws_indices_[IPCMD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g1<scalar_type, index_type>::evaluateResidual()
      {
        const auto EQCMD = static_cast<size_t>(Wt3g1ExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3g1ExternalVariables::IPCMD);

        auto* ws = ws_.getData();

        ws[EQCMD] = eqcmd_set_;
        ws[IPCMD] = ipcmd_set_;

        if (auto port = ports_.in.template get<Wt3g1SignalInputs::eqcmd>())
        {
          ws[EQCMD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3g1SignalInputs::ipcmd>())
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
      const Model::VariableMonitorBase* Wt3g1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt3g1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EQ    = static_cast<size_t>(Wt3g1InternalVariables::EQ);
        const auto IP    = static_cast<size_t>(Wt3g1InternalVariables::IP);
        const auto XPLL  = static_cast<size_t>(Wt3g1InternalVariables::XPLL);
        const auto DELTA = static_cast<size_t>(Wt3g1InternalVariables::DELTA);
        const auto IR    = static_cast<size_t>(Wt3g1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Wt3g1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Wt3g1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Wt3g1InternalVariables::QBR);

        const auto EQCMD = static_cast<size_t>(Wt3g1ExternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(Wt3g1ExternalVariables::IPCMD);

        const ScalarT eq    = y[EQ];
        const ScalarT ip    = y[IP];
        const ScalarT xpll  = y[XPLL];
        const ScalarT delta = y[DELTA];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT eq_dot    = yp[EQ];
        const ScalarT ip_dot    = yp[IP];
        const ScalarT xpll_dot  = yp[XPLL];
        const ScalarT delta_dot = yp[DELTA];

        const ScalarT eqcmd = ws[EQCMD];
        const ScalarT ipcmd = this->toComponentBase(ws[IPCMD]);

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT wbase = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT cosd  = std::cos(delta);
        const ScalarT sind  = std::sin(delta);
        const ScalarT vy    = vi * cosd - vr * sind;
        const ScalarT epll  = Kpll_ / wbase * vy;
        const ScalarT iy    = -eq / Lpp_;

        f[EQ]    = -eq_dot + (eqcmd - eq) / Tcmd_;
        f[IP]    = -ip_dot + (ipcmd - ip) / Tcmd_;
        f[XPLL]  = -xpll_dot + Math::antiwindup(xpll, Kipll_ * epll, -Pllmax_, Pllmax_);
        f[DELTA] = -delta_dot + wbase * Math::clamp(epll + xpll, -Pllmax_, Pllmax_);
        f[IR]    = -this->toComponentBase(ir) + ip * cosd - iy * sind - vi / Lpp_;
        f[II]    = -this->toComponentBase(ii) + ip * sind + iy * cosd + vr / Lpp_;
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
      __attribute__((always_inline)) inline int Wt3g1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Wt3g1InternalVariables::IR);
        const auto II = static_cast<size_t>(Wt3g1InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt3g1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3g1");
        const Model::ParameterReader    reader(data, "Wt3g1");

        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Lpp_    = reader.readReal(Params::Lpp).value_or(Lpp_);
        Kpll_   = reader.readNonNegative(Params::Kpll).value_or(Kpll_);
        Kipll_  = reader.readNonNegative(Params::Kipll).value_or(Kipll_);
        Pllmax_ = reader.readReal(Params::Pllmax).value_or(Pllmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3g1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g1InternalVariables::QBR)]; });
        monitor_->set(Variable::eq, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g1InternalVariables::EQ)]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3g1InternalVariables::DELTA)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3g1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        Tcmd_ = static_cast<RealT>(0.02);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3g1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
