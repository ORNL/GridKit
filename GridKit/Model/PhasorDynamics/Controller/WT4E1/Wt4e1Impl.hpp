/**
 * @file Wt4e1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT4E1 electrical control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E1/Wt4e1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E1/Wt4e1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT4E1 electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt4e1<scalar_type, index_type>::Wt4e1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt4e1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt4e1<scalar_type, index_type>::~Wt4e1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::allocate()
      {
        const auto IQCMD = static_cast<size_t>(Wt4e1InternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(Wt4e1InternalVariables::IPCMD);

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

        const auto signal_size = Utilities::enum_size<Wt4e1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt4e1SignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &(this->getVariableIndex(static_cast<IdxT>(IQCMD))));
        }
        if (auto port = ports_.out.template get<Wt4e1SignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT4E1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt4e1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt4e1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kvi_ > ZERO<RealT>, "Kvi must be positive");
        checks.check(Kpp_ + Kip_ > ZERO<RealT>, "Kpp and Kip must not both be zero");
        checks.check(Qmin_ < Qmax_ && Qmax_ > ZERO<RealT>, "Qmax must be positive and exceed Qmin");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(dPmin_ < dPmax_, "dPmin must be less than dPmax");
        checks.check(Iplim_ > ZERO<RealT>, "Ipmax and Iphl must be positive");
        checks.check(ImaxTD_ > ZERO<RealT> && Iqhl_ > ZERO<RealT>, "ImaxTD and Iqhl must be positive");
        checks.check(ports_.out.template get<Wt4e1SignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<Wt4e1SignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<Wt4e1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<Wt4e1SignalInputs::qelec>().connected(), "qelec input signal must be assigned");

        auto check_attached_signal = [&]<Wt4e1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt4e1SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Wt4e1SignalInputs::qelec>("qelec");
        check_attached_signal.template operator()<Wt4e1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Wt4e1SignalInputs::qref>("qref");
        check_attached_signal.template operator()<Wt4e1SignalInputs::pfaref>("pfaref");
        check_attached_signal.template operator()<Wt4e1SignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::initialize()
      {
        const auto VQ    = static_cast<size_t>(Wt4e1InternalVariables::VQ);
        const auto IQ    = static_cast<size_t>(Wt4e1InternalVariables::IQ);
        const auto XPV   = static_cast<size_t>(Wt4e1InternalVariables::XPV);
        const auto VM    = static_cast<size_t>(Wt4e1InternalVariables::VM);
        const auto XIV   = static_cast<size_t>(Wt4e1InternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(Wt4e1InternalVariables::QORD);
        const auto PM    = static_cast<size_t>(Wt4e1InternalVariables::PM);
        const auto PF    = static_cast<size_t>(Wt4e1InternalVariables::PF);
        const auto XDP   = static_cast<size_t>(Wt4e1InternalVariables::XDP);
        const auto XF    = static_cast<size_t>(Wt4e1InternalVariables::XF);
        const auto QCMD  = static_cast<size_t>(Wt4e1InternalVariables::QCMD);
        const auto DP    = static_cast<size_t>(Wt4e1InternalVariables::DP);
        const auto ICIRC = static_cast<size_t>(Wt4e1InternalVariables::ICIRC);
        const auto IQMAX = static_cast<size_t>(Wt4e1InternalVariables::IQMAX);
        const auto IPMAX = static_cast<size_t>(Wt4e1InternalVariables::IPMAX);
        const auto IQCMD = static_cast<size_t>(Wt4e1InternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(Wt4e1InternalVariables::IPCMD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt4e1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT iqcmd = static_cast<RealT>(y[IQCMD]);
        const RealT ipcmd = static_cast<RealT>(y[IPCMD]);
        const RealT ec    = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Wt4e1SignalInputs::qelec>())
        {
          qelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT qelec = this->toComponentBase(static_cast<RealT>(qelec_set_));

        ret = std::isfinite(iqcmd) && std::isfinite(ipcmd) && std::isfinite(ec) && std::isfinite(pelec) && std::isfinite(qelec);
        if (!ret)
        {
          Log::error() << "Wt4e1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt4e1: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vm   = ec;
        const RealT xpv  = ZERO<RealT>;
        const RealT pm   = pelec;
        const RealT pf   = pelec;
        const RealT qcmd = qelec;

        ret = qcmd > Qmin_ && qcmd < Qmax_;
        if (!ret)
        {
          Log::error() << "Wt4e1: initial reactive power is outside the limits\n";
          return 1;
        }

        const RealT qsel = inverseClamp(qcmd, Qmin_, Qmax_);

        ret = plant_on_ == ZERO<RealT> || (qsel > Qmin_ && qsel < Qmax_);
        if (!ret)
        {
          Log::error() << "Wt4e1: initial plant reactive-power order is outside the limits\n";
          return 1;
        }

        ret = pf_on_ == ZERO<RealT> || pm > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt4e1: power-factor control needs positive initial active power\n";
          return 1;
        }

        RealT integral = qcmd;
        if (plant_on_ > ZERO<RealT>)
        {
          integral = inverseClamp(qsel, Qmin_, Qmax_);
        }
        RealT angle = ZERO<RealT>;
        if (pm > ZERO<RealT>)
        {
          angle = std::atan(qsel / pm);
        }
        const RealT xiv   = integral;
        const RealT qord  = Math::clamp(xiv, Qmin_, Qmax_);
        const RealT iq    = this->toComponentBase(iqcmd);
        const RealT ip    = this->toComponentBase(ipcmd);
        const RealT iqv   = Iqv0_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Iqv0_);
        const RealT ih    = pq_on_ * ip + (ONE<RealT> - pq_on_) * iq;
        const RealT icirc = static_cast<RealT>(sqrtramp(static_cast<ScalarT>((ImaxTD_ - ih) * (ImaxTD_ + ih))));
        const RealT iqmax = Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        const RealT ipmax = Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iplim_);

        ret = std::abs(iq) < iqmax && ip < ipmax;
        if (!ret)
        {
          Log::error() << "Wt4e1: initial current commands exceed the converter current limit\n";
          return 1;
        }

        const RealT vql = ec + inverseMin(inverseMax(ZERO<RealT>, (-iqmax - iq) / TIME_CONSTANT_MINIMUM, ONE<RealT>), (iqmax - iq) / TIME_CONSTANT_MINIMUM, ONE<RealT>) / Kvi_;

        ret = vql > Vmin_ && vql < Vmax_;
        if (!ret)
        {
          Log::error() << "Wt4e1: initial terminal voltage reference is outside Vmin and Vmax\n";
          return 1;
        }

        const RealT vq   = inverseClamp(vql, Vmin_, Vmax_);
        const RealT pord = Math::max(ec, Vdiv_) * inverseMin(ip, ipmax, ONE<RealT>);
        const RealT dp   = pf - pord;

        ret = dp > dPmin_ && dp < dPmax_;
        if (!ret)
        {
          Log::error() << "Wt4e1: initial active-power regulator output is outside dPmin and dPmax\n";
          return 1;
        }

        const RealT xdp = inverseClamp(dp, dPmin_, dPmax_);
        const RealT xf  = dp;

        y[VQ]    = vq;
        y[IQ]    = iq;
        y[XPV]   = xpv;
        y[VM]    = vm;
        y[XIV]   = xiv;
        y[QORD]  = qord;
        y[PM]    = pm;
        y[PF]    = pf;
        y[XDP]   = xdp;
        y[XF]    = xf;
        y[QCMD]  = qcmd;
        y[DP]    = dp;
        y[ICIRC] = icirc;
        y[IQMAX] = iqmax;
        y[IPMAX] = ipmax;

        vref_set_ = vm;
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(qsel);
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        pfaref_set_ = angle;
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pfaref>())
        {
          port.writeValue(pfaref_set_);
        }
        pref_set_ = this->toSystemBase(pf);
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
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
      int Wt4e1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VQ   = static_cast<size_t>(Wt4e1InternalVariables::VQ);
        const auto IQ   = static_cast<size_t>(Wt4e1InternalVariables::IQ);
        const auto XPV  = static_cast<size_t>(Wt4e1InternalVariables::XPV);
        const auto VM   = static_cast<size_t>(Wt4e1InternalVariables::VM);
        const auto XIV  = static_cast<size_t>(Wt4e1InternalVariables::XIV);
        const auto QORD = static_cast<size_t>(Wt4e1InternalVariables::QORD);
        const auto PM   = static_cast<size_t>(Wt4e1InternalVariables::PM);
        const auto PF   = static_cast<size_t>(Wt4e1InternalVariables::PF);
        const auto XDP  = static_cast<size_t>(Wt4e1InternalVariables::XDP);
        const auto XF   = static_cast<size_t>(Wt4e1InternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[IQ]   = true;
        tag_[XPV]  = true;
        tag_[VM]   = true;
        tag_[XIV]  = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        tag_[PF]   = true;
        tag_[XDP]  = true;
        tag_[XF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC  = static_cast<size_t>(Wt4e1ExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(Wt4e1ExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(Wt4e1ExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Wt4e1ExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Wt4e1ExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(Wt4e1ExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::qelec>())
        {
          ws_indices_[QELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pfaref>())
        {
          ws_indices_[PFAREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt4e1<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC  = static_cast<size_t>(Wt4e1ExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(Wt4e1ExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(Wt4e1ExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Wt4e1ExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Wt4e1ExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(Wt4e1ExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[PELEC]  = pelec_set_;
        ws[QELEC]  = qelec_set_;
        ws[VREF]   = vref_set_;
        ws[QREF]   = qref_set_;
        ws[PFAREF] = pfaref_set_;
        ws[PREF]   = pref_set_;

        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::qelec>())
        {
          ws[QELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pfaref>())
        {
          ws[PFAREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt4e1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Wt4e1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt4e1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VQ    = static_cast<size_t>(Wt4e1InternalVariables::VQ);
        const auto IQ    = static_cast<size_t>(Wt4e1InternalVariables::IQ);
        const auto XPV   = static_cast<size_t>(Wt4e1InternalVariables::XPV);
        const auto VM    = static_cast<size_t>(Wt4e1InternalVariables::VM);
        const auto XIV   = static_cast<size_t>(Wt4e1InternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(Wt4e1InternalVariables::QORD);
        const auto PM    = static_cast<size_t>(Wt4e1InternalVariables::PM);
        const auto PF    = static_cast<size_t>(Wt4e1InternalVariables::PF);
        const auto XDP   = static_cast<size_t>(Wt4e1InternalVariables::XDP);
        const auto XF    = static_cast<size_t>(Wt4e1InternalVariables::XF);
        const auto QCMD  = static_cast<size_t>(Wt4e1InternalVariables::QCMD);
        const auto DP    = static_cast<size_t>(Wt4e1InternalVariables::DP);
        const auto ICIRC = static_cast<size_t>(Wt4e1InternalVariables::ICIRC);
        const auto IQMAX = static_cast<size_t>(Wt4e1InternalVariables::IQMAX);
        const auto IPMAX = static_cast<size_t>(Wt4e1InternalVariables::IPMAX);
        const auto IQCMD = static_cast<size_t>(Wt4e1InternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(Wt4e1InternalVariables::IPCMD);

        const auto PELEC  = static_cast<size_t>(Wt4e1ExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(Wt4e1ExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(Wt4e1ExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Wt4e1ExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Wt4e1ExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(Wt4e1ExternalVariables::PREF);

        const ScalarT vq    = y[VQ];
        const ScalarT iq    = y[IQ];
        const ScalarT xpv   = y[XPV];
        const ScalarT vm    = y[VM];
        const ScalarT xiv   = y[XIV];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT pf    = y[PF];
        const ScalarT xdp   = y[XDP];
        const ScalarT xf    = y[XF];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT dp    = y[DP];
        const ScalarT icirc = y[ICIRC];
        const ScalarT iqmax = y[IQMAX];
        const ScalarT ipmax = y[IPMAX];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ipcmd = y[IPCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT xpv_dot  = yp[XPV];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xiv_dot  = yp[XIV];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT pf_dot   = yp[PF];
        const ScalarT xdp_dot  = yp[XDP];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT qelec  = this->toComponentBase(ws[QELEC]);
        const ScalarT vref   = ws[VREF];
        const ScalarT qref   = this->toComponentBase(ws[QREF]);
        const ScalarT pfaref = ws[PFAREF];
        const ScalarT pref   = this->toComponentBase(ws[PREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vql = Math::clamp(vq, Vmin_, Vmax_);
        const ScalarT ev  = vref - vm;
        const ScalarT ep  = pf - pref - Kf_ / Tf_ * (dp - xf);
        const ScalarT udp = Kpp_ * ep + xdp;
        const ScalarT ih  = pq_on_ * this->toComponentBase(ipcmd) + (ONE<RealT> - pq_on_) * iq;
        const ScalarT iqv = Iqv0_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Iqv0_);

        f[VQ]    = -vq_dot + Kqi_ * Math::antiwindup(vq, qcmd - qelec, Vmin_, Vmax_);
        f[IQ]    = -iq_dot + Math::max(Math::min(Kvi_ * (vql - ec), (iqmax - iq) / TIME_CONSTANT_MINIMUM), (-iqmax - iq) / TIME_CONSTANT_MINIMUM);
        f[XPV]   = -xpv_dot + (Kpv_ * ev - xpv) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XIV]   = -xiv_dot + plant_on_ * Kiv_ * ev;
        f[QORD]  = -qord_dot + (Math::clamp(xpv + xiv, Qmin_, Qmax_) - qord) / Tfv_;
        f[PM]    = -pm_dot + (pelec - pm) / Tp_;
        f[PF]    = -pf_dot + (pelec - pf) / Tpwr_;
        f[XDP]   = -xdp_dot + Kip_ * Math::antiwindup(udp, ep, dPmin_, dPmax_);
        f[XF]    = -xf_dot + (dp - xf) / Tf_;
        f[QCMD]  = -qcmd + Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pm * std::tan(pfaref), Qmin_, Qmax_);
        f[DP]    = -dp + Math::clamp(udp, dPmin_, dPmax_);
        f[ICIRC] = -icirc + sqrtramp((ImaxTD_ - ih) * (ImaxTD_ + ih));
        f[IQMAX] = -iqmax + Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        f[IPMAX] = -ipmax + Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iplim_);
        f[IQCMD] = -this->toComponentBase(iqcmd) + iq;
        f[IPCMD] = -this->toComponentBase(ipcmd) + Math::min((pref - dp) / Math::max(ec, Vdiv_), ipmax);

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
      typename Wt4e1<scalar_type, index_type>::RealT Wt4e1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Wt4e1<scalar_type, index_type>::RealT Wt4e1<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Wt4e1<scalar_type, index_type>::RealT Wt4e1<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Wt4e1<scalar_type, index_type>::RealT Wt4e1<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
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
      __attribute__((always_inline)) inline scalar_type Wt4e1<scalar_type, index_type>::sqrtramp(ScalarT x)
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
      void Wt4e1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wt4e1");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        pfaflg_ = reader.readBool(Params::pfaflg).value_or(pfaflg_);
        varflg_ = reader.readBool(Params::varflg).value_or(varflg_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Tfv_    = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Kpv_    = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        Kpp_    = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_    = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kf_     = reader.readNonNegative(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Ipmax_  = reader.readReal(Params::Ipmax).value_or(Ipmax_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        dPmax_  = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_  = reader.readReal(Params::dPmin).value_or(dPmin_);
        Tpwr_   = reader.readNonNegative(Params::Tpwr).value_or(Tpwr_);
        Kqi_    = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        ImaxTD_ = reader.readReal(Params::ImaxTD).value_or(ImaxTD_);
        Iphl_   = reader.readReal(Params::Iphl).value_or(Iphl_);
        Iqhl_   = reader.readReal(Params::Iqhl).value_or(Iqhl_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt4e1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4e1InternalVariables::IQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4e1InternalVariables::IPCMD)]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4e1InternalVariables::QCMD)]; });
        monitor_->set(Variable::vqref, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4e1InternalVariables::VQ)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt4e1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt4e1: Tfv, Tf, Tr, Tpwr, Tv, and Tp below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt4e1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfv_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM || Tpwr_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfv_  = std::max(Tfv_, TIME_CONSTANT_MINIMUM);
        Tf_   = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tr_   = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tpwr_ = std::max(Tpwr_, TIME_CONSTANT_MINIMUM);
        Tv_   = std::max(Tv_, TIME_CONSTANT_MINIMUM);
        Tp_   = std::max(Tp_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (varflg_)
        {
          plant_on_ = ONE<RealT>;
        }
        if (!varflg_ && pfaflg_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (!varflg_ && !pfaflg_)
        {
          qset_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        Iplim_ = std::min(Ipmax_, Iphl_);
        Iqv0_  = static_cast<RealT>(1.6);
        Vdiv_  = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt4e1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt4e1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
