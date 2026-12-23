/**
 * @file Wt3e1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3E1 electrical-control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1Data.hpp>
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
       * @brief Construct a WT3E1 electrical-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3e1<scalar_type, index_type>::Wt3e1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt3e1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt3e1<scalar_type, index_type>::~Wt3e1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::allocate()
      {
        const auto WREF  = static_cast<size_t>(Wt3e1InternalVariables::WREF);
        const auto EQCMD = static_cast<size_t>(Wt3e1InternalVariables::EQCMD);
        const auto PORD  = static_cast<size_t>(Wt3e1InternalVariables::PORD);
        const auto IPCMD = static_cast<size_t>(Wt3e1InternalVariables::IPCMD);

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

        const auto signal_size = Utilities::enum_size<Wt3e1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::eqcmd>())
        {
          port.link(&y[EQCMD], &(this->getVariableIndex(static_cast<IdxT>(EQCMD))));
        }
        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }
        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::pord>())
        {
          port.link(&y[PORD], &(this->getVariableIndex(static_cast<IdxT>(PORD))));
        }
        if (auto port = ports_.out.template get<Wt3e1SignalOutputs::wref>())
        {
          port.link(&y[WREF], &(this->getVariableIndex(static_cast<IdxT>(WREF))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT3E1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3e1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3e1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(varflg_ == 0 || varflg_ == 1 || varflg_ == static_cast<IdxT>(-1), "varflg must be -1, 0 or 1");
        checks.check(vltflg_ == 0 || vltflg_ == 1 || vltflg_ == 2, "vltflg must be 0, 1 or 2");
        checks.check(vltflg_ == 0 || Kqv_ > ZERO<RealT>, "Kqv must be positive with terminal voltage control");
        checks.check(Kpp_ + Kip_ > ZERO<RealT>, "Kpp and Kip must not both be zero");
        checks.check(Pmin_ < P20_ && Pmin_ < Pmax_, "Pmin must be less than 0.2 and Pmax");
        checks.check(PWP_ > P60_, "PWP must exceed 0.6");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(XIqmin_ < XIqmax_, "XIqmin must be less than XIqmax");
        checks.check(Ipmax_ > ZERO<RealT>, "Ipmax must be positive");
        checks.check(RPMin_ < ZERO<RealT> && RPMax_ > ZERO<RealT>, "RPMin must be negative and RPMax positive");
        checks.check(Fn_ > ZERO<RealT>, "Fn must be positive");
        checks.check(ports_.out.template get<Wt3e1SignalOutputs::eqcmd>().connected(), "eqcmd output signal must be assigned");
        checks.check(ports_.out.template get<Wt3e1SignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<Wt3e1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<Wt3e1SignalInputs::qelec>().connected(), "qelec input signal must be assigned");

        auto check_attached_signal = [&]<Wt3e1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt3e1SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Wt3e1SignalInputs::qelec>("qelec");
        check_attached_signal.template operator()<Wt3e1SignalInputs::speedg>("speedg");
        check_attached_signal.template operator()<Wt3e1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Wt3e1SignalInputs::qref>("qref");
        check_attached_signal.template operator()<Wt3e1SignalInputs::pfaref>("pfaref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::initialize()
      {
        const auto VQ    = static_cast<size_t>(Wt3e1InternalVariables::VQ);
        const auto EQ    = static_cast<size_t>(Wt3e1InternalVariables::EQ);
        const auto XPV   = static_cast<size_t>(Wt3e1InternalVariables::XPV);
        const auto VM    = static_cast<size_t>(Wt3e1InternalVariables::VM);
        const auto XIV   = static_cast<size_t>(Wt3e1InternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(Wt3e1InternalVariables::QORD);
        const auto PM    = static_cast<size_t>(Wt3e1InternalVariables::PM);
        const auto WREF  = static_cast<size_t>(Wt3e1InternalVariables::WREF);
        const auto XT    = static_cast<size_t>(Wt3e1InternalVariables::XT);
        const auto PO    = static_cast<size_t>(Wt3e1InternalVariables::PO);
        const auto QCMD  = static_cast<size_t>(Wt3e1InternalVariables::QCMD);
        const auto EQCMD = static_cast<size_t>(Wt3e1InternalVariables::EQCMD);
        const auto PORD  = static_cast<size_t>(Wt3e1InternalVariables::PORD);
        const auto IPCMD = static_cast<size_t>(Wt3e1InternalVariables::IPCMD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt3e1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT eqcmd = static_cast<RealT>(y[EQCMD]);
        const RealT ipcmd = static_cast<RealT>(y[IPCMD]);
        const RealT ec    = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Wt3e1SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Wt3e1SignalInputs::qelec>())
        {
          qelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT qelec = this->toComponentBase(static_cast<RealT>(qelec_set_));

        ret = std::isfinite(eqcmd) && std::isfinite(ipcmd) && std::isfinite(ec) && std::isfinite(pelec) && std::isfinite(qelec);
        if (!ret)
        {
          Log::error() << "Wt3e1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt3e1: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vm   = ec;
        const RealT xpv  = ZERO<RealT>;
        const RealT pm   = pelec;
        const RealT qcmd = qelec;

        ret = qcmd > Qmin_ && qcmd < Qmax_;
        if (!ret)
        {
          Log::error() << "Wt3e1: initial reactive power is outside the limits\n";
          return 1;
        }

        const RealT qsel = inverseClamp(qcmd, Qmin_, Qmax_);

        ret = plant_on_ == ZERO<RealT> || (qsel > Qmin_ && qsel < Qmax_);
        if (!ret)
        {
          Log::error() << "Wt3e1: initial plant reactive power order is outside the limits\n";
          return 1;
        }

        ret = pf_on_ == ZERO<RealT> || pm > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt3e1: power factor control needs positive initial active power\n";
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
        const RealT xiv  = integral;
        const RealT qord = Math::clamp(xiv, Qmin_, Qmax_);
        const RealT eq   = eqcmd;
        const RealT eqlo = offset_on_ * ec + XIqmin_;
        const RealT eqhi = offset_on_ * ec + XIqmax_;

        ret = volt_on_ == ZERO<RealT> || (eq > eqlo && eq < eqhi);
        if (!ret)
        {
          Log::error() << "Wt3e1: initial internal voltage command is outside the limits\n";
          return 1;
        }

        RealT target = eqcmd + ec;
        if (volt_on_ > ZERO<RealT>)
        {
          target = ec + inverseClamp(ZERO<RealT>, (eqlo - eq) / TIME_CONSTANT_MINIMUM, (eqhi - eq) / TIME_CONSTANT_MINIMUM) / Kqv_;
        }
        const RealT vq = target;

        ret = vq >= Vmin_ && vq <= Vmax_;
        if (!ret)
        {
          Log::error() << "Wt3e1: initial terminal voltage reference is outside Vmin and Vmax\n";
          return 1;
        }

        const RealT wref = static_cast<RealT>(speedCurve(static_cast<ScalarT>(rating_ * pelec)));

        ret = wref > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt3e1: initial speed reference must be positive\n";
          return 1;
        }

        const RealT ip = rating_ * this->toComponentBase(ipcmd);

        ret = ip < Ipmax_;
        if (!ret)
        {
          Log::error() << "Wt3e1: initial active current exceeds Ipmax\n";
          return 1;
        }

        const RealT po = Math::max(ec, Vdiv_) * inverseMin(ip, Ipmax_, ONE<RealT>);

        ret = po >= Pmin_ && po <= Pmax_;
        if (!ret)
        {
          Log::error() << "Wt3e1: initial power order is outside the limits\n";
          return 1;
        }

        const RealT pord = this->toSystemBase(po / rating_);
        const RealT xt   = (po + Tfp_ * inverseClamp(ZERO<RealT>, RPMin_, RPMax_)) / wref;

        y[VQ]   = vq;
        y[EQ]   = eq;
        y[XPV]  = xpv;
        y[VM]   = vm;
        y[XIV]  = xiv;
        y[QORD] = qord;
        y[PM]   = pm;
        y[WREF] = wref;
        y[XT]   = xt;
        y[PO]   = po;
        y[QCMD] = qcmd;
        y[PORD] = pord;

        omegag_set_ = wref;
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::speedg>())
        {
          port.writeValue(omegag_set_);
        }
        vref_set_ = vm;
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(qsel);
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        pfaref_set_ = angle;
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::pfaref>())
        {
          port.writeValue(pfaref_set_);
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
      int Wt3e1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VQ   = static_cast<size_t>(Wt3e1InternalVariables::VQ);
        const auto EQ   = static_cast<size_t>(Wt3e1InternalVariables::EQ);
        const auto XPV  = static_cast<size_t>(Wt3e1InternalVariables::XPV);
        const auto VM   = static_cast<size_t>(Wt3e1InternalVariables::VM);
        const auto XIV  = static_cast<size_t>(Wt3e1InternalVariables::XIV);
        const auto QORD = static_cast<size_t>(Wt3e1InternalVariables::QORD);
        const auto PM   = static_cast<size_t>(Wt3e1InternalVariables::PM);
        const auto WREF = static_cast<size_t>(Wt3e1InternalVariables::WREF);
        const auto XT   = static_cast<size_t>(Wt3e1InternalVariables::XT);
        const auto PO   = static_cast<size_t>(Wt3e1InternalVariables::PO);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[EQ]   = true;
        tag_[XPV]  = true;
        tag_[VM]   = true;
        tag_[XIV]  = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        tag_[WREF] = true;
        tag_[XT]   = true;
        tag_[PO]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC  = static_cast<size_t>(Wt3e1ExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(Wt3e1ExternalVariables::QELEC);
        const auto OMEGAG = static_cast<size_t>(Wt3e1ExternalVariables::OMEGAG);
        const auto VREF   = static_cast<size_t>(Wt3e1ExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Wt3e1ExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Wt3e1ExternalVariables::PFAREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::qelec>())
        {
          ws_indices_[QELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::speedg>())
        {
          ws_indices_[OMEGAG] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::pfaref>())
        {
          ws_indices_[PFAREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC  = static_cast<size_t>(Wt3e1ExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(Wt3e1ExternalVariables::QELEC);
        const auto OMEGAG = static_cast<size_t>(Wt3e1ExternalVariables::OMEGAG);
        const auto VREF   = static_cast<size_t>(Wt3e1ExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Wt3e1ExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Wt3e1ExternalVariables::PFAREF);

        auto* ws = ws_.getData();

        ws[PELEC]  = pelec_set_;
        ws[QELEC]  = qelec_set_;
        ws[OMEGAG] = omegag_set_;
        ws[VREF]   = vref_set_;
        ws[QREF]   = qref_set_;
        ws[PFAREF] = pfaref_set_;

        if (auto port = ports_.in.template get<Wt3e1SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::qelec>())
        {
          ws[QELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::speedg>())
        {
          ws[OMEGAG] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3e1SignalInputs::pfaref>())
        {
          ws[PFAREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Wt3e1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt3e1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VQ    = static_cast<size_t>(Wt3e1InternalVariables::VQ);
        const auto EQ    = static_cast<size_t>(Wt3e1InternalVariables::EQ);
        const auto XPV   = static_cast<size_t>(Wt3e1InternalVariables::XPV);
        const auto VM    = static_cast<size_t>(Wt3e1InternalVariables::VM);
        const auto XIV   = static_cast<size_t>(Wt3e1InternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(Wt3e1InternalVariables::QORD);
        const auto PM    = static_cast<size_t>(Wt3e1InternalVariables::PM);
        const auto WREF  = static_cast<size_t>(Wt3e1InternalVariables::WREF);
        const auto XT    = static_cast<size_t>(Wt3e1InternalVariables::XT);
        const auto PO    = static_cast<size_t>(Wt3e1InternalVariables::PO);
        const auto QCMD  = static_cast<size_t>(Wt3e1InternalVariables::QCMD);
        const auto EQCMD = static_cast<size_t>(Wt3e1InternalVariables::EQCMD);
        const auto PORD  = static_cast<size_t>(Wt3e1InternalVariables::PORD);
        const auto IPCMD = static_cast<size_t>(Wt3e1InternalVariables::IPCMD);

        const auto PELEC  = static_cast<size_t>(Wt3e1ExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(Wt3e1ExternalVariables::QELEC);
        const auto OMEGAG = static_cast<size_t>(Wt3e1ExternalVariables::OMEGAG);
        const auto VREF   = static_cast<size_t>(Wt3e1ExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Wt3e1ExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Wt3e1ExternalVariables::PFAREF);

        const ScalarT vq    = y[VQ];
        const ScalarT eq    = y[EQ];
        const ScalarT xpv   = y[XPV];
        const ScalarT vm    = y[VM];
        const ScalarT xiv   = y[XIV];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT wref  = y[WREF];
        const ScalarT xt    = y[XT];
        const ScalarT po    = y[PO];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT eqcmd = y[EQCMD];
        const ScalarT pord  = y[PORD];
        const ScalarT ipcmd = y[IPCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT eq_dot   = yp[EQ];
        const ScalarT xpv_dot  = yp[XPV];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xiv_dot  = yp[XIV];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT wref_dot = yp[WREF];
        const ScalarT xt_dot   = yp[XT];
        const ScalarT po_dot   = yp[PO];

        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT qelec  = this->toComponentBase(ws[QELEC]);
        const ScalarT omegag = ws[OMEGAG];
        const ScalarT vref   = ws[VREF];
        const ScalarT qref   = this->toComponentBase(ws[QREF]);
        const ScalarT pfaref = ws[PFAREF];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ev     = (vref - vm) / Fn_;
        const ScalarT eqlo   = offset_on_ * ec + XIqmin_;
        const ScalarT eqhi   = offset_on_ * ec + XIqmax_;
        const ScalarT wcurve = speedCurve(rating_ * pelec);
        const ScalarT ew     = omegag - wref;
        const ScalarT porate = ((Kpp_ * ew + xt) * omegag - po) / Tfp_;

        f[VQ]    = -vq_dot + Math::antiwindup(vq, Kqi_ * (qcmd - qelec), Vmin_, Vmax_);
        f[EQ]    = -eq_dot + volt_on_ * Math::clamp(Kqv_ * (vq - ec), (eqlo - eq) / TIME_CONSTANT_MINIMUM, (eqhi - eq) / TIME_CONSTANT_MINIMUM);
        f[XPV]   = -xpv_dot + (Kpv_ * ev - xpv) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XIV]   = -xiv_dot + plant_on_ * Kiv_ * ev;
        f[QORD]  = -qord_dot + (Math::clamp(xpv + xiv, Qmin_, Qmax_) - qord) / Tfv_;
        f[PM]    = -pm_dot + (pelec - pm) / Tp_;
        f[WREF]  = -wref_dot + (wcurve - wref) / Tpwr_;
        f[XT]    = -xt_dot + Kip_ * ew;
        f[PO]    = -po_dot + Math::antiwindup(po, Math::clamp(porate, RPMin_, RPMax_), Pmin_, Pmax_);
        f[QCMD]  = -qcmd + Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pm * std::tan(pfaref), Qmin_, Qmax_);
        f[EQCMD] = -eqcmd + volt_on_ * eq + (ONE<RealT> - volt_on_) * (vq - ec);
        f[PORD]  = -rating_ * this->toComponentBase(pord) + po;
        f[IPCMD] = -rating_ * this->toComponentBase(ipcmd) + Math::min(po / Math::max(ec, Vdiv_), Ipmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Speed reference of the power-speed curve
       *
       * @param[in] power Electrical power per unit of the turbine rating.
       * @return Absolute per-unit speed reference.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wt3e1<scalar_type, index_type>::speedCurve(ScalarT power) const
      {
        return Wpmin_ + Math::linseg(power, Pmin_, P20_, WP20_ - Wpmin_)
               + Math::linseg(power, P20_, P40_, WP40_ - WP20_)
               + Math::linseg(power, P40_, P60_, WP60_ - WP40_)
               + Math::linseg(power, P60_, PWP_, WP100_ - WP60_);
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
      typename Wt3e1<scalar_type, index_type>::RealT Wt3e1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Wt3e1<scalar_type, index_type>::RealT Wt3e1<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Wt3e1<scalar_type, index_type>::RealT Wt3e1<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Wt3e1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wt3e1");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Prated_ = reader.readNonNegative(Params::Prated).value_or(Prated_);
        varflg_ = reader.readInteger(Params::varflg).value_or(varflg_);
        vltflg_ = reader.readInteger(Params::vltflg).value_or(vltflg_);
        Tfv_    = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Kpv_    = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        Tfp_    = reader.readNonNegative(Params::Tfp).value_or(Tfp_);
        Kpp_    = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_    = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Ipmax_  = reader.readReal(Params::Ipmax).value_or(Ipmax_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        RPMax_  = reader.readReal(Params::RPMax).value_or(RPMax_);
        RPMin_  = reader.readReal(Params::RPMin).value_or(RPMin_);
        Tpwr_   = reader.readNonNegative(Params::Tpwr).value_or(Tpwr_);
        Kqi_    = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Kqv_    = reader.readNonNegative(Params::Kqv).value_or(Kqv_);
        XIqmin_ = reader.readReal(Params::XIqmin).value_or(XIqmin_);
        XIqmax_ = reader.readReal(Params::XIqmax).value_or(XIqmax_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Fn_     = reader.readReal(Params::Fn).value_or(Fn_);
        Wpmin_  = reader.readReal(Params::Wpmin).value_or(Wpmin_);
        WP20_   = reader.readReal(Params::WP20).value_or(WP20_);
        WP40_   = reader.readReal(Params::WP40).value_or(WP40_);
        WP60_   = reader.readReal(Params::WP60).value_or(WP60_);
        PWP_    = reader.readReal(Params::PWP).value_or(PWP_);
        WP100_  = reader.readReal(Params::WP100).value_or(WP100_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3e1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::eqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3e1InternalVariables::EQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3e1InternalVariables::IPCMD)]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3e1InternalVariables::PORD)]; });
        monitor_->set(Variable::wref, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3e1InternalVariables::WREF)]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3e1InternalVariables::QCMD)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt3e1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt3e1: Tfv, Tfp, Tr, Tpwr, Tv, and Tp below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3e1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfv_ < TIME_CONSTANT_MINIMUM || Tfp_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM || Tpwr_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfv_  = std::max(Tfv_, TIME_CONSTANT_MINIMUM);
        Tfp_  = std::max(Tfp_, TIME_CONSTANT_MINIMUM);
        Tr_   = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tpwr_ = std::max(Tpwr_, TIME_CONSTANT_MINIMUM);
        Tv_   = std::max(Tv_, TIME_CONSTANT_MINIMUM);
        Tp_   = std::max(Tp_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        rating_ = ONE<RealT>;
        if (Prated_ > ZERO<RealT>)
        {
          rating_ = mva_ / Prated_;
        }
        if (varflg_ == 0)
        {
          qset_on_ = ONE<RealT>;
        }
        if (varflg_ == 1)
        {
          plant_on_ = ONE<RealT>;
        }
        if (varflg_ == static_cast<IdxT>(-1))
        {
          pf_on_ = ONE<RealT>;
        }
        if (vltflg_ > 0)
        {
          volt_on_ = ONE<RealT>;
        }
        if (vltflg_ == 1)
        {
          offset_on_ = ONE<RealT>;
        }
        P20_  = static_cast<RealT>(0.2);
        P40_  = static_cast<RealT>(0.4);
        P60_  = static_cast<RealT>(0.6);
        Vdiv_ = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3e1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt3e1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
