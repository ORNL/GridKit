/**
 * @file ExwtgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXWTGE electrical control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTGE/Exwtge.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTGE/ExwtgeData.hpp>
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
       * @brief Construct a EXWTGE electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exwtge<scalar_type, index_type>::Exwtge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<ExwtgeInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exwtge<scalar_type, index_type>::~Exwtge()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exwtge<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exwtge<scalar_type, index_type>::allocate()
      {
        const auto EQCMD = static_cast<size_t>(ExwtgeInternalVariables::EQCMD);
        const auto IPCMD = static_cast<size_t>(ExwtgeInternalVariables::IPCMD);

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

        const auto signal_size = Utilities::enum_size<ExwtgeExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ExwtgeSignalOutputs::eqcmd>())
        {
          port.link(&y[EQCMD], &(this->getVariableIndex(static_cast<IdxT>(EQCMD))));
        }
        if (auto port = ports_.out.template get<ExwtgeSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXWTGE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exwtge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exwtge");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(varflg_ == 0 || varflg_ == 1 || varflg_ == static_cast<IdxT>(-1), "varflg must be -1, 0 or 1");
        checks.check(Kvi_ > ZERO<RealT>, "Kvi must be positive");
        checks.check(Fn_ > ZERO<RealT>, "Fn must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(XIqmin_ < XIqmax_, "XIqmin must be less than XIqmax");
        checks.check(Ipmax_ > ZERO<RealT>, "Ipmax must be positive");
        checks.check(VerMn_ < ZERO<RealT> && VerMx_ > ZERO<RealT>, "VerMn must be negative and VerMx positive");
        checks.check(ports_.out.template get<ExwtgeSignalOutputs::eqcmd>().connected(), "eqcmd output signal must be assigned");
        checks.check(ports_.out.template get<ExwtgeSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<ExwtgeSignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<ExwtgeSignalInputs::qelec>().connected(), "qelec input signal must be assigned");

        auto check_attached_signal = [&]<ExwtgeSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<ExwtgeSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<ExwtgeSignalInputs::qelec>("qelec");
        check_attached_signal.template operator()<ExwtgeSignalInputs::vref>("vref");
        check_attached_signal.template operator()<ExwtgeSignalInputs::qref>("qref");
        check_attached_signal.template operator()<ExwtgeSignalInputs::pfaref>("pfaref");
        check_attached_signal.template operator()<ExwtgeSignalInputs::qext>("qext");
        check_attached_signal.template operator()<ExwtgeSignalInputs::pord>("pord");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Exwtge<scalar_type, index_type>::initialize()
      {
        const auto VQ    = static_cast<size_t>(ExwtgeInternalVariables::VQ);
        const auto EQCMD = static_cast<size_t>(ExwtgeInternalVariables::EQCMD);
        const auto XPV   = static_cast<size_t>(ExwtgeInternalVariables::XPV);
        const auto VM    = static_cast<size_t>(ExwtgeInternalVariables::VM);
        const auto XIV   = static_cast<size_t>(ExwtgeInternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(ExwtgeInternalVariables::QORD);
        const auto PM    = static_cast<size_t>(ExwtgeInternalVariables::PM);
        const auto QF    = static_cast<size_t>(ExwtgeInternalVariables::QF);
        const auto QCMD  = static_cast<size_t>(ExwtgeInternalVariables::QCMD);
        const auto IPCMD = static_cast<size_t>(ExwtgeInternalVariables::IPCMD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Exwtge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT eqcmd = static_cast<RealT>(y[EQCMD]);
        const RealT ipcmd = static_cast<RealT>(y[IPCMD]);
        const RealT ec    = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qelec>())
        {
          qelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT qelec = this->toComponentBase(static_cast<RealT>(qelec_set_));

        ret = std::isfinite(eqcmd) && std::isfinite(ipcmd) && std::isfinite(ec) && std::isfinite(pelec) && std::isfinite(qelec);
        if (!ret)
        {
          Log::error() << "Exwtge: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Exwtge: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vm   = ec;
        const RealT xpv  = ZERO<RealT>;
        const RealT pm   = pelec;
        const RealT qf   = qelec;
        const RealT qcmd = qelec;

        ret = qcmd > Qmin_ && qcmd < Qmax_;
        if (!ret)
        {
          Log::error() << "Exwtge: initial reactive power is outside the limits\n";
          return 1;
        }

        const RealT qsel = inverseClamp(qcmd, Qmin_, Qmax_);

        ret = plant_on_ == ZERO<RealT> || (qsel > Qmin_ && qsel < Qmax_);
        if (!ret)
        {
          Log::error() << "Exwtge: initial plant reactive-power order is outside the limits\n";
          return 1;
        }

        ret = pf_on_ == ZERO<RealT> || pm > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Exwtge: power-factor control needs positive initial active power\n";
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
        const RealT ip   = this->toComponentBase(ipcmd);
        const RealT eqlo = ec + XIqmin_;
        const RealT eqhi = ec + XIqmax_;

        ret = eqcmd > eqlo && eqcmd < eqhi;
        if (!ret)
        {
          Log::error() << "Exwtge: initial internal voltage command is outside the limits\n";
          return 1;
        }

        ret = ip < Ipmax_;
        if (!ret)
        {
          Log::error() << "Exwtge: initial active current exceeds Ipmax\n";
          return 1;
        }

        const RealT vq = ec + inverseClamp(ZERO<RealT>, (eqlo - eqcmd) / TIME_CONSTANT_MINIMUM, (eqhi - eqcmd) / TIME_CONSTANT_MINIMUM) / Kvi_;

        ret = vq >= Vmin_ && vq <= Vmax_;
        if (!ret)
        {
          Log::error() << "Exwtge: initial terminal voltage reference is outside Vmin and Vmax\n";
          return 1;
        }

        const RealT order = Math::max(ec, Vdiv_) * inverseMin(ip, Ipmax_, ONE<RealT>);

        y[VQ]   = vq;
        y[XPV]  = xpv;
        y[VM]   = vm;
        y[XIV]  = xiv;
        y[QORD] = qord;
        y[PM]   = pm;
        y[QF]   = qf;
        y[QCMD] = qcmd;

        vref_set_ = vm + Kqd_ * qf + inverseClamp(ZERO<RealT>, VerMn_, VerMx_);
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(qsel);
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        pfaref_set_ = angle;
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pfaref>())
        {
          port.writeValue(pfaref_set_);
        }
        qext_set_ = this->toSystemBase(qsel);
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qext>())
        {
          port.writeValue(qext_set_);
        }
        pord_set_ = this->toSystemBase(order);
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pord>())
        {
          port.writeValue(pord_set_);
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
      int Exwtge<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VQ    = static_cast<size_t>(ExwtgeInternalVariables::VQ);
        const auto EQCMD = static_cast<size_t>(ExwtgeInternalVariables::EQCMD);
        const auto XPV   = static_cast<size_t>(ExwtgeInternalVariables::XPV);
        const auto VM    = static_cast<size_t>(ExwtgeInternalVariables::VM);
        const auto XIV   = static_cast<size_t>(ExwtgeInternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(ExwtgeInternalVariables::QORD);
        const auto PM    = static_cast<size_t>(ExwtgeInternalVariables::PM);
        const auto QF    = static_cast<size_t>(ExwtgeInternalVariables::QF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]    = true;
        tag_[EQCMD] = true;
        tag_[XPV]   = true;
        tag_[VM]    = true;
        tag_[XIV]   = true;
        tag_[QORD]  = true;
        tag_[PM]    = true;
        tag_[QF]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exwtge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exwtge<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC  = static_cast<size_t>(ExwtgeExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(ExwtgeExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(ExwtgeExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(ExwtgeExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(ExwtgeExternalVariables::PFAREF);
        const auto QEXT   = static_cast<size_t>(ExwtgeExternalVariables::QEXT);
        const auto PORD   = static_cast<size_t>(ExwtgeExternalVariables::PORD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qelec>())
        {
          ws_indices_[QELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pfaref>())
        {
          ws_indices_[PFAREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qext>())
        {
          ws_indices_[QEXT] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pord>())
        {
          ws_indices_[PORD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exwtge<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC  = static_cast<size_t>(ExwtgeExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(ExwtgeExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(ExwtgeExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(ExwtgeExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(ExwtgeExternalVariables::PFAREF);
        const auto QEXT   = static_cast<size_t>(ExwtgeExternalVariables::QEXT);
        const auto PORD   = static_cast<size_t>(ExwtgeExternalVariables::PORD);

        auto* ws = ws_.getData();

        ws[PELEC]  = pelec_set_;
        ws[QELEC]  = qelec_set_;
        ws[VREF]   = vref_set_;
        ws[QREF]   = qref_set_;
        ws[PFAREF] = pfaref_set_;
        ws[QEXT]   = qext_set_;
        ws[PORD]   = pord_set_;

        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qelec>())
        {
          ws[QELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pfaref>())
        {
          ws[PFAREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::qext>())
        {
          ws[QEXT] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExwtgeSignalInputs::pord>())
        {
          ws[PORD] = port.readSignal();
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
      const Model::VariableMonitorBase* Exwtge<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exwtge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VQ    = static_cast<size_t>(ExwtgeInternalVariables::VQ);
        const auto EQCMD = static_cast<size_t>(ExwtgeInternalVariables::EQCMD);
        const auto XPV   = static_cast<size_t>(ExwtgeInternalVariables::XPV);
        const auto VM    = static_cast<size_t>(ExwtgeInternalVariables::VM);
        const auto XIV   = static_cast<size_t>(ExwtgeInternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(ExwtgeInternalVariables::QORD);
        const auto PM    = static_cast<size_t>(ExwtgeInternalVariables::PM);
        const auto QF    = static_cast<size_t>(ExwtgeInternalVariables::QF);
        const auto QCMD  = static_cast<size_t>(ExwtgeInternalVariables::QCMD);
        const auto IPCMD = static_cast<size_t>(ExwtgeInternalVariables::IPCMD);

        const auto PELEC  = static_cast<size_t>(ExwtgeExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(ExwtgeExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(ExwtgeExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(ExwtgeExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(ExwtgeExternalVariables::PFAREF);
        const auto QEXT   = static_cast<size_t>(ExwtgeExternalVariables::QEXT);
        const auto PORD   = static_cast<size_t>(ExwtgeExternalVariables::PORD);

        const ScalarT vq    = y[VQ];
        const ScalarT eqcmd = y[EQCMD];
        const ScalarT xpv   = y[XPV];
        const ScalarT vm    = y[VM];
        const ScalarT xiv   = y[XIV];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT qf    = y[QF];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT ipcmd = y[IPCMD];

        const ScalarT vq_dot    = yp[VQ];
        const ScalarT eqcmd_dot = yp[EQCMD];
        const ScalarT xpv_dot   = yp[XPV];
        const ScalarT vm_dot    = yp[VM];
        const ScalarT xiv_dot   = yp[XIV];
        const ScalarT qord_dot  = yp[QORD];
        const ScalarT pm_dot    = yp[PM];
        const ScalarT qf_dot    = yp[QF];

        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT qelec  = this->toComponentBase(ws[QELEC]);
        const ScalarT vref   = ws[VREF];
        const ScalarT qref   = this->toComponentBase(ws[QREF]);
        const ScalarT pfaref = ws[PFAREF];
        const ScalarT qext   = this->toComponentBase(ws[QEXT]);
        const ScalarT pord   = this->toComponentBase(ws[PORD]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ev   = Math::clamp(vref - Kqd_ * qf - vm, VerMn_, VerMx_) / Fn_;
        const ScalarT thaw = Math::above(ec, Vfrz_);
        const ScalarT eqlo = ec + XIqmin_;
        const ScalarT eqhi = ec + XIqmax_;

        f[VQ]    = -vq_dot + Math::antiwindup(vq, Kqi_ * (qcmd - qelec), Vmin_, Vmax_);
        f[EQCMD] = -eqcmd_dot + Math::clamp(Kvi_ * (vq - ec), (eqlo - eqcmd) / TIME_CONSTANT_MINIMUM, (eqhi - eqcmd) / TIME_CONSTANT_MINIMUM);
        f[XPV]   = -xpv_dot + (Kpv_ * ev - xpv) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XIV]   = -xiv_dot + plant_on_ * Kiv_ * thaw * ev;
        f[QORD]  = -qord_dot + (Math::clamp(xpv + xiv, Qmin_, Qmax_) - qord) / Tc_;
        f[PM]    = -pm_dot + (pelec - pm) / Tp_;
        f[QF]    = -qf_dot + (qelec - qf) / Tlpqd_;
        f[QCMD]  = -qcmd + Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pm * std::tan(pfaref) + ext_on_ * qext, Qmin_, Qmax_);
        f[IPCMD] = -this->toComponentBase(ipcmd) + Math::min(pord / Math::max(ec, Vdiv_), Ipmax_);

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
      typename Exwtge<scalar_type, index_type>::RealT Exwtge<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Exwtge<scalar_type, index_type>::RealT Exwtge<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Exwtge<scalar_type, index_type>::RealT Exwtge<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Exwtge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Exwtge");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        varflg_ = reader.readInteger(Params::varflg).value_or(varflg_);
        Kqi_    = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        XIqmax_ = reader.readReal(Params::XIqmax).value_or(XIqmax_);
        XIqmin_ = reader.readReal(Params::XIqmin).value_or(XIqmin_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Kpv_    = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        pfaflg_ = reader.readBool(Params::pfaflg).value_or(pfaflg_);
        Fn_     = reader.readReal(Params::Fn).value_or(Fn_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Ipmax_  = reader.readReal(Params::Ipmax).value_or(Ipmax_);
        Kqd_    = reader.readNonNegative(Params::Kqd).value_or(Kqd_);
        Tlpqd_  = reader.readNonNegative(Params::Tlpqd).value_or(Tlpqd_);
        VerMn_  = reader.readReal(Params::VerMn).value_or(VerMn_);
        VerMx_  = reader.readReal(Params::VerMx).value_or(VerMx_);
        Vfrz_   = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exwtge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::eqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ExwtgeInternalVariables::EQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ExwtgeInternalVariables::IPCMD)]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ExwtgeInternalVariables::QCMD)]; });
        monitor_->set(Variable::vqref, [this]
                      { return y_.getData()[static_cast<size_t>(ExwtgeInternalVariables::VQ)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exwtge<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exwtge: Tr, Tc, Tv, Tp, and Tlpqd below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exwtge<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tc_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tlpqd_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_    = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tc_    = std::max(Tc_, TIME_CONSTANT_MINIMUM);
        Tv_    = std::max(Tv_, TIME_CONSTANT_MINIMUM);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tlpqd_ = std::max(Tlpqd_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (varflg_ == 1)
        {
          plant_on_ = ONE<RealT>;
        }
        if (varflg_ == static_cast<IdxT>(-1))
        {
          ext_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && pfaflg_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && !pfaflg_)
        {
          qset_on_ = ONE<RealT>;
        }
        Vdiv_ = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exwtge<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exwtge<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
