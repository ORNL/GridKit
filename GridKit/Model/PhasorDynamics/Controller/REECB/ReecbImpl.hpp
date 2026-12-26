/**
 * @file ReecbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECB electrical-control model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <format>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/ReecbData.hpp>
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
      /// Logger used for REECB diagnostics.
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      struct Reecb<scalar_type, index_type>::InitialPoint
      {
        // TODO: this should be fixed. sizing this array based on ordering of
        //       variables seems fragile
        std::array<RealT, static_cast<size_t>(ReecbInternalVariables::IQCMD)>
            variables{};
        std::array<RealT, Utilities::enum_size<ReecbExternalVariables>()>
              signals{};
        RealT vref{};
      };

      /**
       * @brief Construct REECB from model data
       *
       * @param[in] data Model parameters and monitor selections.
       */
      template <typename scalar_type, typename index_type>
      Reecb<scalar_type, index_type>::Reecb(const ModelDataT& data)
        : ComponentT(std::type_identity<Reecb>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
      }

      /**
       * @brief Destroy the electrical controller and its optional variable monitor.
       */
      template <typename scalar_type, typename index_type>
      Reecb<scalar_type, index_type>::~Reecb()
      {
      }

      /**
       * @brief Set the component ID
       *
       * @param[in] component_id Identifier assigned by the system model.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate model vectors and wire assigned current-command outputs
       *
       * Sizes the state, residual, bus, and signal-interface buffers, initializes
       * identity index maps, and points assigned command nodes at the internal
       * system-base states that REECB publishes. Repeated allocation reuses the
       * existing model vectors and signal links.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::allocate()
      {
        const auto IQCMD = static_cast<size_t>(ReecbInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(ReecbInternalVariables::IPCMD);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        const auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<ReecbExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ReecbSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &(this->getVariableIndex(static_cast<IdxT>(IQCMD))));
        }

        if (auto port = ports_.out.template get<ReecbSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REECB configuration
       *
       * Checks finiteness and static relationships, system/component bases
       * and conversion ratios, the terminal bus, and attached optional
       * signals. Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reecb<scalar_type, index_type>::verify() const
      {
        const ScalarT* p = p_.getData();

        const RealT Trv   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Trv)]);
        const RealT Tp    = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Tp)]);
        const RealT Vref0 = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vref0)]);
        const RealT Vdip  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vdip)]);
        const RealT Vup   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vup)]);
        const RealT dbd1  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::dbd1)]);
        const RealT dbd2  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::dbd2)]);
        const RealT kqv   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::kqv)]);
        const RealT Iql1  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Iql1)]);
        const RealT Iqh1  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Iqh1)]);
        const RealT Qmax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Qmax)]);
        const RealT Qmin  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Qmin)]);
        const RealT Kqp   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kqp)]);
        const RealT Kqi   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kqi)]);
        const RealT Vmax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vmax)]);
        const RealT Vmin  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vmin)]);
        const RealT Kvp   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kvp)]);
        const RealT Kvi   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kvi)]);
        const RealT Tiq   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Tiq)]);
        const RealT Tpord = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Tpord)]);
        const RealT dPmax = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::dPmax)]);
        const RealT dPmin = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::dPmin)]);
        const RealT Pmax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Pmax)]);
        const RealT Pmin  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Pmin)]);
        const RealT Imax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Imax)]);
        const RealT mva   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::mva)]);

        Model::ConfigurationChecks checks("Reecb");

        bus_ports_.verify(checks);

        const bool valid_component_base = std::isfinite(mva)
                                          && mva > ZERO<RealT>;
        const bool valid_system_base = std::isfinite(va_system_base_)
                                       && va_system_base_ > ZERO<RealT>;
        checks.check(valid_component_base, "component power base must be finite and positive");
        checks.check(valid_system_base, "system power base must be finite and positive");
        if (valid_component_base && valid_system_base)
        {
          const RealT system_to_component = this->toComponentBase(ONE<RealT>, mva);
          const RealT component_to_system = this->toSystemBase(ONE<RealT>, mva);
          checks.check(std::isfinite(system_to_component)
                           && system_to_component > ZERO<RealT>
                           && std::isfinite(component_to_system)
                           && component_to_system > ZERO<RealT>,
                       "system/component power-base conversion ratios must be finite and positive");
        }

        checks.check(std::isfinite(Trv), "Trv must be finite");
        checks.check(std::isfinite(Tp), "Tp must be finite");
        checks.check(std::isfinite(Vref0), "Vref0 must be finite");

        const bool finite_voltage_thresholds = std::isfinite(Vdip) && std::isfinite(Vup);
        checks.check(finite_voltage_thresholds, "Vdip and Vup must be finite");
        if (finite_voltage_thresholds)
        {
          checks.check(Vdip < Vup, "Vdip must be less than Vup");
        }

        const bool finite_voltage_deadband = std::isfinite(dbd1) && std::isfinite(dbd2);
        checks.check(finite_voltage_deadband, "dbd1 and dbd2 must be finite");
        if (finite_voltage_deadband)
        {
          checks.check(dbd1 <= ZERO<RealT> && ZERO<RealT> <= dbd2, "dbd1 <= 0 <= dbd2 is required");
        }

        checks.check(std::isfinite(kqv) && kqv >= ZERO<RealT>, "kqv must be finite and non-negative");

        const bool finite_injection_limits = std::isfinite(Iql1) && std::isfinite(Iqh1);
        checks.check(finite_injection_limits, "Iql1 and Iqh1 must be finite");
        if (finite_injection_limits)
        {
          checks.check(Iql1 <= Iqh1, "Iql1 must be less than or equal to Iqh1");
        }

        const bool finite_reactive_limits = std::isfinite(Qmin) && std::isfinite(Qmax);
        checks.check(finite_reactive_limits, "Qmin and Qmax must be finite");
        if (finite_reactive_limits)
        {
          checks.check(Qmin <= Qmax, "Qmin must be less than or equal to Qmax");
        }

        checks.check(std::isfinite(Kqp) && Kqp >= ZERO<RealT>, "Kqp must be finite and non-negative");
        checks.check(std::isfinite(Kqi) && Kqi >= ZERO<RealT>, "Kqi must be finite and non-negative");

        const bool finite_voltage_limits = std::isfinite(Vmin) && std::isfinite(Vmax);
        checks.check(finite_voltage_limits, "Vmin and Vmax must be finite");
        if (finite_voltage_limits)
        {
          checks.check(Vmin <= Vmax, "Vmin must be less than or equal to Vmax");
        }

        checks.check(std::isfinite(Kvp) && Kvp >= ZERO<RealT>, "Kvp must be finite and non-negative");
        checks.check(std::isfinite(Kvi) && Kvi >= ZERO<RealT>, "Kvi must be finite and non-negative");
        checks.check(std::isfinite(Tiq), "Tiq must be finite");
        checks.check(std::isfinite(Tpord), "Tpord must be finite");

        const bool finite_ramp_limits = std::isfinite(dPmin) && std::isfinite(dPmax);
        checks.check(finite_ramp_limits, "dPmin and dPmax must be finite");
        if (finite_ramp_limits)
        {
          checks.check(dPmin < ZERO<RealT> && ZERO<RealT> < dPmax, "dPmin < 0 < dPmax is required");
        }

        const bool finite_active_limits = std::isfinite(Pmin) && std::isfinite(Pmax);
        checks.check(finite_active_limits, "Pmin and Pmax must be finite");
        if (finite_active_limits)
        {
          checks.check(Pmin <= Pmax, "Pmin must be less than or equal to Pmax");
        }

        checks.check(std::isfinite(Imax) && Imax > ZERO<RealT>, "Imax must be finite and positive");

        auto check_optional_signal = [&]<ReecbSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected()
              && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_optional_signal.template operator()<ReecbSignalInputs::pe>("pe");
        check_optional_signal.template operator()<ReecbSignalInputs::qgen>("qgen");
        check_optional_signal.template operator()<ReecbSignalInputs::qext>("qext");
        check_optional_signal.template operator()<ReecbSignalInputs::pfaref>("pfaref");
        check_optional_signal.template operator()<ReecbSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize REECB from the initial current commands and feedback
       *
       * Preserves the system-base command states, consumes attached initialized
       * power feedback or reconstructs unattached feedback, and constructs the
       * remaining states and reference setpoints at a steady operating point.
       *
       * @pre allocate() has completed.
       * @pre verify() reports a valid parameter and port configuration.
       * @pre The terminal bus and current-command states are initialized.
       *
       * @post On failure no state, derivative, parameter, or signal storage is
       *       modified.
       *
       * @return 0 on success; nonzero when allocation, configuration,
       *         initial-value, limiter inversion, or steady-state checks fail.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::initialize()
      {
        if (!allocated_)
        {
          Log::error() << "Reecb: allocate must complete before initialize\n";
          return 1;
        }

        if (!this->verifyAndLog())
        {
          Log::error() << "Reecb: cannot initialize with invalid configuration\n";
          return 1;
        }

        InitialPoint point;
        if (!buildInitialPoint(point))
        {
          return 1;
        }

        commitInitialPoint(point);

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Construct and validate a steady initial point
       *
       * @param[out] point Initial point.
       * @return true on success.
       */
      template <typename scalar_type, typename index_type>
      bool Reecb<scalar_type, index_type>::buildInitialPoint(InitialPoint& point)
      {
        const ScalarT* p = p_.getData();

        const RealT Vref0 = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vref0)]);
        const RealT Vdip  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vdip)]);
        const RealT Vup   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vup)]);
        const RealT dbd1  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::dbd1)]);
        const RealT dbd2  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::dbd2)]);
        const RealT kqv   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::kqv)]);
        const RealT Iql1  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Iql1)]);
        const RealT Iqh1  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Iqh1)]);
        const RealT Qmax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Qmax)]);
        const RealT Qmin  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Qmin)]);
        const RealT Kqp   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kqp)]);
        const RealT Kqi   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kqi)]);
        const RealT Vmax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vmax)]);
        const RealT Vmin  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Vmin)]);
        const RealT Kvp   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kvp)]);
        const RealT Kvi   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Kvi)]);
        const RealT Pmax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Pmax)]);
        const RealT Pmin  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Pmin)]);
        const RealT Imax  = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::Imax)]);
        const RealT mva   = static_cast<RealT>(p[static_cast<size_t>(ReecbParameters::mva)]);

        const auto VMEAS  = static_cast<size_t>(ReecbInternalVariables::VMEAS);
        const auto PMEAS  = static_cast<size_t>(ReecbInternalVariables::PMEAS);
        const auto XPIQ   = static_cast<size_t>(ReecbInternalVariables::XPIQ);
        const auto XPIV   = static_cast<size_t>(ReecbInternalVariables::XPIV);
        const auto QV     = static_cast<size_t>(ReecbInternalVariables::QV);
        const auto PORD   = static_cast<size_t>(ReecbInternalVariables::PORD);
        const auto VT     = static_cast<size_t>(ReecbInternalVariables::VT);
        const auto VSAFE  = static_cast<size_t>(ReecbInternalVariables::VSAFE);
        const auto SDIP   = static_cast<size_t>(ReecbInternalVariables::SDIP);
        const auto IQV    = static_cast<size_t>(ReecbInternalVariables::IQV);
        const auto QREF   = static_cast<size_t>(ReecbInternalVariables::QREF);
        const auto EQ     = static_cast<size_t>(ReecbInternalVariables::EQ);
        const auto VPIQ   = static_cast<size_t>(ReecbInternalVariables::VPIQ);
        const auto EPIV   = static_cast<size_t>(ReecbInternalVariables::EPIV);
        const auto RPORD  = static_cast<size_t>(ReecbInternalVariables::RPORD);
        const auto ILCAP  = static_cast<size_t>(ReecbInternalVariables::ILCAP);
        const auto IQMAX  = static_cast<size_t>(ReecbInternalVariables::IQMAX);
        const auto IPMAX  = static_cast<size_t>(ReecbInternalVariables::IPMAX);
        const auto IQBASE = static_cast<size_t>(ReecbInternalVariables::IQBASE);
        const auto IQRAW  = static_cast<size_t>(ReecbInternalVariables::IQRAW);
        const auto IQCMD  = static_cast<size_t>(ReecbInternalVariables::IQCMD);
        const auto IPCMD  = static_cast<size_t>(ReecbInternalVariables::IPCMD);

        const auto PE     = static_cast<size_t>(ReecbExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecbExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecbExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecbExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecbExternalVariables::PREF);

        const auto* y = y_.getData();

        const RealT ipcmd0_system = static_cast<RealT>(y[IPCMD]);
        const RealT iqcmd0_system = static_cast<RealT>(y[IQCMD]);
        const RealT ipcmd0        = this->toComponentBase(ipcmd0_system, mva);
        const RealT iqcmd0        = this->toComponentBase(iqcmd0_system, mva);
        const RealT vr0           = static_cast<RealT>(Vr());
        const RealT vi0           = static_cast<RealT>(Vi());
        const RealT vt0           = std::sqrt(vr0 * vr0 + vi0 * vi0);
        const RealT vmeas0        = vt0;
        const RealT vmeas_safe0   = Math::max(vmeas0, VMEAS_MINIMUM);

        RealT pe0_system   = this->toSystemBase(ipcmd0 * vmeas_safe0, mva);
        RealT qgen0_system = this->toSystemBase(iqcmd0 * vmeas_safe0, mva);

        if (auto pe_port = ports_.in.template get<ReecbSignalInputs::pe>())
        {
          pe0_system = static_cast<RealT>(pe_port.readSignal());
        }
        if (auto qgen_port = ports_.in.template get<ReecbSignalInputs::qgen>())
        {
          qgen0_system = static_cast<RealT>(qgen_port.readSignal());
        }

        const RealT pmeas0 = this->toComponentBase(pe0_system, mva);
        const RealT qgen0  = this->toComponentBase(qgen0_system, mva);
        RealT       vref0  = vmeas0;
        if (Vref0_given_)
        {
          vref0 = Vref0;
        }

        if (!std::isfinite(vr0) || !std::isfinite(vi0) || !std::isfinite(vt0) || !std::isfinite(vmeas_safe0)
            || !std::isfinite(ipcmd0) || !std::isfinite(iqcmd0) || !std::isfinite(pmeas0)
            || !std::isfinite(qgen0) || !std::isfinite(vref0))
        {
          Log::error() << "Reecb: initial bus, command, and feedback values must be finite\n";
          return false;
        }
        if (vt0 <= ZERO<RealT>)
        {
          Log::error() << "Reecb: initial terminal-voltage magnitude must be positive\n";
          return false;
        }

        if (ipcmd0 < ZERO<RealT>)
        {
          Log::error() << "Reecb: initial active-current command must be non-negative\n";
          return false;
        }

        const RealT verr0 = Math::deadband2(vref0 - vmeas0, dbd1, dbd2);
        const RealT iqv0  = Math::clamp(kqv * verr0, Iql1, Iqh1);

        RealT high0 = std::abs(iqcmd0);
        if (Pqflag_)
        {
          high0 = ipcmd0;
        }
        const RealT ilcap0 = sqrtramp(circleSquare(Imax, high0));

        RealT iqmax0 = Imax;
        RealT ipmax0 = ilcap0;
        if (Pqflag_)
        {
          iqmax0 = ilcap0;
          ipmax0 = Imax;
        }

        RealT ipraw0 = ZERO<RealT>;
        RealT iqraw0 = ZERO<RealT>;
        if (!iclamp(ipcmd0, ZERO<RealT>, ipmax0, ipraw0)
            || !iclamp(iqcmd0, -iqmax0, iqmax0, iqraw0))
        {
          Log::error() << "Reecb: initial current commands exceed the limits set by Imax\n";
          return false;
        }

        const RealT iqctl0 = iqraw0 - iqv0;
        const RealT pord0  = vmeas_safe0 * ipraw0;
        if (pord0 < Pmin - INITIALIZATION_TOLERANCE || pord0 > Pmax + INITIALIZATION_TOLERANCE)
        {
          Log::error() << "Reecb: initial active-power order is outside [Pmin, Pmax]\n";
          return false;
        }
        const RealT pref0_system = this->toSystemBase(pord0, mva);

        RealT qtarget0 = ZERO<RealT>;
        if (!QFlag_)
        {
          qtarget0 = iqctl0 * vmeas_safe0;
        }
        else if (VFlag_ && !iclamp(qgen0, Qmin, Qmax, qtarget0))
        {
          Log::error() << "Reecb: initial reactive power cannot be reproduced within [Qmin, Qmax]\n";
          return false;
        }

        RealT qref0      = ZERO<RealT>;
        RealT qext0_port = ZERO<RealT>;
        RealT pfaref0    = ZERO<RealT>;

        if (QFlag_ && !VFlag_)
        {
          if (!iclamp(vmeas0, Vmin, Vmax, qext0_port))
          {
            Log::error() << "Reecb: initial terminal voltage cannot be reproduced within [Vmin, Vmax]\n";
            return false;
          }
        }
        else if (PfFlag_)
        {
          if (pmeas0 == ZERO<RealT> && qtarget0 != ZERO<RealT>)
          {
            Log::error() << "Reecb: power-factor mode cannot reproduce the reactive target at zero active power\n";
            return false;
          }
          if (pmeas0 != ZERO<RealT>)
          {
            pfaref0 = std::atan(qtarget0 / pmeas0);
          }
          qref0 = pmeas0 * std::tan(pfaref0);
          if (std::abs(qref0 - qtarget0) > std::abs(qtarget0) * INITIALIZATION_TOLERANCE)
          {
            Log::error() << "Reecb: power-factor angle cannot reproduce the reactive target\n";
            return false;
          }
        }
        else
        {
          qext0_port = this->toSystemBase(qtarget0, mva);
          qref0      = this->toComponentBase(qext0_port, mva);
        }

        const RealT eq0   = Math::clamp(qref0, Qmin, Qmax) - qgen0;
        RealT       xpiq0 = ZERO<RealT>;
        if (QFlag_ && VFlag_)
        {
          RealT vpiq_input0 = ZERO<RealT>;
          if (!iclamp(vmeas0, Vmin, Vmax, vpiq_input0))
          {
            Log::error() << "Reecb: initial terminal voltage cannot be reproduced within [Vmin, Vmax]\n";
            return false;
          }
          xpiq0 = vpiq_input0 - Kqp * eq0;
        }

        const RealT vpiq0 = Math::clamp(Kqp * eq0 + xpiq0, Vmin, Vmax);
        RealT       epiv0 = ZERO<RealT>;
        RealT       qv0   = ZERO<RealT>;
        RealT       xpiv0 = ZERO<RealT>;

        if (QFlag_)
        {
          if (VFlag_)
          {
            epiv0 = vpiq0 - vmeas0;
          }
          else
          {
            epiv0 = Math::clamp(qext0_port, Vmin, Vmax) - vmeas0;
          }

          if (iqmax0 <= INITIALIZATION_TOLERANCE)
          {
            xpiv0 = -Kvp * epiv0;
          }
          else
          {
            RealT iqctl_input0 = ZERO<RealT>;
            if (!iclamp(iqctl0, -iqmax0, iqmax0, iqctl_input0))
            {
              Log::error() << "Reecb: voltage-controller current cannot be reproduced by its limiter\n";
              return false;
            }
            xpiv0 = iqctl_input0 - Kvp * epiv0;
          }
        }
        else
        {
          qv0 = qref0 / vmeas_safe0;
        }

        const RealT sdip0  = Math::inside(vt0, Vdip, Vup);
        RealT       qrate0 = ZERO<RealT>;
        if (QFlag_ && VFlag_)
        {
          qrate0 = sdip0 * Math::antiwindup(Kqp * eq0 + xpiq0, Kqi * eq0, Vmin, Vmax);
        }

        const ScalarT vstate0{Kvp * epiv0 + xpiv0};
        const ScalarT vderiv0{Kvi * epiv0};
        RealT         vrate0 = ZERO<RealT>;
        if (QFlag_)
        {
          vrate0 = sdip0 * static_cast<RealT>(awband(vstate0, vderiv0, ScalarT{iqmax0}));
        }

        const RealT iqbase0     = Math::clamp(Kvp * epiv0 + xpiv0, -iqmax0, iqmax0);
        RealT       iqraw_check = qv0 + iqv0;
        if (QFlag_)
        {
          iqraw_check = iqbase0 + iqv0;
        }

        const RealT iqcmd_check = Math::clamp(iqraw_check, -iqmax0, iqmax0);
        const RealT ipcmd_check = Math::clamp(pord0 / vmeas_safe0, ZERO<RealT>, ipmax0);

        if (!std::isfinite(ilcap0)
            || !std::isfinite(iqmax0) || !std::isfinite(ipmax0)
            || !std::isfinite(ipraw0) || !std::isfinite(iqraw0) || !std::isfinite(pord0)
            || !std::isfinite(pref0_system) || !std::isfinite(qtarget0) || !std::isfinite(qref0)
            || !std::isfinite(qext0_port) || !std::isfinite(pfaref0) || !std::isfinite(eq0)
            || !std::isfinite(xpiq0) || !std::isfinite(epiv0) || !std::isfinite(xpiv0)
            || !std::isfinite(qv0) || !std::isfinite(qrate0) || !std::isfinite(vrate0)
            || !std::isfinite(iqbase0) || !std::isfinite(iqraw_check)
            || !std::isfinite(iqcmd_check) || !std::isfinite(ipcmd_check))
        {
          Log::error() << "Reecb: initialization produced a nonfinite value\n";
          return false;
        }
        if (std::abs(qrate0) > INITIALIZATION_TOLERANCE || std::abs(vrate0) > INITIALIZATION_TOLERANCE)
        {
          Log::error() << "Reecb: controller state rate is nonzero at initialization\n";
          return false;
        }
        if (std::abs(iqcmd_check - iqcmd0) > INITIALIZATION_TOLERANCE
            || std::abs(ipcmd_check - ipcmd0) > INITIALIZATION_TOLERANCE)
        {
          Log::error() << "Reecb: current-command limiter reconstruction is inexact\n";
          return false;
        }

        point.variables[VMEAS]  = vmeas0;
        point.variables[PMEAS]  = pmeas0;
        point.variables[XPIQ]   = xpiq0;
        point.variables[XPIV]   = xpiv0;
        point.variables[QV]     = qv0;
        point.variables[PORD]   = pord0;
        point.variables[VT]     = vt0;
        point.variables[VSAFE]  = vmeas_safe0;
        point.variables[SDIP]   = sdip0;
        point.variables[IQV]    = iqv0;
        point.variables[QREF]   = qref0;
        point.variables[EQ]     = eq0;
        point.variables[VPIQ]   = vpiq0;
        point.variables[EPIV]   = epiv0;
        point.variables[RPORD]  = ZERO<RealT>;
        point.variables[ILCAP]  = ilcap0;
        point.variables[IQMAX]  = iqmax0;
        point.variables[IPMAX]  = ipmax0;
        point.variables[IQBASE] = iqbase0;
        point.variables[IQRAW]  = iqraw_check;
        point.signals[PE]       = pe0_system;
        point.signals[QGEN]     = qgen0_system;
        point.signals[QEXT]     = qext0_port;
        point.signals[PFAREF]   = pfaref0;
        point.signals[PREF]     = pref0_system;

        point.vref = vref0;
        return true;
      }

      /**
       * @brief Commit a validated initial point
       *
       * @param[in] point Initial point.
       */
      template <typename scalar_type, typename index_type>
      void Reecb<scalar_type, index_type>::commitInitialPoint(const InitialPoint& point)
      {
        const auto PE     = static_cast<size_t>(ReecbExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecbExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecbExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecbExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecbExternalVariables::PREF);

        auto* y = y_.getData();
        // Preserve the owned IQCMD and IPCMD inputs.
        for (size_t entry = 0; entry < point.variables.size(); ++entry)
        {
          y[entry] = static_cast<ScalarT>(point.variables[entry]);
        }

        if (!Vref0_given_)
        {
          p_.getData()[static_cast<size_t>(ReecbParameters::Vref0)] = point.vref;
        }

        pe_set_     = static_cast<RealT>(point.signals[PE]);
        qgen_set_   = static_cast<RealT>(point.signals[QGEN]);
        qext_set_   = static_cast<RealT>(point.signals[QEXT]);
        pfaref_set_ = static_cast<RealT>(point.signals[PFAREF]);
        pref_set_   = static_cast<RealT>(point.signals[PREF]);

        if (ports_.in.template get<ReecbSignalInputs::qext>())
        {
          ports_.in.template get<ReecbSignalInputs::qext>().writeValue(qext_set_);
        }
        if (ports_.in.template get<ReecbSignalInputs::pfaref>())
        {
          ports_.in.template get<ReecbSignalInputs::pfaref>().writeValue(pfaref_set_);
        }
        if (ports_.in.template get<ReecbSignalInputs::pref>())
        {
          ports_.in.template get<ReecbSignalInputs::pref>().writeValue(pref_set_);
        }

        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));
      }

      /**
       * @brief Identify the differential variables
       *
       * The two measurement filters, two PI states, reactive-current lag, and
       * active-power order carry derivatives; all other rows are algebraic.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VMEAS = static_cast<size_t>(ReecbInternalVariables::VMEAS);
        const auto PMEAS = static_cast<size_t>(ReecbInternalVariables::PMEAS);
        const auto XPIQ  = static_cast<size_t>(ReecbInternalVariables::XPIQ);
        const auto XPIV  = static_cast<size_t>(ReecbInternalVariables::XPIV);
        const auto QV    = static_cast<size_t>(ReecbInternalVariables::QV);
        const auto PORD  = static_cast<size_t>(ReecbInternalVariables::PORD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[PMEAS] = true;
        tag_[XPIQ]  = true;
        tag_[XPIV]  = true;
        tag_[QV]    = true;
        tag_[PORD]  = true;
        return 0;
      }

      /**
       * @brief Set one absolute tolerance for every REECB variable
       *
       * @param[in] rel_tol Solver relative tolerance used as the absolute floor.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::setSignalIndices()
      {
        const auto PE     = static_cast<size_t>(ReecbExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecbExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecbExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecbExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecbExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto pe_port = ports_.in.template get<ReecbSignalInputs::pe>())
        {
          ws_indices_[PE] = pe_port.signalVariableIndex();
        }
        if (auto qgen_port = ports_.in.template get<ReecbSignalInputs::qgen>())
        {
          ws_indices_[QGEN] = qgen_port.signalVariableIndex();
        }
        if (auto qext_port = ports_.in.template get<ReecbSignalInputs::qext>())
        {
          ws_indices_[QEXT] = qext_port.signalVariableIndex();
        }
        if (auto pfaref_port = ports_.in.template get<ReecbSignalInputs::pfaref>())
        {
          ws_indices_[PFAREF] = pfaref_port.signalVariableIndex();
        }
        if (auto pref_port = ports_.in.template get<ReecbSignalInputs::pref>())
        {
          ws_indices_[PREF] = pref_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Evaluate the model residuals
       *
       * Starts from latched values, refreshes attached signals,
       * refreshes terminal-bus voltage, and evaluates the internal residual.
       * REECB contributes no bus residual.
       */
      template <typename scalar_type, typename index_type>
      int Reecb<scalar_type, index_type>::evaluateResidual()
      {
        const auto PE     = static_cast<size_t>(ReecbExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecbExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecbExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecbExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecbExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[PE]     = pe_set_;
        ws[QGEN]   = qgen_set_;
        ws[QEXT]   = qext_set_;
        ws[PFAREF] = pfaref_set_;
        ws[PREF]   = pref_set_;

        if (auto pe_port = ports_.in.template get<ReecbSignalInputs::pe>())
        {
          ws[PE] = pe_port.readSignal();
        }
        if (auto qgen_port = ports_.in.template get<ReecbSignalInputs::qgen>())
        {
          ws[QGEN] = qgen_port.readSignal();
        }
        if (auto qext_port = ports_.in.template get<ReecbSignalInputs::qext>())
        {
          ws[QEXT] = qext_port.readSignal();
        }
        if (auto pfaref_port = ports_.in.template get<ReecbSignalInputs::pfaref>())
        {
          ws[PFAREF] = pfaref_port.readSignal();
        }
        if (auto pref_port = ports_.in.template get<ReecbSignalInputs::pref>())
        {
          ws[PREF] = pref_port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        evaluateInternalResidual(y_.getData(), yp_.getData(), wb, ws, p_.getData(), f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /**
       * @brief Access the optional variable monitor
       *
       * @return Monitor, or nullptr when constructed without model data.
       */
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Reecb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the REECB internal residual
       *
       * Evaluates the residual rows in enum order. Selector masks keep the
       * differentiated path branch-free.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal variable derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws External signal values in their documented port units and bases.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int
      Reecb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const
      {
        const ScalarT* d = p + Utilities::enum_size<ReecbParameters>();

        const ScalarT Trv   = p[static_cast<size_t>(ReecbParameters::Trv)];
        const ScalarT Tp    = p[static_cast<size_t>(ReecbParameters::Tp)];
        const ScalarT Vref0 = p[static_cast<size_t>(ReecbParameters::Vref0)];
        const ScalarT Vdip  = p[static_cast<size_t>(ReecbParameters::Vdip)];
        const ScalarT Vup   = p[static_cast<size_t>(ReecbParameters::Vup)];
        const ScalarT dbd1  = p[static_cast<size_t>(ReecbParameters::dbd1)];
        const ScalarT dbd2  = p[static_cast<size_t>(ReecbParameters::dbd2)];
        const ScalarT kqv   = p[static_cast<size_t>(ReecbParameters::kqv)];
        const ScalarT Iql1  = p[static_cast<size_t>(ReecbParameters::Iql1)];
        const ScalarT Iqh1  = p[static_cast<size_t>(ReecbParameters::Iqh1)];
        const ScalarT Qmax  = p[static_cast<size_t>(ReecbParameters::Qmax)];
        const ScalarT Qmin  = p[static_cast<size_t>(ReecbParameters::Qmin)];
        const ScalarT Kqp   = p[static_cast<size_t>(ReecbParameters::Kqp)];
        const ScalarT Kqi   = p[static_cast<size_t>(ReecbParameters::Kqi)];
        const ScalarT Vmax  = p[static_cast<size_t>(ReecbParameters::Vmax)];
        const ScalarT Vmin  = p[static_cast<size_t>(ReecbParameters::Vmin)];
        const ScalarT Kvp   = p[static_cast<size_t>(ReecbParameters::Kvp)];
        const ScalarT Kvi   = p[static_cast<size_t>(ReecbParameters::Kvi)];
        const ScalarT Tiq   = p[static_cast<size_t>(ReecbParameters::Tiq)];
        const ScalarT Tpord = p[static_cast<size_t>(ReecbParameters::Tpord)];
        const ScalarT dPmax = p[static_cast<size_t>(ReecbParameters::dPmax)];
        const ScalarT dPmin = p[static_cast<size_t>(ReecbParameters::dPmin)];
        const ScalarT Pmax  = p[static_cast<size_t>(ReecbParameters::Pmax)];
        const ScalarT Pmin  = p[static_cast<size_t>(ReecbParameters::Pmin)];
        const ScalarT Imax  = p[static_cast<size_t>(ReecbParameters::Imax)];

        const ScalarT k_base = d[static_cast<size_t>(ReecbDerivedParameters::k_base)];

        const auto VMEAS  = static_cast<size_t>(ReecbInternalVariables::VMEAS);
        const auto PMEAS  = static_cast<size_t>(ReecbInternalVariables::PMEAS);
        const auto XPIQ   = static_cast<size_t>(ReecbInternalVariables::XPIQ);
        const auto XPIV   = static_cast<size_t>(ReecbInternalVariables::XPIV);
        const auto QV     = static_cast<size_t>(ReecbInternalVariables::QV);
        const auto PORD   = static_cast<size_t>(ReecbInternalVariables::PORD);
        const auto VT     = static_cast<size_t>(ReecbInternalVariables::VT);
        const auto VSAFE  = static_cast<size_t>(ReecbInternalVariables::VSAFE);
        const auto SDIP   = static_cast<size_t>(ReecbInternalVariables::SDIP);
        const auto IQV    = static_cast<size_t>(ReecbInternalVariables::IQV);
        const auto QREF   = static_cast<size_t>(ReecbInternalVariables::QREF);
        const auto EQ     = static_cast<size_t>(ReecbInternalVariables::EQ);
        const auto VPIQ   = static_cast<size_t>(ReecbInternalVariables::VPIQ);
        const auto EPIV   = static_cast<size_t>(ReecbInternalVariables::EPIV);
        const auto RPORD  = static_cast<size_t>(ReecbInternalVariables::RPORD);
        const auto ILCAP  = static_cast<size_t>(ReecbInternalVariables::ILCAP);
        const auto IQMAX  = static_cast<size_t>(ReecbInternalVariables::IQMAX);
        const auto IPMAX  = static_cast<size_t>(ReecbInternalVariables::IPMAX);
        const auto IQBASE = static_cast<size_t>(ReecbInternalVariables::IQBASE);
        const auto IQRAW  = static_cast<size_t>(ReecbInternalVariables::IQRAW);
        const auto IQCMD  = static_cast<size_t>(ReecbInternalVariables::IQCMD);
        const auto IPCMD  = static_cast<size_t>(ReecbInternalVariables::IPCMD);

        const auto PE     = static_cast<size_t>(ReecbExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecbExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecbExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecbExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecbExternalVariables::PREF);

        const ScalarT vmeas        = y[VMEAS];
        const ScalarT pmeas        = y[PMEAS];
        const ScalarT xpiq         = y[XPIQ];
        const ScalarT xpiv         = y[XPIV];
        const ScalarT qv           = y[QV];
        const ScalarT pord         = y[PORD];
        const ScalarT vt           = y[VT];
        const ScalarT vsafe        = y[VSAFE];
        const ScalarT sdip         = y[SDIP];
        const ScalarT iqv          = y[IQV];
        const ScalarT qref         = y[QREF];
        const ScalarT eq           = y[EQ];
        const ScalarT vpiq         = y[VPIQ];
        const ScalarT epiv         = y[EPIV];
        const ScalarT rpord        = y[RPORD];
        const ScalarT ilcap        = y[ILCAP];
        const ScalarT iqmax        = y[IQMAX];
        const ScalarT ipmax        = y[IPMAX];
        const ScalarT iqbase       = y[IQBASE];
        const ScalarT iqraw        = y[IQRAW];
        const ScalarT iqcmd_system = y[IQCMD];
        const ScalarT ipcmd_system = y[IPCMD];

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xpiq_dot  = yp[XPIQ];
        const ScalarT xpiv_dot  = yp[XPIV];
        const ScalarT qv_dot    = yp[QV];
        const ScalarT pord_dot  = yp[PORD];

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT pe     = k_base * ws[PE];
        const ScalarT qgen   = k_base * ws[QGEN];
        const ScalarT extref = ws[QEXT];
        const ScalarT pfaref = ws[PFAREF];
        const ScalarT pref   = k_base * ws[PREF];
        const ScalarT iqcmd  = k_base * iqcmd_system;
        const ScalarT ipcmd  = k_base * ipcmd_system;

        const ScalarT verr        = Math::deadband2(Vref0 - vmeas, dbd1, dbd2);
        const ScalarT q_pi_state  = Kqp * eq + xpiq;
        const ScalarT v_pi_state  = Kvp * epiv + xpiv;
        const ScalarT fpord       = (pref - pord) / Tpord;
        // Select before the factored square to avoid 0 * inf on the inactive path.
        const ScalarT high        = k_base * (pq_on_ * ipcmd_system + pq_off_ * iqcmd_system);
        const ScalarT capacity    = sqrtramp(circleSquare(Imax, high));
        const ScalarT iq_limit    = pq_on_ * capacity + pq_off_ * Imax;
        const ScalarT ip_limit    = pq_on_ * Imax + pq_off_ * capacity;
        const ScalarT q_pi_rate   = q_pi_on_ * sdip * Math::antiwindup(q_pi_state, Kqi * eq, Vmin, Vmax);
        const ScalarT v_pi_rate   = q_on_ * sdip * awband(v_pi_state, Kvi * epiv, iq_limit);
        const ScalarT qv_rate     = q_off_ * sdip * (qref / vsafe - qv) / Tiq;
        const ScalarT pord_rate   = sdip * Math::antiwindup(pord, rpord, Pmin, Pmax);
        const ScalarT iqv_target  = Math::clamp(kqv * verr, Iql1, Iqh1);
        // The Volt/VAr channel is a system-base reactive power unless
        // direct-voltage mode selects it as a terminal-voltage reference,
        // which takes no power-base conversion.
        const ScalarT qref_target = q_ref_on_ * (pf_on_ * pmeas * std::tan(pfaref) + pf_off_ * k_base * extref);

        f[VMEAS]  = -vmeas_dot + (vt - vmeas) / Trv;
        f[PMEAS]  = -pmeas_dot + (pe - pmeas) / Tp;
        f[XPIQ]   = -xpiq_dot + q_pi_rate;
        f[XPIV]   = -xpiv_dot + v_pi_rate;
        f[QV]     = -qv_dot + qv_rate;
        f[PORD]   = -pord_dot + pord_rate;
        f[VT]     = -vt * vt + vr * vr + vi * vi;
        f[VSAFE]  = -vsafe + Math::max(vmeas, VMEAS_MINIMUM);
        f[SDIP]   = -sdip + Math::inside(vt, Vdip, Vup);
        f[IQV]    = -iqv + iqv_target;
        f[QREF]   = -qref + qref_target;
        f[EQ]     = -eq + Math::clamp(qref, Qmin, Qmax) - qgen;
        f[VPIQ]   = -vpiq + Math::clamp(q_pi_state, Vmin, Vmax);
        f[EPIV]   = -epiv + q_pi_on_ * vpiq + v_ref_on_ * Math::clamp(extref, Vmin, Vmax) - q_on_ * vmeas;
        f[RPORD]  = -rpord + aslew(fpord, dPmin, dPmax);
        f[ILCAP]  = -ilcap + capacity;
        f[IQMAX]  = -iqmax + iq_limit;
        f[IPMAX]  = -ipmax + ip_limit;
        f[IQBASE] = -iqbase + Math::clamp(v_pi_state, -iq_limit, iq_limit);
        f[IQRAW]  = -iqraw + q_on_ * iqbase + q_off_ * qv + iqv;
        f[IQCMD]  = -iqcmd + Math::clamp(iqraw, -iq_limit, iq_limit);
        f[IPCMD]  = -ipcmd + Math::clamp(pord / vsafe, ZERO<RealT>, ip_limit);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth asymmetric slew-rate limiter
       *
       * @param[in] rate Unconstrained rate.
       * @param[in] lower Negative rate limit.
       * @param[in] upper Positive rate limit.
       * @return Limited rate.
       */
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline scalar_type
      Reecb<scalar_type, index_type>::aslew(ScalarT rate, ScalarT lower, ScalarT upper)
      {
        assert(lower < ZERO<RealT> && ZERO<RealT> < upper);
        return rate
               / (ONE<RealT> + Math::ramp(rate / upper - ONE<RealT>) + Math::ramp(rate / lower - ONE<RealT>));
      }

      /**
       * @brief Smooth anti-windup derivative within a moving symmetric band
       *
       * Math::antiwindup over [-band, band] with a band edge that is an
       * algebraic quantity, so differentiation carries the band's own
       * contributions through the gate.
       *
       * @param[in] state Limited PI state.
       * @param[in] rate Pre-limit derivative of state.
       * @param[in] band Nonnegative symmetric band edge.
       * @return Anti-windup-limited derivative.
       *
       * @todo Fold moving-limit support into Math::antiwindup in CommonMath.
       */
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline scalar_type
      Reecb<scalar_type, index_type>::awband(ScalarT state, ScalarT rate, ScalarT band)
      {
        const ScalarT above_min = Math::above(state, -band);
        const ScalarT below_max = Math::below(state, band);
        return (above_min * below_max + (ONE<RealT> - below_max) * Math::sigmoid(-rate)
                + (ONE<RealT> - above_min) * Math::sigmoid(rate))
               * rate;
      }

      /**
       * @brief Smooth nonnegative root of a current-circle squared radius
       *
       * Softens both the hinge and root so the current-circle row remains
       * differentiable as the circle opens and closes. `std::hypot` avoids
       * squaring a large argument.
       *
       * @tparam ValueT Differentiable scalar or plain real.
       * @param[in] x Argument.
       * @return Softened off-axis current on the component base.
       */
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline ValueT
      Reecb<scalar_type, index_type>::sqrtramp(ValueT x)
      {
        const RealT  root_width = ONE<RealT> / Math::MU<RealT>;
        const ValueT hinged     = HALF<RealT> * (x + std::hypot(x, CURRENT_CIRCLE_KNEE));
        // Divide through by MU to avoid overflow for large finite circles.
        return hinged / std::sqrt(hinged + root_width * root_width);
      }

      /**
       * @brief Compute a difference of squares without overflowing its sum
       *
       * @param[in] limit Total-current limit on the component base.
       * @param[in] high Priority-axis current on the component base.
       * @return @f$limit^2-high^2@f$.
       */
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline ValueT
      Reecb<scalar_type, index_type>::circleSquare(ValueT limit, ValueT high)
      {
        return ((HALF<RealT> * limit - HALF<RealT> * high)
                * (HALF<RealT> * limit + HALF<RealT> * high))
               * FOUR<RealT>;
      }

      /**
       * @brief Read parameters from model data
       *
       * Omitted optional parameters retain their documented defaults. Invalid
       * values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Reecb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Reecb");

        // A missing rating leaves the zero component base that verify() rejects

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Params::mva)] = reader.readReal(Params::mva).value_or(ZERO<RealT>);

        PfFlag_                               = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_                                = reader.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_                                = reader.readBool(Params::QFlag).value_or(QFlag_);
        Pqflag_                               = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        p[static_cast<size_t>(Params::Trv)]   = reader.readNonNegative(Params::Trv).value_or(0.02);
        p[static_cast<size_t>(Params::Tp)]    = reader.readNonNegative(Params::Tp).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Vref0)] = reader.readReal(Params::Vref0).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Vdip)]  = reader.readReal(Params::Vdip).value_or(0.85);
        p[static_cast<size_t>(Params::Vup)]   = reader.readReal(Params::Vup).value_or(1.15);
        p[static_cast<size_t>(Params::dbd1)]  = reader.readReal(Params::dbd1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::dbd2)]  = reader.readReal(Params::dbd2).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::kqv)]   = reader.readReal(Params::kqv).value_or(5.0);
        p[static_cast<size_t>(Params::Iql1)]  = reader.readReal(Params::Iql1).value_or(-1.1);
        p[static_cast<size_t>(Params::Iqh1)]  = reader.readReal(Params::Iqh1).value_or(1.1);
        p[static_cast<size_t>(Params::Qmax)]  = reader.readReal(Params::Qmax).value_or(0.436);
        p[static_cast<size_t>(Params::Qmin)]  = reader.readReal(Params::Qmin).value_or(-0.436);
        p[static_cast<size_t>(Params::Kqp)]   = reader.readReal(Params::Kqp).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Kqi)]   = reader.readReal(Params::Kqi).value_or(0.1);
        p[static_cast<size_t>(Params::Vmax)]  = reader.readReal(Params::Vmax).value_or(1.1);
        p[static_cast<size_t>(Params::Vmin)]  = reader.readReal(Params::Vmin).value_or(0.9);
        p[static_cast<size_t>(Params::Kvp)]   = reader.readReal(Params::Kvp).value_or(18.0);
        p[static_cast<size_t>(Params::Kvi)]   = reader.readReal(Params::Kvi).value_or(5.0);
        p[static_cast<size_t>(Params::Tiq)]   = reader.readNonNegative(Params::Tiq).value_or(0.02);
        p[static_cast<size_t>(Params::Tpord)] = reader.readNonNegative(Params::Tpord).value_or(0.02);
        p[static_cast<size_t>(Params::dPmax)] = reader.readReal(Params::dPmax).value_or(99.0);
        p[static_cast<size_t>(Params::dPmin)] = reader.readReal(Params::dPmin).value_or(-99.0);
        p[static_cast<size_t>(Params::Pmax)]  = reader.readReal(Params::Pmax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::Pmin)]  = reader.readReal(Params::Pmin).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Imax)]  = reader.readReal(Params::Imax).value_or(1.3);

        if (PfFlag_ && QFlag_)
        {
          Log::warning() << "Reecb: PfFlag and QFlag are both enabled; "
                         << "this is an atypical control configuration\n";
        }

        Vref0_given_ = reader.readReal(Params::Vref0).has_value();

        pf_on_    = static_cast<RealT>(PfFlag_);
        pf_off_   = ONE<RealT> - pf_on_;
        q_on_     = static_cast<RealT>(QFlag_);
        q_off_    = ONE<RealT> - q_on_;
        q_pi_on_  = static_cast<RealT>(QFlag_ && VFlag_);
        v_ref_on_ = static_cast<RealT>(QFlag_ && !VFlag_);
        q_ref_on_ = ONE<RealT> - v_ref_on_;
        pq_on_    = static_cast<RealT>(Pqflag_);
        pq_off_   = ONE<RealT> - pq_on_;

        if (p[static_cast<size_t>(ReecbParameters::Trv)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(ReecbParameters::Tp)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(ReecbParameters::Tiq)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(ReecbParameters::Tpord)] < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        setDerivedParameters(p);
      }

      /**
       * @brief Raise the time constants to their minimum
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Reecb<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        const ScalarT minimum{TIME_CONSTANT_MINIMUM};
        p[static_cast<size_t>(ReecbParameters::Trv)]   = std::max(p[static_cast<size_t>(ReecbParameters::Trv)], minimum);
        p[static_cast<size_t>(ReecbParameters::Tp)]    = std::max(p[static_cast<size_t>(ReecbParameters::Tp)], minimum);
        p[static_cast<size_t>(ReecbParameters::Tiq)]   = std::max(p[static_cast<size_t>(ReecbParameters::Tiq)], minimum);
        p[static_cast<size_t>(ReecbParameters::Tpord)] = std::max(p[static_cast<size_t>(ReecbParameters::Tpord)], minimum);

        ScalarT* d = p + Utilities::enum_size<ReecbParameters>();

        d[static_cast<size_t>(ReecbDerivedParameters::k_base)] = this->toComponentBase(ONE<RealT>, p[static_cast<size_t>(ReecbParameters::mva)]);
      }

      /**
       * @brief Bind monitor selections to REECB internal states
       */
      template <typename scalar_type, typename index_type>
      void Reecb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReecbInternalVariables::IQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReecbInternalVariables::IPCMD)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(ReecbInternalVariables::VMEAS)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(ReecbInternalVariables::PMEAS)]; });
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Reecb<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Reecb: any of Trv, Tp, Tiq, or Tpord below "
                       << TIME_CONSTANT_MINIMUM
                       << " s is raised to that floor to keep the controller lags well posed\n";
      }

      /**
       * @brief Evaluate log(1 - exp(-x)) accurately for positive x
       *
       * The small-x hyperbolic form avoids cancellation; the large-x form uses
       * log1p. The algebraically equivalent branches agree in value and first
       * derivative at x = log(2).
       *
       * @param[in] x Strictly positive argument.
       * @return Numerically stable value of log(1 - exp(-x)).
       * @pre `x > 0`.
       * @warning This function contains conditional branching and as such can
       * be used in initialization methods but not in residual evaluation.
       */
      template <typename scalar_type, typename index_type>
      typename Reecb<scalar_type, index_type>::RealT
      Reecb<scalar_type, index_type>::logOneMinusExp(RealT x)
      {
        static constexpr auto log_two = std::numbers::ln2_v<RealT>;

        if (x < log_two)
        {
          return log_two - HALF<RealT> * x + std::log(std::sinh(HALF<RealT> * x));
        }
        return std::log1p(-std::exp(-x));
      }

      /**
       * @brief Recover the input that produces a requested smooth-clamp output
       *
       * Exact bounds use a finite offset derived from the initialization
       * tolerance; collapsed bounds are reproduced directly.
       *
       * @param[in] output Requested output.
       * @param[in] lower Lower smooth-clamp limit.
       * @param[in] upper Upper smooth-clamp limit.
       * @param[out] input Recovered clamp input on success.
       * @return true when a finite admissible input was recovered.
       * @warning This function contains conditional branching and as such can
       * be used in initialization methods but not in residual evaluation.
       */
      template <typename scalar_type, typename index_type>
      bool Reecb<scalar_type, index_type>::iclamp(RealT output, RealT lower, RealT upper, RealT& input) const
      {
        if (!std::isfinite(output) || !std::isfinite(lower) || !std::isfinite(upper) || lower > upper
            || output < lower - INITIALIZATION_TOLERANCE || output > upper + INITIALIZATION_TOLERANCE)
        {
          return false;
        }

        output = std::clamp(output, lower, upper);
        if (upper == lower)
        {
          input = lower;
          return true;
        }

        const RealT mu     = Math::MU<RealT>;
        const RealT offset = -std::log(std::expm1(mu * HALF<RealT> * INITIALIZATION_TOLERANCE)) / mu;
        if (output == lower)
        {
          input = lower - offset;
          return true;
        }
        if (output == upper)
        {
          input = upper + offset;
          return true;
        }

        const RealT a = mu * (output - lower);
        const RealT b = mu * (upper - output);
        input         = lower + (a + logOneMinusExp(a) - logOneMinusExp(b)) / mu;
        return std::isfinite(input);
      }

      /**
       * @brief Access the terminal-bus real voltage component
       *
       * @return Mutable reference to the bus real voltage state.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Reecb<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      /**
       * @brief Access the terminal-bus imaginary voltage component
       *
       * @return Mutable reference to the bus imaginary voltage state.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Reecb<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
