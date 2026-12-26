/**
 * @file RepcaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCA phasor-dynamics plant-control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <format>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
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
      /// Logger used for REPCA diagnostics.
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct REPCA from model data
       *
       * @param[in] data Model parameters and monitor selections.
       */
      template <typename scalar_type, typename index_type>
      Repca<scalar_type, index_type>::Repca(const ModelDataT& data)
        : ComponentT(std::type_identity<Repca>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
      }

      /**
       * @brief Destroy the plant controller and its optional variable monitor.
       */
      template <typename scalar_type, typename index_type>
      Repca<scalar_type, index_type>::~Repca()
      {
      }

      /**
       * @brief Set the component ID
       *
       * @param[in] component_id Identifier assigned by the system model.
       */
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate model vectors and wire assigned command outputs
       *
       * Sizes the state, residual, bus, and signal-interface buffers, initializes
       * identity index maps, and points assigned `qext` and `pext` nodes at
       * the internal system-base states that REPCA publishes. Repeated
       * allocation reuses the existing model vectors and signal links.
       */
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::allocate()
      {
        const auto QEXT = static_cast<size_t>(RepcaInternalVariables::QEXT);
        const auto PEXT = static_cast<size_t>(RepcaInternalVariables::PEXT);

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

        const auto signal_size = Utilities::enum_size<RepcaExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<RepcaSignalOutputs::qext>())
        {
          port.link(&y[QEXT], &(this->getVariableIndex(static_cast<IdxT>(QEXT))));
        }

        if (auto port = ports_.out.template get<RepcaSignalOutputs::pext>())
        {
          port.link(&y[PEXT], &(this->getVariableIndex(static_cast<IdxT>(PEXT))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REPCA configuration
       *
       * Checks static parameter relationships, system/component bases and
       * both conversion ratios, the regulated bus, required measurement
       * signals, and attached optional reference signals. Command-output
       * assignment is optional.
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repca<scalar_type, index_type>::verify() const
      {
        const ScalarT* p = p_.getData();

        const RealT dbdlow   = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::dbdlow)]);
        const RealT dbdupper = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::dbdupper)]);
        const RealT emax     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::emax)]);
        const RealT emin     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::emin)]);
        const RealT Kp       = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Kp)]);
        const RealT Qmax     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Qmax)]);
        const RealT Qmin     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Qmin)]);
        const RealT fdbd1    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::fdbd1)]);
        const RealT fdbd2    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::fdbd2)]);
        const RealT Ddn      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Ddn)]);
        const RealT Dup      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Dup)]);
        const RealT femax    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::femax)]);
        const RealT femin    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::femin)]);
        const RealT Kpg      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Kpg)]);
        const RealT Pmax     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Pmax)]);
        const RealT Pmin     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Pmin)]);
        const RealT mva      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::mva)]);

        Model::ConfigurationChecks checks("Repca");

        bus_ports_.verify(checks);

        const bool valid_component_base = std::isfinite(mva)
                                          && mva > ZERO<RealT>;
        const bool valid_system_base = std::isfinite(va_system_base_)
                                       && va_system_base_ > ZERO<RealT>;
        checks.check(valid_component_base,
                     "mva must define a finite positive component power base");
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

        checks.check(Kp >= ZERO<RealT>, "Kp must be non-negative");
        checks.check(Kpg >= ZERO<RealT>, "Kpg must be non-negative");
        checks.check(dbdlow <= ZERO<RealT> && ZERO<RealT> <= dbdupper,
                     "dbdlow <= 0 <= dbdupper is required");
        checks.check(emin <= ZERO<RealT> && ZERO<RealT> <= emax,
                     "emin <= 0 <= emax is required");
        checks.check(Qmin <= Qmax, "Qmin must be less than or equal to Qmax");
        checks.check(fdbd1 <= ZERO<RealT> && ZERO<RealT> <= fdbd2,
                     "fdbd1 <= 0 <= fdbd2 is required");
        checks.check(Ddn >= ZERO<RealT>, "Ddn must be non-negative");
        checks.check(Dup >= ZERO<RealT>, "Dup must be non-negative");
        checks.check(femin <= ZERO<RealT> && ZERO<RealT> <= femax,
                     "femin <= 0 <= femax is required");
        checks.check(Pmin <= Pmax, "Pmin must be less than or equal to Pmax");

        auto check_required_signal = [&]<RepcaSignalInputs variable>(const char* name)
        {
          if (!ports_.in.template get<variable>().connected())
          {
            checks.fail(std::format("{} signal is required", name));
          }
          else if (!ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_required_signal.template operator()<RepcaSignalInputs::ir>("ir");
        check_required_signal.template operator()<RepcaSignalInputs::ii>("ii");
        check_required_signal.template operator()<RepcaSignalInputs::p>("p");
        check_required_signal.template operator()<RepcaSignalInputs::q>("q");

        auto check_optional_signal = [&]<RepcaSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected()
              && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_optional_signal.template operator()<RepcaSignalInputs::vref>("vref");
        check_optional_signal.template operator()<RepcaSignalInputs::pref>("pref");
        check_optional_signal.template operator()<RepcaSignalInputs::qref>("qref");
        check_optional_signal.template operator()<RepcaSignalInputs::freq>("freq");
        check_optional_signal.template operator()<RepcaSignalInputs::freqref>("freqref");

        return checks;
      }

      /**
       * @brief Initialize REPCA from the initial plant commands
       *
       * Reads the required bus and measurement ports, preserves the initial
       * system-base `qext` value and, when frequency control is enabled, `pext`,
       * reconstructs the steady controller state, and publishes the resolved
       * optional references.
       *
       * @pre allocate() has completed.
       * @pre verify() reports a valid parameter and port configuration.
       * @pre `qext` and, when frequency control is enabled, `pext` contain the
       *      initial plant commands.
       *
       * @post On failure, states, derivatives, latches, and signal values
       *       are unchanged.
       *
       * @return 0 on success; nonzero when allocation, configuration, initial-
       *         value, candidate, or steady-state checks fail.
       */
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::initialize()
      {
        const ScalarT* p = p_.getData();

        const RealT Vfrz     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Vfrz)]);
        const RealT Rc       = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Rc)]);
        const RealT Xc       = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Xc)]);
        const RealT Kc       = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Kc)]);
        const RealT dbdlow   = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::dbdlow)]);
        const RealT dbdupper = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::dbdupper)]);
        const RealT emax     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::emax)]);
        const RealT emin     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::emin)]);
        const RealT Kp       = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Kp)]);
        const RealT Qmax     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Qmax)]);
        const RealT Qmin     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Qmin)]);
        const RealT fdbd1    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::fdbd1)]);
        const RealT fdbd2    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::fdbd2)]);
        const RealT Ddn      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Ddn)]);
        const RealT Dup      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Dup)]);
        const RealT femax    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::femax)]);
        const RealT femin    = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::femin)]);
        const RealT Kpg      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Kpg)]);
        const RealT Pmax     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Pmax)]);
        const RealT Pmin     = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::Pmin)]);
        const RealT mva      = static_cast<RealT>(p[static_cast<size_t>(RepcaParameters::mva)]);

        const auto VMEAS  = static_cast<size_t>(RepcaInternalVariables::VMEAS);
        const auto QMEAS  = static_cast<size_t>(RepcaInternalVariables::QMEAS);
        const auto XQPI   = static_cast<size_t>(RepcaInternalVariables::XQPI);
        const auto XQLAG  = static_cast<size_t>(RepcaInternalVariables::XQLAG);
        const auto PMEAS  = static_cast<size_t>(RepcaInternalVariables::PMEAS);
        const auto XPPI   = static_cast<size_t>(RepcaInternalVariables::XPPI);
        const auto PREF   = static_cast<size_t>(RepcaInternalVariables::PREF);
        const auto V      = static_cast<size_t>(RepcaInternalVariables::V);
        const auto VLDC   = static_cast<size_t>(RepcaInternalVariables::VLDC);
        const auto VDROOP = static_cast<size_t>(RepcaInternalVariables::VDROOP);
        const auto VCTRL  = static_cast<size_t>(RepcaInternalVariables::VCTRL);
        const auto SFRZ   = static_cast<size_t>(RepcaInternalVariables::SFRZ);
        const auto ERQ    = static_cast<size_t>(RepcaInternalVariables::ERQ);
        const auto ERQDB  = static_cast<size_t>(RepcaInternalVariables::ERQDB);
        const auto ERQLIM = static_cast<size_t>(RepcaInternalVariables::ERQLIM);
        const auto QPI    = static_cast<size_t>(RepcaInternalVariables::QPI);
        const auto QEXT   = static_cast<size_t>(RepcaInternalVariables::QEXT);
        const auto EF     = static_cast<size_t>(RepcaInternalVariables::EF);
        const auto EP     = static_cast<size_t>(RepcaInternalVariables::EP);
        const auto EPLIM  = static_cast<size_t>(RepcaInternalVariables::EPLIM);
        const auto PPI    = static_cast<size_t>(RepcaInternalVariables::PPI);
        const auto PEXT   = static_cast<size_t>(RepcaInternalVariables::PEXT);

        if (!allocated_)
        {
          Log::error() << "Repca: allocate must complete before initialize\n";
          return 1;
        }

        if (!this->verifyAndLog())
        {
          Log::error() << "Repca: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT qext0_system = y[QEXT];
        const ScalarT pext0_system = y[PEXT];
        const ScalarT qext0        = this->toComponentBase(qext0_system, mva);
        const ScalarT pext0        = this->toComponentBase(pext0_system, mva);

        const ScalarT vr = Vr();
        const ScalarT vi = Vi();
        const ScalarT ir_system =
            ports_.in.template get<RepcaSignalInputs::ir>().readSignal();
        const ScalarT ii_system =
            ports_.in.template get<RepcaSignalInputs::ii>().readSignal();
        const ScalarT p_system =
            ports_.in.template get<RepcaSignalInputs::p>().readSignal();
        const ScalarT q_system =
            ports_.in.template get<RepcaSignalInputs::q>().readSignal();
        const ScalarT ir   = this->toComponentBase(ir_system, mva);
        const ScalarT ii   = this->toComponentBase(ii_system, mva);
        ScalarT       freq = static_cast<ScalarT>(ONE<RealT>);
        if (auto freq_port = ports_.in.template get<RepcaSignalInputs::freq>())
        {
          freq = freq_port.readSignal();
        }

        auto is_finite = [](ScalarT value)
        {
          return std::isfinite(static_cast<RealT>(value));
        };
        if (!is_finite(vr) || !is_finite(vi) || !is_finite(ir_system)
            || !is_finite(ii_system) || !is_finite(p_system)
            || !is_finite(q_system) || !is_finite(freq) || !is_finite(qext0)
            || (Freqflag_ && !is_finite(pext0)))
        {
          Log::error() << "Repca: initial bus, signal, and command values must be finite\n";
          return 1;
        }

        const ScalarT pbranch = this->toComponentBase(p_system, mva);
        const ScalarT qbranch = this->toComponentBase(q_system, mva);

        const ScalarT vldc_r = vr - Rc * ir + Xc * ii;
        const ScalarT vldc_i = vi - Rc * ii - Xc * ir;

        const ScalarT v0      = std::sqrt(vr * vr + vi * vi);
        const ScalarT vldc0   = std::sqrt(vldc_r * vldc_r + vldc_i * vldc_i);
        const ScalarT vdroop0 = v0 + Kc * qbranch;
        const ScalarT vctrl0  = vcomp_on_ * vldc0 + vcomp_off_ * vdroop0;
        const ScalarT vmeas0  = vctrl0;
        const ScalarT qmeas0  = qbranch;
        const ScalarT pmeas0  = pbranch;
        const ScalarT sfrz0   = Math::above(v0, Vfrz);

        const ScalarT zero = static_cast<ScalarT>(ZERO<RealT>);
        ScalarT       erq0{};
        ScalarT       erqdb0{};
        if (!invertClamp(zero, emin, emax, erqdb0)
            || !invertDeadband(erqdb0, dbdlow, dbdupper, erq0))
        {
          Log::error() << "Repca: reactive error blocks have no finite steady input\n";
          return 1;
        }
        const ScalarT erqlim0 = zero;
        const ScalarT qpi0    = qext0;
        const ScalarT xqlag0  = qpi0;

        ScalarT qpi_input0{};
        if (!invertClamp(qpi0, Qmin, Qmax, qpi_input0))
        {
          Log::error() << "Repca: initial reactive PI output cannot be reproduced within [Qmin, Qmax]\n";
          return 1;
        }
        const ScalarT xqpi0 = qpi_input0 - Kp * erqlim0;

        ScalarT frequency_error0{};
        ScalarT ep0{};
        if (!invertDeadband(zero, fdbd1, fdbd2, frequency_error0)
            || !invertClamp(zero, femin, femax, ep0))
        {
          Log::error() << "Repca: active error blocks have no finite steady input\n";
          return 1;
        }
        const ScalarT ef0    = zero;
        const ScalarT pfreq0 = droop(ef0, ScalarT{Ddn}, ScalarT{Dup});
        const ScalarT eplim0 = zero;
        const ScalarT pref0  = Freqflag_ ? pext0 : pmeas0;
        const ScalarT ppi0   = pref0;

        ScalarT ppi_input0{};
        if (!invertClamp(ppi0, Pmin, Pmax, ppi_input0))
        {
          Log::error() << "Repca: initial active PI output cannot be reproduced within [Pmin, Pmax]\n";
          return 1;
        }
        const ScalarT xppi0 = ppi_input0 - Kpg * eplim0;

        const ScalarT pext_output0 = Freqflag_ ? pext0_system : zero;
        const ScalarT freqref0     = freq + frequency_error0;
        ScalarT       vref0        = vmeas0;
        ScalarT       qref0_system = q_system;
        if (RefFlag_)
        {
          vref0 += erq0;
        }
        else
        {
          qref0_system = this->toSystemBase(qmeas0 + erq0, mva);
        }
        const ScalarT pref0_system = p_system + this->toSystemBase(ep0 - pfreq0, mva);

        const bool candidates_are_finite =
            is_finite(qext0_system)
            && (!Freqflag_ || is_finite(pext0_system))
            && is_finite(qext0)
            && (!Freqflag_ || is_finite(pext0))
            && is_finite(pbranch)
            && is_finite(qbranch)
            && is_finite(vldc_r)
            && is_finite(vldc_i)
            && is_finite(v0)
            && is_finite(vldc0)
            && is_finite(vdroop0)
            && is_finite(vctrl0)
            && is_finite(vmeas0)
            && is_finite(qmeas0)
            && is_finite(pmeas0)
            && is_finite(sfrz0)
            && is_finite(erq0)
            && is_finite(erqdb0)
            && is_finite(erqlim0)
            && is_finite(qpi0)
            && is_finite(xqlag0)
            && is_finite(qpi_input0)
            && is_finite(xqpi0)
            && is_finite(ef0)
            && is_finite(pfreq0)
            && is_finite(ep0)
            && is_finite(eplim0)
            && is_finite(pref0)
            && is_finite(ppi0)
            && is_finite(ppi_input0)
            && is_finite(xppi0)
            && is_finite(pext_output0)
            && is_finite(freqref0)
            && is_finite(vref0)
            && is_finite(qref0_system)
            && is_finite(pref0_system);
        if (!candidates_are_finite)
        {
          Log::error() << "Repca: derived initial values must be finite\n";
          return 1;
        }

        y[VMEAS]  = vmeas0;
        y[QMEAS]  = qmeas0;
        y[XQPI]   = xqpi0;
        y[XQLAG]  = xqlag0;
        y[PMEAS]  = pmeas0;
        y[XPPI]   = xppi0;
        y[PREF]   = pref0;
        y[V]      = v0;
        y[VLDC]   = vldc0;
        y[VDROOP] = vdroop0;
        y[VCTRL]  = vctrl0;
        y[SFRZ]   = sfrz0;
        y[ERQ]    = erq0;
        y[ERQDB]  = erqdb0;
        y[ERQLIM] = erqlim0;
        y[QPI]    = qpi0;
        y[QEXT]   = qext0_system;
        y[EF]     = ef0;
        y[EP]     = ep0;
        y[EPLIM]  = eplim0;
        y[PPI]    = ppi0;
        y[PEXT]   = pext_output0;

        freqref_set_ = static_cast<RealT>(freqref0);
        vref_set_    = static_cast<RealT>(vref0);
        qref_set_    = static_cast<RealT>(qref0_system);
        pref_set_    = static_cast<RealT>(pref0_system);

        if (auto vref_port = ports_.in.template get<RepcaSignalInputs::vref>())
        {
          vref_port.writeValue(vref_set_);
        }
        if (auto pref_port = ports_.in.template get<RepcaSignalInputs::pref>())
        {
          pref_port.writeValue(pref_set_);
        }
        if (auto qref_port = ports_.in.template get<RepcaSignalInputs::qref>())
        {
          qref_port.writeValue(qref_set_);
        }
        if (auto freqref_port = ports_.in.template get<RepcaSignalInputs::freqref>())
        {
          freqref_port.writeValue(freqref_set_);
        }

        if (Freqflag_
            && (Ddn != ZERO<RealT> || Dup != ZERO<RealT>)
            && !ports_.in.template get<RepcaSignalInputs::freq>())
        {
          Log::warning() << "Repca: Freqflag is enabled without a freq signal; "
                            "frequency remains nominal and cannot track bus-frequency deviations\n";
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
       *
       * The voltage and power filters, reactive PI and lead-lag states, and
       * active PI and command-lag states carry derivatives; every other
       * internal variable is algebraic.
       */
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VMEAS = static_cast<size_t>(RepcaInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepcaInternalVariables::QMEAS);
        const auto XQPI  = static_cast<size_t>(RepcaInternalVariables::XQPI);
        const auto XQLAG = static_cast<size_t>(RepcaInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepcaInternalVariables::PMEAS);
        const auto XPPI  = static_cast<size_t>(RepcaInternalVariables::XPPI);
        const auto PREF  = static_cast<size_t>(RepcaInternalVariables::PREF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[QMEAS] = true;
        tag_[XQPI]  = true;
        tag_[XQLAG] = true;
        tag_[PMEAS] = true;
        tag_[XPPI]  = true;
        tag_[PREF]  = true;
        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * REPCA variables are dimensionless per-unit signals and controller
       * states of the same order, so they share the relative tolerance as
       * their absolute floor.
       *
       * @param[in] rel_tol Solver relative tolerance.
       */
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(RepcaExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcaExternalVariables::II);
        const auto P       = static_cast<size_t>(RepcaExternalVariables::P);
        const auto Q       = static_cast<size_t>(RepcaExternalVariables::Q);
        const auto FREQ    = static_cast<size_t>(RepcaExternalVariables::FREQ);
        const auto VREF    = static_cast<size_t>(RepcaExternalVariables::VREF);
        const auto PREF    = static_cast<size_t>(RepcaExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(RepcaExternalVariables::QREF);
        const auto FREQREF = static_cast<size_t>(RepcaExternalVariables::FREQREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        ws_indices_[IR] = ports_.in.template get<RepcaSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II] = ports_.in.template get<RepcaSignalInputs::ii>().signalVariableIndex();
        ws_indices_[P]  = ports_.in.template get<RepcaSignalInputs::p>().signalVariableIndex();
        ws_indices_[Q]  = ports_.in.template get<RepcaSignalInputs::q>().signalVariableIndex();
        if (auto freq_port = ports_.in.template get<RepcaSignalInputs::freq>())
        {
          ws_indices_[FREQ] = freq_port.signalVariableIndex();
        }
        if (auto vref_port = ports_.in.template get<RepcaSignalInputs::vref>())
        {
          ws_indices_[VREF] = vref_port.signalVariableIndex();
        }
        if (auto pref_port = ports_.in.template get<RepcaSignalInputs::pref>())
        {
          ws_indices_[PREF] = pref_port.signalVariableIndex();
        }
        if (auto qref_port = ports_.in.template get<RepcaSignalInputs::qref>())
        {
          ws_indices_[QREF] = qref_port.signalVariableIndex();
        }
        if (auto freqref_port = ports_.in.template get<RepcaSignalInputs::freqref>())
        {
          ws_indices_[FREQREF] = freqref_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Evaluate the REPCA-owned residual rows
       *
       * Refreshes required bus and measurement inputs, starts optional
       * references from the values latched by initialize(), then overwrites
       * them from attached signals. REPCA contributes no bus residual.
       */
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(RepcaExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcaExternalVariables::II);
        const auto P       = static_cast<size_t>(RepcaExternalVariables::P);
        const auto Q       = static_cast<size_t>(RepcaExternalVariables::Q);
        const auto FREQ    = static_cast<size_t>(RepcaExternalVariables::FREQ);
        const auto VREF    = static_cast<size_t>(RepcaExternalVariables::VREF);
        const auto PREF    = static_cast<size_t>(RepcaExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(RepcaExternalVariables::QREF);
        const auto FREQREF = static_cast<size_t>(RepcaExternalVariables::FREQREF);

        auto* ws = ws_.getData();

        ws[VREF]    = vref_set_;
        ws[PREF]    = pref_set_;
        ws[QREF]    = qref_set_;
        ws[FREQ]    = static_cast<ScalarT>(ONE<RealT>);
        ws[FREQREF] = freqref_set_;

        ws[IR] = ports_.in.template get<RepcaSignalInputs::ir>().readSignal();
        ws[II] = ports_.in.template get<RepcaSignalInputs::ii>().readSignal();
        ws[P]  = ports_.in.template get<RepcaSignalInputs::p>().readSignal();
        ws[Q]  = ports_.in.template get<RepcaSignalInputs::q>().readSignal();
        if (auto freq_port = ports_.in.template get<RepcaSignalInputs::freq>())
        {
          ws[FREQ] = freq_port.readSignal();
        }

        if (auto vref_port = ports_.in.template get<RepcaSignalInputs::vref>())
        {
          ws[VREF] = vref_port.readSignal();
        }
        if (auto pref_port = ports_.in.template get<RepcaSignalInputs::pref>())
        {
          ws[PREF] = pref_port.readSignal();
        }
        if (auto qref_port = ports_.in.template get<RepcaSignalInputs::qref>())
        {
          ws[QREF] = qref_port.readSignal();
        }
        if (auto freqref_port = ports_.in.template get<RepcaSignalInputs::freqref>())
        {
          ws[FREQREF] = freqref_port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, p_.getData(), f);
        f_.setDataUpdated();
        return 0;
      }

      /**
       * @brief Access the configured monitor
       *
       * @return Monitor for this model, or nullptr when constructed without data.
       */
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Repca<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the REPCA internal residual
       *
       * Evaluates seven differential and fifteen algebraic rows in enum order.
       * Precomputed mode masks keep the differentiated path branch- and
       * loop-free with a fixed dependency structure.
       *
       * @param[in] y Internal variables in `RepcaInternalVariables` order and
       *              on the bases documented by their enums.
       * @param[in] yp Internal derivatives in the same enum order and bases.
       * @param[in] wb Regulated-bus real and imaginary voltage components.
       * @param[in] ws External signals in `RepcaExternalVariables` order.
       * @param[out] f Caller-provided residual output buffer in
       *               `RepcaInternalVariables` order.
       */
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int
      Repca<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const
      {
        const ScalarT* d = p + Utilities::enum_size<RepcaParameters>();

        const ScalarT Tfltr    = p[static_cast<size_t>(RepcaParameters::Tfltr)];
        const ScalarT Vfrz     = p[static_cast<size_t>(RepcaParameters::Vfrz)];
        const ScalarT Rc       = p[static_cast<size_t>(RepcaParameters::Rc)];
        const ScalarT Xc       = p[static_cast<size_t>(RepcaParameters::Xc)];
        const ScalarT Kc       = p[static_cast<size_t>(RepcaParameters::Kc)];
        const ScalarT dbdlow   = p[static_cast<size_t>(RepcaParameters::dbdlow)];
        const ScalarT dbdupper = p[static_cast<size_t>(RepcaParameters::dbdupper)];
        const ScalarT emax     = p[static_cast<size_t>(RepcaParameters::emax)];
        const ScalarT emin     = p[static_cast<size_t>(RepcaParameters::emin)];
        const ScalarT Kp       = p[static_cast<size_t>(RepcaParameters::Kp)];
        const ScalarT Qmax     = p[static_cast<size_t>(RepcaParameters::Qmax)];
        const ScalarT Qmin     = p[static_cast<size_t>(RepcaParameters::Qmin)];
        const ScalarT Tft      = p[static_cast<size_t>(RepcaParameters::Tft)];
        const ScalarT Tfv      = p[static_cast<size_t>(RepcaParameters::Tfv)];
        const ScalarT Tp       = p[static_cast<size_t>(RepcaParameters::Tp)];
        const ScalarT fdbd1    = p[static_cast<size_t>(RepcaParameters::fdbd1)];
        const ScalarT fdbd2    = p[static_cast<size_t>(RepcaParameters::fdbd2)];
        const ScalarT Ddn      = p[static_cast<size_t>(RepcaParameters::Ddn)];
        const ScalarT Dup      = p[static_cast<size_t>(RepcaParameters::Dup)];
        const ScalarT femax    = p[static_cast<size_t>(RepcaParameters::femax)];
        const ScalarT femin    = p[static_cast<size_t>(RepcaParameters::femin)];
        const ScalarT Kpg      = p[static_cast<size_t>(RepcaParameters::Kpg)];
        const ScalarT Pmax     = p[static_cast<size_t>(RepcaParameters::Pmax)];
        const ScalarT Pmin     = p[static_cast<size_t>(RepcaParameters::Pmin)];
        const ScalarT Tlag     = p[static_cast<size_t>(RepcaParameters::Tlag)];
        const ScalarT mva      = p[static_cast<size_t>(RepcaParameters::mva)];

        const ScalarT q_feedback_gain = d[static_cast<size_t>(RepcaDerivedParameters::q_feedback_gain)];
        const ScalarT q_integral_gain = d[static_cast<size_t>(RepcaDerivedParameters::q_integral_gain)];
        const ScalarT p_feedback_gain = d[static_cast<size_t>(RepcaDerivedParameters::p_feedback_gain)];
        const ScalarT p_integral_gain = d[static_cast<size_t>(RepcaDerivedParameters::p_integral_gain)];

        const auto VMEAS      = static_cast<size_t>(RepcaInternalVariables::VMEAS);
        const auto QMEAS      = static_cast<size_t>(RepcaInternalVariables::QMEAS);
        const auto XQPI       = static_cast<size_t>(RepcaInternalVariables::XQPI);
        const auto XQLAG      = static_cast<size_t>(RepcaInternalVariables::XQLAG);
        const auto PMEAS      = static_cast<size_t>(RepcaInternalVariables::PMEAS);
        const auto XPPI       = static_cast<size_t>(RepcaInternalVariables::XPPI);
        const auto PREF_STATE = static_cast<size_t>(RepcaInternalVariables::PREF);
        const auto V          = static_cast<size_t>(RepcaInternalVariables::V);
        const auto VLDC       = static_cast<size_t>(RepcaInternalVariables::VLDC);
        const auto VDROOP     = static_cast<size_t>(RepcaInternalVariables::VDROOP);
        const auto VCTRL      = static_cast<size_t>(RepcaInternalVariables::VCTRL);
        const auto SFRZ       = static_cast<size_t>(RepcaInternalVariables::SFRZ);
        const auto ERQ        = static_cast<size_t>(RepcaInternalVariables::ERQ);
        const auto ERQDB      = static_cast<size_t>(RepcaInternalVariables::ERQDB);
        const auto ERQLIM     = static_cast<size_t>(RepcaInternalVariables::ERQLIM);
        const auto QPI        = static_cast<size_t>(RepcaInternalVariables::QPI);
        const auto QEXT       = static_cast<size_t>(RepcaInternalVariables::QEXT);
        const auto EF         = static_cast<size_t>(RepcaInternalVariables::EF);
        const auto EP         = static_cast<size_t>(RepcaInternalVariables::EP);
        const auto EPLIM      = static_cast<size_t>(RepcaInternalVariables::EPLIM);
        const auto PPI        = static_cast<size_t>(RepcaInternalVariables::PPI);
        const auto PEXT       = static_cast<size_t>(RepcaInternalVariables::PEXT);

        const auto IR         = static_cast<size_t>(RepcaExternalVariables::IR);
        const auto II         = static_cast<size_t>(RepcaExternalVariables::II);
        const auto P          = static_cast<size_t>(RepcaExternalVariables::P);
        const auto Q          = static_cast<size_t>(RepcaExternalVariables::Q);
        const auto FREQ       = static_cast<size_t>(RepcaExternalVariables::FREQ);
        const auto VREF       = static_cast<size_t>(RepcaExternalVariables::VREF);
        const auto PREF_INPUT = static_cast<size_t>(RepcaExternalVariables::PREF);
        const auto QREF       = static_cast<size_t>(RepcaExternalVariables::QREF);
        const auto FREQREF    = static_cast<size_t>(RepcaExternalVariables::FREQREF);

        const ScalarT vmeas  = y[VMEAS];
        const ScalarT qmeas  = y[QMEAS];
        const ScalarT xqpi   = y[XQPI];
        const ScalarT xqlag  = y[XQLAG];
        const ScalarT pmeas  = y[PMEAS];
        const ScalarT xppi   = y[XPPI];
        const ScalarT pref   = y[PREF_STATE];
        const ScalarT v      = y[V];
        const ScalarT vldc   = y[VLDC];
        const ScalarT vdroop = y[VDROOP];
        const ScalarT vctrl  = y[VCTRL];
        const ScalarT sfrz   = y[SFRZ];
        const ScalarT erq    = y[ERQ];
        const ScalarT erqdb  = y[ERQDB];
        const ScalarT erqlim = y[ERQLIM];
        const ScalarT qpi    = y[QPI];
        const ScalarT qext   = this->toComponentBase(y[QEXT], mva);
        const ScalarT ef     = y[EF];
        const ScalarT ep     = y[EP];
        const ScalarT eplim  = y[EPLIM];
        const ScalarT ppi    = y[PPI];
        const ScalarT pext   = this->toComponentBase(y[PEXT], mva);

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT qmeas_dot = yp[QMEAS];
        const ScalarT xqpi_dot  = yp[XQPI];
        const ScalarT xqlag_dot = yp[XQLAG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xppi_dot  = yp[XPPI];
        const ScalarT pref_dot  = yp[PREF_STATE];

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT ir      = this->toComponentBase(ws[IR], mva);
        const ScalarT ii      = this->toComponentBase(ws[II], mva);
        const ScalarT pbranch = this->toComponentBase(ws[P], mva);
        const ScalarT qbranch = this->toComponentBase(ws[Q], mva);
        const ScalarT freq    = ws[FREQ];
        const ScalarT freqref = ws[FREQREF];
        const ScalarT vref    = ws[VREF];
        const ScalarT qref    = this->toComponentBase(ws[QREF], mva);
        const ScalarT pref_in = this->toComponentBase(ws[PREF_INPUT], mva);

        const ScalarT vldc_r = vr - Rc * ir + Xc * ii;
        const ScalarT vldc_i = vi - Rc * ii - Xc * ir;
        const ScalarT pfreq  = droop(ef, Ddn, Dup);

        const ScalarT q_pi_rate = q_feedback_gain * (qpi - Math::clamp(xqpi, Qmin, Qmax))
                                  + Math::antiwindup(xqpi, q_integral_gain * erqlim, Qmin, Qmax);
        const ScalarT p_pi_rate = p_feedback_gain * (ppi - Math::clamp(xppi, Pmin, Pmax))
                                  + Math::antiwindup(xppi, p_integral_gain * eplim, Pmin, Pmax);

        f[VMEAS]      = -vmeas_dot + (vctrl - vmeas) / Tfltr;
        f[QMEAS]      = -qmeas_dot + (qbranch - qmeas) / Tfltr;
        f[XQPI]       = -xqpi_dot + sfrz * q_pi_rate;
        f[XQLAG]      = -xqlag_dot + (qpi - xqlag) / Tfv;
        f[PMEAS]      = -pmeas_dot + (pbranch - pmeas) / Tp;
        f[XPPI]       = -xppi_dot + p_pi_rate;
        f[PREF_STATE] = -pref_dot + (ppi - pref) / Tlag;

        f[V]      = -v * v + vr * vr + vi * vi;
        f[VLDC]   = -vldc * vldc + vldc_r * vldc_r + vldc_i * vldc_i;
        f[VDROOP] = -vdroop + v + Kc * qbranch;
        f[VCTRL]  = -vctrl + vcomp_on_ * vldc + vcomp_off_ * vdroop;
        f[SFRZ]   = -sfrz + Math::above(v, Vfrz);
        f[ERQ]    = -erq + ref_on_ * (vref - vmeas) + ref_off_ * (qref - qmeas);
        f[ERQDB]  = -erqdb + Math::deadband2(erq, dbdlow, dbdupper);
        f[ERQLIM] = -erqlim + Math::clamp(erqdb, emin, emax);
        f[QPI]    = -qpi + Math::clamp(Kp * erqlim + xqpi, Qmin, Qmax);
        f[QEXT]   = -qext + Math::leadlag(qpi, xqlag, Tft, Tfv);

        f[EF]    = -ef + Math::deadband2(freqref - freq, fdbd1, fdbd2);
        f[EP]    = -ep + freq_on_ * (pref_in - pmeas + pfreq);
        f[EPLIM] = -eplim + Math::clamp(ep, femin, femax);
        f[PPI]   = -ppi + Math::clamp(Kpg * eplim + xppi, Pmin, Pmax);
        f[PEXT]  = -pext + freq_on_ * pref;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth asymmetric frequency-droop response
       *
       * @param[in] error Deadbanded frequency error.
       * @param[in] down Down-regulation (overfrequency) gain.
       * @param[in] up Up-regulation (underfrequency) gain.
       * @return Active-power frequency response.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type
      Repca<scalar_type, index_type>::droop(ScalarT error, ScalarT down, ScalarT up)
      {
        return error * (down + (up - down) * Math::sigmoid(error));
      }

      /**
       * @brief Read optional parameters from model data
       *
       * Omitted parameters retain their documented defaults. Real parameters
       * accept real and integer values and must be finite; selectors require
       * Boolean values. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Repca<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Repca");

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Params::mva)]      = reader.readReal(Params::mva).value_or(100.0);
        VcompFlag_                               = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        RefFlag_                                 = reader.readBool(Params::RefFlag).value_or(RefFlag_);
        Freqflag_                                = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        p[static_cast<size_t>(Params::Tfltr)]    = reader.readNonNegative(Params::Tfltr).value_or(0.05);
        p[static_cast<size_t>(Params::Vfrz)]     = reader.readReal(Params::Vfrz).value_or(0.7);
        p[static_cast<size_t>(Params::Rc)]       = reader.readReal(Params::Rc).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Xc)]       = reader.readReal(Params::Xc).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Kc)]       = reader.readReal(Params::Kc).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::dbdlow)]   = reader.readReal(Params::dbdlow).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::dbdupper)] = reader.readReal(Params::dbdupper).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::emax)]     = reader.readReal(Params::emax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::emin)]     = reader.readReal(Params::emin).value_or(-ONE<RealT>);
        p[static_cast<size_t>(Params::Kp)]       = reader.readReal(Params::Kp).value_or(10.0);
        p[static_cast<size_t>(Params::Ki)]       = reader.readReal(Params::Ki).value_or(10.0);
        p[static_cast<size_t>(Params::Qmax)]     = reader.readReal(Params::Qmax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::Qmin)]     = reader.readReal(Params::Qmin).value_or(-ONE<RealT>);
        p[static_cast<size_t>(Params::Tft)]      = reader.readNonNegative(Params::Tft).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Tfv)]      = reader.readNonNegative(Params::Tfv).value_or(3.0);
        p[static_cast<size_t>(Params::Tp)]       = reader.readNonNegative(Params::Tp).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::fdbd1)]    = reader.readReal(Params::fdbd1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::fdbd2)]    = reader.readReal(Params::fdbd2).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Ddn)]      = reader.readReal(Params::Ddn).value_or(20.0);
        p[static_cast<size_t>(Params::Dup)]      = reader.readReal(Params::Dup).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::femax)]    = reader.readReal(Params::femax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::femin)]    = reader.readReal(Params::femin).value_or(-ONE<RealT>);
        p[static_cast<size_t>(Params::Kpg)]      = reader.readReal(Params::Kpg).value_or(10.0);
        p[static_cast<size_t>(Params::Kig)]      = reader.readReal(Params::Kig).value_or(10.0);
        p[static_cast<size_t>(Params::Pmax)]     = reader.readReal(Params::Pmax).value_or(2.0);
        p[static_cast<size_t>(Params::Pmin)]     = reader.readReal(Params::Pmin).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Tlag)]     = reader.readNonNegative(Params::Tlag).value_or(3.0);

        vcomp_on_  = static_cast<RealT>(VcompFlag_);
        vcomp_off_ = ONE<RealT> - vcomp_on_;
        ref_on_    = static_cast<RealT>(RefFlag_);
        ref_off_   = ONE<RealT> - ref_on_;
        freq_on_   = static_cast<RealT>(Freqflag_);

        if (p[static_cast<size_t>(RepcaParameters::Tfltr)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(RepcaParameters::Tfv)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(RepcaParameters::Tp)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(RepcaParameters::Tlag)] < TIME_CONSTANT_MINIMUM)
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
       * @brief Raise the time constants to their minimum and compute the controller gains
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Repca<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        ScalarT* d = p + Utilities::enum_size<RepcaParameters>();

        const ScalarT minimum{TIME_CONSTANT_MINIMUM};
        p[static_cast<size_t>(RepcaParameters::Tfltr)] = std::max(p[static_cast<size_t>(RepcaParameters::Tfltr)], minimum);
        p[static_cast<size_t>(RepcaParameters::Tfv)]   = std::max(p[static_cast<size_t>(RepcaParameters::Tfv)], minimum);
        p[static_cast<size_t>(RepcaParameters::Tp)]    = std::max(p[static_cast<size_t>(RepcaParameters::Tp)], minimum);
        p[static_cast<size_t>(RepcaParameters::Tlag)]  = std::max(p[static_cast<size_t>(RepcaParameters::Tlag)], minimum);

        const ScalarT Kp  = p[static_cast<size_t>(RepcaParameters::Kp)];
        const ScalarT Ki  = p[static_cast<size_t>(RepcaParameters::Ki)];
        const ScalarT Kpg = p[static_cast<size_t>(RepcaParameters::Kpg)];
        const ScalarT Kig = p[static_cast<size_t>(RepcaParameters::Kig)];

        ScalarT q_feedback_gain{ZERO<RealT>};
        ScalarT q_integral_gain = Ki;
        if (Kp > ZERO<RealT>)
        {
          q_feedback_gain = Ki / Kp;
          q_integral_gain = ZERO<RealT>;
        }

        ScalarT p_feedback_gain{ZERO<RealT>};
        ScalarT p_integral_gain = Kig;
        if (Kpg > ZERO<RealT>)
        {
          p_feedback_gain = Kig / Kpg;
          p_integral_gain = ZERO<RealT>;
        }

        d[static_cast<size_t>(RepcaDerivedParameters::q_feedback_gain)] = q_feedback_gain;
        d[static_cast<size_t>(RepcaDerivedParameters::q_integral_gain)] = q_integral_gain;
        d[static_cast<size_t>(RepcaDerivedParameters::p_feedback_gain)] = p_feedback_gain;
        d[static_cast<size_t>(RepcaDerivedParameters::p_integral_gain)] = p_integral_gain;
      }

      /**
       * @brief Bind monitor selections to REPCA internal states
       */
      template <typename scalar_type, typename index_type>
      void Repca<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::qext, [this]
                      { return y_.getData()[static_cast<size_t>(RepcaInternalVariables::QEXT)]; });
        monitor_->set(Variable::pext, [this]
                      { return y_.getData()[static_cast<size_t>(RepcaInternalVariables::PEXT)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcaInternalVariables::VMEAS)]; });
        monitor_->set(Variable::qmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcaInternalVariables::QMEAS)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcaInternalVariables::PMEAS)]; });
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Repca<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Repca: Tfltr, Tfv, Tp, and Tlag below "
                       << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor to keep the controller lags well posed\n";
      }

      /**
       * @brief Recover an input for a requested smooth-clamp output
       *
       * This initialization-only helper inverts the CommonMath smooth clamp,
       * including collapsed limits. Exact-bound requests use a 0.1 offset,
       * leaving less than 2e-13 at CommonMath MU = 240.
       *
       * @param[in] output Requested smooth-clamp output.
       * @param[in] lower Lower clamp limit.
       * @param[in] upper Upper clamp limit.
       * @param[out] input Recovered clamp input on success.
       * @return true when a finite admissible input was recovered.
       * @warning Contains conditional branching and is for initialization only;
       *          do not use it during residual evaluation.
       */
      template <typename scalar_type, typename index_type>
      bool Repca<scalar_type, index_type>::invertClamp(ScalarT output, RealT lower, RealT upper, ScalarT& input) const
      {
        const RealT value = static_cast<RealT>(output);

        if (!std::isfinite(value)
            || !std::isfinite(lower)
            || !std::isfinite(upper)
            || lower > upper
            || value < lower
            || value > upper)
        {
          return false;
        }

        const RealT width = upper - lower;
        if (width <= INITIALIZATION_TOLERANCE)
        {
          input = static_cast<ScalarT>(lower);
          return true;
        }

        const RealT distance_from_lower = value - lower;
        const RealT distance_from_upper = upper - value;
        if (distance_from_lower <= INITIALIZATION_TOLERANCE)
        {
          input = static_cast<ScalarT>(lower - INITIALIZATION_LIMIT_OFFSET);
          return true;
        }
        if (distance_from_upper <= INITIALIZATION_TOLERANCE)
        {
          input = static_cast<ScalarT>(upper + INITIALIZATION_LIMIT_OFFSET);
          return true;
        }

        const RealT mu                    = Math::MU<RealT>;
        const RealT scaled_lower_distance = mu * distance_from_lower;
        const RealT scaled_upper_distance = mu * distance_from_upper;
        const RealT log_lower             = logOneMinusExp(scaled_lower_distance);
        const RealT log_upper             = logOneMinusExp(scaled_upper_distance);
        const RealT correction            = (scaled_lower_distance + log_lower - log_upper) / mu;

        input = static_cast<ScalarT>(lower + correction);
        return std::isfinite(static_cast<RealT>(input));
      }

      /**
       * @brief Recover an input for a requested smooth deadband output
       *
       * @param[in] output Requested deadband output.
       * @param[in] lower Lower deadband threshold.
       * @param[in] upper Upper deadband threshold.
       * @param[out] input Recovered deadband input on success.
       * @return true when a finite input was recovered.
       * @warning Contains conditional branching and is for initialization only;
       *          do not use it during residual evaluation.
       */
      template <typename scalar_type, typename index_type>
      bool Repca<scalar_type, index_type>::invertDeadband(ScalarT output, RealT lower, RealT upper, ScalarT& input) const
      {
        const RealT value = static_cast<RealT>(output);

        if (!std::isfinite(value)
            || !std::isfinite(lower)
            || !std::isfinite(upper)
            || lower > upper)
        {
          return false;
        }

        const RealT midpoint = HALF<RealT> * lower + HALF<RealT> * upper;
        if (std::abs(value) <= INITIALIZATION_TOLERANCE)
        {
          input = static_cast<ScalarT>(midpoint);
          return true;
        }

        RealT lower_input = midpoint;
        RealT upper_input = midpoint;
        if (value < ZERO<RealT>)
        {
          lower_input = lower + value;
        }
        else
        {
          upper_input = upper + value;
        }

        const RealT lower_output = Math::deadband2(lower_input, lower, upper);
        const RealT upper_output = Math::deadband2(upper_input, lower, upper);
        if (!std::isfinite(lower_output)
            || !std::isfinite(upper_output)
            || lower_output - value > INITIALIZATION_TOLERANCE
            || value - upper_output > INITIALIZATION_TOLERANCE)
        {
          return false;
        }

        for (std::size_t iteration = 0; iteration < 128; ++iteration)
        {
          const RealT mid = lower_input + HALF<RealT> * (upper_input - lower_input);
          if (Math::deadband2(mid, lower, upper) < value)
          {
            lower_input = mid;
          }
          else
          {
            upper_input = mid;
          }
        }

        const RealT result = lower_input + HALF<RealT> * (upper_input - lower_input);
        input              = static_cast<ScalarT>(result);
        return std::isfinite(result)
               && std::abs(Math::deadband2(result, lower, upper) - value)
                      <= INITIALIZATION_TOLERANCE;
      }

      /**
       * @brief Evaluate log(1 - exp(-x)) accurately for positive x
       *
       * The small-x form avoids cancellation in `1 - exp(-x)`; the large-x
       * form uses `log1p`. The two algebraically equivalent forms agree in
       * value and first derivative at x = log(2).
       *
       * @param[in] x Positive argument.
       * @return Numerically stable value of log(1 - exp(-x)).
       */
      template <typename scalar_type, typename index_type>
      typename Repca<scalar_type, index_type>::RealT
      Repca<scalar_type, index_type>::logOneMinusExp(RealT x)
      {
        static constexpr auto log_two = std::numbers::ln2_v<RealT>;

        if (x < log_two)
        {
          return log_two - HALF<RealT> * x
                 + std::log(std::sinh(HALF<RealT> * x));
        }
        return std::log1p(-std::exp(-x));
      }

      /**
       * @brief Access the regulated-bus real voltage component
       *
       * @return Mutable reference to the bus real voltage state.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Repca<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      /**
       * @brief Access the regulated-bus imaginary voltage component
       *
       * @return Mutable reference to the bus imaginary voltage state.
       */
      template <typename scalar_type, typename index_type>
      scalar_type& Repca<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
