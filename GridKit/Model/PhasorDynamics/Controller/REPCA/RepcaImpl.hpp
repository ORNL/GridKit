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
        : monitor_(std::make_unique<MonitorT>(data))
      {
        if (!data.initial_values.empty())
        {
          setInitialValues(data);
        }
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<RepcaInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      void Repca<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "Repca");

        this->has_initial_values_ = false;
        qext_                     = initial_values.requireReal(InitialValue::qext);
        pext_                     = initial_values.requireReal(InitialValue::pext);
        ir_                       = initial_values.requireReal(InitialValue::ir);
        ii_                       = initial_values.requireReal(InitialValue::ii);
        p_                        = initial_values.requireReal(InitialValue::p);
        q_                        = initial_values.requireReal(InitialValue::q);
        freq_                     = initial_values.requireReal(InitialValue::freq);
        vref_                     = initial_values.requireReal(InitialValue::vref);
        pref_                     = initial_values.requireReal(InitialValue::pref);
        qref_                     = initial_values.requireReal(InitialValue::qref);
        freqref_                  = initial_values.requireReal(InitialValue::freqref);
        this->has_initial_values_ = true;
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
        Model::ConfigurationChecks checks("Repca");

        bus_ports_.verify(checks);

        const bool valid_component_base = std::isfinite(mva_base_)
                                          && mva_base_ > ZERO<RealT>
                                          && std::isfinite(va_component_base_)
                                          && va_component_base_ > ZERO<RealT>;
        const bool valid_system_base = std::isfinite(va_system_base_)
                                       && va_system_base_ > ZERO<RealT>;
        checks.check(valid_component_base,
                     "mva must define a finite positive component power base");
        checks.check(valid_system_base, "system power base must be finite and positive");
        if (valid_component_base && valid_system_base)
        {
          const RealT system_to_component = va_system_base_ / va_component_base_;
          const RealT component_to_system = va_component_base_ / va_system_base_;
          checks.check(std::isfinite(system_to_component)
                           && system_to_component > ZERO<RealT>
                           && std::isfinite(component_to_system)
                           && component_to_system > ZERO<RealT>,
                       "system/component power-base conversion ratios must be finite and positive");
        }

        checks.check(Kp_ >= ZERO<RealT>, "Kp must be non-negative");
        checks.check(Kpg_ >= ZERO<RealT>, "Kpg must be non-negative");
        checks.check(dbdlow_ <= ZERO<RealT> && ZERO<RealT> <= dbdupper_,
                     "dbdlow <= 0 <= dbdupper is required");
        checks.check(emin_ <= ZERO<RealT> && ZERO<RealT> <= emax_,
                     "emin <= 0 <= emax is required");
        checks.check(Qmin_ <= Qmax_, "Qmin must be less than or equal to Qmax");
        checks.check(fdbd1_ <= ZERO<RealT> && ZERO<RealT> <= fdbd2_,
                     "fdbd1 <= 0 <= fdbd2 is required");
        checks.check(Ddn_ >= ZERO<RealT>, "Ddn must be non-negative");
        checks.check(Dup_ >= ZERO<RealT>, "Dup must be non-negative");
        checks.check(femin_ <= ZERO<RealT> && ZERO<RealT> <= femax_,
                     "femin <= 0 <= femax is required");
        checks.check(Pmin_ <= Pmax_, "Pmin must be less than or equal to Pmax");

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

      /// Solve the internal steady state at the supplied boundary values.
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::initialize()
      {
        if (!this->allocated_ || !this->verifyAndLog())
        {
          return 1;
        }
        if (!this->has_initial_values_)
        {
          Log::error() << "Repca: missing initial values\n";
          return 1;
        }

        const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        const ScalarT vr   = bus->initialVr();
        const ScalarT vi   = bus->initialVi();
        const ScalarT wb[] = {vr, vi};
        using External     = RepcaExternalVariables;
        ScalarT ws[Utilities::enum_size<External>()]{};
        ws[static_cast<size_t>(External::IR)]      = ir_;
        ws[static_cast<size_t>(External::II)]      = ii_;
        ws[static_cast<size_t>(External::P)]       = p_;
        ws[static_cast<size_t>(External::Q)]       = q_;
        ws[static_cast<size_t>(External::FREQ)]    = freq_;
        ws[static_cast<size_t>(External::VREF)]    = vref_;
        ws[static_cast<size_t>(External::PREF)]    = pref_;
        ws[static_cast<size_t>(External::QREF)]    = qref_;
        ws[static_cast<size_t>(External::FREQREF)] = freqref_;

        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT p{this->toComponentBase(p_)};
        const ScalarT q{this->toComponentBase(q_)};
        const ScalarT v      = std::sqrt(vr * vr + vi * vi);
        const ScalarT vldc_r = vr - Rc_ * ir + Xc_ * ii;
        const ScalarT vldc_i = vi - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc   = std::sqrt(vldc_r * vldc_r + vldc_i * vldc_i);
        const ScalarT vdroop = v + Kc_ * q;
        const ScalarT vctrl  = vcomp_on_ * vldc + vcomp_off_ * vdroop;
        const ScalarT sfrz   = Math::above(v, Vfrz_);

        const ScalarT erq    = RefFlag_ ? vref_ - vctrl : this->toComponentBase(qref_) - q;
        const ScalarT erqdb  = Math::deadband2(erq, dbdlow_, dbdupper_);
        const ScalarT erqlim = Math::clamp(erqdb, emin_, emax_);
        const ScalarT qpi{this->toComponentBase(qext_)};
        const ScalarT ef{Math::deadband2(freqref_ - freq_, fdbd1_, fdbd2_)};
        const ScalarT ep    = freq_on_ * (this->toComponentBase(pref_) - p + droop(ef, Ddn_, Dup_));
        const ScalarT eplim = Math::clamp(ep, femin_, femax_);
        const ScalarT ppi{Freqflag_ ? this->toComponentBase(pext_) : static_cast<RealT>(p)};

        ScalarT qinput{};
        ScalarT pinput{};
        if (!invertClamp(qpi, Qmin_, Qmax_, qinput) || !invertClamp(ppi, Pmin_, Pmax_, pinput))
        {
          Log::error() << "Repca: command outside configured PI limits\n";
          return 1;
        }
        const ScalarT xqpi = qinput - Kp_ * erqlim;
        const ScalarT xppi = pinput - Kpg_ * eplim;
        using Internal     = RepcaInternalVariables;
        ScalarT y[Utilities::enum_size<Internal>()]{};
        y[static_cast<size_t>(Internal::VMEAS)]  = vctrl;
        y[static_cast<size_t>(Internal::QMEAS)]  = q;
        y[static_cast<size_t>(Internal::XQPI)]   = xqpi;
        y[static_cast<size_t>(Internal::XQLAG)]  = qpi;
        y[static_cast<size_t>(Internal::PMEAS)]  = p;
        y[static_cast<size_t>(Internal::XPPI)]   = xppi;
        y[static_cast<size_t>(Internal::PREF)]   = ppi;
        y[static_cast<size_t>(Internal::V)]      = v;
        y[static_cast<size_t>(Internal::VLDC)]   = vldc;
        y[static_cast<size_t>(Internal::VDROOP)] = vdroop;
        y[static_cast<size_t>(Internal::VCTRL)]  = vctrl;
        y[static_cast<size_t>(Internal::SFRZ)]   = sfrz;
        y[static_cast<size_t>(Internal::ERQ)]    = erq;
        y[static_cast<size_t>(Internal::ERQDB)]  = erqdb;
        y[static_cast<size_t>(Internal::ERQLIM)] = erqlim;
        y[static_cast<size_t>(Internal::QPI)]    = qpi;
        y[static_cast<size_t>(Internal::QEXT)]   = qext_;
        y[static_cast<size_t>(Internal::EF)]     = ef;
        y[static_cast<size_t>(Internal::EP)]     = ep;
        y[static_cast<size_t>(Internal::EPLIM)]  = eplim;
        y[static_cast<size_t>(Internal::PPI)]    = ppi;
        y[static_cast<size_t>(Internal::PEXT)]   = pext_;

        return this->finishInitialization(*this, y, wb, ws);
      }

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

      template <typename scalar_type, typename index_type>
      auto Repca<scalar_type, index_type>::controlledVoltage(RealT vr, RealT vi, RealT ir, RealT ii, RealT q) const -> RealT
      {
        ir                = this->toComponentBase(ir);
        ii                = this->toComponentBase(ii);
        q                 = this->toComponentBase(q);
        const auto real   = vr - Rc_ * ir + Xc_ * ii;
        const auto imag   = vi - Rc_ * ii - Xc_ * ir;
        const auto vldc   = std::sqrt(real * real + imag * imag);
        const auto vdroop = std::sqrt(vr * vr + vi * vi) + Kc_ * q;
        return vcomp_on_ * vldc + vcomp_off_ * vdroop;
      }

      template <typename scalar_type, typename index_type>
      template <class State>
      void Repca<scalar_type, index_type>::steadyState(State& state) const
      {
        using V             = typename ModelDataT::InitialValues;
        const auto [vr, vi] = state.voltage();
        for (auto key : {V::ir, V::ii, V::p, V::q})
          state.requireConnection(key);
        state.defaultInput(V::freq, 1.0);

        double deadband{}, reactive_error{}, active_error{};
        if (!invertClamp(0.0, emin_, emax_, deadband)
            || !invertDeadband(deadband, dbdlow_, dbdupper_, reactive_error)
            || (Freqflag_ && !invertClamp(0.0, femin_, femax_, active_error)))
          throw std::invalid_argument("REPCA has no nominal zero-error equilibrium");

        if (RefFlag_ || state.local(V::vref))
          state.add("voltage reference", [this, reactive_error](double vref, double vr, double vi, double ir, double ii, double q)
                    { return vref - controlledVoltage(vr, vi, ir, ii, q) - (RefFlag_ ? reactive_error : 0.0); },
                    V::vref,
                    vr,
                    vi,
                    V::ir,
                    V::ii,
                    V::q);
        if (!RefFlag_ || state.local(V::qref))
          state.add("reactive reference", [this, reactive_error](double qref, double q)
                    { return qref - q - (RefFlag_ ? 0.0 : this->toSystemBase(reactive_error)); },
                    V::qref,
                    V::q);

        if (state.local(V::freqref))
          state.add("frequency reference", [this](double freqref, double freq)
                    { return freqref - freq - 0.5 * (fdbd1_ + fdbd2_); },
                    V::freqref,
                    V::freq);
        if (Freqflag_)
        {
          const auto activeReference = [this, active_error](double pref, double p, double freqref, double freq)
          {
            const auto error = Math::deadband2(freqref - freq, fdbd1_, fdbd2_);
            return this->toComponentBase(pref - p) + droop(error, Ddn_, Dup_) - active_error;
          };
          state.add("active reference", activeReference, V::pref, V::p, V::freqref, V::freq);
        }
        else
        {
          state.fix(V::pext, 0.0);
          if (state.local(V::pref))
            state.add("active reference", [](double pref, double p)
                      { return pref - p; },
                      V::pref,
                      V::p);
        }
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
       * references from their supplied values, then overwrites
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

        ws[VREF]    = vref_;
        ws[PREF]    = pref_;
        ws[QREF]    = qref_;
        ws[FREQ]    = freq_;
        ws[FREQREF] = freqref_;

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

        evaluateInternalResidual(y, yp, wb, ws, f);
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
          ScalarT*       f)
      {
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
        const ScalarT qext   = this->toComponentBase(y[QEXT]);
        const ScalarT ef     = y[EF];
        const ScalarT ep     = y[EP];
        const ScalarT eplim  = y[EPLIM];
        const ScalarT ppi    = y[PPI];
        const ScalarT pext   = this->toComponentBase(y[PEXT]);

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT qmeas_dot = yp[QMEAS];
        const ScalarT xqpi_dot  = yp[XQPI];
        const ScalarT xqlag_dot = yp[XQLAG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xppi_dot  = yp[XPPI];
        const ScalarT pref_dot  = yp[PREF_STATE];

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT ir      = this->toComponentBase(ws[IR]);
        const ScalarT ii      = this->toComponentBase(ws[II]);
        const ScalarT p       = this->toComponentBase(ws[P]);
        const ScalarT q       = this->toComponentBase(ws[Q]);
        const ScalarT freq    = ws[FREQ];
        const ScalarT freqref = ws[FREQREF];
        const ScalarT vref    = ws[VREF];
        const ScalarT qref    = this->toComponentBase(ws[QREF]);
        const ScalarT pref_in = this->toComponentBase(ws[PREF_INPUT]);

        const ScalarT vldc_r = vr - Rc_ * ir + Xc_ * ii;
        const ScalarT vldc_i = vi - Rc_ * ii - Xc_ * ir;
        const ScalarT pfreq  = droop(ef, Ddn_, Dup_);

        const ScalarT q_pi_rate = q_feedback_gain_ * (qpi - Math::clamp(xqpi, Qmin_, Qmax_))
                                  + Math::antiwindup(xqpi, q_integral_gain_ * erqlim, Qmin_, Qmax_);
        const ScalarT p_pi_rate = p_feedback_gain_ * (ppi - Math::clamp(xppi, Pmin_, Pmax_))
                                  + Math::antiwindup(xppi, p_integral_gain_ * eplim, Pmin_, Pmax_);

        f[VMEAS]      = -vmeas_dot + (vctrl - vmeas) / Tfltr_;
        f[QMEAS]      = -qmeas_dot + (q - qmeas) / Tfltr_;
        f[XQPI]       = -xqpi_dot + sfrz * q_pi_rate;
        f[XQLAG]      = -xqlag_dot + (qpi - xqlag) / Tfv_;
        f[PMEAS]      = -pmeas_dot + (p - pmeas) / Tp_;
        f[XPPI]       = -xppi_dot + p_pi_rate;
        f[PREF_STATE] = -pref_dot + (ppi - pref) / Tlag_;

        f[V]      = -v * v + vr * vr + vi * vi;
        f[VLDC]   = -vldc * vldc + vldc_r * vldc_r + vldc_i * vldc_i;
        f[VDROOP] = -vdroop + v + Kc_ * q;
        f[VCTRL]  = -vctrl + vcomp_on_ * vldc + vcomp_off_ * vdroop;
        f[SFRZ]   = -sfrz + Math::above(v, Vfrz_);
        f[ERQ]    = -erq + ref_on_ * (vref - vmeas) + ref_off_ * (qref - qmeas);
        f[ERQDB]  = -erqdb + Math::deadband2(erq, dbdlow_, dbdupper_);
        f[ERQLIM] = -erqlim + Math::clamp(erqdb, emin_, emax_);
        f[QPI]    = -qpi + Math::clamp(Kp_ * erqlim + xqpi, Qmin_, Qmax_);
        f[QEXT]   = -qext + Math::leadlag(qpi, xqlag, Tft_, Tfv_);

        f[EF]    = -ef + Math::deadband2(freqref - freq, fdbd1_, fdbd2_);
        f[EP]    = -ep + freq_on_ * (pref_in - pmeas + pfreq);
        f[EPLIM] = -eplim + Math::clamp(ep, femin_, femax_);
        f[PPI]   = -ppi + Math::clamp(Kpg_ * eplim + xppi, Pmin_, Pmax_);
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
      Repca<scalar_type, index_type>::droop(ScalarT error, RealT down, RealT up)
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

        mva_base_  = reader.readReal(Params::mva).value_or(mva_base_);
        VcompFlag_ = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        RefFlag_   = reader.readBool(Params::RefFlag).value_or(RefFlag_);
        Freqflag_  = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        Tfltr_     = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Vfrz_      = reader.readReal(Params::Vfrz).value_or(Vfrz_);
        Rc_        = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_        = reader.readReal(Params::Xc).value_or(Xc_);
        Kc_        = reader.readReal(Params::Kc).value_or(Kc_);
        dbdlow_    = reader.readReal(Params::dbdlow).value_or(dbdlow_);
        dbdupper_  = reader.readReal(Params::dbdupper).value_or(dbdupper_);
        emax_      = reader.readReal(Params::emax).value_or(emax_);
        emin_      = reader.readReal(Params::emin).value_or(emin_);
        Kp_        = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_        = reader.readReal(Params::Ki).value_or(Ki_);
        Qmax_      = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_      = reader.readReal(Params::Qmin).value_or(Qmin_);
        Tft_       = reader.readNonNegative(Params::Tft).value_or(Tft_);
        Tfv_       = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        fdbd1_     = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_     = reader.readReal(Params::fdbd2).value_or(fdbd2_);
        Ddn_       = reader.readReal(Params::Ddn).value_or(Ddn_);
        Dup_       = reader.readReal(Params::Dup).value_or(Dup_);
        femax_     = reader.readReal(Params::femax).value_or(femax_);
        femin_     = reader.readReal(Params::femin).value_or(femin_);
        Kpg_       = reader.readReal(Params::Kpg).value_or(Kpg_);
        Kig_       = reader.readReal(Params::Kig).value_or(Kig_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tlag_      = reader.readNonNegative(Params::Tlag).value_or(Tlag_);

        setDerivedParameters();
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
       * @brief Resolve parameter-derived constants
       *
       * Raises the explicit controller lags in place, computes the component
       * power base, and resolves selector masks and PI rate gains.
       */
      template <typename scalar_type, typename index_type>
      void Repca<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfltr_ < TIME_CONSTANT_MINIMUM || Tfv_ < TIME_CONSTANT_MINIMUM
            || Tp_ < TIME_CONSTANT_MINIMUM || Tlag_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfltr_ = std::max(Tfltr_, TIME_CONSTANT_MINIMUM);
        Tfv_   = std::max(Tfv_, TIME_CONSTANT_MINIMUM);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tlag_  = std::max(Tlag_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_base_ * static_cast<RealT>(1.0e6));

        vcomp_on_  = VcompFlag_ ? ONE<RealT> : ZERO<RealT>;
        vcomp_off_ = ONE<RealT> - vcomp_on_;
        ref_on_    = RefFlag_ ? ONE<RealT> : ZERO<RealT>;
        ref_off_   = ONE<RealT> - ref_on_;
        freq_on_   = Freqflag_ ? ONE<RealT> : ZERO<RealT>;

        q_feedback_gain_ = ZERO<RealT>;
        q_integral_gain_ = Ki_;
        if (Kp_ > ZERO<RealT>)
        {
          q_feedback_gain_ = Ki_ / Kp_;
          q_integral_gain_ = ZERO<RealT>;
        }

        p_feedback_gain_ = ZERO<RealT>;
        p_integral_gain_ = Kig_;
        if (Kpg_ > ZERO<RealT>)
        {
          p_feedback_gain_ = Kig_ / Kpg_;
          p_integral_gain_ = ZERO<RealT>;
        }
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
