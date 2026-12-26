/**
 * @file HygovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOV governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <format>
#include <numeric>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a HYGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hygov<scalar_type, index_type>::Hygov(const ModelDataT& data)
        : ComponentT(std::type_identity<Hygov>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Hygov<scalar_type, index_type>::~Hygov()
      {
      }

      /**
       * @brief Set the component ID
       *
       * @param[in] component_id Identifier assigned by the system model.
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and wire the mechanical-power output
       *
       * Sizes the state, residual, and signal-interface buffers, initializes
       * the identity index maps, and points the assigned `pmech` node at the
       * internal state it publishes. That node aliases HYGOV storage from
       * here on, which is how initialize() reads the machine value.
       * HYGOV attaches to no bus, so the bus-interface buffer stays empty.
       * Repeated calls reuse the allocated vectors.
       *
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(HygovInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<HygovExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        if (auto port = ports_.out.template get<HygovSignalOutputs::pmech>())
        {
          auto* y = y_.getData();
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the HYGOV configuration
       *
       * Checks static parameter relationships, the power-base domain,
       * gate-curve shape, gate-limit domain, the assigned mechanical-power
       * output, and attached external signals. Mechanical-power feasibility
       * is operating-point dependent and is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov<scalar_type, index_type>::verify() const
      {
        const ScalarT* p = p_.getData();

        const RealT Trate = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Trate)]);
        const RealT Rtemp = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Rtemp)]);
        const RealT Velm  = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Velm)]);
        const RealT Gmax  = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Gmax)]);
        const RealT Gmin  = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Gmin)]);
        const RealT At    = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::At)]);
        const RealT Dturb = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Dturb)]);
        const RealT Tn    = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Tn)]);
        const RealT db1   = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::db1)]);
        const RealT Hdam  = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Hdam)]);

        Model::ConfigurationChecks checks("Hygov");

        const bool valid_component_base = std::isfinite(Trate)
                                          && Trate > ZERO<RealT>;
        const bool valid_system_base = std::isfinite(va_system_base_)
                                       && va_system_base_ > ZERO<RealT>;
        checks.check(valid_component_base,
                     "component power base must be finite and positive");
        checks.check(valid_system_base,
                     "system power base must be finite and positive");
        if (valid_component_base && valid_system_base)
        {
          const RealT system_to_component = this->toComponentBase(ONE<RealT>, Trate);
          const RealT component_to_system = this->toSystemBase(ONE<RealT>, Trate);
          const bool  valid_base_ratios   = std::isfinite(system_to_component)
                                         && system_to_component > ZERO<RealT>
                                         && std::isfinite(component_to_system)
                                         && component_to_system > ZERO<RealT>;
          checks.check(valid_base_ratios,
                       "system/component power-base conversion ratios must be finite and positive");
        }

        checks.check(Rtemp > ZERO<RealT>, "Rtemp must be nonzero");
        checks.check(Tn >= ZERO<RealT>, "Tn must be non-negative");
        checks.check(Velm >= ZERO<RealT>, "Velm must be non-negative");
        checks.check(Gmin < Gmax, "Gmin must be less than Gmax");
        checks.check(At > ZERO<RealT>, "At must be positive");
        checks.check(Dturb >= ZERO<RealT>, "Dturb must be non-negative");
        checks.check(db1 >= ZERO<RealT>, "db1 must be non-negative");
        checks.check(Hdam > ZERO<RealT>, "Hdam must be positive");

        const ScalarT* Gv  = p + static_cast<size_t>(HygovParameters::Gv0);
        const ScalarT* Pgv = p + static_cast<size_t>(HygovParameters::Pgv0);

        bool curve_shape_is_valid = true;
        for (size_t i = 1; i < NUM_CURVE_POINTS; ++i)
        {
          const bool gate_points_increase  = Gv[i - 1] < Gv[i];
          const bool power_points_increase = Pgv[i - 1] <= Pgv[i];

          checks.check(gate_points_increase, "Gv points must be strictly increasing");
          checks.check(power_points_increase, "Pgv points must be non-decreasing");

          if (!gate_points_increase || !power_points_increase)
          {
            curve_shape_is_valid = false;
          }
        }
        const bool minimum_gate_is_valid = Gv[0] <= Gmin;
        const bool maximum_gate_is_valid = Gmax <= Gv[5];
        checks.check(minimum_gate_is_valid, "Gmin must be at or above the first Gv point");
        checks.check(maximum_gate_is_valid, "Gmax must be at or below the last Gv point");

        const bool can_check_power_range = curve_shape_is_valid
                                           && Gmin < Gmax
                                           && minimum_gate_is_valid
                                           && maximum_gate_is_valid
                                           && At > ZERO<RealT>
                                           && Hdam > ZERO<RealT>;
        if (can_check_power_range)
        {
          // A rise no wider than the tolerance that pins a seed to a range
          // edge leaves the gate undetermined by the mechanical power.
          const RealT minimum_power      = initialMechanicalPower(static_cast<RealT>(Gv[0]), Hdam);
          const RealT maximum_power      = initialMechanicalPower(static_cast<RealT>(Gv[5]), Hdam);
          const RealT power_range        = maximum_power - minimum_power;
          const bool  finite_power_range = std::isfinite(minimum_power)
                                          && std::isfinite(maximum_power)
                                          && std::isfinite(power_range);
          checks.check(finite_power_range,
                       "mechanical-power range must be finite");
          if (finite_power_range)
          {
            checks.check(power_range > INITIALIZATION_TOLERANCE,
                         "mechanical power must rise across [Gv0, Gv5]");
          }
        }

        checks.check(ports_.out.template get<HygovSignalOutputs::pmech>().connected(),
                     "pmech output signal must be assigned");

        // An attached port must resolve to readable signal storage. The
        // enumerator is a template argument, so each port names itself once.
        auto check_attached_signal =
            [&]<HygovSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected()
              && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<HygovSignalInputs::speed>("speed");
        check_attached_signal.template operator()<HygovSignalInputs::pref>("pref");
        check_attached_signal.template operator()<HygovSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize HYGOV from the mechanical-power port
       *
       * Reads the assigned system-base `pmech` node and the attached speed
       * and auxiliary-power inputs, solves the component-base steady state
       * that preserves the given value, and publishes the resolved load reference
       * to an attached `pref` signal.
       *
       * @pre allocate() has completed.
       * @pre The machine model has initialized the assigned `pmech` node.
       *
       * @post On success the state zeros every residual row at machine
       *       rounding; a value clipped to the achievable-power range edge
       *       leaves a mechanical-power residual up to the initialization
       *       tolerance.
       * @post On failure state and signal storage are unchanged.
       *
       * @return int 0 on success; nonzero when the configuration or initial
       *             values are invalid, the initial speed deviation is
       *             nonzero, or the initial mechanical power cannot be
       *             reproduced.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::initialize()
      {
        const ScalarT* p = p_.getData();

        const RealT Trate = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Trate)]);
        const RealT Rperm = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Rperm)]);
        const RealT Tn    = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Tn)]);
        const RealT Tnp   = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Tnp)]);
        const RealT db1   = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::db1)]);
        const RealT Hdam  = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Hdam)]);

        const auto XN      = static_cast<size_t>(HygovInternalVariables::XN);
        const auto XF      = static_cast<size_t>(HygovInternalVariables::XF);
        const auto C       = static_cast<size_t>(HygovInternalVariables::C);
        const auto G       = static_cast<size_t>(HygovInternalVariables::G);
        const auto Q       = static_cast<size_t>(HygovInternalVariables::Q);
        const auto OMEGADB = static_cast<size_t>(HygovInternalVariables::OMEGADB);
        const auto EF      = static_cast<size_t>(HygovInternalVariables::EF);
        const auto FC      = static_cast<size_t>(HygovInternalVariables::FC);
        const auto RC      = static_cast<size_t>(HygovInternalVariables::RC);
        const auto PGV     = static_cast<size_t>(HygovInternalVariables::PGV);
        const auto H       = static_cast<size_t>(HygovInternalVariables::H);
        const auto PMECH   = static_cast<size_t>(HygovInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Hygov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        // The assigned pmech node aliases this entry after allocate(). Its
        // system-base value remains untouched throughout initialization.
        const ScalarT pmech0_system = y[PMECH];

        ScalarT omega0{ZERO<RealT>};
        if (auto omega_port = ports_.in.template get<HygovSignalInputs::speed>())
        {
          omega0 = omega_port.readSignal();
        }

        ScalarT paux0_system{ZERO<RealT>};
        if (auto paux_port = ports_.in.template get<HygovSignalInputs::paux>())
        {
          paux0_system = paux_port.readSignal();
        }

        auto is_finite = [](ScalarT value)
        {
          return std::isfinite(static_cast<RealT>(value));
        };
        ret = is_finite(pmech0_system)
              && is_finite(omega0)
              && is_finite(paux0_system);
        if (!ret)
        {
          Log::error() << "Hygov: initial pmech, speed, and paux values must be finite\n";
          return 1;
        }

        const ScalarT pmech0 = this->toComponentBase(pmech0_system, Trate);
        const ScalarT paux0  = this->toComponentBase(paux0_system, Trate);
        ret                  = is_finite(pmech0)
              && is_finite(paux0);
        if (!ret)
        {
          Log::error() << "Hygov: initial power-base conversions must be finite\n";
          return 1;
        }

        // Synchronous machines provide an exactly zero speed deviation. A
        // moving machine would need a multi-root gate search, which this
        // model does not support. The speed was verified finite above, so
        // this is an exact comparison by intent rather than a tolerance test.
        const RealT speed0 = static_cast<RealT>(omega0);

        ret = speed0 == ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Hygov: initialization requires zero speed deviation\n";
          return 1;
        }

        const RealT gate0 = solveInitialGate(static_cast<RealT>(pmech0));
        if (!std::isfinite(gate0))
        {
          Log::error() << "Hygov: no gate in [Gmin, Gmax] reproduces the initial mechanical power at Hdam\n";
          return 1;
        }

        const ScalarT h0       = static_cast<ScalarT>(Hdam);
        const ScalarT pgv0     = gatePower(static_cast<ScalarT>(gate0), p);
        const ScalarT q0       = std::sqrt(Hdam) * pgv0;
        const ScalarT omegadb0 = Math::deadband1(omega0, -db1, db1);
        const ScalarT xn0      = omegadb0;
        const ScalarT yomega0  = Math::leadlag(omegadb0, xn0, Tn, Tnp);
        const ScalarT pref0    = this->toSystemBase(yomega0 + Rperm * gate0 - paux0, Trate);

        ret = is_finite(h0)
              && is_finite(pgv0)
              && is_finite(q0)
              && is_finite(omegadb0)
              && is_finite(xn0)
              && is_finite(yomega0)
              && is_finite(pref0);
        if (!ret)
        {
          Log::error() << "Hygov: initialization produced a nonfinite value\n";
          return 1;
        }

        y[XN]      = xn0;
        y[XF]      = ZERO<RealT>;
        y[C]       = gate0;
        y[G]       = gate0;
        y[Q]       = q0;
        y[OMEGADB] = omegadb0;
        y[EF]      = ZERO<RealT>;
        y[FC]      = ZERO<RealT>;
        y[RC]      = ZERO<RealT>;
        y[PGV]     = pgv0;
        y[H]       = h0;

        pref_set_ = static_cast<RealT>(pref0);
        paux_set_ = static_cast<RealT>(paux0_system);

        if (auto pref_port = ports_.in.template get<HygovSignalInputs::pref>())
        {
          pref_port.writeValue(pref_set_);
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
       * The speed lead-lag state, the governor error filter, the desired
       * gate, the gate servo, and the turbine flow carry derivatives; every
       * other internal variable is algebraic.
       *
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XN = static_cast<size_t>(HygovInternalVariables::XN);
        const auto XF = static_cast<size_t>(HygovInternalVariables::XF);
        const auto C  = static_cast<size_t>(HygovInternalVariables::C);
        const auto G  = static_cast<size_t>(HygovInternalVariables::G);
        const auto Q  = static_cast<size_t>(HygovInternalVariables::Q);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XN] = true;
        tag_[XF] = true;
        tag_[C]  = true;
        tag_[G]  = true;
        tag_[Q]  = true;
        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * All HYGOV variables are per-unit speeds, gates, flows, heads, and
       * powers of the same order, so their absolute and relative tolerance
       * have the same value.
       *
       * @param[in] rel_tol Solver relative tolerance.
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(HygovExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(HygovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(HygovExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto speed_port = ports_.in.template get<HygovSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = speed_port.signalVariableIndex();
        }
        if (auto pref_port = ports_.in.template get<HygovSignalInputs::pref>())
        {
          ws_indices_[PREF] = pref_port.signalVariableIndex();
        }
        if (auto paux_port = ports_.in.template get<HygovSignalInputs::paux>())
        {
          ws_indices_[PAUX] = paux_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Residuals of system equations
       *
       * Refreshes the signal interface buffers and evaluates the internal
       * residual. HYGOV attaches to no bus, so there is no bus interface to
       * refresh. An unattached reference or auxiliary port falls back to the
       * value latched by initialize(); an unattached speed port reads zero
       * deviation.
       *
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(HygovExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(HygovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(HygovExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = ZERO<RealT>;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto omega_port = ports_.in.template get<HygovSignalInputs::speed>())
        {
          ws[OMEGA] = omega_port.readSignal();
        }
        if (auto pref_port = ports_.in.template get<HygovSignalInputs::pref>())
        {
          ws[PREF] = pref_port.readSignal();
        }
        if (auto paux_port = ports_.in.template get<HygovSignalInputs::paux>())
        {
          ws[PAUX] = paux_port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, p_.getData(), f);
        f_.setDataUpdated();
        return 0;
      }

      /**
       * @brief Access the monitor
       *
       * @return Monitor for this model, or nullptr when the model was
       *         constructed without data.
       */
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hygov<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Internal residual
       *
       * Evaluates the five governor states and the seven algebraic rows
       * documented in the model README. The body is kept free of branches
       * and loops so that sparse automatic differentiation resolves a fixed
       * structure; the gate curve enters as a fixed sum of smooth linear
       * segments.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal variable derivatives.
       * @param[in] wb Bus voltage components; unused, HYGOV attaches to no bus.
       * @param[in] ws External signal values on system base.
       * @param[out] f Internal residuals.
       * @return int 0 on success.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int
      Hygov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          const ScalarT*                  p,
          ScalarT*                        f) const
      {
        const ScalarT Trate = p[static_cast<size_t>(HygovParameters::Trate)];
        const ScalarT Rperm = p[static_cast<size_t>(HygovParameters::Rperm)];
        const ScalarT Rtemp = p[static_cast<size_t>(HygovParameters::Rtemp)];
        const ScalarT Tr    = p[static_cast<size_t>(HygovParameters::Tr)];
        const ScalarT Tf    = p[static_cast<size_t>(HygovParameters::Tf)];
        const ScalarT Tg    = p[static_cast<size_t>(HygovParameters::Tg)];
        const ScalarT Velm  = p[static_cast<size_t>(HygovParameters::Velm)];
        const ScalarT Gmax  = p[static_cast<size_t>(HygovParameters::Gmax)];
        const ScalarT Gmin  = p[static_cast<size_t>(HygovParameters::Gmin)];
        const ScalarT Tw    = p[static_cast<size_t>(HygovParameters::Tw)];
        const ScalarT At    = p[static_cast<size_t>(HygovParameters::At)];
        const ScalarT Dturb = p[static_cast<size_t>(HygovParameters::Dturb)];
        const ScalarT Qnl   = p[static_cast<size_t>(HygovParameters::Qnl)];
        const ScalarT Tn    = p[static_cast<size_t>(HygovParameters::Tn)];
        const ScalarT Tnp   = p[static_cast<size_t>(HygovParameters::Tnp)];
        const ScalarT db1   = p[static_cast<size_t>(HygovParameters::db1)];
        const ScalarT Hdam  = p[static_cast<size_t>(HygovParameters::Hdam)];

        const auto XN      = static_cast<size_t>(HygovInternalVariables::XN);
        const auto XF      = static_cast<size_t>(HygovInternalVariables::XF);
        const auto C       = static_cast<size_t>(HygovInternalVariables::C);
        const auto G       = static_cast<size_t>(HygovInternalVariables::G);
        const auto Q       = static_cast<size_t>(HygovInternalVariables::Q);
        const auto OMEGADB = static_cast<size_t>(HygovInternalVariables::OMEGADB);
        const auto EF      = static_cast<size_t>(HygovInternalVariables::EF);
        const auto FC      = static_cast<size_t>(HygovInternalVariables::FC);
        const auto RC      = static_cast<size_t>(HygovInternalVariables::RC);
        const auto PGV     = static_cast<size_t>(HygovInternalVariables::PGV);
        const auto H       = static_cast<size_t>(HygovInternalVariables::H);
        const auto PMECH   = static_cast<size_t>(HygovInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(HygovExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(HygovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(HygovExternalVariables::PAUX);

        const ScalarT xn      = y[XN];
        const ScalarT xf      = y[XF];
        const ScalarT c       = y[C];
        const ScalarT g       = y[G];
        const ScalarT q       = y[Q];
        const ScalarT omegadb = y[OMEGADB];
        const ScalarT ef      = y[EF];
        const ScalarT fc      = y[FC];
        const ScalarT rc      = y[RC];
        const ScalarT pgv     = y[PGV];
        const ScalarT head    = y[H];
        const ScalarT pmech   = y[PMECH];

        const ScalarT xn_dot = yp[XN];
        const ScalarT xf_dot = yp[XF];
        const ScalarT c_dot  = yp[C];
        const ScalarT g_dot  = yp[G];
        const ScalarT q_dot  = yp[Q];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = ws[PREF];
        const ScalarT paux  = ws[PAUX];

        const ScalarT yomega = Math::leadlag(omegadb, xn, Tn, Tnp);

        f[XN]      = -xn_dot + (omegadb - xn) / Tnp;
        f[XF]      = -xf_dot + (ef - xf) / Tf;
        f[C]       = -c_dot + Math::antiwindup(c, rc, Gmin, Gmax);
        f[G]       = -g_dot + (c - g) / Tg;
        f[Q]       = -q_dot + (Hdam - head) / Tw;
        f[OMEGADB] = -omegadb + Math::deadband1(omega, -db1, db1);
        f[EF]      = -ef + this->toComponentBase(pref + paux, Trate) - yomega - Rperm * c;
        f[FC]      = -Rtemp * fc + xf / Tr + (ef - xf) / Tf;
        f[RC]      = -rc + Math::clamp(fc, -Velm, Velm);
        f[PGV]     = -pgv + gatePower(g, p);
        f[H]       = -q * q + head * pgv * pgv;
        f[PMECH]   = -this->toComponentBase(pmech, Trate) + At * head * (q - Qnl) - Dturb * omega * g;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted optional parameters retain their documented defaults. Invalid
       * values throw std::invalid_argument. All-zero `Gv` and `Pgv` source
       * points select the identity gate curve.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Hygov");

        // A missing rating leaves the zero component base that verify() rejects

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Params::Trate)] = reader.readReal(Params::Trate).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Rperm)] = reader.readReal(Params::Rperm).value_or(0.04);
        p[static_cast<size_t>(Params::Rtemp)] = reader.readReal(Params::Rtemp).value_or(0.3);
        p[static_cast<size_t>(Params::Tr)]    = reader.readNonNegative(Params::Tr).value_or(5.0);
        p[static_cast<size_t>(Params::Tf)]    = reader.readNonNegative(Params::Tf).value_or(0.05);
        p[static_cast<size_t>(Params::Tg)]    = reader.readNonNegative(Params::Tg).value_or(0.5);
        p[static_cast<size_t>(Params::Velm)]  = reader.readReal(Params::Velm).value_or(0.2);
        p[static_cast<size_t>(Params::Gmax)]  = reader.readReal(Params::Gmax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::Gmin)]  = reader.readReal(Params::Gmin).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Tw)]    = reader.readNonNegative(Params::Tw).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::At)]    = reader.readReal(Params::At).value_or(1.2);
        p[static_cast<size_t>(Params::Dturb)] = reader.readReal(Params::Dturb).value_or(0.5);
        p[static_cast<size_t>(Params::Qnl)]   = reader.readReal(Params::Qnl).value_or(0.05);
        p[static_cast<size_t>(Params::Tn)]    = reader.readReal(Params::Tn).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Tnp)]   = reader.readNonNegative(Params::Tnp).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::db1)]   = reader.readReal(Params::db1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::db2)]   = reader.readReal(Params::db2).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Hdam)]  = reader.readReal(Params::Hdam).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::Gv0)]   = reader.readReal(Params::Gv0).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Gv1)]   = reader.readReal(Params::Gv1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Gv2)]   = reader.readReal(Params::Gv2).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Gv3)]   = reader.readReal(Params::Gv3).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Gv4)]   = reader.readReal(Params::Gv4).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Gv5)]   = reader.readReal(Params::Gv5).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Pgv0)]  = reader.readReal(Params::Pgv0).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Pgv1)]  = reader.readReal(Params::Pgv1).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Pgv2)]  = reader.readReal(Params::Pgv2).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Pgv3)]  = reader.readReal(Params::Pgv3).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Pgv4)]  = reader.readReal(Params::Pgv4).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Pgv5)]  = reader.readReal(Params::Pgv5).value_or(ZERO<RealT>);

        // Model data uses an all-exact-zero curve to mean "no curve supplied",
        // so this is an exact comparison by intent rather than a tolerance
        // test. Any nonzero point selects the given curve.
        auto is_nonzero = [](const ScalarT& value)
        { return value != ZERO<RealT>; };

        ScalarT* Gv  = p + static_cast<size_t>(Params::Gv0);
        ScalarT* Pgv = p + static_cast<size_t>(Params::Pgv0);
        if (std::none_of(Gv, Gv + NUM_CURVE_POINTS, is_nonzero)
            && std::none_of(Pgv, Pgv + NUM_CURVE_POINTS, is_nonzero))
        {
          const std::array<RealT, NUM_CURVE_POINTS> points{0.0, 0.2, 0.4, 0.6, 0.8, 1.0};
          std::copy(points.begin(), points.end(), Gv);
          std::copy(points.begin(), points.end(), Pgv);
        }

        if (p[static_cast<size_t>(Params::db2)] != ZERO<RealT>)
        {
          Log::warning() << "Hygov: nonzero db2 requests mechanical backlash, "
                            "but backlash is not implemented and db2 is ignored\n";
        }

        if (p[static_cast<size_t>(HygovParameters::Tr)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(HygovParameters::Tf)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(HygovParameters::Tg)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(HygovParameters::Tw)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(HygovParameters::Tnp)] < TIME_CONSTANT_MINIMUM)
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
      __attribute__((always_inline)) inline void Hygov<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        // HYGOV residuals solve explicitly for the state derivatives to preserve
        // Hessenberg form. A zero time constant would instead require an implicit
        // residual formulation, so enforce a strictly positive lower bound.
        const ScalarT minimum{TIME_CONSTANT_MINIMUM};
        p[static_cast<size_t>(HygovParameters::Tr)]  = std::max(p[static_cast<size_t>(HygovParameters::Tr)], minimum);
        p[static_cast<size_t>(HygovParameters::Tf)]  = std::max(p[static_cast<size_t>(HygovParameters::Tf)], minimum);
        p[static_cast<size_t>(HygovParameters::Tg)]  = std::max(p[static_cast<size_t>(HygovParameters::Tg)], minimum);
        p[static_cast<size_t>(HygovParameters::Tw)]  = std::max(p[static_cast<size_t>(HygovParameters::Tw)], minimum);
        p[static_cast<size_t>(HygovParameters::Tnp)] = std::max(p[static_cast<size_t>(HygovParameters::Tnp)], minimum);
      }

      /**
       * @brief Bind the monitorable variables to their internal states
       *
       * The mechanical-power output is published on the system base and the
       * remaining outputs on the component base, as documented in the model
       * README.
       */
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(HygovInternalVariables::PMECH)]; });
        monitor_->set(Variable::filter, [this]
                      { return y_.getData()[static_cast<size_t>(HygovInternalVariables::XF)]; });
        monitor_->set(Variable::desiredgate, [this]
                      { return y_.getData()[static_cast<size_t>(HygovInternalVariables::C)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(HygovInternalVariables::G)]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[static_cast<size_t>(HygovInternalVariables::Q)]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[static_cast<size_t>(HygovInternalVariables::H)]; });
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Hygov: Tr, Tf, Tg, Tw, and Tnp below "
                       << TIME_CONSTANT_MINIMUM
                       << " s are raised to preserve Hessenberg form\n";
      }

      /**
       * @brief Evaluate the nonlinear gate-to-power curve
       *
       * Sums the five smooth CommonMath linear segments spanned by the
       * `Gv`/`Pgv` points, so the same fixed expression serves the residual
       * and both scalar instantiations.
       *
       * @param[in] gate Gate position.
       * @return Turbine power at nominal head.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type
      Hygov<scalar_type, index_type>::gatePower(const ScalarT gate, const ScalarT* p) const
      {
        const ScalarT* Gv  = p + static_cast<size_t>(HygovParameters::Gv0);
        const ScalarT* Pgv = p + static_cast<size_t>(HygovParameters::Pgv0);

        ScalarT retval = Pgv[0]
                         + Math::linseg(gate, Gv[0], Gv[1], Pgv[1] - Pgv[0])
                         + Math::linseg(gate, Gv[1], Gv[2], Pgv[2] - Pgv[1])
                         + Math::linseg(gate, Gv[2], Gv[3], Pgv[3] - Pgv[2])
                         + Math::linseg(gate, Gv[3], Gv[4], Pgv[4] - Pgv[3])
                         + Math::linseg(gate, Gv[4], Gv[5], Pgv[5] - Pgv[4]);

        return retval;
      }

      /**
       * @brief Steady component-base mechanical power at a gate and dam head
       *
       * At the steady state the head equals the given dam head and the flow
       * follows the gate curve, so the PGV, H, and PMECH rows collapse to
       * @f[
       *   P_{\mathrm{m}}(g,H_{\mathrm{dam}})
       *     = A_t H_{\mathrm{dam}}
       *       \left(\sqrt{H_{\mathrm{dam}}}\,N_{\mathrm{GV}}(g)
       *             - q_{\mathrm{NL}}\right).
       * @f]
       * The expression is composed exactly as those rows compose it, so a
       * gate solved against it zeros the implemented residual at machine
       * rounding.
       *
       * @param[in] gate Gate position.
       * @param[in] Hdam Dam head.
       * @return Steady mechanical power on the component base.
       */
      template <typename scalar_type, typename index_type>
      typename Hygov<scalar_type, index_type>::RealT
      Hygov<scalar_type, index_type>::initialMechanicalPower(RealT gate,
                                                             RealT Hdam) const
      {
        const ScalarT* p = p_.getData();

        const RealT At  = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::At)]);
        const RealT Qnl = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Qnl)]);

        const RealT pgv = static_cast<RealT>(gatePower(static_cast<ScalarT>(gate), p));
        const RealT q   = std::sqrt(Hdam) * pgv;
        return At * Hdam * (q - Qnl);
      }

      /**
       * @brief Bisect a bracketed initialization residual
       *
       * Each iteration replaces one endpoint with a representable midpoint
       * strictly inside the interval. A finite floating-point interval has a
       * finite number of representable values, so the loop terminates when no
       * interior midpoint remains.
       *
       * @tparam FuncT Residual callable.
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] fa Residual at the lower endpoint.
       * @param[in] fb Residual at the upper endpoint.
       * @param[in] residual Residual callable.
       * @pre The endpoints are finite, @f$a < b@f$, and @f$f(a) \le 0 \le f(b)@f$.
       * @return The endpoint with the smaller residual magnitude, or a quiet
       *         NaN if an interior residual is NaN.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Hygov<scalar_type, index_type>::RealT
      Hygov<scalar_type, index_type>::bisectInitialRoot(RealT a,
                                                        RealT b,
                                                        RealT fa,
                                                        RealT fb,
                                                        FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }

          const RealT fmid = residual(mid);
          if (std::isnan(fmid))
          {
            return std::numeric_limits<RealT>::quiet_NaN();
          }
          if (fmid <= ZERO<RealT>)
          {
            a  = mid;
            fa = fmid;
          }
          else
          {
            b  = mid;
            fb = fmid;
          }
        }

        if (std::abs(fa) <= std::abs(fb))
        {
          return a;
        }
        return b;
      }

      /**
       * @brief Solve the steady gate position for a given mechanical power
       *
       * Initialization requires a zero speed deviation, so the residuals at
       * Gmin and Gmax decide feasibility and bisection converges to a root of
       * the nondecreasing steady-power curve at the configured dam head.
       *
       * @pre verify() reports no errors.
       *
       * @param[in] pmech Mechanical power on the component base.
       * @return The gate position, or a quiet NaN when no gate inside
       *         [Gmin, Gmax] reproduces the value within the initialization
       *         tolerance.
       *
       * @warning This function contains conditional branching and may be used
       *          during initialization, but not during residual evaluation.
       */
      template <typename scalar_type, typename index_type>
      typename Hygov<scalar_type, index_type>::RealT
      Hygov<scalar_type, index_type>::solveInitialGate(RealT pmech) const
      {
        const ScalarT* p = p_.getData();

        const RealT Gmax = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Gmax)]);
        const RealT Gmin = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Gmin)]);
        const RealT Hdam = static_cast<RealT>(p[static_cast<size_t>(HygovParameters::Hdam)]);

        const auto residual = [this, pmech, Hdam](RealT gate)
        { return initialMechanicalPower(gate, Hdam) - pmech; };

        RealT a  = Gmin;
        RealT b  = Gmax;
        RealT fa = residual(a);
        RealT fb = residual(b);

        // A value just outside the achievable range pins to the nearer gate
        // limit when it is within the initialization tolerance of that edge.
        if (fa > ZERO<RealT>)
        {
          if (fa <= INITIALIZATION_TOLERANCE)
          {
            return a;
          }
          return std::numeric_limits<RealT>::quiet_NaN();
        }
        if (fb < ZERO<RealT>)
        {
          if (-fb <= INITIALIZATION_TOLERANCE)
          {
            return b;
          }
          return std::numeric_limits<RealT>::quiet_NaN();
        }

        return bisectInitialRoot(a, b, fa, fb, residual);
      }

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
