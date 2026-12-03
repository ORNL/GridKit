#pragma once

/**
 * @file Tgov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @brief Definition of the TGOV1 turbine-governor model.
 */

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Constructs a Tgov1 governor model from its parameters
       *
       * @param data Data to initialize the model from.
       */
      template <typename scalar_type, typename index_type>
      Tgov1<scalar_type, index_type>::Tgov1(
          const ModelDataT& data)
      {
        initializeParameters(data);

        size_ = 3;
        setDerivedParams();
      }

      /**
       * @brief Helper function to extract and assign model parameters.
       *
       * Parses values from the ModelDataT and assigns them to internal
       * parameters.
       *
       * @param data Structure containing model parameters.
       */
      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter    = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::ParameterReader    reader(data, "Tgov1");
        const Model::InitialValueReader initial_values(data, "Tgov1");

        pmech_init_ = initial_values.readReal(InitialValue::pmech);
        pref_init_  = initial_values.readReal(InitialValue::pref);

        Trate_ = reader.readReal(Parameter::Trate).value_or(Trate_);
        R_     = reader.readReal(Parameter::R).value_or(R_);
        Pvmin_ = reader.readReal(Parameter::Pvmin).value_or(Pvmin_);
        Pvmax_ = reader.readReal(Parameter::Pvmax).value_or(Pvmax_);
        T1_    = reader.readNonNegative(Parameter::T1).value_or(T1_);
        T2_    = reader.readReal(Parameter::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Parameter::T3).value_or(T3_);
        Dt_    = reader.readReal(Parameter::Dt).value_or(Dt_);
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Tgov1: T1 and T3 below " << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor\n";
      }

      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::setDerivedParams()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(Trate_ * static_cast<RealT>(1.0e6));
      }

      /**
       * @brief Whether two initial values agree within INITIAL_VALUE_TOLERANCE
       *
       * The tolerance is relative to the larger magnitude, and absolute below one.
       * Nonfinite values never agree.
       */
      template <typename scalar_type, typename index_type>
      bool Tgov1<scalar_type, index_type>::agrees(RealT a, RealT b)
      {
        if (!std::isfinite(a) || !std::isfinite(b))
        {
          return false;
        }
        const RealT scale = std::max({ONE<RealT>, std::abs(a), std::abs(b)});
        return std::abs(a - b) <= INITIAL_VALUE_TOLERANCE * scale;
      }

      /**
       * @brief The pmech a connected machine seeded during this initialization
       *
       * A machine that initializes before TGOV1 writes pmech after allocate()
       * seeded it. Once a machine has supplied pmech, a later pass keeps taking
       * it from the machine, even if it rewrote the same value.
       *
       * Transitional: needed only while machines seed pmech by backward
       * initialization (issues #405 and #656).
       *
       * @return The machine value, or nothing when no machine wrote pmech
       */
      template <typename scalar_type, typename index_type>
      std::optional<typename Tgov1<scalar_type, index_type>::RealT>
      Tgov1<scalar_type, index_type>::machineSeededPmech()
      {
        const auto  PM      = static_cast<size_t>(Tgov1InternalVariables::PM);
        const RealT current = static_cast<RealT>(y_.getData()[PM]);

        if (pmech_from_machine_ || !sameBits(current, pmech_seed_))
        {
          return current;
        }
        return std::nullopt;
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /*!
       * @brief Allocate memory for model
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::allocate()
      {
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        // Allocate local component data
        auto size = static_cast<size_t>(size_); // avoid compiler warnings

        tag_.resize(size);

        variable_indices_.resize(size);
        residual_indices_.resize(size);

        // Default variable and residual index mapping to local index
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        // Resize signal variable data
        const auto signal_size = Utilities::enum_size<Tgov1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        // Set output signals
        if (auto pmech_port = ports_.out.template port<Tgov1SignalOutputs::pmech>())
        {
          auto*      y  = y_.getData();
          const auto PM = static_cast<IdxT>(Tgov1InternalVariables::PM);
          pmech_port.link(
              &y[static_cast<size_t>(PM)], &(this->getVariableIndex(PM)));
        }

        // Seed the pmech output from the state. A machine that seeds pmech
        // before initialize() overwrites this value, which initialize() detects.
        if (hasStateInitialValues())
        {
          auto*      y  = y_.getData();
          const auto PM = static_cast<size_t>(Tgov1InternalVariables::PM);

          pmech_seed_         = pmech_init_.value_or(unseededPmech());
          pmech_from_machine_ = false;
          y[PM]               = static_cast<ScalarT>(pmech_seed_);
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief verify method checks that attached signals are also linked
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov1");

        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(std::isfinite(Trate_ * static_cast<RealT>(1.0e6)), "Trate must be finite in VA");
        checks.check(va_system_base_ > ZERO<RealT>, "system power base must be positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must be less than or equal to Pvmax");
        checks.check(ports_.out.template port<Tgov1SignalOutputs::pmech>().connected(),
                     "pmech output signal must be assigned");

        auto speed_port = ports_.in.template port<Tgov1SignalInputs::speed>();
        if (speed_port.connected() && !speed_port.linked())
        {
          checks.fail("speed signal attached with no linked generator");
        }

        auto pref_port = ports_.in.template port<Tgov1SignalInputs::pref>();
        if (pref_port.connected() && !pref_port.linked())
        {
          checks.fail("pref signal attached with no linked source");
        }

        if (pref_port.connected() && pref_init_)
        {
          checks.fail("pref initial value given while the pref signal is connected; "
                      "set the reference at its source");
        }

        return checks;
      }

      /**
       * @brief Initialization of the Governor
       *
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tgov1: cannot initialize with invalid configuration\n";
          return 1;
        }

        const auto PTX = static_cast<size_t>(Tgov1InternalVariables::PTX);
        const auto PV  = static_cast<size_t>(Tgov1InternalVariables::PV);
        const auto PM  = static_cast<size_t>(Tgov1InternalVariables::PM);

        auto* y = y_.getData();

        ScalarT omega0{ZERO<RealT>};
        if (auto speed_port = ports_.in.template port<Tgov1SignalInputs::speed>())
        {
          omega0 = speed_port.readSignal();
        }

        if (!std::isfinite(static_cast<RealT>(omega0)))
        {
          Log::error() << "Tgov1: speed signal is not finite\n";
          return 1;
        }

        // pmech and pref are on system base at the ports; the valve
        // equations use the component (Trate) base
        ScalarT pv0{ZERO<RealT>};
        ScalarT pref0{ZERO<RealT>};
        ScalarT pmech0{y[PM]};
        bool    machine_seeded = false;

        if (!hasStateInitialValues())
        {
          // The connected machine seeds pmech
          pv0   = this->toComponentBase(pmech0) + Dt_ * omega0;
          pref0 = this->toSystemBase(omega0 + R_ * pv0);
        }
        else
        {
          const std::optional<RealT> machine = machineSeededPmech();
          machine_seeded                     = machine.has_value();

          std::optional<RealT> pmech_known;
          if (pmech_init_)
          {
            if (machine && !agrees(*machine, *pmech_init_))
            {
              Log::error() << "Tgov1: initial pmech " << *pmech_init_
                           << " conflicts with pmech " << *machine
                           << " seeded by the connected machine\n";
              return 1;
            }
            // Keep the machine's value so the coupled steady state is exact
            pmech_known = machine.value_or(*pmech_init_);
          }
          else
          {
            pmech_known = machine;
          }

          if (pmech_known)
          {
            pmech0 = static_cast<ScalarT>(*pmech_known);
            pv0    = this->toComponentBase(pmech0) + Dt_ * omega0;
            pref0  = this->toSystemBase(omega0 + R_ * pv0);

            if (pref_init_ && !agrees(static_cast<RealT>(pref0), *pref_init_))
            {
              Log::error() << "Tgov1: initial pref " << *pref_init_
                           << " conflicts with pref " << static_cast<RealT>(pref0)
                           << " required by pmech " << *pmech_known << "\n";
              return 1;
            }
          }
          else
          {
            // Only pref is known: invert the steady-state valve equation
            pref0  = static_cast<ScalarT>(*pref_init_);
            pv0    = (this->toComponentBase(pref0) - omega0) / R_;
            pmech0 = this->toSystemBase(pv0 - Dt_ * omega0);
          }
        }

        const ScalarT pturb0 = pv0;

        if (!std::isfinite(static_cast<RealT>(pmech0))
            || !std::isfinite(static_cast<RealT>(pv0))
            || !std::isfinite(static_cast<RealT>(pref0)))
        {
          Log::error() << "Tgov1: initial pmech, valve position or pref is not finite\n";
          return 1;
        }

        const RealT pv0_value       = static_cast<RealT>(pv0);
        const RealT limit_tolerance = static_cast<RealT>(4.0) * std::numeric_limits<RealT>::epsilon();
        if (pv0_value < Pvmin_ - limit_tolerance || pv0_value > Pvmax_ + limit_tolerance)
        {
          Log::error() << "Tgov1: initial valve position is outside [Pvmin, Pvmax]. "
                          "Check initial dispatch and valve limits\n";
          return 1;
        }

        y[PTX] = pturb0;
        y[PV]  = pv0;
        y[PM]  = pmech0;

        if (hasStateInitialValues())
        {
          pmech_seed_         = static_cast<RealT>(pmech0);
          pmech_from_machine_ = machine_seeded;
        }

        pref_set_ = static_cast<RealT>(pref0);
        if (auto pref_port = ports_.in.template port<Tgov1SignalInputs::pref>())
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
       * @brief Identify differential variables.
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[0] = true;  // Ptx
        tag_[1] = true;  // Pv
        tag_[2] = false; // Pmech

        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * @param rel_tol The relative tolerance which can be used to pick the
       *        absolute tolerance.
       * @tparam scalar_type Scalar data type
       * @tparam index_type Index data type
       * @return int 0 if successful, non-zero otherwise.
       *
       * This represents a "noise" level close to zero for which pure relative
       * error cannot be used.
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Internal residuals
       *
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PTX = static_cast<size_t>(Tgov1InternalVariables::PTX);
        const auto PV  = static_cast<size_t>(Tgov1InternalVariables::PV);
        const auto PM  = static_cast<size_t>(Tgov1InternalVariables::PM);

        const auto DELTAOMEGA = static_cast<size_t>(Tgov1ExternalVariables::DELTAOMEGA);
        const auto PREF       = static_cast<size_t>(Tgov1ExternalVariables::PREF);

        const ScalarT pturb = y[PTX];
        const ScalarT pv    = y[PV];
        const ScalarT pmech = y[PM];

        const ScalarT pturb_dot = yp[PTX];
        const ScalarT pv_dot    = yp[PV];

        const ScalarT omega = ws[DELTAOMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);

        f[PTX] = -pturb_dot - (pturb - pv - T2_ * pv_dot) / T3_;
        f[PV]  = -pv_dot + Math::antiwindup(pv, -pv + (pref - omega) / R_, Pvmin_, Pvmax_) / T1_;
        f[PM]  = -this->toComponentBase(pmech) + pturb - Dt_ * omega;

        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::setSignalIndices()
      {
        const auto DELTAOMEGA = static_cast<size_t>(Tgov1ExternalVariables::DELTAOMEGA);
        const auto PREF       = static_cast<size_t>(Tgov1ExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);

        if (auto speed_port = ports_.in.template port<Tgov1SignalInputs::speed>())
        {
          ws_indices_[DELTAOMEGA] = speed_port.signalVariableIndex();
        }

        if (auto pref_port = ports_.in.template port<Tgov1SignalInputs::pref>())
        {
          ws_indices_[PREF] = pref_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Residuals of system equations
       *
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateResidual()
      {
        const auto DELTAOMEGA = static_cast<size_t>(Tgov1ExternalVariables::DELTAOMEGA);
        const auto PREF       = static_cast<size_t>(Tgov1ExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[DELTAOMEGA] = ScalarT{ZERO<RealT>};
        ws[PREF]       = pref_set_;

        if (auto speed_port = ports_.in.template port<Tgov1SignalInputs::speed>())
        {
          ws[DELTAOMEGA] = speed_port.readSignal();
        }

        if (auto pref_port = ports_.in.template port<Tgov1SignalInputs::pref>())
        {
          ws[PREF] = pref_port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        evaluateInternalResidual(y, yp, nullptr, ws, f);

        f_.setDataUpdated();

        return 0;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
