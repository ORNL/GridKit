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
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Tgov1");

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Parameter::Trate)] = reader.readReal(Parameter::Trate).value_or(100.0);
        p[static_cast<size_t>(Parameter::R)]     = reader.readReal(Parameter::R).value_or(0.05);
        p[static_cast<size_t>(Parameter::Pvmin)] = reader.readReal(Parameter::Pvmin).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Parameter::Pvmax)] = reader.readReal(Parameter::Pvmax).value_or(ONE<RealT>);
        p[static_cast<size_t>(Parameter::T1)]    = reader.readNonNegative(Parameter::T1).value_or(0.5);
        p[static_cast<size_t>(Parameter::T2)]    = reader.readReal(Parameter::T2).value_or(2.5);
        p[static_cast<size_t>(Parameter::T3)]    = reader.readNonNegative(Parameter::T3).value_or(7.5);
        p[static_cast<size_t>(Parameter::Dt)]    = reader.readReal(Parameter::Dt).value_or(ZERO<RealT>);

        if (p[static_cast<size_t>(Tgov1Parameters::T1)] < TIME_CONSTANT_MINIMUM
            || p[static_cast<size_t>(Tgov1Parameters::T3)] < TIME_CONSTANT_MINIMUM)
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
      __attribute__((always_inline)) inline void Tgov1<scalar_type, index_type>::setDerivedParameters(ScalarT* p) const
      {
        const ScalarT minimum{TIME_CONSTANT_MINIMUM};
        p[static_cast<size_t>(Tgov1Parameters::T1)] = std::max(p[static_cast<size_t>(Tgov1Parameters::T1)], minimum);
        p[static_cast<size_t>(Tgov1Parameters::T3)] = std::max(p[static_cast<size_t>(Tgov1Parameters::T3)], minimum);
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
        if (auto pmech_port = ports_.out.template get<Tgov1SignalOutputs::pmech>())
        {
          auto*      y  = y_.getData();
          const auto PM = static_cast<IdxT>(Tgov1InternalVariables::PM);
          pmech_port.link(
              &y[static_cast<size_t>(PM)], &(this->getVariableIndex(PM)));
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
        const ScalarT* p = p_.getData();

        const RealT Trate = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::Trate)]);
        const RealT R     = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::R)]);
        const RealT Pvmax = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::Pvmax)]);
        const RealT Pvmin = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::Pvmin)]);

        Model::ConfigurationChecks checks("Tgov1");

        checks.check(Trate > ZERO<RealT>, "Trate must be positive");
        checks.check(va_system_base_ > ZERO<RealT>, "system power base must be positive");
        checks.check(R != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin <= Pvmax, "Pvmin must be less than or equal to Pvmax");
        checks.check(ports_.out.template get<Tgov1SignalOutputs::pmech>().connected(),
                     "pmech output signal must be assigned");

        auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>();
        if (speed_port.connected() && !speed_port.linked())
        {
          checks.fail("speed signal attached with no linked generator");
        }

        auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>();
        if (pref_port.connected() && !pref_port.linked())
        {
          checks.fail("pref signal attached with no linked source");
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
        const ScalarT* p = p_.getData();

        const RealT Trate = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::Trate)]);
        const RealT R     = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::R)]);
        const RealT Pvmax = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::Pvmax)]);
        const RealT Pvmin = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::Pvmin)]);
        const RealT Dt    = static_cast<RealT>(p[static_cast<size_t>(Tgov1Parameters::Dt)]);

        if (!this->verifyAndLog())
        {
          Log::error() << "Tgov1: cannot initialize with invalid configuration\n";
          return 1;
        }

        const auto XTURB = static_cast<size_t>(Tgov1InternalVariables::XTURB);
        const auto PV    = static_cast<size_t>(Tgov1InternalVariables::PV);
        const auto PM    = static_cast<size_t>(Tgov1InternalVariables::PM);

        auto* y = y_.getData();

        ScalarT omega0{ZERO<RealT>};
        if (auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>())
        {
          omega0 = speed_port.readSignal();
        }

        const ScalarT pmech0 = y[PM];
        const ScalarT pm0    = this->toComponentBase(pmech0, Trate);
        const ScalarT pv0    = pm0 + Dt * omega0;
        const ScalarT pref   = this->toSystemBase(omega0 + R * pv0, Trate);

        const RealT pv0_value       = static_cast<RealT>(pv0);
        const RealT limit_tolerance = static_cast<RealT>(4.0) * std::numeric_limits<RealT>::epsilon();
        if (pv0_value < Pvmin - limit_tolerance || pv0_value > Pvmax + limit_tolerance)
        {
          Log::error() << "Tgov1: initial valve position is outside [Pvmin, Pvmax]. "
                          "Check initial dispatch and valve limits\n";
          return 1;
        }

        y[XTURB] = pv0;
        y[PV]    = pv0;

        pref_set_ = static_cast<RealT>(pref);
        if (auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>())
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
        tag_[0] = true;  // xturb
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
          const ScalarT*                  p,
          ScalarT*                        f) const
      {
        const ScalarT Trate = p[static_cast<size_t>(Tgov1Parameters::Trate)];
        const ScalarT R     = p[static_cast<size_t>(Tgov1Parameters::R)];
        const ScalarT T1    = p[static_cast<size_t>(Tgov1Parameters::T1)];
        const ScalarT T2    = p[static_cast<size_t>(Tgov1Parameters::T2)];
        const ScalarT T3    = p[static_cast<size_t>(Tgov1Parameters::T3)];
        const ScalarT Pvmax = p[static_cast<size_t>(Tgov1Parameters::Pvmax)];
        const ScalarT Pvmin = p[static_cast<size_t>(Tgov1Parameters::Pvmin)];
        const ScalarT Dt    = p[static_cast<size_t>(Tgov1Parameters::Dt)];

        const auto XTURB = static_cast<size_t>(Tgov1InternalVariables::XTURB);
        const auto PV    = static_cast<size_t>(Tgov1InternalVariables::PV);
        const auto PM    = static_cast<size_t>(Tgov1InternalVariables::PM);

        const auto DELTAOMEGA = static_cast<size_t>(Tgov1ExternalVariables::DELTAOMEGA);
        const auto PREF       = static_cast<size_t>(Tgov1ExternalVariables::PREF);

        const ScalarT xturb = y[XTURB];
        const ScalarT pv    = y[PV];
        const ScalarT pmech = y[PM];

        const ScalarT xturb_dot = yp[XTURB];
        const ScalarT pv_dot    = yp[PV];

        const ScalarT omega = ws[DELTAOMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF], Trate);
        const ScalarT pturb = Math::leadlag(pv, xturb, T2, T3);

        f[XTURB] = -xturb_dot + (pv - xturb) / T3;
        f[PV]    = -pv_dot + Math::antiwindup(pv, -pv + (pref - omega) / R, Pvmin, Pvmax) / T1;
        f[PM]    = -this->toComponentBase(pmech, Trate) + pturb - Dt * omega;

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

        if (auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>())
        {
          ws_indices_[DELTAOMEGA] = speed_port.signalVariableIndex();
        }

        if (auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>())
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

        if (auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>())
        {
          ws[DELTAOMEGA] = speed_port.readSignal();
        }

        if (auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>())
        {
          ws[PREF] = pref_port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        evaluateInternalResidual(y, yp, nullptr, ws, p_.getData(), f);

        f_.setDataUpdated();

        return 0;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
