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
        setInitialValues(data);
        initializeParameters(data);

        size_ = 3;
        setDerivedParams();
      }

      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader reader(data, "Tgov1");
        pmech_ = reader.readReal(InitialValue::pmech).value_or(ZERO<RealT>);
        speed_ = reader.readReal(InitialValue::speed).value_or(ZERO<RealT>);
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

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Check governor parameters and power bases
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1<scalar_type, index_type>::verifyParameters() const
      {
        Model::ConfigurationChecks checks("Tgov1");

        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(va_system_base_ > ZERO<RealT>, "system power base must be positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must be less than or equal to Pvmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1<scalar_type, index_type>::verify() const
      {
        auto checks = verifyParameters();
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
        return checks;
      }

      template <typename scalar_type, typename index_type>
      auto Tgov1<scalar_type, index_type>::valvePosition(RealT pmech, RealT speed) const -> RealT
      {
        return this->toComponentBase(pmech) + Dt_ * speed;
      }

      template <typename scalar_type, typename index_type>
      auto Tgov1<scalar_type, index_type>::referencePower(RealT valve, RealT speed) const -> RealT
      {
        return this->toSystemBase(speed + R_ * valve);
      }

      template <typename scalar_type, typename index_type>
      bool Tgov1<scalar_type, index_type>::validValvePosition(RealT valve) const
      {
        const RealT tolerance = static_cast<RealT>(4.0) * std::numeric_limits<RealT>::epsilon();
        return valve >= Pvmin_ - tolerance && valve <= Pvmax_ + tolerance;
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

        const auto XTURB = static_cast<size_t>(Tgov1InternalVariables::XTURB);
        const auto PV    = static_cast<size_t>(Tgov1InternalVariables::PV);
        const auto PM    = static_cast<size_t>(Tgov1InternalVariables::PM);

        auto* y = y_.getData();

        const RealT valve = valvePosition(pmech_, speed_);
        if (!validValvePosition(valve))
        {
          Log::error() << "Tgov1: initial valve position is outside [Pvmin, Pvmax]. "
                          "Check initial dispatch and valve limits\n";
          return 1;
        }

        y[PM]    = pmech_;
        y[XTURB] = valve;
        y[PV]    = valve;

        pref_set_ = referencePower(valve, speed_);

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
          ScalarT*                        f)
      {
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
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT pturb = Math::leadlag(pv, xturb, T2_, T3_);

        f[XTURB] = -xturb_dot + (pv - xturb) / T3_;
        f[PV]    = -pv_dot + Math::antiwindup(pv, -pv + (pref - omega) / R_, Pvmin_, Pvmax_) / T1_;
        f[PM]    = -this->toComponentBase(pmech) + pturb - Dt_ * omega;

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

        ws[DELTAOMEGA] = speed_;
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
