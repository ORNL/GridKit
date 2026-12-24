/**
 * @file HrsgsimpleImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HRSGSimple governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HRSGSimple/Hrsgsimple.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HRSGSimple/HrsgsimpleData.hpp>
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
       * @brief Construct a HRSGSimple governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hrsgsimple<scalar_type, index_type>::Hrsgsimple(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<HrsgsimpleInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Hrsgsimple<scalar_type, index_type>::~Hrsgsimple()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(HrsgsimpleInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<HrsgsimpleExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<HrsgsimpleSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the HRSGSimple configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hrsgsimple<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hrsgsimple");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(ports_.out.template get<HrsgsimpleSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<HrsgsimpleSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<HrsgsimpleSignalInputs::psource1>("psource1");
        check_attached_signal.template operator()<HrsgsimpleSignalInputs::psource2>("psource2");
        check_attached_signal.template operator()<HrsgsimpleSignalInputs::psource3>("psource3");
        check_attached_signal.template operator()<HrsgsimpleSignalInputs::psource4>("psource4");
        check_attached_signal.template operator()<HrsgsimpleSignalInputs::psource5>("psource5");
        check_attached_signal.template operator()<HrsgsimpleSignalInputs::psource6>("psource6");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::initialize()
      {
        const auto XP    = static_cast<size_t>(HrsgsimpleInternalVariables::XP);
        const auto PMECH = static_cast<size_t>(HrsgsimpleInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Hrsgsimple: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource1>())
        {
          psource1_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource2>())
        {
          psource2_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource3>())
        {
          psource3_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource4>())
        {
          psource4_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource5>())
        {
          psource5_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource6>())
        {
          psource6_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT psource1 = this->toComponentBase(static_cast<RealT>(psource1_set_));
        const RealT psource2 = this->toComponentBase(static_cast<RealT>(psource2_set_));
        const RealT psource3 = this->toComponentBase(static_cast<RealT>(psource3_set_));
        const RealT psource4 = this->toComponentBase(static_cast<RealT>(psource4_set_));
        const RealT psource5 = this->toComponentBase(static_cast<RealT>(psource5_set_));
        const RealT psource6 = this->toComponentBase(static_cast<RealT>(psource6_set_));

        ret = std::isfinite(pmech) && std::isfinite(psource1) && std::isfinite(psource2) && std::isfinite(psource3) && std::isfinite(psource4) && std::isfinite(psource5) && std::isfinite(psource6);
        if (!ret)
        {
          Log::error() << "Hrsgsimple: initial values must be finite\n";
          return 1;
        }

        const RealT xp = this->toComponentBase(pmech);

        ret = xp >= ZERO<RealT> && xp <= Pmax_;
        if (!ret)
        {
          Log::error() << "Hrsgsimple: initial mechanical power is outside the limits\n";
          return 1;
        }

        const RealT psum = K1_ * psource1 + K2_ * psource2 + K3_ * psource3 + K4_ * psource4 + K5_ * psource5 + K6_ * psource6;

        ret = psum > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Hrsgsimple: initial source power must be positive\n";
          return 1;
        }

        mult_ = xp / psum;

        y[XP] = xp;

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
      int Hrsgsimple<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XP = static_cast<size_t>(HrsgsimpleInternalVariables::XP);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XP] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::setSignalIndices()
      {
        const auto PSOURCE1 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE1);
        const auto PSOURCE2 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE2);
        const auto PSOURCE3 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE3);
        const auto PSOURCE4 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE4);
        const auto PSOURCE5 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE5);
        const auto PSOURCE6 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE6);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource1>())
        {
          ws_indices_[PSOURCE1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource2>())
        {
          ws_indices_[PSOURCE2] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource3>())
        {
          ws_indices_[PSOURCE3] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource4>())
        {
          ws_indices_[PSOURCE4] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource5>())
        {
          ws_indices_[PSOURCE5] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource6>())
        {
          ws_indices_[PSOURCE6] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Hrsgsimple<scalar_type, index_type>::evaluateResidual()
      {
        const auto PSOURCE1 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE1);
        const auto PSOURCE2 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE2);
        const auto PSOURCE3 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE3);
        const auto PSOURCE4 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE4);
        const auto PSOURCE5 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE5);
        const auto PSOURCE6 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE6);

        auto* ws = ws_.getData();

        ws[PSOURCE1] = psource1_set_;
        ws[PSOURCE2] = psource2_set_;
        ws[PSOURCE3] = psource3_set_;
        ws[PSOURCE4] = psource4_set_;
        ws[PSOURCE5] = psource5_set_;
        ws[PSOURCE6] = psource6_set_;

        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource1>())
        {
          ws[PSOURCE1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource2>())
        {
          ws[PSOURCE2] = port.readSignal();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource3>())
        {
          ws[PSOURCE3] = port.readSignal();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource4>())
        {
          ws[PSOURCE4] = port.readSignal();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource5>())
        {
          ws[PSOURCE5] = port.readSignal();
        }
        if (auto port = ports_.in.template get<HrsgsimpleSignalInputs::psource6>())
        {
          ws[PSOURCE6] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hrsgsimple<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Hrsgsimple<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XP    = static_cast<size_t>(HrsgsimpleInternalVariables::XP);
        const auto PMECH = static_cast<size_t>(HrsgsimpleInternalVariables::PMECH);

        const auto PSOURCE1 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE1);
        const auto PSOURCE2 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE2);
        const auto PSOURCE3 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE3);
        const auto PSOURCE4 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE4);
        const auto PSOURCE5 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE5);
        const auto PSOURCE6 = static_cast<size_t>(HrsgsimpleExternalVariables::PSOURCE6);

        const ScalarT xp    = y[XP];
        const ScalarT pmech = y[PMECH];

        const ScalarT xp_dot = yp[XP];

        const ScalarT psource1 = this->toComponentBase(ws[PSOURCE1]);
        const ScalarT psource2 = this->toComponentBase(ws[PSOURCE2]);
        const ScalarT psource3 = this->toComponentBase(ws[PSOURCE3]);
        const ScalarT psource4 = this->toComponentBase(ws[PSOURCE4]);
        const ScalarT psource5 = this->toComponentBase(ws[PSOURCE5]);
        const ScalarT psource6 = this->toComponentBase(ws[PSOURCE6]);

        const ScalarT psum = K1_ * psource1 + K2_ * psource2 + K3_ * psource3 + K4_ * psource4 + K5_ * psource5 + K6_ * psource6;

        f[XP]    = -xp_dot + Math::antiwindup(xp, mult_ * psum - xp, ZERO<RealT>, Pmax_) / T_;
        f[PMECH] = -this->toComponentBase(pmech) + xp;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Hrsgsimple<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Hrsgsimple");

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        K1_   = reader.readNonNegative(Params::K1).value_or(K1_);
        K2_   = reader.readNonNegative(Params::K2).value_or(K2_);
        K3_   = reader.readNonNegative(Params::K3).value_or(K3_);
        K4_   = reader.readNonNegative(Params::K4).value_or(K4_);
        K5_   = reader.readNonNegative(Params::K5).value_or(K5_);
        K6_   = reader.readNonNegative(Params::K6).value_or(K6_);
        T_    = reader.readNonNegative(Params::T).value_or(T_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hrsgsimple<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(HrsgsimpleInternalVariables::PMECH)]; });
        monitor_->set(Variable::multiplier, [this]
                      { return mult_; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Hrsgsimple<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Hrsgsimple: T below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hrsgsimple<scalar_type, index_type>::setDerivedParameters()
      {
        if (T_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T_ = std::max(T_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
