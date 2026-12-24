/**
 * @file Pauxss1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PAUXSS1A auxiliary power controller model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PAUXSS1A/Pauxss1a.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PAUXSS1A/Pauxss1aData.hpp>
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
       * @brief Construct a PAUXSS1A auxiliary power controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pauxss1a<scalar_type, index_type>::Pauxss1a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pauxss1aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pauxss1a<scalar_type, index_type>::~Pauxss1a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::allocate()
      {
        const auto PAUX = static_cast<size_t>(Pauxss1aInternalVariables::PAUX);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Pauxss1aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pauxss1aSignalOutputs::paux>())
        {
          port.link(&y[PAUX], &(this->getVariableIndex(static_cast<IdxT>(PAUX))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PAUXSS1A configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pauxss1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pauxss1a");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ics_ >= static_cast<IdxT>(1) && Ics_ <= static_cast<IdxT>(3), "Ics must be 1, 2, or 3");
        checks.check(Lsmin_ <= ZERO<RealT> && Lsmax_ >= ZERO<RealT> && Lsmin_ < Lsmax_, "Lsmin must be nonpositive, Lsmax nonnegative, and the two different");
        checks.check(Ics_ != static_cast<IdxT>(1) || ports_.in.template get<Pauxss1aSignalInputs::freq>().connected(), "freq signal is required when Ics is 1");
        checks.check(Ics_ != static_cast<IdxT>(2) || ports_.in.template get<Pauxss1aSignalInputs::pelec>().connected(), "pelec signal is required when Ics is 2");
        checks.check(Ics_ != static_cast<IdxT>(3) || ports_.in.template get<Pauxss1aSignalInputs::pbranch>().connected(), "pbranch signal is required when Ics is 3");
        checks.check(ports_.out.template get<Pauxss1aSignalOutputs::paux>().connected(), "paux output signal must be assigned");

        auto check_attached_signal = [&]<Pauxss1aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pauxss1aSignalInputs::freq>("freq");
        check_attached_signal.template operator()<Pauxss1aSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Pauxss1aSignalInputs::pbranch>("pbranch");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::initialize()
      {
        const auto X6   = static_cast<size_t>(Pauxss1aInternalVariables::X6);
        const auto X5   = static_cast<size_t>(Pauxss1aInternalVariables::X5);
        const auto N1   = static_cast<size_t>(Pauxss1aInternalVariables::N1);
        const auto N2   = static_cast<size_t>(Pauxss1aInternalVariables::N2);
        const auto X2   = static_cast<size_t>(Pauxss1aInternalVariables::X2);
        const auto X4   = static_cast<size_t>(Pauxss1aInternalVariables::X4);
        const auto PAUX = static_cast<size_t>(Pauxss1aInternalVariables::PAUX);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pauxss1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::pbranch>())
        {
          pbranch_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT freq    = static_cast<RealT>(freq_set_);
        const RealT pelec   = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT pbranch = this->toComponentBase(static_cast<RealT>(pbranch_set_));

        ret = std::isfinite(freq) && std::isfinite(pelec) && std::isfinite(pbranch);
        if (!ret)
        {
          Log::error() << "Pauxss1a: initial values must be finite\n";
          return 1;
        }

        const RealT x6   = freq_in_ * freq + pelec_in_ * pelec + branch_in_ * pbranch;
        const RealT x5   = x6;
        const RealT n1   = ZERO<RealT>;
        const RealT n2   = ZERO<RealT>;
        const RealT x2   = ZERO<RealT>;
        const RealT x4   = ZERO<RealT>;
        const RealT paux = this->toSystemBase(Math::clamp(ZERO<RealT>, Lsmin_, Lsmax_));

        y[X6]   = x6;
        y[X5]   = x5;
        y[N1]   = n1;
        y[N2]   = n2;
        y[X2]   = x2;
        y[X4]   = x4;
        y[PAUX] = paux;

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
      int Pauxss1a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X6 = static_cast<size_t>(Pauxss1aInternalVariables::X6);
        const auto X5 = static_cast<size_t>(Pauxss1aInternalVariables::X5);
        const auto N1 = static_cast<size_t>(Pauxss1aInternalVariables::N1);
        const auto N2 = static_cast<size_t>(Pauxss1aInternalVariables::N2);
        const auto X2 = static_cast<size_t>(Pauxss1aInternalVariables::X2);
        const auto X4 = static_cast<size_t>(Pauxss1aInternalVariables::X4);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X6] = true;
        tag_[X5] = true;
        tag_[N1] = true;
        tag_[N2] = true;
        tag_[X2] = true;
        tag_[X4] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::setSignalIndices()
      {
        const auto FREQ    = static_cast<size_t>(Pauxss1aExternalVariables::FREQ);
        const auto PELEC   = static_cast<size_t>(Pauxss1aExternalVariables::PELEC);
        const auto PBRANCH = static_cast<size_t>(Pauxss1aExternalVariables::PBRANCH);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::pbranch>())
        {
          ws_indices_[PBRANCH] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::evaluateResidual()
      {
        const auto FREQ    = static_cast<size_t>(Pauxss1aExternalVariables::FREQ);
        const auto PELEC   = static_cast<size_t>(Pauxss1aExternalVariables::PELEC);
        const auto PBRANCH = static_cast<size_t>(Pauxss1aExternalVariables::PBRANCH);

        auto* ws = ws_.getData();

        ws[FREQ]    = freq_set_;
        ws[PELEC]   = pelec_set_;
        ws[PBRANCH] = pbranch_set_;

        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pauxss1aSignalInputs::pbranch>())
        {
          ws[PBRANCH] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pauxss1a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pauxss1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X6   = static_cast<size_t>(Pauxss1aInternalVariables::X6);
        const auto X5   = static_cast<size_t>(Pauxss1aInternalVariables::X5);
        const auto N1   = static_cast<size_t>(Pauxss1aInternalVariables::N1);
        const auto N2   = static_cast<size_t>(Pauxss1aInternalVariables::N2);
        const auto X2   = static_cast<size_t>(Pauxss1aInternalVariables::X2);
        const auto X4   = static_cast<size_t>(Pauxss1aInternalVariables::X4);
        const auto PAUX = static_cast<size_t>(Pauxss1aInternalVariables::PAUX);

        const auto FREQ    = static_cast<size_t>(Pauxss1aExternalVariables::FREQ);
        const auto PELEC   = static_cast<size_t>(Pauxss1aExternalVariables::PELEC);
        const auto PBRANCH = static_cast<size_t>(Pauxss1aExternalVariables::PBRANCH);

        const ScalarT x6   = y[X6];
        const ScalarT x5   = y[X5];
        const ScalarT n1   = y[N1];
        const ScalarT n2   = y[N2];
        const ScalarT x2   = y[X2];
        const ScalarT x4   = y[X4];
        const ScalarT paux = y[PAUX];

        const ScalarT x6_dot = yp[X6];
        const ScalarT x5_dot = yp[X5];
        const ScalarT n1_dot = yp[N1];
        const ScalarT n2_dot = yp[N2];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x4_dot = yp[X4];

        const ScalarT freq    = ws[FREQ];
        const ScalarT pelec   = this->toComponentBase(ws[PELEC]);
        const ScalarT pbranch = this->toComponentBase(ws[PBRANCH]);

        const ScalarT u  = freq_in_ * freq + pelec_in_ * pelec + branch_in_ * pbranch;
        const ScalarT vw = Ks_ * (x6 - x5);
        const ScalarT v1 = Math::leadlag(n1, x2, T1_, T2_);
        const ScalarT v2 = Math::leadlag(v1, x4, T3_, T4_);

        f[X6]   = -x6_dot + (u - x6) / T6_;
        f[X5]   = -x5_dot + (x6 - x5) / T5_;
        f[N1]   = -n1_dot + second_on_ * n2 + G1_ * (vw - n1);
        f[N2]   = -n2_dot + G2_ * (vw - n1 - A1_ * n2) - (ONE<RealT> - second_on_) * n2;
        f[X2]   = -x2_dot + (n1 - x2) / T2_;
        f[X4]   = -x4_dot + (v1 - x4) / T4_;
        f[PAUX] = -this->toComponentBase(paux) + Math::clamp(v2, Lsmin_, Lsmax_);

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
      void Pauxss1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pauxss1a");

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        FlowDir_ = reader.readInteger(Params::FlowDir).value_or(FlowDir_);
        Ics_     = reader.readInteger(Params::Ics).value_or(Ics_);
        A1_      = reader.readNonNegative(Params::A1).value_or(A1_);
        A2_      = reader.readNonNegative(Params::A2).value_or(A2_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_      = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_      = reader.readNonNegative(Params::T6).value_or(T6_);
        Ks_      = reader.readReal(Params::Ks).value_or(Ks_);
        Lsmax_   = reader.readReal(Params::Lsmax).value_or(Lsmax_);
        Lsmin_   = reader.readReal(Params::Lsmin).value_or(Lsmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pauxss1a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::paux, [this]
                      { return y_.getData()[static_cast<size_t>(Pauxss1aInternalVariables::PAUX)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pauxss1a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pauxss1a: T2, T4, T5, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pauxss1a<scalar_type, index_type>::setDerivedParameters()
      {
        if (T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Ics_ == static_cast<IdxT>(1))
        {
          freq_in_ = ONE<RealT>;
        }
        if (Ics_ == static_cast<IdxT>(2))
        {
          pelec_in_ = ONE<RealT>;
        }
        if (Ics_ == static_cast<IdxT>(3))
        {
          branch_in_ = ONE<RealT>;
          if (FlowDir_ < static_cast<IdxT>(0))
          {
            branch_in_ = -ONE<RealT>;
          }
        }
        if (A2_ > ZERO<RealT>)
        {
          second_on_ = ONE<RealT>;
        }
        if (A2_ == ZERO<RealT>)
        {
          G1_ = ONE<RealT> / std::max(A1_, TIME_CONSTANT_MINIMUM);
        }
        if (A2_ > ZERO<RealT>)
        {
          G2_ = ONE<RealT> / A2_;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
