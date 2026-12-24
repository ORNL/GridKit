/**
 * @file Pss6cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS6C stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS6C/Pss6c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS6C/Pss6cData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a PSS6C stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss6c<scalar_type, index_type>::Pss6c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pss6cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pss6c<scalar_type, index_type>::~Pss6c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Pss6cInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Pss6cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pss6cSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PSS6C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss6c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss6c");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Td_ > ZERO<RealT>, "Td must be positive");
        checks.check(Ti1_ > ZERO<RealT> && Ti2_ > ZERO<RealT> && Ti3_ > ZERO<RealT> && Ti4_ > ZERO<RealT>, "Ti1, Ti2, Ti3, and Ti4 must be positive");
        checks.check(Vsi1min_ < Vsi1max_, "Vsi1min must be less than Vsi1max");
        checks.check(Vsi2min_ < Vsi2max_, "Vsi2min must be less than Vsi2max");
        checks.check(VSTmin_ <= ZERO<RealT> && VSTmax_ >= ZERO<RealT>, "VSTmin must be nonpositive and VSTmax nonnegative");
        checks.check(PSSActivation_ == PSSDeactivation_, "PSSDeactivation must equal PSSActivation");
        checks.check(ports_.in.template get<Pss6cSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Pss6cSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Pss6cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pss6cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Pss6cSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Pss6cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss6cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss6cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss6cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss6cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss6cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss6cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss6cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss6cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss6cInternalVariables::X10);
        const auto VSS = static_cast<size_t>(Pss6cInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pss6c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Pss6cSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pss6cSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(omega) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Pss6c: initial values must be finite\n";
          return 1;
        }

        const RealT c1  = Math::clamp(pelec, Vsi1min_, Vsi1max_);
        const RealT c2  = Math::clamp(omega, Vsi2min_, Vsi2max_);
        const RealT x2  = c1;
        const RealT x3  = Ks2_ * c2;
        const RealT x4  = Ks1_ * x2;
        const RealT x5  = x3;
        const RealT x1  = x2 - x4;
        const RealT x6  = ZERO<RealT>;
        const RealT x7  = ZERO<RealT>;
        const RealT x8  = ZERO<RealT>;
        const RealT x9  = ZERO<RealT>;
        const RealT x10 = pelec;
        const RealT gp  = ONE<RealT> + pss_on_ * (Math::above(x10, Pon_) - ONE<RealT>);
        const RealT vss = gp * Math::clamp(ZERO<RealT>, VSTmin_, VSTmax_);

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x3;
        y[X4]  = x4;
        y[X5]  = x5;
        y[X6]  = x6;
        y[X7]  = x7;
        y[X8]  = x8;
        y[X9]  = x9;
        y[X10] = x10;
        y[VSS] = vss;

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
      int Pss6c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1  = static_cast<size_t>(Pss6cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss6cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss6cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss6cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss6cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss6cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss6cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss6cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss6cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss6cInternalVariables::X10);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[X3]  = true;
        tag_[X4]  = true;
        tag_[X5]  = true;
        tag_[X6]  = true;
        tag_[X7]  = true;
        tag_[X8]  = true;
        tag_[X9]  = true;
        tag_[X10] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Pss6cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss6cExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pss6cSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pss6cSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Pss6cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss6cExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<Pss6cSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pss6cSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pss6c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pss6c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(Pss6cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss6cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss6cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss6cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss6cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss6cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss6cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss6cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss6cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss6cInternalVariables::X10);
        const auto VSS = static_cast<size_t>(Pss6cInternalVariables::VSS);

        const auto OMEGA = static_cast<size_t>(Pss6cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss6cExternalVariables::PELEC);

        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT x5  = y[X5];
        const ScalarT x6  = y[X6];
        const ScalarT x7  = y[X7];
        const ScalarT x8  = y[X8];
        const ScalarT x9  = y[X9];
        const ScalarT x10 = y[X10];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x3_dot  = yp[X3];
        const ScalarT x4_dot  = yp[X4];
        const ScalarT x5_dot  = yp[X5];
        const ScalarT x6_dot  = yp[X6];
        const ScalarT x7_dot  = yp[X7];
        const ScalarT x8_dot  = yp[X8];
        const ScalarT x9_dot  = yp[X9];
        const ScalarT x10_dot = yp[X10];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT c1 = Math::clamp(pelec, Vsi1min_, Vsi1max_);
        const ScalarT c2 = Math::clamp(omega, Vsi2min_, Vsi2max_);
        const ScalarT v1 = x2 - x4 - Macc_ / T4_ * (x3 - x5);
        const ScalarT v6 = x1 - v1 - x6 / Ti1_ - x7 / Ti2_ - x8 / Ti3_ - x9 / Ti4_;
        const ScalarT v7 = K0_ * v6 + K1_ / Ti1_ * x6 + K2_ / Ti2_ * x7 + K3_ / Ti3_ * x8 + K4_ / Ti4_ * x9;
        const ScalarT gp = ONE<RealT> + pss_on_ * (Math::above(x10, Pon_) - ONE<RealT>);

        f[X1]  = -x1_dot + (v1 - x1) / Td_;
        f[X2]  = -x2_dot + (c1 - x2) / T1_;
        f[X3]  = -x3_dot + (Ks2_ * c2 - x3) / T2_;
        f[X4]  = -x4_dot + (Ks1_ * x2 - x4) / T3_;
        f[X5]  = -x5_dot + (x3 - x5) / T4_;
        f[X6]  = -x6_dot + v6;
        f[X7]  = -x7_dot + x6 / Ti1_;
        f[X8]  = -x8_dot + Ki3_ / Ti2_ * x7;
        f[X9]  = -x9_dot + Ki4_ / Ti3_ * x8;
        f[X10] = -x10_dot + (pelec - x10) / Tpgfilt_;
        f[VSS] = -vss + gp * Math::clamp(Ks_ * v7, VSTmin_, VSTmax_);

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
      void Pss6c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pss6c");

        mva_             = reader.readReal(Params::mva).value_or(mva_);
        Ks1_             = reader.readReal(Params::Ks1).value_or(Ks1_);
        T1_              = reader.readNonNegative(Params::T1).value_or(T1_);
        T3_              = reader.readNonNegative(Params::T3).value_or(T3_);
        Ks2_             = reader.readReal(Params::Ks2).value_or(Ks2_);
        Macc_            = reader.readReal(Params::Macc).value_or(Macc_);
        T2_              = reader.readNonNegative(Params::T2).value_or(T2_);
        T4_              = reader.readNonNegative(Params::T4).value_or(T4_);
        Td_              = reader.readReal(Params::Td).value_or(Td_);
        K0_              = reader.readReal(Params::K0).value_or(K0_);
        K1_              = reader.readReal(Params::K1).value_or(K1_);
        K2_              = reader.readReal(Params::K2).value_or(K2_);
        K3_              = reader.readReal(Params::K3).value_or(K3_);
        K4_              = reader.readReal(Params::K4).value_or(K4_);
        Ki3_             = reader.readNonNegative(Params::Ki3).value_or(Ki3_);
        Ki4_             = reader.readNonNegative(Params::Ki4).value_or(Ki4_);
        Ks_              = reader.readReal(Params::Ks).value_or(Ks_);
        Ti1_             = reader.readReal(Params::Ti1).value_or(Ti1_);
        Ti2_             = reader.readReal(Params::Ti2).value_or(Ti2_);
        Ti3_             = reader.readReal(Params::Ti3).value_or(Ti3_);
        Ti4_             = reader.readReal(Params::Ti4).value_or(Ti4_);
        Vsi1max_         = reader.readReal(Params::Vsi1max).value_or(Vsi1max_);
        Vsi1min_         = reader.readReal(Params::Vsi1min).value_or(Vsi1min_);
        Vsi2max_         = reader.readReal(Params::Vsi2max).value_or(Vsi2max_);
        Vsi2min_         = reader.readReal(Params::Vsi2min).value_or(Vsi2min_);
        VSTmax_          = reader.readReal(Params::VSTmax).value_or(VSTmax_);
        VSTmin_          = reader.readReal(Params::VSTmin).value_or(VSTmin_);
        PSSActivation_   = reader.readNonNegative(Params::PSSActivation).value_or(PSSActivation_);
        PSSDeactivation_ = reader.readNonNegative(Params::PSSDeactivation).value_or(PSSDeactivation_);
        Tpgfilt_         = reader.readNonNegative(Params::Tpgfilt).value_or(Tpgfilt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pss6c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Pss6cInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pss6c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pss6c: T1, T3, T2, T4, and Tpgfilt below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss6c<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || Tpgfilt_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_      = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_      = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T2_      = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_      = std::max(T4_, TIME_CONSTANT_MINIMUM);
        Tpgfilt_ = std::max(Tpgfilt_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        pss_on_ = static_cast<RealT>(PSSActivation_ > ZERO<RealT>);
        Pon_    = PSSActivation_ * static_cast<RealT>(1.0e6) / va_component_base_;
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
