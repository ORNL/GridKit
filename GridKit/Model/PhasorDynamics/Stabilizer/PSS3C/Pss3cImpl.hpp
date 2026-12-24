/**
 * @file Pss3cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS3C stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3C/Pss3c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3C/Pss3cData.hpp>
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
       * @brief Construct a PSS3C stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss3c<scalar_type, index_type>::Pss3c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pss3cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pss3c<scalar_type, index_type>::~Pss3c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Pss3cInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Pss3cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pss3cSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PSS3C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss3c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss3c");

        checks.check(A4_ == ZERO<RealT> || A3_ > ZERO<RealT>, "A3 must be positive when A4 is nonzero");
        checks.check(A4_ > ZERO<RealT> || A2_ == ZERO<RealT>, "A2 must be zero when A4 is zero");
        checks.check(A4_ > ZERO<RealT> || A3_ > ZERO<RealT> || A1_ == ZERO<RealT>, "A1 must be zero when A3 and A4 are zero");
        checks.check(A8_ == ZERO<RealT> || A7_ > ZERO<RealT>, "A7 must be positive when A8 is nonzero");
        checks.check(A8_ > ZERO<RealT> || A6_ == ZERO<RealT>, "A6 must be zero when A8 is zero");
        checks.check(A8_ > ZERO<RealT> || A7_ > ZERO<RealT> || A5_ == ZERO<RealT>, "A5 must be zero when A7 and A8 are zero");
        checks.check(Vstmin_ <= ZERO<RealT> && Vstmax_ >= ZERO<RealT>, "Vstmin must be nonpositive and Vstmax nonnegative");
        checks.check(PSSActivation_ == PSSDeactivation_, "PSSDeactivation must equal PSSActivation");
        checks.check(PSSActivation_ == ZERO<RealT> || ports_.in.template get<Pss3cSignalInputs::pelec>().connected(), "pelec signal is required when PSSActivation is nonzero");
        checks.check(ports_.in.template get<Pss3cSignalInputs::input1>().connected(), "input1 input signal must be assigned");

        auto check_attached_signal = [&]<Pss3cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pss3cSignalInputs::input1>("input1");
        check_attached_signal.template operator()<Pss3cSignalInputs::input2>("input2");
        check_attached_signal.template operator()<Pss3cSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Pss3cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss3cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss3cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss3cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss3cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss3cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss3cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss3cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss3cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss3cInternalVariables::X10);
        const auto VSS = static_cast<size_t>(Pss3cInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pss3c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Pss3cSignalInputs::input1>())
        {
          input1_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pss3cSignalInputs::input2>())
        {
          input2_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pss3cSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT input1 = static_cast<RealT>(input1_set_);
        const RealT input2 = static_cast<RealT>(input2_set_);
        const RealT pelec  = static_cast<RealT>(pelec_set_);

        ret = std::isfinite(input1) && std::isfinite(input2) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Pss3c: initial values must be finite\n";
          return 1;
        }

        const RealT x1  = input1;
        const RealT x2  = input2;
        const RealT x3  = K1_ * x1;
        const RealT x4  = K2_ * x2;
        const RealT x5  = x3 - tw1_on_ * x3 + x4 - tw2_on_ * x4;
        const RealT x7  = x5 - tw3_on_ * x5;
        const RealT x9  = x7;
        const RealT x6  = ZERO<RealT>;
        const RealT x8  = ZERO<RealT>;
        Pon_            = PSSActivation_ * static_cast<RealT>(1.0e6) / va_system_base_;
        const RealT x10 = pelec;
        const RealT gp  = ONE<RealT> + pss_on_ * (Math::above(x10, Pon_) - ONE<RealT>);
        const RealT vss = gp * Math::clamp(x9, Vstmin_, Vstmax_);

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
      int Pss3c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1  = static_cast<size_t>(Pss3cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss3cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss3cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss3cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss3cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss3cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss3cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss3cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss3cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss3cInternalVariables::X10);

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
      int Pss3c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::setSignalIndices()
      {
        const auto INPUT1 = static_cast<size_t>(Pss3cExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(Pss3cExternalVariables::INPUT2);
        const auto PELEC  = static_cast<size_t>(Pss3cExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pss3cSignalInputs::input1>())
        {
          ws_indices_[INPUT1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pss3cSignalInputs::input2>())
        {
          ws_indices_[INPUT2] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pss3cSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::evaluateResidual()
      {
        const auto INPUT1 = static_cast<size_t>(Pss3cExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(Pss3cExternalVariables::INPUT2);
        const auto PELEC  = static_cast<size_t>(Pss3cExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[INPUT1] = input1_set_;
        ws[INPUT2] = input2_set_;
        ws[PELEC]  = pelec_set_;

        if (auto port = ports_.in.template get<Pss3cSignalInputs::input1>())
        {
          ws[INPUT1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pss3cSignalInputs::input2>())
        {
          ws[INPUT2] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pss3cSignalInputs::pelec>())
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
      const Model::VariableMonitorBase* Pss3c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pss3c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(Pss3cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss3cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss3cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss3cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss3cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss3cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss3cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss3cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss3cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss3cInternalVariables::X10);
        const auto VSS = static_cast<size_t>(Pss3cInternalVariables::VSS);

        const auto INPUT1 = static_cast<size_t>(Pss3cExternalVariables::INPUT1);
        const auto INPUT2 = static_cast<size_t>(Pss3cExternalVariables::INPUT2);
        const auto PELEC  = static_cast<size_t>(Pss3cExternalVariables::PELEC);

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

        const ScalarT input1 = ws[INPUT1];
        const ScalarT input2 = ws[INPUT2];
        const ScalarT pelec  = ws[PELEC];

        const ScalarT v3 = K1_ * x1 - tw1_on_ * x3;
        const ScalarT v4 = K2_ * x2 - tw2_on_ * x4;
        const ScalarT v5 = v3 + v4 - tw3_on_ * x5;
        const ScalarT d7 = f12_on_ * x6 + R11_ * (v5 - x7);
        const ScalarT d6 = R12_ * (v5 - x7 - A3_ * x6);
        const ScalarT v6 = x7 + f10_on_ * (v5 - x7) + A1_ * d7 + A2_ * d6;
        const ScalarT d9 = f22_on_ * x8 + R21_ * (v6 - x9);
        const ScalarT d8 = R22_ * (v6 - x9 - A7_ * x8);
        const ScalarT v7 = x9 + f20_on_ * (v6 - x9) + A5_ * d9 + A6_ * d8;
        const ScalarT gp = ONE<RealT> + pss_on_ * (Math::above(x10, Pon_) - ONE<RealT>);

        f[X1]  = -x1_dot + (input1 - x1) / T1_;
        f[X2]  = -x2_dot + (input2 - x2) / T2_;
        f[X3]  = -x3_dot + (K1_ * x1 - x3) / Tw1_;
        f[X4]  = -x4_dot + (K2_ * x2 - x4) / Tw2_;
        f[X5]  = -x5_dot + (v3 + v4 - x5) / Tw3_;
        f[X6]  = -x6_dot + d6;
        f[X7]  = -x7_dot + d7;
        f[X8]  = -x8_dot + d8;
        f[X9]  = -x9_dot + d9;
        f[X10] = -x10_dot + (pelec - x10) / Tpgfilt_;
        f[VSS] = -vss + gp * Math::clamp(v7, Vstmin_, Vstmax_);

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
      void Pss3c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pss3c");

        K1_              = reader.readReal(Params::K1).value_or(K1_);
        T1_              = reader.readNonNegative(Params::T1).value_or(T1_);
        Tw1_             = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        K2_              = reader.readReal(Params::K2).value_or(K2_);
        T2_              = reader.readNonNegative(Params::T2).value_or(T2_);
        Tw2_             = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Tw3_             = reader.readNonNegative(Params::Tw3).value_or(Tw3_);
        A1_              = reader.readReal(Params::A1).value_or(A1_);
        A2_              = reader.readReal(Params::A2).value_or(A2_);
        A3_              = reader.readNonNegative(Params::A3).value_or(A3_);
        A4_              = reader.readNonNegative(Params::A4).value_or(A4_);
        A5_              = reader.readReal(Params::A5).value_or(A5_);
        A6_              = reader.readReal(Params::A6).value_or(A6_);
        A7_              = reader.readNonNegative(Params::A7).value_or(A7_);
        A8_              = reader.readNonNegative(Params::A8).value_or(A8_);
        Vstmax_          = reader.readReal(Params::Vstmax).value_or(Vstmax_);
        Vstmin_          = reader.readReal(Params::Vstmin).value_or(Vstmin_);
        PSSActivation_   = reader.readNonNegative(Params::PSSActivation).value_or(PSSActivation_);
        PSSDeactivation_ = reader.readNonNegative(Params::PSSDeactivation).value_or(PSSDeactivation_);
        Tpgfilt_         = reader.readNonNegative(Params::Tpgfilt).value_or(Tpgfilt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pss3c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Pss3cInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pss3c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pss3c: T1, Tw1, T2, Tw2, Tw3, and Tpgfilt below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss3c<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || Tw1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || Tw2_ < TIME_CONSTANT_MINIMUM || Tw3_ < TIME_CONSTANT_MINIMUM || Tpgfilt_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_      = std::max(T1_, TIME_CONSTANT_MINIMUM);
        Tw1_     = std::max(Tw1_, TIME_CONSTANT_MINIMUM);
        T2_      = std::max(T2_, TIME_CONSTANT_MINIMUM);
        Tw2_     = std::max(Tw2_, TIME_CONSTANT_MINIMUM);
        Tw3_     = std::max(Tw3_, TIME_CONSTANT_MINIMUM);
        Tpgfilt_ = std::max(Tpgfilt_, TIME_CONSTANT_MINIMUM);

        tw1_on_ = static_cast<RealT>(Tw1_ > TIME_CONSTANT_MINIMUM);
        tw2_on_ = static_cast<RealT>(Tw2_ > TIME_CONSTANT_MINIMUM);
        tw3_on_ = static_cast<RealT>(Tw3_ > TIME_CONSTANT_MINIMUM);
        f12_on_ = static_cast<RealT>(A4_ > ZERO<RealT>);
        f10_on_ = static_cast<RealT>(A4_ == ZERO<RealT> && A3_ == ZERO<RealT>);
        if (A4_ > ZERO<RealT>)
        {
          R12_ = ONE<RealT> / A4_;
        }
        if (A4_ == ZERO<RealT> && A3_ > ZERO<RealT>)
        {
          R11_ = ONE<RealT> / A3_;
        }
        f22_on_ = static_cast<RealT>(A8_ > ZERO<RealT>);
        f20_on_ = static_cast<RealT>(A8_ == ZERO<RealT> && A7_ == ZERO<RealT>);
        if (A8_ > ZERO<RealT>)
        {
          R22_ = ONE<RealT> / A8_;
        }
        if (A8_ == ZERO<RealT> && A7_ > ZERO<RealT>)
        {
          R21_ = ONE<RealT> / A7_;
        }
        pss_on_ = static_cast<RealT>(PSSActivation_ > ZERO<RealT>);
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
