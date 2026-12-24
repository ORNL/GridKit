/**
 * @file Pss7cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS7C stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS7C/Pss7c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS7C/Pss7cData.hpp>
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
       * @brief Construct a PSS7C stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss7c<scalar_type, index_type>::Pss7c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pss7cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pss7c<scalar_type, index_type>::~Pss7c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pss7c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss7c<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Pss7cInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Pss7cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pss7cSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PSS7C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss7c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss7c");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(N_ == 0 || (N_ >= 1 && M_ >= 1 && M_ * N_ <= 10), "M and N must be positive with M N at most 10, or N must be zero");
        checks.check(Ti1_ > ZERO<RealT> && Ti2_ > ZERO<RealT> && Ti3_ > ZERO<RealT> && Ti4_ > ZERO<RealT>, "Ti1, Ti2, Ti3, and Ti4 must be positive");
        checks.check(Vsi1min_ < Vsi1max_, "Vsi1min must be less than Vsi1max");
        checks.check(Vsi2min_ < Vsi2max_, "Vsi2min must be less than Vsi2max");
        checks.check(VSTmin_ <= ZERO<RealT> && VSTmax_ >= ZERO<RealT>, "VSTmin must be nonpositive and VSTmax nonnegative");
        checks.check(PSSActivation_ == PSSDeactivation_, "PSSDeactivation must equal PSSActivation");
        checks.check(ports_.in.template get<Pss7cSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Pss7cSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Pss7cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pss7cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Pss7cSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pss7c<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Pss7cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss7cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss7cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss7cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss7cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss7cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss7cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss7cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss7cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss7cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss7cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss7cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss7cInternalVariables::X13);
        const auto X14 = static_cast<size_t>(Pss7cInternalVariables::X14);
        const auto X15 = static_cast<size_t>(Pss7cInternalVariables::X15);
        const auto X16 = static_cast<size_t>(Pss7cInternalVariables::X16);
        const auto X17 = static_cast<size_t>(Pss7cInternalVariables::X17);
        const auto X18 = static_cast<size_t>(Pss7cInternalVariables::X18);
        const auto X19 = static_cast<size_t>(Pss7cInternalVariables::X19);
        const auto X20 = static_cast<size_t>(Pss7cInternalVariables::X20);
        const auto X21 = static_cast<size_t>(Pss7cInternalVariables::X21);
        const auto VRT = static_cast<size_t>(Pss7cInternalVariables::VRT);
        const auto VSS = static_cast<size_t>(Pss7cInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pss7c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Pss7cSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pss7cSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(omega) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Pss7c: initial values must be finite\n";
          return 1;
        }

        const RealT c1  = Math::clamp(omega, Vsi1min_, Vsi1max_);
        const RealT c2  = Math::clamp(pelec, Vsi2min_, Vsi2max_);
        const RealT x1  = c1;
        const RealT x4  = c1 - tw1_on_ * x1;
        const RealT x2  = x4 - tw2_on_ * x4;
        const RealT x5  = c2;
        const RealT x10 = c2 - tw3_on_ * x5;
        const RealT x3  = Ks2_ * (x10 - tw4_on_ * x10);
        const RealT vrt = x2 + Ks3_ * x3;
        const RealT x11 = vrt;
        const RealT x12 = vrt;
        const RealT x13 = vrt;
        const RealT x14 = vrt;
        const RealT x15 = vrt;
        const RealT x16 = vrt;
        const RealT x17 = vrt;
        const RealT x18 = vrt;
        const RealT x19 = vrt;
        const RealT x20 = vrt;
        const RealT v5  = Ks1_ * (vrt - x3);
        const RealT x6  = ZERO<RealT>;
        const RealT x7  = static_cast<RealT>(Ki3_ == ZERO<RealT>) * Ti2_ * v5;
        const RealT x8  = static_cast<RealT>(Ki3_ > ZERO<RealT> && Ki4_ == ZERO<RealT>) * Ti3_ * v5;
        const RealT x9  = static_cast<RealT>(Ki3_ > ZERO<RealT> && Ki4_ > ZERO<RealT>) * Ti4_ * v5;
        const RealT x21 = pelec;
        const RealT gp  = ONE<RealT> + pss_on_ * (Math::above(x21, Pon_) - ONE<RealT>);
        const RealT vss = gp * Math::clamp(K2_ / Ti2_ * x7 + K3_ / Ti3_ * x8 + K4_ / Ti4_ * x9, VSTmin_, VSTmax_);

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
        y[X11] = x11;
        y[X12] = x12;
        y[X13] = x13;
        y[X14] = x14;
        y[X15] = x15;
        y[X16] = x16;
        y[X17] = x17;
        y[X18] = x18;
        y[X19] = x19;
        y[X20] = x20;
        y[X21] = x21;
        y[VRT] = vrt;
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
      int Pss7c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1  = static_cast<size_t>(Pss7cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss7cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss7cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss7cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss7cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss7cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss7cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss7cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss7cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss7cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss7cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss7cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss7cInternalVariables::X13);
        const auto X14 = static_cast<size_t>(Pss7cInternalVariables::X14);
        const auto X15 = static_cast<size_t>(Pss7cInternalVariables::X15);
        const auto X16 = static_cast<size_t>(Pss7cInternalVariables::X16);
        const auto X17 = static_cast<size_t>(Pss7cInternalVariables::X17);
        const auto X18 = static_cast<size_t>(Pss7cInternalVariables::X18);
        const auto X19 = static_cast<size_t>(Pss7cInternalVariables::X19);
        const auto X20 = static_cast<size_t>(Pss7cInternalVariables::X20);
        const auto X21 = static_cast<size_t>(Pss7cInternalVariables::X21);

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
        tag_[X11] = true;
        tag_[X12] = true;
        tag_[X13] = true;
        tag_[X14] = true;
        tag_[X15] = true;
        tag_[X16] = true;
        tag_[X17] = true;
        tag_[X18] = true;
        tag_[X19] = true;
        tag_[X20] = true;
        tag_[X21] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pss7c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pss7c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Pss7cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss7cExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pss7cSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pss7cSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pss7c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Pss7cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss7cExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<Pss7cSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pss7cSignalInputs::pelec>())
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
      const Model::VariableMonitorBase* Pss7c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pss7c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(Pss7cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss7cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss7cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss7cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss7cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss7cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss7cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss7cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss7cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss7cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss7cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss7cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss7cInternalVariables::X13);
        const auto X14 = static_cast<size_t>(Pss7cInternalVariables::X14);
        const auto X15 = static_cast<size_t>(Pss7cInternalVariables::X15);
        const auto X16 = static_cast<size_t>(Pss7cInternalVariables::X16);
        const auto X17 = static_cast<size_t>(Pss7cInternalVariables::X17);
        const auto X18 = static_cast<size_t>(Pss7cInternalVariables::X18);
        const auto X19 = static_cast<size_t>(Pss7cInternalVariables::X19);
        const auto X20 = static_cast<size_t>(Pss7cInternalVariables::X20);
        const auto X21 = static_cast<size_t>(Pss7cInternalVariables::X21);
        const auto VRT = static_cast<size_t>(Pss7cInternalVariables::VRT);
        const auto VSS = static_cast<size_t>(Pss7cInternalVariables::VSS);

        const auto OMEGA = static_cast<size_t>(Pss7cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss7cExternalVariables::PELEC);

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
        const ScalarT x11 = y[X11];
        const ScalarT x12 = y[X12];
        const ScalarT x13 = y[X13];
        const ScalarT x14 = y[X14];
        const ScalarT x15 = y[X15];
        const ScalarT x16 = y[X16];
        const ScalarT x17 = y[X17];
        const ScalarT x18 = y[X18];
        const ScalarT x19 = y[X19];
        const ScalarT x20 = y[X20];
        const ScalarT x21 = y[X21];
        const ScalarT vrt = y[VRT];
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
        const ScalarT x11_dot = yp[X11];
        const ScalarT x12_dot = yp[X12];
        const ScalarT x13_dot = yp[X13];
        const ScalarT x14_dot = yp[X14];
        const ScalarT x15_dot = yp[X15];
        const ScalarT x16_dot = yp[X16];
        const ScalarT x17_dot = yp[X17];
        const ScalarT x18_dot = yp[X18];
        const ScalarT x19_dot = yp[X19];
        const ScalarT x20_dot = yp[X20];
        const ScalarT x21_dot = yp[X21];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT c1  = Math::clamp(omega, Vsi1min_, Vsi1max_);
        const ScalarT c2  = Math::clamp(pelec, Vsi2min_, Vsi2max_);
        const ScalarT v1  = c1 - tw1_on_ * x1;
        const ScalarT v2  = v1 - tw2_on_ * x4;
        const ScalarT v3  = c2 - tw3_on_ * x5;
        const ScalarT v4  = v3 - tw4_on_ * x10;
        const ScalarT w0  = x2 + Ks3_ * x3;
        const ScalarT w1  = x11 + R1_ * (w0 - x11);
        const ScalarT w2  = x12 + R2_ * (w1 - x12);
        const ScalarT w3  = x13 + R3_ * (w2 - x13);
        const ScalarT w4  = x14 + R4_ * (w3 - x14);
        const ScalarT w5  = x15 + R5_ * (w4 - x15);
        const ScalarT w6  = x16 + R6_ * (w5 - x16);
        const ScalarT w7  = x17 + R7_ * (w6 - x17);
        const ScalarT w8  = x18 + R8_ * (w7 - x18);
        const ScalarT w9  = x19 + R9_ * (w8 - x19);
        const ScalarT w10 = x20 + R10_ * (w9 - x20);
        const ScalarT v5  = Ks1_ * (vrt - x3);
        const ScalarT v6  = v5 - x6 / Ti1_ - x7 / Ti2_ - x8 / Ti3_ - x9 / Ti4_;
        const ScalarT v7  = K0_ * v6 + K1_ / Ti1_ * x6 + K2_ / Ti2_ * x7 + K3_ / Ti3_ * x8 + K4_ / Ti4_ * x9;
        const ScalarT gp  = ONE<RealT> + pss_on_ * (Math::above(x21, Pon_) - ONE<RealT>);

        f[X1]  = -x1_dot + (c1 - x1) / Tw1_;
        f[X2]  = -x2_dot + (v2 - x2) / T6_;
        f[X3]  = -x3_dot + (Ks2_ * v4 - x3) / T7_;
        f[X4]  = -x4_dot + (v1 - x4) / Tw2_;
        f[X5]  = -x5_dot + (c2 - x5) / Tw3_;
        f[X6]  = -x6_dot + v6;
        f[X7]  = -x7_dot + x6 / Ti1_;
        f[X8]  = -x8_dot + Ki3_ / Ti2_ * x7;
        f[X9]  = -x9_dot + Ki4_ / Ti3_ * x8;
        f[X10] = -x10_dot + (v3 - x10) / Tw4_;
        f[X11] = -x11_dot + (w0 - x11) / T9_;
        f[X12] = -x12_dot + (w1 - x12) / T9_;
        f[X13] = -x13_dot + (w2 - x13) / T9_;
        f[X14] = -x14_dot + (w3 - x14) / T9_;
        f[X15] = -x15_dot + (w4 - x15) / T9_;
        f[X16] = -x16_dot + (w5 - x16) / T9_;
        f[X17] = -x17_dot + (w6 - x17) / T9_;
        f[X18] = -x18_dot + (w7 - x18) / T9_;
        f[X19] = -x19_dot + (w8 - x19) / T9_;
        f[X20] = -x20_dot + (w9 - x20) / T9_;
        f[X21] = -x21_dot + (pelec - x21) / Tpgfilt_;
        f[VRT] = -vrt + w10;
        f[VSS] = -vss + gp * Math::clamp(v7, VSTmin_, VSTmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Lead-to-lag ratio of a ramp-tracking filter stage
       *
       * A ratio of one passes the stage input.
       *
       * @param[in] stage Stage number, from one.
       * @return Lead-to-lag ratio.
       */
      template <typename scalar_type, typename index_type>
      typename Pss7c<scalar_type, index_type>::RealT Pss7c<scalar_type, index_type>::rampRatio(IdxT stage) const
      {
        if (stage <= N_)
        {
          return T8_ / T9_;
        }
        if (stage <= M_ * N_)
        {
          return ZERO<RealT>;
        }
        return ONE<RealT>;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Pss7c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pss7c");

        mva_             = reader.readReal(Params::mva).value_or(mva_);
        M_               = reader.readInteger(Params::M).value_or(M_);
        N_               = reader.readInteger(Params::N).value_or(N_);
        Ks1_             = reader.readReal(Params::Ks1).value_or(Ks1_);
        Ks2_             = reader.readReal(Params::Ks2).value_or(Ks2_);
        Ks3_             = reader.readReal(Params::Ks3).value_or(Ks3_);
        T6_              = reader.readNonNegative(Params::T6).value_or(T6_);
        T7_              = reader.readNonNegative(Params::T7).value_or(T7_);
        Tw1_             = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        Tw2_             = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Tw3_             = reader.readNonNegative(Params::Tw3).value_or(Tw3_);
        Tw4_             = reader.readNonNegative(Params::Tw4).value_or(Tw4_);
        T8_              = reader.readNonNegative(Params::T8).value_or(T8_);
        T9_              = reader.readNonNegative(Params::T9).value_or(T9_);
        K0_              = reader.readReal(Params::K0).value_or(K0_);
        K1_              = reader.readReal(Params::K1).value_or(K1_);
        K2_              = reader.readReal(Params::K2).value_or(K2_);
        K3_              = reader.readReal(Params::K3).value_or(K3_);
        K4_              = reader.readReal(Params::K4).value_or(K4_);
        Ki3_             = reader.readNonNegative(Params::Ki3).value_or(Ki3_);
        Ki4_             = reader.readNonNegative(Params::Ki4).value_or(Ki4_);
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
      void Pss7c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Pss7cInternalVariables::VSS)]; });
        monitor_->set(Variable::vrt, [this]
                      { return y_.getData()[static_cast<size_t>(Pss7cInternalVariables::VRT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pss7c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pss7c: T6, T7, Tw1, Tw2, Tw3, Tw4, T9, and Tpgfilt below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss7c<scalar_type, index_type>::setDerivedParameters()
      {
        if (T6_ < TIME_CONSTANT_MINIMUM || T7_ < TIME_CONSTANT_MINIMUM || Tw1_ < TIME_CONSTANT_MINIMUM || Tw2_ < TIME_CONSTANT_MINIMUM || Tw3_ < TIME_CONSTANT_MINIMUM || Tw4_ < TIME_CONSTANT_MINIMUM || T9_ < TIME_CONSTANT_MINIMUM || Tpgfilt_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T6_      = std::max(T6_, TIME_CONSTANT_MINIMUM);
        T7_      = std::max(T7_, TIME_CONSTANT_MINIMUM);
        Tw1_     = std::max(Tw1_, TIME_CONSTANT_MINIMUM);
        Tw2_     = std::max(Tw2_, TIME_CONSTANT_MINIMUM);
        Tw3_     = std::max(Tw3_, TIME_CONSTANT_MINIMUM);
        Tw4_     = std::max(Tw4_, TIME_CONSTANT_MINIMUM);
        T9_      = std::max(T9_, TIME_CONSTANT_MINIMUM);
        Tpgfilt_ = std::max(Tpgfilt_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        tw1_on_ = static_cast<RealT>(Tw1_ > TIME_CONSTANT_MINIMUM);
        tw2_on_ = static_cast<RealT>(Tw2_ > TIME_CONSTANT_MINIMUM);
        tw3_on_ = static_cast<RealT>(Tw3_ > TIME_CONSTANT_MINIMUM);
        tw4_on_ = static_cast<RealT>(Tw4_ > TIME_CONSTANT_MINIMUM);
        R1_     = rampRatio(1);
        R2_     = rampRatio(2);
        R3_     = rampRatio(3);
        R4_     = rampRatio(4);
        R5_     = rampRatio(5);
        R6_     = rampRatio(6);
        R7_     = rampRatio(7);
        R8_     = rampRatio(8);
        R9_     = rampRatio(9);
        R10_    = rampRatio(10);
        pss_on_ = static_cast<RealT>(PSSActivation_ > ZERO<RealT>);
        Pon_    = PSSActivation_ * static_cast<RealT>(1.0e6) / va_component_base_;
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
