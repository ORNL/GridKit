/**
 * @file Pss4cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS4C stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS4C/Pss4c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS4C/Pss4cData.hpp>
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
       * @brief Construct a PSS4C stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss4c<scalar_type, index_type>::Pss4c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pss4cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pss4c<scalar_type, index_type>::~Pss4c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pss4c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss4c<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Pss4cInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Pss4cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pss4cSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PSS4C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss4c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss4c");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(ALI_ > ZERO<RealT> && BLI_ > ZERO<RealT>, "ALI and BLI must be positive");
        checks.check(AH_ > ZERO<RealT> && BH_ > ZERO<RealT>, "AH and BH must be positive");
        checks.check(BWLI1_ == ZERO<RealT> || WLI1_ > ZERO<RealT>, "WLI1 must be positive when BWLI1 is nonzero");
        checks.check(BWLI2_ == ZERO<RealT> || WLI2_ > ZERO<RealT>, "WLI2 must be positive when BWLI2 is nonzero");
        checks.check(BWH1_ == ZERO<RealT> || WH1_ > ZERO<RealT>, "WH1 must be positive when BWH1 is nonzero");
        checks.check(BWH2_ == ZERO<RealT> || WH2_ > ZERO<RealT>, "WH2 must be positive when BWH2 is nonzero");
        checks.check(VLmin_ <= ZERO<RealT> && VLmax_ >= ZERO<RealT>, "VLmin must be nonpositive and VLmax nonnegative");
        checks.check(VImin_ <= ZERO<RealT> && VImax_ >= ZERO<RealT>, "VImin must be nonpositive and VImax nonnegative");
        checks.check(VHmin_ <= ZERO<RealT> && VHmax_ >= ZERO<RealT>, "VHmin must be nonpositive and VHmax nonnegative");
        checks.check(VVLmin_ <= ZERO<RealT> && VVLmax_ >= ZERO<RealT>, "VVLmin must be nonpositive and VVLmax nonnegative");
        checks.check(VSTmin_ <= ZERO<RealT> && VSTmax_ >= ZERO<RealT>, "VSTmin must be nonpositive and VSTmax nonnegative");
        checks.check(ports_.in.template get<Pss4cSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Pss4cSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Pss4cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pss4cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Pss4cSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pss4c<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Pss4cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss4cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss4cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss4cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss4cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss4cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss4cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss4cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss4cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss4cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss4cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss4cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss4cInternalVariables::X13);
        const auto X14 = static_cast<size_t>(Pss4cInternalVariables::X14);
        const auto X15 = static_cast<size_t>(Pss4cInternalVariables::X15);
        const auto X16 = static_cast<size_t>(Pss4cInternalVariables::X16);
        const auto X17 = static_cast<size_t>(Pss4cInternalVariables::X17);
        const auto X18 = static_cast<size_t>(Pss4cInternalVariables::X18);
        const auto X19 = static_cast<size_t>(Pss4cInternalVariables::X19);
        const auto X20 = static_cast<size_t>(Pss4cInternalVariables::X20);
        const auto X21 = static_cast<size_t>(Pss4cInternalVariables::X21);
        const auto X22 = static_cast<size_t>(Pss4cInternalVariables::X22);
        const auto X23 = static_cast<size_t>(Pss4cInternalVariables::X23);
        const auto X24 = static_cast<size_t>(Pss4cInternalVariables::X24);
        const auto X25 = static_cast<size_t>(Pss4cInternalVariables::X25);
        const auto X26 = static_cast<size_t>(Pss4cInternalVariables::X26);
        const auto X27 = static_cast<size_t>(Pss4cInternalVariables::X27);
        const auto X28 = static_cast<size_t>(Pss4cInternalVariables::X28);
        const auto X29 = static_cast<size_t>(Pss4cInternalVariables::X29);
        const auto X30 = static_cast<size_t>(Pss4cInternalVariables::X30);
        const auto X31 = static_cast<size_t>(Pss4cInternalVariables::X31);
        const auto X32 = static_cast<size_t>(Pss4cInternalVariables::X32);
        const auto X33 = static_cast<size_t>(Pss4cInternalVariables::X33);
        const auto X34 = static_cast<size_t>(Pss4cInternalVariables::X34);
        const auto X35 = static_cast<size_t>(Pss4cInternalVariables::X35);
        const auto X36 = static_cast<size_t>(Pss4cInternalVariables::X36);
        const auto X37 = static_cast<size_t>(Pss4cInternalVariables::X37);
        const auto X38 = static_cast<size_t>(Pss4cInternalVariables::X38);
        const auto WLI = static_cast<size_t>(Pss4cInternalVariables::WLI);
        const auto WH  = static_cast<size_t>(Pss4cInternalVariables::WH);
        const auto VSS = static_cast<size_t>(Pss4cInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pss4c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Pss4cSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pss4cSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(omega) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Pss4c: initial values must be finite\n";
          return 1;
        }

        const RealT x21 = omega;
        const RealT x20 = ZERO<RealT>;
        const RealT x23 = ZERO<RealT>;
        const RealT x25 = ZERO<RealT>;
        const RealT x22 = BWLI1_ * omega;
        const RealT x24 = BWLI2_ * omega;
        const RealT wli = omega;
        const RealT x32 = -pelec;
        const RealT x27 = x32;
        const RealT x26 = ZERO<RealT>;
        const RealT x1  = ZERO<RealT>;
        const RealT x28 = ZERO<RealT>;
        const RealT x29 = ZERO<RealT>;
        const RealT x30 = ZERO<RealT>;
        const RealT x31 = ZERO<RealT>;
        const RealT wh  = ZERO<RealT>;
        const RealT x2  = KL1_ * wli;
        const RealT x3  = KL11_ * x2;
        const RealT x4  = x3;
        const RealT x5  = KL2_ * wli;
        const RealT x6  = KL17_ * x5;
        const RealT x7  = x6;
        const RealT vl  = Math::clamp(KL_ * (x4 - x7), VLmin_, VLmax_);
        const RealT x8  = KI1_ * wli;
        const RealT x9  = KI11_ * x8;
        const RealT x10 = x9;
        const RealT x11 = KI2_ * wli;
        const RealT x12 = KI17_ * x11;
        const RealT x13 = x12;
        const RealT vi  = Math::clamp(KI_ * (x10 - x13), VImin_, VImax_);
        const RealT x14 = KH1_ * wh;
        const RealT x15 = KH11_ * x14;
        const RealT x16 = x15;
        const RealT x17 = KH2_ * wh;
        const RealT x18 = KH17_ * x17;
        const RealT x19 = x18;
        const RealT vh  = Math::clamp(KH_ * (x16 - x19), VHmin_, VHmax_);
        const RealT x33 = KVL1_ * wli;
        const RealT x34 = KVL11_ * x33;
        const RealT x35 = x34;
        const RealT x36 = KVL2_ * wli;
        const RealT x37 = KVL17_ * x36;
        const RealT x38 = x37;
        const RealT vvl = Math::clamp(KVL_ * (x35 - x38), VVLmin_, VVLmax_);
        const RealT vss = Math::clamp(vvl + vl + vi + vh, VSTmin_, VSTmax_);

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
        y[X22] = x22;
        y[X23] = x23;
        y[X24] = x24;
        y[X25] = x25;
        y[X26] = x26;
        y[X27] = x27;
        y[X28] = x28;
        y[X29] = x29;
        y[X30] = x30;
        y[X31] = x31;
        y[X32] = x32;
        y[X33] = x33;
        y[X34] = x34;
        y[X35] = x35;
        y[X36] = x36;
        y[X37] = x37;
        y[X38] = x38;
        y[WLI] = wli;
        y[WH]  = wh;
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
      int Pss4c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1  = static_cast<size_t>(Pss4cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss4cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss4cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss4cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss4cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss4cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss4cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss4cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss4cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss4cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss4cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss4cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss4cInternalVariables::X13);
        const auto X14 = static_cast<size_t>(Pss4cInternalVariables::X14);
        const auto X15 = static_cast<size_t>(Pss4cInternalVariables::X15);
        const auto X16 = static_cast<size_t>(Pss4cInternalVariables::X16);
        const auto X17 = static_cast<size_t>(Pss4cInternalVariables::X17);
        const auto X18 = static_cast<size_t>(Pss4cInternalVariables::X18);
        const auto X19 = static_cast<size_t>(Pss4cInternalVariables::X19);
        const auto X20 = static_cast<size_t>(Pss4cInternalVariables::X20);
        const auto X21 = static_cast<size_t>(Pss4cInternalVariables::X21);
        const auto X22 = static_cast<size_t>(Pss4cInternalVariables::X22);
        const auto X23 = static_cast<size_t>(Pss4cInternalVariables::X23);
        const auto X24 = static_cast<size_t>(Pss4cInternalVariables::X24);
        const auto X25 = static_cast<size_t>(Pss4cInternalVariables::X25);
        const auto X26 = static_cast<size_t>(Pss4cInternalVariables::X26);
        const auto X27 = static_cast<size_t>(Pss4cInternalVariables::X27);
        const auto X28 = static_cast<size_t>(Pss4cInternalVariables::X28);
        const auto X29 = static_cast<size_t>(Pss4cInternalVariables::X29);
        const auto X30 = static_cast<size_t>(Pss4cInternalVariables::X30);
        const auto X31 = static_cast<size_t>(Pss4cInternalVariables::X31);
        const auto X32 = static_cast<size_t>(Pss4cInternalVariables::X32);
        const auto X33 = static_cast<size_t>(Pss4cInternalVariables::X33);
        const auto X34 = static_cast<size_t>(Pss4cInternalVariables::X34);
        const auto X35 = static_cast<size_t>(Pss4cInternalVariables::X35);
        const auto X36 = static_cast<size_t>(Pss4cInternalVariables::X36);
        const auto X37 = static_cast<size_t>(Pss4cInternalVariables::X37);
        const auto X38 = static_cast<size_t>(Pss4cInternalVariables::X38);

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
        tag_[X22] = true;
        tag_[X23] = true;
        tag_[X24] = true;
        tag_[X25] = true;
        tag_[X26] = true;
        tag_[X27] = true;
        tag_[X28] = true;
        tag_[X29] = true;
        tag_[X30] = true;
        tag_[X31] = true;
        tag_[X32] = true;
        tag_[X33] = true;
        tag_[X34] = true;
        tag_[X35] = true;
        tag_[X36] = true;
        tag_[X37] = true;
        tag_[X38] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pss4c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pss4c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Pss4cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss4cExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pss4cSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pss4cSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pss4c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Pss4cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss4cExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<Pss4cSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pss4cSignalInputs::pelec>())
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
      const Model::VariableMonitorBase* Pss4c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pss4c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(Pss4cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss4cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss4cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss4cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss4cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss4cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss4cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss4cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss4cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss4cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss4cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss4cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss4cInternalVariables::X13);
        const auto X14 = static_cast<size_t>(Pss4cInternalVariables::X14);
        const auto X15 = static_cast<size_t>(Pss4cInternalVariables::X15);
        const auto X16 = static_cast<size_t>(Pss4cInternalVariables::X16);
        const auto X17 = static_cast<size_t>(Pss4cInternalVariables::X17);
        const auto X18 = static_cast<size_t>(Pss4cInternalVariables::X18);
        const auto X19 = static_cast<size_t>(Pss4cInternalVariables::X19);
        const auto X20 = static_cast<size_t>(Pss4cInternalVariables::X20);
        const auto X21 = static_cast<size_t>(Pss4cInternalVariables::X21);
        const auto X22 = static_cast<size_t>(Pss4cInternalVariables::X22);
        const auto X23 = static_cast<size_t>(Pss4cInternalVariables::X23);
        const auto X24 = static_cast<size_t>(Pss4cInternalVariables::X24);
        const auto X25 = static_cast<size_t>(Pss4cInternalVariables::X25);
        const auto X26 = static_cast<size_t>(Pss4cInternalVariables::X26);
        const auto X27 = static_cast<size_t>(Pss4cInternalVariables::X27);
        const auto X28 = static_cast<size_t>(Pss4cInternalVariables::X28);
        const auto X29 = static_cast<size_t>(Pss4cInternalVariables::X29);
        const auto X30 = static_cast<size_t>(Pss4cInternalVariables::X30);
        const auto X31 = static_cast<size_t>(Pss4cInternalVariables::X31);
        const auto X32 = static_cast<size_t>(Pss4cInternalVariables::X32);
        const auto X33 = static_cast<size_t>(Pss4cInternalVariables::X33);
        const auto X34 = static_cast<size_t>(Pss4cInternalVariables::X34);
        const auto X35 = static_cast<size_t>(Pss4cInternalVariables::X35);
        const auto X36 = static_cast<size_t>(Pss4cInternalVariables::X36);
        const auto X37 = static_cast<size_t>(Pss4cInternalVariables::X37);
        const auto X38 = static_cast<size_t>(Pss4cInternalVariables::X38);
        const auto WLI = static_cast<size_t>(Pss4cInternalVariables::WLI);
        const auto WH  = static_cast<size_t>(Pss4cInternalVariables::WH);
        const auto VSS = static_cast<size_t>(Pss4cInternalVariables::VSS);

        const auto OMEGA = static_cast<size_t>(Pss4cExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Pss4cExternalVariables::PELEC);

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
        const ScalarT x22 = y[X22];
        const ScalarT x23 = y[X23];
        const ScalarT x24 = y[X24];
        const ScalarT x25 = y[X25];
        const ScalarT x26 = y[X26];
        const ScalarT x27 = y[X27];
        const ScalarT x28 = y[X28];
        const ScalarT x29 = y[X29];
        const ScalarT x30 = y[X30];
        const ScalarT x31 = y[X31];
        const ScalarT x32 = y[X32];
        const ScalarT x33 = y[X33];
        const ScalarT x34 = y[X34];
        const ScalarT x35 = y[X35];
        const ScalarT x36 = y[X36];
        const ScalarT x37 = y[X37];
        const ScalarT x38 = y[X38];
        const ScalarT wli = y[WLI];
        const ScalarT wh  = y[WH];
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
        const ScalarT x22_dot = yp[X22];
        const ScalarT x23_dot = yp[X23];
        const ScalarT x24_dot = yp[X24];
        const ScalarT x25_dot = yp[X25];
        const ScalarT x26_dot = yp[X26];
        const ScalarT x27_dot = yp[X27];
        const ScalarT x28_dot = yp[X28];
        const ScalarT x29_dot = yp[X29];
        const ScalarT x30_dot = yp[X30];
        const ScalarT x31_dot = yp[X31];
        const ScalarT x32_dot = yp[X32];
        const ScalarT x33_dot = yp[X33];
        const ScalarT x34_dot = yp[X34];
        const ScalarT x35_dot = yp[X35];
        const ScalarT x36_dot = yp[X36];
        const ScalarT x37_dot = yp[X37];
        const ScalarT x38_dot = yp[X38];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT d20 = (omega - x21 - BLI_ * x20) / ALI_;
        const ScalarT n1  = x21 + DLI_ * x20 + CLI_ * d20 - li1_on_ * x23;
        const ScalarT d26 = (GH_ * (x32 - x27) - BH_ * x26) / AH_;
        const ScalarT n3  = x1 - h1_on_ * x29;
        const ScalarT v2  = KL11_ * x2 + TL1_ / TL2_ * (KL1_ * wli - x2);
        const ScalarT v3  = Math::leadlag(v2, x3, TL3_, TL4_);
        const ScalarT v4  = Math::leadlag(v3, x4, TL5_, TL6_);
        const ScalarT v5  = KL17_ * x5 + TL7_ / TL8_ * (KL2_ * wli - x5);
        const ScalarT v6  = Math::leadlag(v5, x6, TL9_, TL10_);
        const ScalarT v7  = Math::leadlag(v6, x7, TL11_, TL12_);
        const ScalarT v8  = KI11_ * x8 + TI1_ / TI2_ * (KI1_ * wli - x8);
        const ScalarT v9  = Math::leadlag(v8, x9, TI3_, TI4_);
        const ScalarT v10 = Math::leadlag(v9, x10, TI5_, TI6_);
        const ScalarT v11 = KI17_ * x11 + TI7_ / TI8_ * (KI2_ * wli - x11);
        const ScalarT v12 = Math::leadlag(v11, x12, TI9_, TI10_);
        const ScalarT v13 = Math::leadlag(v12, x13, TI11_, TI12_);
        const ScalarT v14 = KH11_ * x14 + TH1_ / TH2_ * (KH1_ * wh - x14);
        const ScalarT v15 = Math::leadlag(v14, x15, TH3_, TH4_);
        const ScalarT v16 = Math::leadlag(v15, x16, TH5_, TH6_);
        const ScalarT v17 = KH17_ * x17 + TH7_ / TH8_ * (KH2_ * wh - x17);
        const ScalarT v18 = Math::leadlag(v17, x18, TH9_, TH10_);
        const ScalarT v19 = Math::leadlag(v18, x19, TH11_, TH12_);
        const ScalarT vl  = Math::clamp(KL_ * (v4 - v7), VLmin_, VLmax_);
        const ScalarT vi  = Math::clamp(KI_ * (v10 - v13), VImin_, VImax_);
        const ScalarT vh  = Math::clamp(KH_ * (v16 - v19), VHmin_, VHmax_);
        const ScalarT v33 = KVL11_ * x33 + TVL1_ / TVL2_ * (KVL1_ * wli - x33);
        const ScalarT v34 = Math::leadlag(v33, x34, TVL3_, TVL4_);
        const ScalarT v35 = Math::leadlag(v34, x35, TVL5_, TVL6_);
        const ScalarT v36 = KVL17_ * x36 + TVL7_ / TVL8_ * (KVL2_ * wli - x36);
        const ScalarT v37 = Math::leadlag(v36, x37, TVL9_, TVL10_);
        const ScalarT v38 = Math::leadlag(v37, x38, TVL11_, TVL12_);
        const ScalarT vvl = Math::clamp(KVL_ * (v35 - v38), VVLmin_, VVLmax_);

        f[X1]  = -x1_dot + (d26 - x1) / (TWO<RealT> * H_);
        f[X2]  = -x2_dot + (KL1_ * wli - x2) / TL2_;
        f[X3]  = -x3_dot + (v2 - x3) / TL4_;
        f[X4]  = -x4_dot + (v3 - x4) / TL6_;
        f[X5]  = -x5_dot + (KL2_ * wli - x5) / TL8_;
        f[X6]  = -x6_dot + (v5 - x6) / TL10_;
        f[X7]  = -x7_dot + (v6 - x7) / TL12_;
        f[X8]  = -x8_dot + (KI1_ * wli - x8) / TI2_;
        f[X9]  = -x9_dot + (v8 - x9) / TI4_;
        f[X10] = -x10_dot + (v9 - x10) / TI6_;
        f[X11] = -x11_dot + (KI2_ * wli - x11) / TI8_;
        f[X12] = -x12_dot + (v11 - x12) / TI10_;
        f[X13] = -x13_dot + (v12 - x13) / TI12_;
        f[X14] = -x14_dot + (KH1_ * wh - x14) / TH2_;
        f[X15] = -x15_dot + (v14 - x15) / TH4_;
        f[X16] = -x16_dot + (v15 - x16) / TH6_;
        f[X17] = -x17_dot + (KH2_ * wh - x17) / TH8_;
        f[X18] = -x18_dot + (v17 - x18) / TH10_;
        f[X19] = -x19_dot + (v18 - x19) / TH12_;
        f[X20] = -x20_dot + d20;
        f[X21] = -x21_dot + x20;
        f[X22] = -x22_dot + WLI1_ * WLI1_ * x23;
        f[X23] = -x23_dot + BWLI1_ * n1 - x22;
        f[X24] = -x24_dot + WLI2_ * WLI2_ * x25;
        f[X25] = -x25_dot + BWLI2_ * wli - x24;
        f[X26] = -x26_dot + d26;
        f[X27] = -x27_dot + x26;
        f[X28] = -x28_dot + WH1_ * WH1_ * x29;
        f[X29] = -x29_dot + BWH1_ * n3 - x28;
        f[X30] = -x30_dot + WH2_ * WH2_ * x31;
        f[X31] = -x31_dot + BWH2_ * wh - x30;
        f[X32] = -x32_dot + (-pelec - x32) / TH_;
        f[X33] = -x33_dot + (KVL1_ * wli - x33) / TVL2_;
        f[X34] = -x34_dot + (v33 - x34) / TVL4_;
        f[X35] = -x35_dot + (v34 - x35) / TVL6_;
        f[X36] = -x36_dot + (KVL2_ * wli - x36) / TVL8_;
        f[X37] = -x37_dot + (v36 - x37) / TVL10_;
        f[X38] = -x38_dot + (v37 - x38) / TVL12_;
        f[WLI] = -wli + n1 - li2_on_ * x25;
        f[WH]  = -wh + n3 - h2_on_ * x31;
        f[VSS] = -vss + Math::clamp(vvl + vl + vi + vh, VSTmin_, VSTmax_);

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
      void Pss4c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pss4c");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        CLI_    = reader.readReal(Params::CLI).value_or(CLI_);
        DLI_    = reader.readReal(Params::DLI).value_or(DLI_);
        ALI_    = reader.readReal(Params::ALI).value_or(ALI_);
        BLI_    = reader.readReal(Params::BLI).value_or(BLI_);
        BWLI1_  = reader.readNonNegative(Params::BWLI1).value_or(BWLI1_);
        WLI1_   = reader.readNonNegative(Params::WLI1).value_or(WLI1_);
        BWLI2_  = reader.readNonNegative(Params::BWLI2).value_or(BWLI2_);
        WLI2_   = reader.readNonNegative(Params::WLI2).value_or(WLI2_);
        TH_     = reader.readNonNegative(Params::TH).value_or(TH_);
        AH_     = reader.readReal(Params::AH).value_or(AH_);
        BH_     = reader.readReal(Params::BH).value_or(BH_);
        H_      = reader.readReal(Params::H).value_or(H_);
        BWH1_   = reader.readNonNegative(Params::BWH1).value_or(BWH1_);
        WH1_    = reader.readNonNegative(Params::WH1).value_or(WH1_);
        BWH2_   = reader.readNonNegative(Params::BWH2).value_or(BWH2_);
        WH2_    = reader.readNonNegative(Params::WH2).value_or(WH2_);
        KL1_    = reader.readReal(Params::KL1).value_or(KL1_);
        KL11_   = reader.readReal(Params::KL11).value_or(KL11_);
        TL1_    = reader.readNonNegative(Params::TL1).value_or(TL1_);
        TL2_    = reader.readNonNegative(Params::TL2).value_or(TL2_);
        TL3_    = reader.readNonNegative(Params::TL3).value_or(TL3_);
        TL4_    = reader.readNonNegative(Params::TL4).value_or(TL4_);
        TL5_    = reader.readNonNegative(Params::TL5).value_or(TL5_);
        TL6_    = reader.readNonNegative(Params::TL6).value_or(TL6_);
        KL2_    = reader.readReal(Params::KL2).value_or(KL2_);
        KL17_   = reader.readReal(Params::KL17).value_or(KL17_);
        TL7_    = reader.readNonNegative(Params::TL7).value_or(TL7_);
        TL8_    = reader.readNonNegative(Params::TL8).value_or(TL8_);
        TL9_    = reader.readNonNegative(Params::TL9).value_or(TL9_);
        TL10_   = reader.readNonNegative(Params::TL10).value_or(TL10_);
        TL11_   = reader.readNonNegative(Params::TL11).value_or(TL11_);
        TL12_   = reader.readNonNegative(Params::TL12).value_or(TL12_);
        KL_     = reader.readReal(Params::KL).value_or(KL_);
        VLmax_  = reader.readReal(Params::VLmax).value_or(VLmax_);
        VLmin_  = reader.readReal(Params::VLmin).value_or(VLmin_);
        KI1_    = reader.readReal(Params::KI1).value_or(KI1_);
        KI11_   = reader.readReal(Params::KI11).value_or(KI11_);
        TI1_    = reader.readNonNegative(Params::TI1).value_or(TI1_);
        TI2_    = reader.readNonNegative(Params::TI2).value_or(TI2_);
        TI3_    = reader.readNonNegative(Params::TI3).value_or(TI3_);
        TI4_    = reader.readNonNegative(Params::TI4).value_or(TI4_);
        TI5_    = reader.readNonNegative(Params::TI5).value_or(TI5_);
        TI6_    = reader.readNonNegative(Params::TI6).value_or(TI6_);
        KI2_    = reader.readReal(Params::KI2).value_or(KI2_);
        KI17_   = reader.readReal(Params::KI17).value_or(KI17_);
        TI7_    = reader.readNonNegative(Params::TI7).value_or(TI7_);
        TI8_    = reader.readNonNegative(Params::TI8).value_or(TI8_);
        TI9_    = reader.readNonNegative(Params::TI9).value_or(TI9_);
        TI10_   = reader.readNonNegative(Params::TI10).value_or(TI10_);
        TI11_   = reader.readNonNegative(Params::TI11).value_or(TI11_);
        TI12_   = reader.readNonNegative(Params::TI12).value_or(TI12_);
        KI_     = reader.readReal(Params::KI).value_or(KI_);
        VImax_  = reader.readReal(Params::VImax).value_or(VImax_);
        VImin_  = reader.readReal(Params::VImin).value_or(VImin_);
        KH1_    = reader.readReal(Params::KH1).value_or(KH1_);
        KH11_   = reader.readReal(Params::KH11).value_or(KH11_);
        TH1_    = reader.readNonNegative(Params::TH1).value_or(TH1_);
        TH2_    = reader.readNonNegative(Params::TH2).value_or(TH2_);
        TH3_    = reader.readNonNegative(Params::TH3).value_or(TH3_);
        TH4_    = reader.readNonNegative(Params::TH4).value_or(TH4_);
        TH5_    = reader.readNonNegative(Params::TH5).value_or(TH5_);
        TH6_    = reader.readNonNegative(Params::TH6).value_or(TH6_);
        KH2_    = reader.readReal(Params::KH2).value_or(KH2_);
        KH17_   = reader.readReal(Params::KH17).value_or(KH17_);
        TH7_    = reader.readNonNegative(Params::TH7).value_or(TH7_);
        TH8_    = reader.readNonNegative(Params::TH8).value_or(TH8_);
        TH9_    = reader.readNonNegative(Params::TH9).value_or(TH9_);
        TH10_   = reader.readNonNegative(Params::TH10).value_or(TH10_);
        TH11_   = reader.readNonNegative(Params::TH11).value_or(TH11_);
        TH12_   = reader.readNonNegative(Params::TH12).value_or(TH12_);
        KH_     = reader.readReal(Params::KH).value_or(KH_);
        VHmax_  = reader.readReal(Params::VHmax).value_or(VHmax_);
        VHmin_  = reader.readReal(Params::VHmin).value_or(VHmin_);
        VSTmax_ = reader.readReal(Params::VSTmax).value_or(VSTmax_);
        VSTmin_ = reader.readReal(Params::VSTmin).value_or(VSTmin_);
        KVL1_   = reader.readReal(Params::KVL1).value_or(KVL1_);
        KVL11_  = reader.readReal(Params::KVL11).value_or(KVL11_);
        TVL1_   = reader.readNonNegative(Params::TVL1).value_or(TVL1_);
        TVL2_   = reader.readNonNegative(Params::TVL2).value_or(TVL2_);
        TVL3_   = reader.readNonNegative(Params::TVL3).value_or(TVL3_);
        TVL4_   = reader.readNonNegative(Params::TVL4).value_or(TVL4_);
        TVL5_   = reader.readNonNegative(Params::TVL5).value_or(TVL5_);
        TVL6_   = reader.readNonNegative(Params::TVL6).value_or(TVL6_);
        KVL2_   = reader.readReal(Params::KVL2).value_or(KVL2_);
        KVL17_  = reader.readReal(Params::KVL17).value_or(KVL17_);
        TVL7_   = reader.readNonNegative(Params::TVL7).value_or(TVL7_);
        TVL8_   = reader.readNonNegative(Params::TVL8).value_or(TVL8_);
        TVL9_   = reader.readNonNegative(Params::TVL9).value_or(TVL9_);
        TVL10_  = reader.readNonNegative(Params::TVL10).value_or(TVL10_);
        TVL11_  = reader.readNonNegative(Params::TVL11).value_or(TVL11_);
        TVL12_  = reader.readNonNegative(Params::TVL12).value_or(TVL12_);
        KVL_    = reader.readReal(Params::KVL).value_or(KVL_);
        VVLmax_ = reader.readReal(Params::VVLmax).value_or(VVLmax_);
        VVLmin_ = reader.readReal(Params::VVLmin).value_or(VVLmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pss4c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Pss4cInternalVariables::VSS)]; });
        monitor_->set(Variable::wli, [this]
                      { return y_.getData()[static_cast<size_t>(Pss4cInternalVariables::WLI)]; });
        monitor_->set(Variable::wh, [this]
                      { return y_.getData()[static_cast<size_t>(Pss4cInternalVariables::WH)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pss4c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pss4c: TH, TL2, TL4, TL6, TL8, TL10, TL12, TI2, TI4, TI6, TI8, TI10, TI12, TH2, TH4, TH6, TH8, TH10, TH12, TVL2, TVL4, TVL6, TVL8, TVL10, and TVL12 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss4c<scalar_type, index_type>::setDerivedParameters()
      {
        if (TH_ < TIME_CONSTANT_MINIMUM || TL2_ < TIME_CONSTANT_MINIMUM || TL4_ < TIME_CONSTANT_MINIMUM || TL6_ < TIME_CONSTANT_MINIMUM || TL8_ < TIME_CONSTANT_MINIMUM || TL10_ < TIME_CONSTANT_MINIMUM || TL12_ < TIME_CONSTANT_MINIMUM || TI2_ < TIME_CONSTANT_MINIMUM || TI4_ < TIME_CONSTANT_MINIMUM || TI6_ < TIME_CONSTANT_MINIMUM || TI8_ < TIME_CONSTANT_MINIMUM || TI10_ < TIME_CONSTANT_MINIMUM || TI12_ < TIME_CONSTANT_MINIMUM || TH2_ < TIME_CONSTANT_MINIMUM || TH4_ < TIME_CONSTANT_MINIMUM || TH6_ < TIME_CONSTANT_MINIMUM || TH8_ < TIME_CONSTANT_MINIMUM || TH10_ < TIME_CONSTANT_MINIMUM || TH12_ < TIME_CONSTANT_MINIMUM || TVL2_ < TIME_CONSTANT_MINIMUM || TVL4_ < TIME_CONSTANT_MINIMUM || TVL6_ < TIME_CONSTANT_MINIMUM || TVL8_ < TIME_CONSTANT_MINIMUM || TVL10_ < TIME_CONSTANT_MINIMUM || TVL12_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TH_    = std::max(TH_, TIME_CONSTANT_MINIMUM);
        TL2_   = std::max(TL2_, TIME_CONSTANT_MINIMUM);
        TL4_   = std::max(TL4_, TIME_CONSTANT_MINIMUM);
        TL6_   = std::max(TL6_, TIME_CONSTANT_MINIMUM);
        TL8_   = std::max(TL8_, TIME_CONSTANT_MINIMUM);
        TL10_  = std::max(TL10_, TIME_CONSTANT_MINIMUM);
        TL12_  = std::max(TL12_, TIME_CONSTANT_MINIMUM);
        TI2_   = std::max(TI2_, TIME_CONSTANT_MINIMUM);
        TI4_   = std::max(TI4_, TIME_CONSTANT_MINIMUM);
        TI6_   = std::max(TI6_, TIME_CONSTANT_MINIMUM);
        TI8_   = std::max(TI8_, TIME_CONSTANT_MINIMUM);
        TI10_  = std::max(TI10_, TIME_CONSTANT_MINIMUM);
        TI12_  = std::max(TI12_, TIME_CONSTANT_MINIMUM);
        TH2_   = std::max(TH2_, TIME_CONSTANT_MINIMUM);
        TH4_   = std::max(TH4_, TIME_CONSTANT_MINIMUM);
        TH6_   = std::max(TH6_, TIME_CONSTANT_MINIMUM);
        TH8_   = std::max(TH8_, TIME_CONSTANT_MINIMUM);
        TH10_  = std::max(TH10_, TIME_CONSTANT_MINIMUM);
        TH12_  = std::max(TH12_, TIME_CONSTANT_MINIMUM);
        TVL2_  = std::max(TVL2_, TIME_CONSTANT_MINIMUM);
        TVL4_  = std::max(TVL4_, TIME_CONSTANT_MINIMUM);
        TVL6_  = std::max(TVL6_, TIME_CONSTANT_MINIMUM);
        TVL8_  = std::max(TVL8_, TIME_CONSTANT_MINIMUM);
        TVL10_ = std::max(TVL10_, TIME_CONSTANT_MINIMUM);
        TVL12_ = std::max(TVL12_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        GH_     = static_cast<RealT>(80.0);
        li1_on_ = static_cast<RealT>(BWLI1_ > ZERO<RealT>);
        li2_on_ = static_cast<RealT>(BWLI2_ > ZERO<RealT>);
        h1_on_  = static_cast<RealT>(BWH1_ > ZERO<RealT>);
        h2_on_  = static_cast<RealT>(BWH2_ > ZERO<RealT>);
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
