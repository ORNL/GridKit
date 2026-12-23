/**
 * @file Pss5cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS5C stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS5C/Pss5c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS5C/Pss5cData.hpp>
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
       * @brief Construct a PSS5C stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss5c<scalar_type, index_type>::Pss5c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pss5cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pss5c<scalar_type, index_type>::~Pss5c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pss5c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss5c<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Pss5cInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Pss5cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pss5cSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PSS5C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss5c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss5c");

        checks.check(FVL_ > ZERO<RealT> && FL_ > ZERO<RealT> && FI_ > ZERO<RealT> && FH_ > ZERO<RealT>, "FVL, FL, FI, and FH must be positive");
        checks.check(k1_ > ZERO<RealT> && k2_ > ZERO<RealT> && k3_ > ZERO<RealT>, "k1, k2, and k3 must be positive");
        checks.check(VVVLmin_ <= ZERO<RealT> && VVVLmax_ >= ZERO<RealT>, "VVVLmin must be nonpositive and VVVLmax nonnegative");
        checks.check(VLmin_ <= ZERO<RealT> && VLmax_ >= ZERO<RealT>, "VLmin must be nonpositive and VLmax nonnegative");
        checks.check(VImin_ <= ZERO<RealT> && VImax_ >= ZERO<RealT>, "VImin must be nonpositive and VImax nonnegative");
        checks.check(VHmin_ <= ZERO<RealT> && VHmax_ >= ZERO<RealT>, "VHmin must be nonpositive and VHmax nonnegative");
        checks.check(Vstmin_ <= ZERO<RealT> && Vstmax_ >= ZERO<RealT>, "Vstmin must be nonpositive and Vstmax nonnegative");
        checks.check(ports_.in.template get<Pss5cSignalInputs::speed>().connected(), "speed input signal must be assigned");

        auto check_attached_signal = [&]<Pss5cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pss5cSignalInputs::speed>("speed");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pss5c<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Pss5cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss5cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss5cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss5cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss5cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss5cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss5cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss5cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss5cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss5cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss5cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss5cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss5cInternalVariables::X13);
        const auto WLI = static_cast<size_t>(Pss5cInternalVariables::WLI);
        const auto WH  = static_cast<size_t>(Pss5cInternalVariables::WH);
        const auto VSS = static_cast<size_t>(Pss5cInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pss5c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Pss5cSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);

        ret = std::isfinite(omega);
        if (!ret)
        {
          Log::error() << "Pss5c: initial values must be finite\n";
          return 1;
        }

        const RealT x1  = omega;
        const RealT x3  = omega;
        const RealT x5  = omega;
        const RealT wli = omega;
        const RealT x2  = ZERO<RealT>;
        const RealT x4  = ZERO<RealT>;
        const RealT wh  = ZERO<RealT>;
        const RealT x12 = ZERO<RealT>;
        const RealT x13 = ZERO<RealT>;
        const RealT x6  = KF_ * wli;
        const RealT x7  = x6;
        const RealT x8  = x6;
        const RealT x9  = x6;
        const RealT x10 = x6;
        const RealT x11 = x6;
        const RealT vvl = Math::clamp(ZERO<RealT>, VVVLmin_, VVVLmax_);
        const RealT vl  = Math::clamp(ZERO<RealT>, VLmin_, VLmax_);
        const RealT vi  = Math::clamp(ZERO<RealT>, VImin_, VImax_);
        const RealT vh  = Math::clamp(ZERO<RealT>, VHmin_, VHmax_);
        const RealT vss = Math::clamp(vvl + vl + vi + vh, Vstmin_, Vstmax_);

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
      int Pss5c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1  = static_cast<size_t>(Pss5cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss5cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss5cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss5cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss5cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss5cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss5cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss5cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss5cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss5cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss5cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss5cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss5cInternalVariables::X13);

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
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pss5c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pss5c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Pss5cExternalVariables::OMEGA);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pss5cSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pss5c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Pss5cExternalVariables::OMEGA);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;

        if (auto port = ports_.in.template get<Pss5cSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pss5c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pss5c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1  = static_cast<size_t>(Pss5cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss5cInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss5cInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss5cInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss5cInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss5cInternalVariables::X6);
        const auto X7  = static_cast<size_t>(Pss5cInternalVariables::X7);
        const auto X8  = static_cast<size_t>(Pss5cInternalVariables::X8);
        const auto X9  = static_cast<size_t>(Pss5cInternalVariables::X9);
        const auto X10 = static_cast<size_t>(Pss5cInternalVariables::X10);
        const auto X11 = static_cast<size_t>(Pss5cInternalVariables::X11);
        const auto X12 = static_cast<size_t>(Pss5cInternalVariables::X12);
        const auto X13 = static_cast<size_t>(Pss5cInternalVariables::X13);
        const auto WLI = static_cast<size_t>(Pss5cInternalVariables::WLI);
        const auto WH  = static_cast<size_t>(Pss5cInternalVariables::WH);
        const auto VSS = static_cast<size_t>(Pss5cInternalVariables::VSS);

        const auto OMEGA = static_cast<size_t>(Pss5cExternalVariables::OMEGA);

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

        const ScalarT omega = ws[OMEGA];

        const ScalarT d2  = GH_ * (x1 - x3) - BH_ * x2;
        const ScalarT v6  = Math::leadlag(KF_ * wli, x6, TVL3_, TVL2_);
        const ScalarT v7  = Math::leadlag(KF_ * wli, x7, TVL2_, TVL1_);
        const ScalarT v8  = Math::leadlag(KF_ * wli, x8, TL3_, TL2_);
        const ScalarT v9  = Math::leadlag(KF_ * wli, x9, TL2_, TL1_);
        const ScalarT v10 = Math::leadlag(KF_ * wli, x10, TI3_, TI2_);
        const ScalarT v11 = Math::leadlag(KF_ * wli, x11, TI2_, TI1_);
        const ScalarT v12 = Math::leadlag(KF_ * wh, x12, TH3_, TH2_);
        const ScalarT v13 = Math::leadlag(KF_ * wh, x13, TH2_, TH1_);
        const ScalarT vvl = Math::clamp(KVL_ * (v6 - v7), VVVLmin_, VVVLmax_);
        const ScalarT vl  = Math::clamp(KL_ * (v8 - v9), VLmin_, VLmax_);
        const ScalarT vi  = Math::clamp(KI_ * (v10 - v11), VImin_, VImax_);
        const ScalarT vh  = Math::clamp(KH_ * (v12 - v13), VHmin_, VHmax_);

        f[X1]  = -x1_dot + (omega - x1) / TH_;
        f[X2]  = -x2_dot + d2;
        f[X3]  = -x3_dot + x2;
        f[X4]  = -x4_dot + (omega - x5 - BLI_ * x4) / ALI_;
        f[X5]  = -x5_dot + x4;
        f[X6]  = -x6_dot + (KF_ * wli - x6) / TVL2_;
        f[X7]  = -x7_dot + (KF_ * wli - x7) / TVL1_;
        f[X8]  = -x8_dot + (KF_ * wli - x8) / TL2_;
        f[X9]  = -x9_dot + (KF_ * wli - x9) / TL1_;
        f[X10] = -x10_dot + (KF_ * wli - x10) / TI2_;
        f[X11] = -x11_dot + (KF_ * wli - x11) / TI1_;
        f[X12] = -x12_dot + (KF_ * wh - x12) / TH2_;
        f[X13] = -x13_dot + (KF_ * wh - x13) / TH1_;
        f[WLI] = -wli + x5 + DLI_ * x4;
        f[WH]  = -wh + d2;
        f[VSS] = -vss + Math::clamp(vvl + vl + vi + vh, Vstmin_, Vstmax_);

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
      void Pss5c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pss5c");

        KVL_     = reader.readReal(Params::KVL).value_or(KVL_);
        FVL_     = reader.readReal(Params::FVL).value_or(FVL_);
        VVVLmax_ = reader.readReal(Params::VVVLmax).value_or(VVVLmax_);
        VVVLmin_ = reader.readReal(Params::VVVLmin).value_or(VVVLmin_);
        KL_      = reader.readReal(Params::KL).value_or(KL_);
        FL_      = reader.readReal(Params::FL).value_or(FL_);
        VLmax_   = reader.readReal(Params::VLmax).value_or(VLmax_);
        VLmin_   = reader.readReal(Params::VLmin).value_or(VLmin_);
        KI_      = reader.readReal(Params::KI).value_or(KI_);
        FI_      = reader.readReal(Params::FI).value_or(FI_);
        VImax_   = reader.readReal(Params::VImax).value_or(VImax_);
        VImin_   = reader.readReal(Params::VImin).value_or(VImin_);
        KH_      = reader.readReal(Params::KH).value_or(KH_);
        FH_      = reader.readReal(Params::FH).value_or(FH_);
        VHmax_   = reader.readReal(Params::VHmax).value_or(VHmax_);
        VHmin_   = reader.readReal(Params::VHmin).value_or(VHmin_);
        k1_      = reader.readReal(Params::k1).value_or(k1_);
        k2_      = reader.readReal(Params::k2).value_or(k2_);
        k3_      = reader.readReal(Params::k3).value_or(k3_);
        Vstmax_  = reader.readReal(Params::Vstmax).value_or(Vstmax_);
        Vstmin_  = reader.readReal(Params::Vstmin).value_or(Vstmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pss5c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Pss5cInternalVariables::VSS)]; });
        monitor_->set(Variable::wli, [this]
                      { return y_.getData()[static_cast<size_t>(Pss5cInternalVariables::WLI)]; });
        monitor_->set(Variable::wh, [this]
                      { return y_.getData()[static_cast<size_t>(Pss5cInternalVariables::WH)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss5c<scalar_type, index_type>::setDerivedParameters()
      {
        ALI_  = static_cast<RealT>(1.2739e-4);
        BLI_  = static_cast<RealT>(1.7823e-2);
        DLI_  = static_cast<RealT>(1.759e-3);
        TH_   = ONE<RealT>;
        BH_   = static_cast<RealT>(81.0);
        GH_   = static_cast<RealT>(80.0);
        KF_   = static_cast<RealT>(66.0);
        TVL1_ = ONE<RealT> / (k1_ * FVL_);
        TVL2_ = ONE<RealT> / (k2_ * FVL_);
        TVL3_ = ONE<RealT> / (k3_ * FVL_);
        TL1_  = ONE<RealT> / (k1_ * FL_);
        TL2_  = ONE<RealT> / (k2_ * FL_);
        TL3_  = ONE<RealT> / (k3_ * FL_);
        TI1_  = ONE<RealT> / (k1_ * FI_);
        TI2_  = ONE<RealT> / (k2_ * FI_);
        TI3_  = ONE<RealT> / (k3_ * FI_);
        TH1_  = ONE<RealT> / (k1_ * FH_);
        TH2_  = ONE<RealT> / (k2_ * FH_);
        TH3_  = ONE<RealT> / (k3_ * FH_);
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
