/**
 * @file Ptist3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PTIST3 stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST3/Ptist3.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PTIST3/Ptist3Data.hpp>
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
       * @brief Construct a PTIST3 stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ptist3<scalar_type, index_type>::Ptist3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ptist3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ptist3<scalar_type, index_type>::~Ptist3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Ptist3InternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<Ptist3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ptist3SignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PTIST3 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ptist3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ptist3");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(ISW_ == 0 || ISW_ == 1, "ISW must be zero or one");
        checks.check(NAV_ == 1, "NAV must be one");
        checks.check(NCL_ == 0, "NCL must be zero");
        checks.check(B0_ > ZERO<RealT>, "B0 must be positive");
        checks.check(B2_ == ZERO<RealT> || B1_ > ZERO<RealT>, "B1 must be positive when B2 is nonzero");
        checks.check(B2_ > ZERO<RealT> || A2_ == ZERO<RealT>, "A2 must be zero when B2 is zero");
        checks.check(B2_ > ZERO<RealT> || B1_ > ZERO<RealT> || A1_ == ZERO<RealT>, "A1 must be zero when B1 and B2 are zero");
        checks.check(B3_ > ZERO<RealT>, "B3 must be positive");
        checks.check(B5_ == ZERO<RealT> || B4_ > ZERO<RealT>, "B4 must be positive when B5 is nonzero");
        checks.check(B5_ > ZERO<RealT> || A5_ == ZERO<RealT>, "A5 must be zero when B5 is zero");
        checks.check(B5_ > ZERO<RealT> || B4_ > ZERO<RealT> || A4_ == ZERO<RealT>, "A4 must be zero when B4 and B5 are zero");
        checks.check(DL_ > ZERO<RealT> && AL_ > ZERO<RealT>, "DL and AL must be positive");
        checks.check(ports_.in.template get<Ptist3SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Ptist3SignalInputs::ii>().connected(), "ii input signal must be assigned");
        checks.check(ports_.in.template get<Ptist3SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Ptist3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ptist3SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ptist3SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ptist3SignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Ptist3InternalVariables::X1);
        const auto X2  = static_cast<size_t>(Ptist3InternalVariables::X2);
        const auto X3  = static_cast<size_t>(Ptist3InternalVariables::X3);
        const auto X4  = static_cast<size_t>(Ptist3InternalVariables::X4);
        const auto X5  = static_cast<size_t>(Ptist3InternalVariables::X5);
        const auto X6  = static_cast<size_t>(Ptist3InternalVariables::X6);
        const auto X7  = static_cast<size_t>(Ptist3InternalVariables::X7);
        const auto X8  = static_cast<size_t>(Ptist3InternalVariables::X8);
        const auto X9  = static_cast<size_t>(Ptist3InternalVariables::X9);
        const auto X10 = static_cast<size_t>(Ptist3InternalVariables::X10);
        const auto X11 = static_cast<size_t>(Ptist3InternalVariables::X11);
        const auto X12 = static_cast<size_t>(Ptist3InternalVariables::X12);
        const auto YC  = static_cast<size_t>(Ptist3InternalVariables::YC);
        const auto VSS = static_cast<size_t>(Ptist3InternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ptist3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());

        if (auto port = ports_.in.template get<Ptist3SignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ptist3SignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ptist3SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir    = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii    = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(ir) && std::isfinite(ii) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Ptist3: initial values must be finite\n";
          return 1;
        }

        const RealT er  = vtr - Xqp_ * ii;
        const RealT ei  = vti + Xqp_ * ir;
        const RealT x1  = std::atan2(ei, er);
        const RealT x4  = pelec;
        const RealT x5  = x4;
        const RealT x2  = ZERO<RealT>;
        const RealT x3  = ZERO<RealT>;
        const RealT x6  = ZERO<RealT>;
        const RealT x7  = ZERO<RealT>;
        const RealT x8  = ZERO<RealT>;
        const RealT x9  = ZERO<RealT>;
        const RealT x10 = ZERO<RealT>;
        const RealT x11 = ZERO<RealT>;
        const RealT x12 = ZERO<RealT>;
        const RealT yc  = ZERO<RealT>;
        const RealT vss = ZERO<RealT>;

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
        y[YC]  = yc;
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
      int Ptist3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1  = static_cast<size_t>(Ptist3InternalVariables::X1);
        const auto X2  = static_cast<size_t>(Ptist3InternalVariables::X2);
        const auto X3  = static_cast<size_t>(Ptist3InternalVariables::X3);
        const auto X4  = static_cast<size_t>(Ptist3InternalVariables::X4);
        const auto X5  = static_cast<size_t>(Ptist3InternalVariables::X5);
        const auto X6  = static_cast<size_t>(Ptist3InternalVariables::X6);
        const auto X7  = static_cast<size_t>(Ptist3InternalVariables::X7);
        const auto X8  = static_cast<size_t>(Ptist3InternalVariables::X8);
        const auto X9  = static_cast<size_t>(Ptist3InternalVariables::X9);
        const auto X10 = static_cast<size_t>(Ptist3InternalVariables::X10);
        const auto X11 = static_cast<size_t>(Ptist3InternalVariables::X11);
        const auto X12 = static_cast<size_t>(Ptist3InternalVariables::X12);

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
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR    = static_cast<size_t>(Ptist3ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Ptist3ExternalVariables::II);
        const auto PELEC = static_cast<size_t>(Ptist3ExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ptist3SignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ptist3SignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ptist3SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR    = static_cast<size_t>(Ptist3ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Ptist3ExternalVariables::II);
        const auto PELEC = static_cast<size_t>(Ptist3ExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[IR]    = ir_set_;
        ws[II]    = ii_set_;
        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<Ptist3SignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ptist3SignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ptist3SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ptist3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ptist3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1  = static_cast<size_t>(Ptist3InternalVariables::X1);
        const auto X2  = static_cast<size_t>(Ptist3InternalVariables::X2);
        const auto X3  = static_cast<size_t>(Ptist3InternalVariables::X3);
        const auto X4  = static_cast<size_t>(Ptist3InternalVariables::X4);
        const auto X5  = static_cast<size_t>(Ptist3InternalVariables::X5);
        const auto X6  = static_cast<size_t>(Ptist3InternalVariables::X6);
        const auto X7  = static_cast<size_t>(Ptist3InternalVariables::X7);
        const auto X8  = static_cast<size_t>(Ptist3InternalVariables::X8);
        const auto X9  = static_cast<size_t>(Ptist3InternalVariables::X9);
        const auto X10 = static_cast<size_t>(Ptist3InternalVariables::X10);
        const auto X11 = static_cast<size_t>(Ptist3InternalVariables::X11);
        const auto X12 = static_cast<size_t>(Ptist3InternalVariables::X12);
        const auto YC  = static_cast<size_t>(Ptist3InternalVariables::YC);
        const auto VSS = static_cast<size_t>(Ptist3InternalVariables::VSS);

        const auto IR    = static_cast<size_t>(Ptist3ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Ptist3ExternalVariables::II);
        const auto PELEC = static_cast<size_t>(Ptist3ExternalVariables::PELEC);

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
        const ScalarT yc  = y[YC];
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

        const ScalarT ir    = this->toComponentBase(ws[IR]);
        const ScalarT ii    = this->toComponentBase(ws[II]);
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT er   = vtr - Xqp_ * ii;
        const ScalarT ei   = vti + Xqp_ * ir;
        const ScalarT sth  = ei * std::cos(x1) - er * std::sin(x1);
        const ScalarT cth  = er * std::cos(x1) + ei * std::sin(x1);
        const ScalarT dth  = TWO<RealT> * std::atan(sth / (std::sqrt(sth * sth + cth * cth + static_cast<RealT>(1.0e-12)) + cth));
        const ScalarT pacc = M_ / Tf_ * (x2 - x3) + x5 - x4;
        const ScalarT v6   = Math::leadlag(K_ * pacc, x6, T1_, T2_);
        const ScalarT v7   = Math::leadlag(v6, x7, T3_, T4_);
        const ScalarT v8   = Math::leadlag(v7, x8, T5_, T6_);
        const ScalarT d10  = f12_on_ * x9 + R11_ * (v8 - B0_ * x10);
        const ScalarT d9   = R12_ * (v8 - B0_ * x10 - B1_ * x9);
        const ScalarT v9   = A0_ * (x10 + f10_on_ * (v8 / B0_ - x10)) + A1_ * d10 + A2_ * d9;
        const ScalarT d12  = f22_on_ * x11 + R21_ * (v9 - B3_ * x12);
        const ScalarT d11  = R22_ * (v9 - B3_ * x12 - B4_ * x11);
        const ScalarT v10  = A3_ * (x12 + f20_on_ * (v9 / B3_ - x12)) + A4_ * d12 + A5_ * d11;
        const ScalarT vd   = ec * tap(Math::clamp(yc, -DL_, DL_));
        const ScalarT va   = Math::clamp(yc, -AL_, AL_);
        const ScalarT gp   = ONE<RealT> + pm_on_ * (Math::above(x4, Pmin_) - ONE<RealT>);

        f[X1]  = -x1_dot + dth / DeltaTc_;
        f[X2]  = -x2_dot + (dth / (DeltaTc_ * w0) - x2) / DeltaTf_;
        f[X3]  = -x3_dot + (x2 - x3) / Tf_;
        f[X4]  = -x4_dot + (pelec - x4) / DeltaTp_;
        f[X5]  = -x5_dot + (x4 - x5) / Tp_;
        f[X6]  = -x6_dot + (K_ * pacc - x6) / T2_;
        f[X7]  = -x7_dot + (v6 - x7) / T4_;
        f[X8]  = -x8_dot + (v7 - x8) / T6_;
        f[X9]  = -x9_dot + d9;
        f[X10] = -x10_dot + d10;
        f[X11] = -x11_dot + d11;
        f[X12] = -x12_dot + d12;
        f[YC]  = -yc + v10;
        f[VSS] = -vss + gp * (vd + an_on_ * (va - vd));

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Deviation of the selected tap from unity
       *
       * Smooth form of the tap selection table.
       *
       * @param[in] x Controller output.
       * @return One minus the tap.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ptist3<scalar_type, index_type>::tap(ScalarT x)
      {
        const RealT   x1     = static_cast<RealT>(0.002);
        const RealT   x2     = static_cast<RealT>(0.005);
        const RealT   x3     = static_cast<RealT>(0.01);
        const RealT   x4     = static_cast<RealT>(0.02);
        const RealT   x5     = static_cast<RealT>(0.04);
        const RealT   x6     = static_cast<RealT>(0.1);
        const ScalarT raise1 = static_cast<RealT>(0.002) * Math::above(x, x1);
        const ScalarT lower1 = static_cast<RealT>(0.002) * Math::above(-x, x1);
        const ScalarT raise2 = static_cast<RealT>(0.003) * Math::above(x, x2);
        const ScalarT lower2 = static_cast<RealT>(0.003) * Math::above(-x, x2);
        const ScalarT raise3 = static_cast<RealT>(0.005) * Math::above(x, x3);
        const ScalarT lower3 = static_cast<RealT>(0.005) * Math::above(-x, x3);
        const ScalarT raise4 = static_cast<RealT>(0.01) * Math::above(x, x4);
        const ScalarT lower4 = static_cast<RealT>(0.01) * Math::above(-x, x4);
        const ScalarT raise5 = static_cast<RealT>(0.02) * Math::above(x, x5);
        const ScalarT lower5 = static_cast<RealT>(0.02) * Math::above(-x, x5);
        const ScalarT raise6 = static_cast<RealT>(0.06) * Math::above(x, x6);
        const ScalarT lower6 = static_cast<RealT>(0.06) * Math::above(-x, x6);
        return (raise1 + raise2 + raise3 + raise4 + raise5 + raise6) - (lower1 + lower2 + lower3 + lower4 + lower5 + lower6);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ptist3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ptist3");

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        ISW_     = reader.readInteger(Params::ISW).value_or(ISW_);
        NAV_     = reader.readInteger(Params::NAV).value_or(NAV_);
        NCL_     = reader.readInteger(Params::NCL).value_or(NCL_);
        DeltaTf_ = reader.readNonNegative(Params::DeltaTf).value_or(DeltaTf_);
        DeltaTp_ = reader.readNonNegative(Params::DeltaTp).value_or(DeltaTp_);
        DeltaTc_ = reader.readNonNegative(Params::DeltaTc).value_or(DeltaTc_);
        Xqp_     = reader.readReal(Params::Xqp).value_or(Xqp_);
        M_       = reader.readReal(Params::M).value_or(M_);
        Tp_      = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        K_       = reader.readReal(Params::K).value_or(K_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_      = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_      = reader.readNonNegative(Params::T6).value_or(T6_);
        A0_      = reader.readReal(Params::A0).value_or(A0_);
        A1_      = reader.readReal(Params::A1).value_or(A1_);
        A2_      = reader.readReal(Params::A2).value_or(A2_);
        B0_      = reader.readNonNegative(Params::B0).value_or(B0_);
        B1_      = reader.readNonNegative(Params::B1).value_or(B1_);
        B2_      = reader.readNonNegative(Params::B2).value_or(B2_);
        A3_      = reader.readReal(Params::A3).value_or(A3_);
        A4_      = reader.readReal(Params::A4).value_or(A4_);
        A5_      = reader.readReal(Params::A5).value_or(A5_);
        B3_      = reader.readNonNegative(Params::B3).value_or(B3_);
        B4_      = reader.readNonNegative(Params::B4).value_or(B4_);
        B5_      = reader.readNonNegative(Params::B5).value_or(B5_);
        DL_      = reader.readReal(Params::DL).value_or(DL_);
        AL_      = reader.readReal(Params::AL).value_or(AL_);
        Pmin_    = reader.readNonNegative(Params::Pmin).value_or(Pmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ptist3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(Ptist3InternalVariables::VSS)]; });
        monitor_->set(Variable::yc, [this]
                      { return y_.getData()[static_cast<size_t>(Ptist3InternalVariables::YC)]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[static_cast<size_t>(Ptist3InternalVariables::X2)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ptist3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ptist3: DeltaTf, DeltaTp, DeltaTc, Tp, Tf, T2, T4, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ptist3<scalar_type, index_type>::setDerivedParameters()
      {
        if (DeltaTf_ < TIME_CONSTANT_MINIMUM || DeltaTp_ < TIME_CONSTANT_MINIMUM || DeltaTc_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        DeltaTf_ = std::max(DeltaTf_, TIME_CONSTANT_MINIMUM);
        DeltaTp_ = std::max(DeltaTp_, TIME_CONSTANT_MINIMUM);
        DeltaTc_ = std::max(DeltaTc_, TIME_CONSTANT_MINIMUM);
        Tp_      = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tf_      = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        T2_      = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_      = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T6_      = std::max(T6_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        an_on_  = static_cast<RealT>(ISW_ == 1);
        pm_on_  = static_cast<RealT>(Pmin_ > ZERO<RealT>);
        f12_on_ = static_cast<RealT>(B2_ > ZERO<RealT>);
        f10_on_ = static_cast<RealT>(B2_ == ZERO<RealT> && B1_ == ZERO<RealT>);
        if (B2_ > ZERO<RealT>)
        {
          R12_ = ONE<RealT> / B2_;
        }
        if (B2_ == ZERO<RealT> && B1_ > ZERO<RealT>)
        {
          R11_ = ONE<RealT> / B1_;
        }
        f22_on_ = static_cast<RealT>(B5_ > ZERO<RealT>);
        f20_on_ = static_cast<RealT>(B5_ == ZERO<RealT> && B4_ == ZERO<RealT>);
        if (B5_ > ZERO<RealT>)
        {
          R22_ = ONE<RealT> / B5_;
        }
        if (B5_ == ZERO<RealT> && B4_ > ZERO<RealT>)
        {
          R21_ = ONE<RealT> / B4_;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ptist3<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ptist3<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
