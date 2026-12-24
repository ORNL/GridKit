/**
 * @file Uel2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the UEL2C limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2C/Uel2c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2C/Uel2cData.hpp>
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
       * @brief Construct a UEL2C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Uel2c<scalar_type, index_type>::Uel2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Uel2cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Uel2c<scalar_type, index_type>::~Uel2c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::allocate()
      {
        const auto VUEL = static_cast<size_t>(Uel2cInternalVariables::VUEL);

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

        const auto signal_size = Utilities::enum_size<Uel2cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Uel2cSignalOutputs::vuel>())
        {
          port.link(&y[VUEL], &(this->getVariableIndex(static_cast<IdxT>(VUEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the UEL2C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Uel2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Uel2c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(K1_ >= static_cast<IdxT>(0) && K1_ <= static_cast<IdxT>(2), "K1 must be 0, 1, or 2");
        checks.check(K2_ >= static_cast<IdxT>(0) && K2_ <= static_cast<IdxT>(2), "K2 must be 0, 1, or 2");
        checks.check(SW1_ == static_cast<IdxT>(1) || SW1_ == static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Vbias_ > ZERO<RealT> && Vbias_ <= ONE<RealT>, "Vbias must be positive and at most 1");
        checks.check(Kfix_ > ZERO<RealT> && Xq_ > ZERO<RealT>, "Kfix and Xq must be positive");
        checks.check(Kul_ > ZERO<RealT> || Kui_ > ZERO<RealT>, "Kul and Kui must not both be zero");
        checks.check(Vuimin_ < Vuimax_, "Vuimin must be less than Vuimax");
        checks.check(VUELmin1_ < VUELmax1_, "VUELmin1 must be less than VUELmax1");
        checks.check(VUELmin2_ < VUELmax2_, "VUELmin2 must be less than VUELmax2");
        checks.check(P0_ >= ZERO<RealT>, "P0 must be nonnegative");
        checks.check(P0_ < P1_ && P1_ < P2_ && P2_ < P3_ && P3_ < P4_ && P4_ < P5_ && P5_ < P6_ && P6_ < P7_ && P7_ < P8_ && P8_ < P9_, "P0 to P9 must be strictly increasing up to the last used point");
        checks.check(Kuf_ == ZERO<RealT> || ports_.in.template get<Uel2cSignalInputs::vf>().connected(), "vf signal is required when Kuf is nonzero");
        checks.check(Kfb_ == ZERO<RealT> || ports_.in.template get<Uel2cSignalInputs::vfb>().connected(), "vfb signal is required when Kfb is nonzero");
        checks.check(ports_.out.template get<Uel2cSignalOutputs::vuel>().connected(), "vuel output signal must be assigned");
        checks.check(ports_.in.template get<Uel2cSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Uel2cSignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Uel2cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Uel2cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Uel2cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Uel2cSignalInputs::vf>("vf");
        check_attached_signal.template operator()<Uel2cSignalInputs::vfb>("vfb");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::initialize()
      {
        const auto VTF  = static_cast<size_t>(Uel2cInternalVariables::VTF);
        const auto PN   = static_cast<size_t>(Uel2cInternalVariables::PN);
        const auto QTF  = static_cast<size_t>(Uel2cInternalVariables::QTF);
        const auto QREF = static_cast<size_t>(Uel2cInternalVariables::QREF);
        const auto XADJ = static_cast<size_t>(Uel2cInternalVariables::XADJ);
        const auto XFB  = static_cast<size_t>(Uel2cInternalVariables::XFB);
        const auto XUI  = static_cast<size_t>(Uel2cInternalVariables::XUI);
        const auto X1   = static_cast<size_t>(Uel2cInternalVariables::X1);
        const auto X2   = static_cast<size_t>(Uel2cInternalVariables::X2);
        const auto PABS = static_cast<size_t>(Uel2cInternalVariables::PABS);
        const auto QN   = static_cast<size_t>(Uel2cInternalVariables::QN);
        const auto EU   = static_cast<size_t>(Uel2cInternalVariables::EU);
        const auto VUI  = static_cast<size_t>(Uel2cInternalVariables::VUI);
        const auto VL1  = static_cast<size_t>(Uel2cInternalVariables::VL1);
        const auto VUEL = static_cast<size_t>(Uel2cInternalVariables::VUEL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Uel2c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Uel2cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Uel2cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Uel2cSignalInputs::vf>())
        {
          vf_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Uel2cSignalInputs::vfb>())
        {
          vfb_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir  = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii  = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT vf  = static_cast<RealT>(vf_set_);
        const RealT vfb = static_cast<RealT>(vfb_set_);

        ret = std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vf) && std::isfinite(vfb);
        if (!ret)
        {
          Log::error() << "Uel2c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Uel2c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vtf   = ec;
        const RealT qtf   = vti * ir - vtr * ii;
        const RealT pt    = vtr * ir + vti * ii;
        const RealT ub    = Math::max(vtf, ONE<RealT>) + Math::min(vtf / Vbias_, ONE<RealT>) - ONE<RealT>;
        const RealT u     = Math::max(ub, umin_);
        const RealT du1   = u - ONE<RealT>;
        const RealT du2   = u * u - ONE<RealT>;
        const RealT pn    = pt / (ONE<RealT> + k11_ * du1 + k12_ * du2);
        const RealT xfb   = vfb;
        const RealT pabs  = Math::ramp(pn) + Math::ramp(-pn);
        const RealT qn    = static_cast<RealT>(limitCurve(static_cast<ScalarT>(pabs)));
        const RealT qref  = (ONE<RealT> + k21_ * du1 + k22_ * du2) * qn;
        const RealT kmin  = static_cast<RealT>(0.1);
        const RealT qx    = ec * ec / Xq_ + qtf;
        const RealT kadj  = qx / std::sqrt(qx * qx + pt * pt + umin_ * umin_);
        const RealT xadj  = restingState(kadj, Tadj_, kmin, ONE<RealT>);
        const RealT kgain = Kfix_ + adj_on_ * (static_cast<RealT>(sharpClamp(static_cast<ScalarT>(xadj), kmin, ONE<RealT>)) - Kfix_);
        const RealT eu    = kgain * (qref - qtf - Kuf_ * vf);

        ret = Kui_ == ZERO<RealT> || eu < ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Uel2c: operating point is outside the permitted region of the limiter\n";
          return 1;
        }

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const RealT closed   = static_cast<RealT>(0.01);
        RealT       integral = ZERO<RealT>;
        if (Kui_ > ZERO<RealT>)
        {
          integral = Vuimin_ - closed - Kul_ * eu;
        }
        const RealT xui  = integral;
        const RealT vui  = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(Kul_ * eu + xui), Vuimin_, Vuimax_));
        const RealT x1   = restingState(vui + Kfb_ * xfb, Tu2_, VUELmin2_, VUELmax2_);
        const RealT ul1  = Math::leadlag(vui + Kfb_ * xfb, x1, Tu1_, Tu2_);
        const RealT vl1  = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(ul1), VUELmin2_, VUELmax2_));
        const RealT x2   = restingState(vl1, Tu4_, VUELmin1_, VUELmax1_);
        const RealT vuel = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(Math::leadlag(vl1, x2, Tu3_, Tu4_)), VUELmin1_, VUELmax1_));

        y[VTF]  = vtf;
        y[PN]   = pn;
        y[QTF]  = qtf;
        y[QREF] = qref;
        y[XADJ] = xadj;
        y[XFB]  = xfb;
        y[XUI]  = xui;
        y[X1]   = x1;
        y[X2]   = x2;
        y[PABS] = pabs;
        y[QN]   = qn;
        y[EU]   = eu;
        y[VUI]  = vui;
        y[VL1]  = vl1;
        y[VUEL] = vuel;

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
      int Uel2c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VTF  = static_cast<size_t>(Uel2cInternalVariables::VTF);
        const auto PN   = static_cast<size_t>(Uel2cInternalVariables::PN);
        const auto QTF  = static_cast<size_t>(Uel2cInternalVariables::QTF);
        const auto QREF = static_cast<size_t>(Uel2cInternalVariables::QREF);
        const auto XADJ = static_cast<size_t>(Uel2cInternalVariables::XADJ);
        const auto XFB  = static_cast<size_t>(Uel2cInternalVariables::XFB);
        const auto XUI  = static_cast<size_t>(Uel2cInternalVariables::XUI);
        const auto X1   = static_cast<size_t>(Uel2cInternalVariables::X1);
        const auto X2   = static_cast<size_t>(Uel2cInternalVariables::X2);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VTF]  = true;
        tag_[PN]   = true;
        tag_[QTF]  = true;
        tag_[QREF] = true;
        tag_[XADJ] = true;
        tag_[XFB]  = true;
        tag_[XUI]  = true;
        tag_[X1]   = true;
        tag_[X2]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR  = static_cast<size_t>(Uel2cExternalVariables::IR);
        const auto II  = static_cast<size_t>(Uel2cExternalVariables::II);
        const auto VF  = static_cast<size_t>(Uel2cExternalVariables::VF);
        const auto VFB = static_cast<size_t>(Uel2cExternalVariables::VFB);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Uel2cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Uel2cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Uel2cSignalInputs::vf>())
        {
          ws_indices_[VF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Uel2cSignalInputs::vfb>())
        {
          ws_indices_[VFB] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR  = static_cast<size_t>(Uel2cExternalVariables::IR);
        const auto II  = static_cast<size_t>(Uel2cExternalVariables::II);
        const auto VF  = static_cast<size_t>(Uel2cExternalVariables::VF);
        const auto VFB = static_cast<size_t>(Uel2cExternalVariables::VFB);

        auto* ws = ws_.getData();

        ws[IR]  = ir_set_;
        ws[II]  = ii_set_;
        ws[VF]  = vf_set_;
        ws[VFB] = vfb_set_;

        if (auto port = ports_.in.template get<Uel2cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Uel2cSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Uel2cSignalInputs::vf>())
        {
          ws[VF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Uel2cSignalInputs::vfb>())
        {
          ws[VFB] = port.readSignal();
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
      const Model::VariableMonitorBase* Uel2c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Uel2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VTF  = static_cast<size_t>(Uel2cInternalVariables::VTF);
        const auto PN   = static_cast<size_t>(Uel2cInternalVariables::PN);
        const auto QTF  = static_cast<size_t>(Uel2cInternalVariables::QTF);
        const auto QREF = static_cast<size_t>(Uel2cInternalVariables::QREF);
        const auto XADJ = static_cast<size_t>(Uel2cInternalVariables::XADJ);
        const auto XFB  = static_cast<size_t>(Uel2cInternalVariables::XFB);
        const auto XUI  = static_cast<size_t>(Uel2cInternalVariables::XUI);
        const auto X1   = static_cast<size_t>(Uel2cInternalVariables::X1);
        const auto X2   = static_cast<size_t>(Uel2cInternalVariables::X2);
        const auto PABS = static_cast<size_t>(Uel2cInternalVariables::PABS);
        const auto QN   = static_cast<size_t>(Uel2cInternalVariables::QN);
        const auto EU   = static_cast<size_t>(Uel2cInternalVariables::EU);
        const auto VUI  = static_cast<size_t>(Uel2cInternalVariables::VUI);
        const auto VL1  = static_cast<size_t>(Uel2cInternalVariables::VL1);
        const auto VUEL = static_cast<size_t>(Uel2cInternalVariables::VUEL);

        const auto IR  = static_cast<size_t>(Uel2cExternalVariables::IR);
        const auto II  = static_cast<size_t>(Uel2cExternalVariables::II);
        const auto VF  = static_cast<size_t>(Uel2cExternalVariables::VF);
        const auto VFB = static_cast<size_t>(Uel2cExternalVariables::VFB);

        const ScalarT vtf  = y[VTF];
        const ScalarT pn   = y[PN];
        const ScalarT qtf  = y[QTF];
        const ScalarT qref = y[QREF];
        const ScalarT xadj = y[XADJ];
        const ScalarT xfb  = y[XFB];
        const ScalarT xui  = y[XUI];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT pabs = y[PABS];
        const ScalarT qn   = y[QN];
        const ScalarT eu   = y[EU];
        const ScalarT vui  = y[VUI];
        const ScalarT vl1  = y[VL1];
        const ScalarT vuel = y[VUEL];

        const ScalarT vtf_dot  = yp[VTF];
        const ScalarT pn_dot   = yp[PN];
        const ScalarT qtf_dot  = yp[QTF];
        const ScalarT qref_dot = yp[QREF];
        const ScalarT xadj_dot = yp[XADJ];
        const ScalarT xfb_dot  = yp[XFB];
        const ScalarT xui_dot  = yp[XUI];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];

        const ScalarT ir  = this->toComponentBase(ws[IR]);
        const ScalarT ii  = this->toComponentBase(ws[II]);
        const ScalarT vf  = ws[VF];
        const ScalarT vfb = ws[VFB];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT pt    = vtr * ir + vti * ii;
        const ScalarT qt    = vti * ir - vtr * ii;
        const ScalarT ub    = Math::max(vtf, ONE<RealT>) + Math::min(vtf / Vbias_, ONE<RealT>) - ONE<RealT>;
        const ScalarT u     = Math::max(ub, umin_);
        const ScalarT du1   = u - ONE<RealT>;
        const ScalarT du2   = u * u - ONE<RealT>;
        const ScalarT d1    = ONE<RealT> + k11_ * du1 + k12_ * du2;
        const ScalarT f2    = ONE<RealT> + k21_ * du1 + k22_ * du2;
        const ScalarT qx    = ec * ec / Xq_ + qt;
        const ScalarT kadj  = qx / std::sqrt(qx * qx + pt * pt + umin_ * umin_);
        const ScalarT kgain = Kfix_ + adj_on_ * (sharpClamp(xadj, static_cast<RealT>(0.1), ONE<RealT>) - Kfix_);
        const ScalarT upi   = Kul_ * eu + xui;
        const ScalarT vsum  = vui + Kfb_ * xfb;
        const ScalarT ul1   = Math::leadlag(vsum, x1, Tu1_, Tu2_);
        const ScalarT ul2   = Math::leadlag(vl1, x2, Tu3_, Tu4_);

        f[VTF]  = -vtf_dot + (ec - vtf) / Tuv_;
        f[PN]   = -pn_dot + (pt / d1 - pn) / Tup_;
        f[QTF]  = -qtf_dot + (qt - qtf) / Tuq_;
        f[QREF] = -qref_dot + (f2 * qn - qref) / TQref_;
        f[XADJ] = -xadj_dot + sharpAntiwindup(xadj, (kadj - xadj) / Tadj_, static_cast<RealT>(0.1), ONE<RealT>);
        f[XFB]  = -xfb_dot + (vfb - xfb) / TuL_;
        f[XUI]  = -xui_dot + Kui_ * sharpAntiwindup(upi, eu, Vuimin_, Vuimax_);
        f[X1]   = -x1_dot + sharpAntiwindup(ul1, (vsum - x1) / Tu2_, VUELmin2_, VUELmax2_);
        f[X2]   = -x2_dot + sharpAntiwindup(ul2, (vl1 - x2) / Tu4_, VUELmin1_, VUELmax1_);
        f[PABS] = -pabs + Math::ramp(pn) + Math::ramp(-pn);
        f[QN]   = -qn + limitCurve(pabs);
        f[EU]   = -eu + kgain * (qref - qtf - Kuf_ * vf);
        f[VUI]  = -vui + sharpClamp(upi, Vuimin_, Vuimax_);
        f[VL1]  = -vl1 + sharpClamp(ul1, VUELmin2_, VUELmax2_);
        f[VUEL] = -vuel + sharpClamp(ul2, VUELmin1_, VUELmax1_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Reactive-power limit of the characteristic
       *
       * @param[in] power Magnitude of the normalized active power.
       * @return Normalized reactive-power limit.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Uel2c<scalar_type, index_type>::limitCurve(ScalarT power) const
      {
        return Q0_
               + Math::linseg(power, P0_, P1_, Q1_ - Q0_)
               + Math::linseg(power, P1_, P2_, Q2_ - Q1_)
               + Math::linseg(power, P2_, P3_, Q3_ - Q2_)
               + Math::linseg(power, P3_, P4_, Q4_ - Q3_)
               + Math::linseg(power, P4_, P5_, Q5_ - Q4_)
               + Math::linseg(power, P5_, P6_, Q6_ - Q5_)
               + Math::linseg(power, P6_, P7_, Q7_ - Q6_)
               + Math::linseg(power, P7_, P8_, Q8_ - Q7_)
               + Math::linseg(power, P8_, P9_, Q9_ - Q8_);
      }

      /**
       * @brief Smooth anti-windup derivative with a narrow transition
       *
       * Same rule as Math::antiwindup() on arguments scaled by 15.
       *
       * @param[in] x Limited state or output.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Uel2c<scalar_type, index_type>::sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        const ScalarT fs    = sharp * f;
        return Math::antiwindup(xs, fs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Smooth clamp with a narrow transition
       *
       * Same rule as Math::clamp() on arguments scaled by 15.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Uel2c<scalar_type, index_type>::sharpClamp(ScalarT x, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        return Math::clamp(xs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Resting state of a limited lag
       *
       * Used only by initialize(). A state whose input exceeds a limit rests just beyond that limit.
       *
       * @param[in] input Input of the lag.
       * @param[in] lag Time constant of the lag.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return State with a zero derivative.
       */
      template <typename scalar_type, typename index_type>
      typename Uel2c<scalar_type, index_type>::RealT Uel2c<scalar_type, index_type>::restingState(RealT input, RealT lag, RealT lower, RealT upper)
      {
        const RealT closed = static_cast<RealT>(0.01);
        const RealT band   = closed * (ONE<RealT> + lag);
        if (input < lower - band)
        {
          return lower - closed;
        }
        if (input > upper + band)
        {
          return upper + closed;
        }
        return input;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Uel2c");

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tup_      = reader.readNonNegative(Params::Tup).value_or(Tup_);
        Tuq_      = reader.readNonNegative(Params::Tuq).value_or(Tuq_);
        Tuv_      = reader.readNonNegative(Params::Tuv).value_or(Tuv_);
        Vbias_    = reader.readReal(Params::Vbias).value_or(Vbias_);
        K1_       = reader.readInteger(Params::K1).value_or(K1_);
        K2_       = reader.readInteger(Params::K2).value_or(K2_);
        Kuf_      = reader.readReal(Params::Kuf).value_or(Kuf_);
        TQref_    = reader.readNonNegative(Params::TQref).value_or(TQref_);
        Kfix_     = reader.readReal(Params::Kfix).value_or(Kfix_);
        Tadj_     = reader.readNonNegative(Params::Tadj).value_or(Tadj_);
        SW1_      = reader.readInteger(Params::SW1).value_or(SW1_);
        Kui_      = reader.readNonNegative(Params::Kui).value_or(Kui_);
        Kul_      = reader.readNonNegative(Params::Kul).value_or(Kul_);
        Vuimax_   = reader.readReal(Params::Vuimax).value_or(Vuimax_);
        Vuimin_   = reader.readReal(Params::Vuimin).value_or(Vuimin_);
        Tu1_      = reader.readNonNegative(Params::Tu1).value_or(Tu1_);
        Tu2_      = reader.readNonNegative(Params::Tu2).value_or(Tu2_);
        Tu3_      = reader.readNonNegative(Params::Tu3).value_or(Tu3_);
        Tu4_      = reader.readNonNegative(Params::Tu4).value_or(Tu4_);
        VUELmax1_ = reader.readReal(Params::VUELmax1).value_or(VUELmax1_);
        VUELmin1_ = reader.readReal(Params::VUELmin1).value_or(VUELmin1_);
        VUELmax2_ = reader.readReal(Params::VUELmax2).value_or(VUELmax2_);
        VUELmin2_ = reader.readReal(Params::VUELmin2).value_or(VUELmin2_);
        Kfb_      = reader.readReal(Params::Kfb).value_or(Kfb_);
        TuL_      = reader.readNonNegative(Params::TuL).value_or(TuL_);
        Xq_       = reader.readReal(Params::Xq).value_or(Xq_);
        P0_       = reader.readReal(Params::P0).value_or(P0_);
        Q0_       = reader.readReal(Params::Q0).value_or(Q0_);
        P1_       = reader.readReal(Params::P1).value_or(P1_);
        Q1_       = reader.readReal(Params::Q1).value_or(Q1_);
        P2_       = reader.readReal(Params::P2).value_or(P2_);
        Q2_       = reader.readReal(Params::Q2).value_or(Q2_);
        P3_       = reader.readReal(Params::P3).value_or(P3_);
        Q3_       = reader.readReal(Params::Q3).value_or(Q3_);
        P4_       = reader.readReal(Params::P4).value_or(P4_);
        Q4_       = reader.readReal(Params::Q4).value_or(Q4_);
        P5_       = reader.readReal(Params::P5).value_or(P5_);
        Q5_       = reader.readReal(Params::Q5).value_or(Q5_);
        P6_       = reader.readReal(Params::P6).value_or(P6_);
        Q6_       = reader.readReal(Params::Q6).value_or(Q6_);
        P7_       = reader.readReal(Params::P7).value_or(P7_);
        Q7_       = reader.readReal(Params::Q7).value_or(Q7_);
        P8_       = reader.readReal(Params::P8).value_or(P8_);
        Q8_       = reader.readReal(Params::Q8).value_or(Q8_);
        P9_       = reader.readReal(Params::P9).value_or(P9_);
        Q9_       = reader.readReal(Params::Q9).value_or(Q9_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vuel, [this]
                      { return y_.getData()[static_cast<size_t>(Uel2cInternalVariables::VUEL)]; });
        monitor_->set(Variable::eu, [this]
                      { return y_.getData()[static_cast<size_t>(Uel2cInternalVariables::EU)]; });
        monitor_->set(Variable::vui, [this]
                      { return y_.getData()[static_cast<size_t>(Uel2cInternalVariables::VUI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Uel2c: Tup, Tuq, Tuv, TQref, Tadj, Tu2, Tu4, and TuL below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tup_ < TIME_CONSTANT_MINIMUM || Tuq_ < TIME_CONSTANT_MINIMUM || Tuv_ < TIME_CONSTANT_MINIMUM || TQref_ < TIME_CONSTANT_MINIMUM || Tadj_ < TIME_CONSTANT_MINIMUM || Tu2_ < TIME_CONSTANT_MINIMUM || Tu4_ < TIME_CONSTANT_MINIMUM || TuL_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tup_   = std::max(Tup_, TIME_CONSTANT_MINIMUM);
        Tuq_   = std::max(Tuq_, TIME_CONSTANT_MINIMUM);
        Tuv_   = std::max(Tuv_, TIME_CONSTANT_MINIMUM);
        TQref_ = std::max(TQref_, TIME_CONSTANT_MINIMUM);
        Tadj_  = std::max(Tadj_, TIME_CONSTANT_MINIMUM);
        Tu2_   = std::max(Tu2_, TIME_CONSTANT_MINIMUM);
        Tu4_   = std::max(Tu4_, TIME_CONSTANT_MINIMUM);
        TuL_   = std::max(TuL_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        umin_ = static_cast<RealT>(0.01);

        // Trailing all-zero points extend the characteristic at its last value
        RealT* const p[]  = {&P0_, &P1_, &P2_, &P3_, &P4_, &P5_, &P6_, &P7_, &P8_, &P9_};
        RealT* const q[]  = {&Q0_, &Q1_, &Q2_, &Q3_, &Q4_, &Q5_, &Q6_, &Q7_, &Q8_, &Q9_};
        size_t       last = 9;
        while (last > 0 && *p[last] == ZERO<RealT> && *q[last] == ZERO<RealT>)
        {
          --last;
        }
        for (size_t k = last + 1; k <= 9; ++k)
        {
          *p[k] = *p[k - 1] + ONE<RealT>;
          *q[k] = *q[k - 1];
        }
        if (K1_ == static_cast<IdxT>(1))
        {
          k11_ = ONE<RealT>;
        }
        if (K1_ == static_cast<IdxT>(2))
        {
          k12_ = ONE<RealT>;
        }
        if (K2_ == static_cast<IdxT>(1))
        {
          k21_ = ONE<RealT>;
        }
        if (K2_ == static_cast<IdxT>(2))
        {
          k22_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(2))
        {
          adj_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Uel2c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Uel2c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
