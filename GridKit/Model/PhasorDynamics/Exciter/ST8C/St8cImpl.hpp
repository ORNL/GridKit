/**
 * @file St8cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST8C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ST8C/St8c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST8C/St8cData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a ST8C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St8c<scalar_type, index_type>::St8c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St8cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St8c<scalar_type, index_type>::~St8c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St8c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St8c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St8cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St8cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St8cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST8C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St8c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St8c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ > ZERO<RealT>, "Kpa must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(VPImin_ < VPImax_, "VPImin must be less than VPImax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Kp_ > ZERO<RealT> || (sw_on_ == ONE<RealT> && KI1_ > ZERO<RealT>), "Kp must be positive, or KI1 when SW1 is 1");
        checks.check(VB1max_ > ZERO<RealT>, "VB1max must be positive");
        checks.check(sw_on_ == ZERO<RealT> || (ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<St8cSignalInputs::ir>().connected() && ports_.in.template get<St8cSignalInputs::ii>().connected()), "ir and ii signals are required when KI1 or Kp and Xl are nonzero");
        checks.check(KI2_ == ZERO<RealT> || VB2max_ > ZERO<RealT>, "VB2max must be positive when KI2 is nonzero");
        checks.check(KI2_ == ZERO<RealT> || (ports_.in.template get<St8cSignalInputs::ir>().connected() && ports_.in.template get<St8cSignalInputs::ii>().connected()), "ir and ii signals are required when KI2 is nonzero");
        checks.check((Kf_ == ZERO<RealT> && KC1_ == ZERO<RealT> && KC2_ == ZERO<RealT>) || ports_.in.template get<St8cSignalInputs::ifd>().connected(), "ifd signal is required when Kf, KC1, or KC2 is nonzero");
        checks.check(ports_.out.template get<St8cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St8cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St8cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<St8cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<St8cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<St8cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St8cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St8cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St8cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St8cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St8cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St8cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int St8c<scalar_type, index_type>::initialize()
      {
        const auto VR   = static_cast<size_t>(St8cInternalVariables::VR);
        const auto VC   = static_cast<size_t>(St8cInternalVariables::VC);
        const auto XA   = static_cast<size_t>(St8cInternalVariables::XA);
        const auto XR   = static_cast<size_t>(St8cInternalVariables::XR);
        const auto IFDF = static_cast<size_t>(St8cInternalVariables::IFDF);
        const auto IREF = static_cast<size_t>(St8cInternalVariables::IREF);
        const auto VX   = static_cast<size_t>(St8cInternalVariables::VX);
        const auto VA   = static_cast<size_t>(St8cInternalVariables::VA);
        const auto VB1  = static_cast<size_t>(St8cInternalVariables::VB1);
        const auto VB2  = static_cast<size_t>(St8cInternalVariables::VB2);
        const auto EFD  = static_cast<size_t>(St8cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "St8c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<St8cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St8cSignalInputs::vscloel>())
        {
          vscloel_set_ = static_cast<RealT>(port.readSignal());
          vscloel_on_  = ONE<RealT>;
        }

        const RealT ir      = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii      = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT ifd     = static_cast<RealT>(ifd_set_);
        const RealT vs      = static_cast<RealT>(vs_set_);
        const RealT vuel    = static_cast<RealT>(vuel_set_);
        const RealT voel    = static_cast<RealT>(voel_set_);
        const RealT vscl    = static_cast<RealT>(vscl_set_);
        const RealT vscluel = static_cast<RealT>(vscluel_set_);
        const RealT vscloel = static_cast<RealT>(vscloel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel) && std::isfinite(vscl) && std::isfinite(vscluel) && std::isfinite(vscloel);
        if (!ret)
        {
          Log::error() << "St8c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "St8c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const RealT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const RealT ve  = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);
        const RealT vb1 = Math::min(ve * static_cast<RealT>(rectifier(static_cast<ScalarT>(KC1_ * ifd / ve))), VB1max_);

        ret = vb1 > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "St8c: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vi  = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const RealT vb2 = b2_on_ * Math::min(vi * static_cast<RealT>(rectifier(static_cast<ScalarT>(KC2_ * ifd / vi))), VB2max_);
        const RealT vr  = (efd - vb2) / vb1;

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "St8c: initial rectifier control signal is outside the limits\n";
          return 1;
        }

        const RealT va = vr / Ka_;

        ret = va > VaMin_ && va < VaMax_;
        if (!ret)
        {
          Log::error() << "St8c: initial field-current regulator output is outside the limits\n";
          return 1;
        }

        const RealT ua       = inverseClamp(va, VaMin_, VaMax_);
        RealT       rest_vlv = ZERO<RealT>;
        if (Kia_ == ZERO<RealT>)
        {
          rest_vlv = ua / Kpa_;
        }
        const RealT vlv     = rest_vlv;
        const RealT xa      = ua - Kpa_ * vlv;
        const RealT ifdf    = Kf_ * ifd;
        const RealT sclo_on = scl2_ * vscloel_on_;
        const RealT oel_on  = oel2_ * voel_on_;

        ret = sclo_on == ZERO<RealT> || vlv < vscloel;
        if (!ret)
        {
          Log::error() << "St8c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl = inverseMin(Kpa_ * vlv, Kpa_ * vscloel, sclo_on) / Kpa_;

        ret = oel_on == ZERO<RealT> || vl < voel;
        if (!ret)
        {
          Log::error() << "St8c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv     = inverseMin(Kpa_ * vl, Kpa_ * voel, oel_on) / Kpa_;
        const RealT sclu_on = scl2_ * vscluel_on_;
        const RealT uel_on  = uel2_ * vuel_on_;

        ret = sclu_on == ZERO<RealT> || vhv > vscluel;
        if (!ret)
        {
          Log::error() << "St8c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh = inverseMax(Kpa_ * vhv, Kpa_ * vscluel, sclu_on) / Kpa_;

        ret = uel_on == ZERO<RealT> || vh > vuel;
        if (!ret)
        {
          Log::error() << "St8c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT ef   = inverseMax(Kpa_ * vh, Kpa_ * vuel, uel_on) / Kpa_;
        const RealT vx   = ifdf + vhv;
        const RealT iref = ef + ifdf;

        ret = iref > VPImin_ && iref < VPImax_;
        if (!ret)
        {
          Log::error() << "St8c: initial field-current reference is outside the limits\n";
          return 1;
        }

        const RealT ur      = inverseClamp(iref, VPImin_, VPImax_);
        RealT       rest_ev = ZERO<RealT>;
        if (Kir_ == ZERO<RealT>)
        {
          rest_ev = ur / Kpr_;
        }
        const RealT ev = rest_ev;
        const RealT xr = ur - Kpr_ * ev;
        const RealT vc = ec;

        y[VR]   = vr;
        y[VC]   = vc;
        y[XA]   = xa;
        y[XR]   = xr;
        y[IFDF] = ifdf;
        y[IREF] = iref;
        y[VX]   = vx;
        y[VA]   = va;
        y[VB1]  = vb1;
        y[VB2]  = vb2;

        vref_set_ = ev + vc - vs - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<St8cSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }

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
      int St8c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VR   = static_cast<size_t>(St8cInternalVariables::VR);
        const auto VC   = static_cast<size_t>(St8cInternalVariables::VC);
        const auto XA   = static_cast<size_t>(St8cInternalVariables::XA);
        const auto XR   = static_cast<size_t>(St8cInternalVariables::XR);
        const auto IFDF = static_cast<size_t>(St8cInternalVariables::IFDF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VR]   = true;
        tag_[VC]   = true;
        tag_[XA]   = true;
        tag_[XR]   = true;
        tag_[IFDF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St8c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St8c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(St8cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St8cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St8cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St8cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St8cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St8cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St8cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St8cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St8cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St8cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<St8cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St8c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(St8cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St8cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St8cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St8cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St8cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St8cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St8cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St8cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St8cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St8cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IR]      = ir_set_;
        ws[II]      = ii_set_;
        ws[IFD]     = ifd_set_;
        ws[VREF]    = vref_set_;
        ws[VS]      = vs_set_;
        ws[VUEL]    = vuel_set_;
        ws[VOEL]    = voel_set_;
        ws[VSCL]    = vscl_set_;
        ws[VSCLUEL] = vscluel_set_;
        ws[VSCLOEL] = vscloel_set_;

        if (auto port = ports_.in.template get<St8cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St8cSignalInputs::vscloel>())
        {
          ws[VSCLOEL] = port.readSignal();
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
      const Model::VariableMonitorBase* St8c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St8c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VR   = static_cast<size_t>(St8cInternalVariables::VR);
        const auto VC   = static_cast<size_t>(St8cInternalVariables::VC);
        const auto XA   = static_cast<size_t>(St8cInternalVariables::XA);
        const auto XR   = static_cast<size_t>(St8cInternalVariables::XR);
        const auto IFDF = static_cast<size_t>(St8cInternalVariables::IFDF);
        const auto IREF = static_cast<size_t>(St8cInternalVariables::IREF);
        const auto VX   = static_cast<size_t>(St8cInternalVariables::VX);
        const auto VA   = static_cast<size_t>(St8cInternalVariables::VA);
        const auto VB1  = static_cast<size_t>(St8cInternalVariables::VB1);
        const auto VB2  = static_cast<size_t>(St8cInternalVariables::VB2);
        const auto EFD  = static_cast<size_t>(St8cInternalVariables::EFD);

        const auto IR      = static_cast<size_t>(St8cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St8cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St8cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St8cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St8cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St8cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St8cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St8cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St8cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St8cExternalVariables::VSCLOEL);

        const ScalarT vr   = y[VR];
        const ScalarT vc   = y[VC];
        const ScalarT xa   = y[XA];
        const ScalarT xr   = y[XR];
        const ScalarT ifdf = y[IFDF];
        const ScalarT iref = y[IREF];
        const ScalarT vx   = y[VX];
        const ScalarT va   = y[VA];
        const ScalarT vb1  = y[VB1];
        const ScalarT vb2  = y[VB2];
        const ScalarT efd  = y[EFD];

        const ScalarT vr_dot   = yp[VR];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xa_dot   = yp[XA];
        const ScalarT xr_dot   = yp[XR];
        const ScalarT ifdf_dot = yp[IFDF];

        const ScalarT ir      = this->toComponentBase(ws[IR]);
        const ScalarT ii      = this->toComponentBase(ws[II]);
        const ScalarT ifd     = ws[IFD];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT ur  = Kpr_ * ev + xr;
        const ScalarT ef  = iref - ifdf;
        const ScalarT vh  = ef + uel2_ * vuel_on_ * (Math::max(Kpa_ * ef, Kpa_ * vuel) / Kpa_ - ef);
        const ScalarT vhv = vx - ifdf;
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(Kpa_ * vhv, Kpa_ * voel) / Kpa_ - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(Kpa_ * vl, Kpa_ * vscloel) / Kpa_ - vl);
        const ScalarT ua  = Kpa_ * vlv + xa;
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ve  = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);
        const ScalarT vi  = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);

        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * va - vr) / Ta_, Vrmin_, Vrmax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XA]   = -xa_dot + Math::antiwindup(ua, Kia_ * vlv, VaMin_, VaMax_);
        f[XR]   = -xr_dot + Math::antiwindup(ur, Kir_ * ev, VPImin_, VPImax_);
        f[IFDF] = -ifdf_dot + (Kf_ * ifd - ifdf) / Tf_;
        f[IREF] = -iref + Math::clamp(ur, VPImin_, VPImax_);
        f[VX]   = -vx + ifdf + vh + scl2_ * vscluel_on_ * (Math::max(Kpa_ * vh, Kpa_ * vscluel) / Kpa_ - vh);
        f[VA]   = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VB1]  = -vb1 + Math::min(ve * rectifier(KC1_ * ifd / ve), VB1max_);
        f[VB2]  = -vb2 + b2_on_ * Math::min(vi * rectifier(KC2_ * ifd / vi), VB2max_);
        f[EFD]  = -efd + vr * vb1 + vb2;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Rectifier loading factor
       *
       * Smooth form of the three-mode commutation characteristic. Its pieces meet at the mode boundaries.
       *
       * @param[in] in Normalized field current.
       * @return Rectifier loading factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type St8c<scalar_type, index_type>::rectifier(ScalarT in)
      {
        const RealT   sqrt3 = std::numbers::sqrt3_v<RealT>;
        const RealT   in1   = static_cast<RealT>(0.25) * sqrt3;
        const RealT   in2   = static_cast<RealT>(0.75);
        const ScalarT mode1 = Math::clamp(in, ZERO<RealT>, in1);
        const ScalarT mode2 = Math::clamp(in, in1, in2);
        const ScalarT mode3 = Math::clamp(in, in2, ONE<RealT>);
        return ONE<RealT> - mode1 / sqrt3 + std::sqrt(in2 - mode2 * mode2) - in2 - sqrt3 * (mode3 - in2);
      }

      /**
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename St8c<scalar_type, index_type>::RealT St8c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename St8c<scalar_type, index_type>::RealT St8c<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth high-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, above @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename St8c<scalar_type, index_type>::RealT St8c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other + inverseRamp(value - other);
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename St8c<scalar_type, index_type>::RealT St8c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void St8c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "St8c");

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        OEL_       = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_       = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_       = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_       = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_       = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_       = reader.readNonNegative(Params::Kir).value_or(Kir_);
        VPImax_    = reader.readReal(Params::VPImax).value_or(VPImax_);
        VPImin_    = reader.readReal(Params::VPImin).value_or(VPImin_);
        Kpa_       = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_       = reader.readReal(Params::Kia).value_or(Kia_);
        VaMax_     = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_     = reader.readReal(Params::VaMin).value_or(VaMin_);
        Ka_        = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_        = reader.readNonNegative(Params::Kf).value_or(Kf_);
        Tf_        = reader.readNonNegative(Params::Tf).value_or(Tf_);
        KC1_       = reader.readNonNegative(Params::KC1).value_or(KC1_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        KI1_       = reader.readNonNegative(Params::KI1).value_or(KI1_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        VB1max_    = reader.readReal(Params::VB1max).value_or(VB1max_);
        KC2_       = reader.readNonNegative(Params::KC2).value_or(KC2_);
        KI2_       = reader.readNonNegative(Params::KI2).value_or(KI2_);
        VB2max_    = reader.readReal(Params::VB2max).value_or(VB2max_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St8c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St8cInternalVariables::EFD)]; });
        monitor_->set(Variable::ifdref, [this]
                      { return y_.getData()[static_cast<size_t>(St8cInternalVariables::IREF)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(St8cInternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(St8cInternalVariables::VR)]; });
        monitor_->set(Variable::vb1, [this]
                      { return y_.getData()[static_cast<size_t>(St8cInternalVariables::VB1)]; });
        monitor_->set(Variable::vb2, [this]
                      { return y_.getData()[static_cast<size_t>(St8cInternalVariables::VB2)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St8c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St8c: Tr, Ta, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St8c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (SCL_ < static_cast<IdxT>(2))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (KI2_ > ZERO<RealT>)
        {
          b2_on_ = ONE<RealT>;
        }
        vi_min_           = static_cast<RealT>(1.0e-3);
        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = KI1_ + kp_re_ * Xl_;
        ki_im_            = kp_im_ * Xl_;
        if (SW1_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St8c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St8c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
