/**
 * @file Dc4cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DC4C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/DC4C/Dc4c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC4C/Dc4cData.hpp>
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
       * @brief Construct a DC4C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Dc4c<scalar_type, index_type>::Dc4c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Dc4cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Dc4c<scalar_type, index_type>::~Dc4c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Dc4cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Dc4cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Dc4cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the DC4C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Dc4c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Dc4c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Kp_ > ZERO<RealT> || (sw_on_ == ONE<RealT> && Ki_ > ZERO<RealT>), "Kp must be positive, or Ki when SW1 is 1");
        checks.check(Vbmax_ > ZERO<RealT>, "Vbmax must be positive");
        checks.check(sw_on_ == ZERO<RealT> || (ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<Dc4cSignalInputs::ir>().connected() && ports_.in.template get<Dc4cSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and XL are nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Dc4cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Dc4cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Dc4cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Dc4cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Dc4cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Dc4cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Dc4cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Dc4cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Dc4cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Dc4cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Dc4cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Dc4cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Dc4cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::initialize()
      {
        const auto EX   = static_cast<size_t>(Dc4cInternalVariables::EX);
        const auto VC   = static_cast<size_t>(Dc4cInternalVariables::VC);
        const auto XI   = static_cast<size_t>(Dc4cInternalVariables::XI);
        const auto XD   = static_cast<size_t>(Dc4cInternalVariables::XD);
        const auto VR   = static_cast<size_t>(Dc4cInternalVariables::VR);
        const auto XF   = static_cast<size_t>(Dc4cInternalVariables::XF);
        const auto VPID = static_cast<size_t>(Dc4cInternalVariables::VPID);
        const auto VHV  = static_cast<size_t>(Dc4cInternalVariables::VHV);
        const auto VLV  = static_cast<size_t>(Dc4cInternalVariables::VLV);
        const auto VFE  = static_cast<size_t>(Dc4cInternalVariables::VFE);
        const auto VB   = static_cast<size_t>(Dc4cInternalVariables::VB);
        const auto EFD  = static_cast<size_t>(Dc4cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Dc4c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT efd{efd_};
        const ScalarT omega{speed_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};

        if (ports_.in.template get<Dc4cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc4cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc4cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc4cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT ex   = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT vfe  = Ke_ * ex + SB_ * Math::qramp(ex - SA_);
        const ScalarT vei  = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ver  = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT ve   = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);
        const ScalarT vb   = Math::min(ve * rectifier(KC1_ * vfe / ve), Vbmax_);
        const ScalarT ev   = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vr   = vfe / vb;
        const ScalarT vlv  = vr / Ka_;
        const ScalarT vl   = (Ka_ * vlv) / Ka_;
        const ScalarT vhv  = (Ka_ * vl) / Ka_;
        const ScalarT vh   = (Ka_ * vhv) / Ka_;
        const ScalarT vpid = (Ka_ * vh) / Ka_;

        y[EX]   = ex;
        y[VC]   = ec;
        y[XI]   = vpid - Kpr_ * ev;
        y[XD]   = ev;
        y[VR]   = vr;
        y[XF]   = ex;
        y[VPID] = vpid;
        y[VHV]  = vhv;
        y[VLV]  = vlv;
        y[VFE]  = vfe;
        y[VB]   = vb;
        y[EFD]  = efd_;

        ports_.in.template get<Dc4cSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Dc4cSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Dc4cSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Dc4cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Dc4cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Dc4cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Dc4cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Dc4cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<Dc4cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<Dc4cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int Dc4c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EX = static_cast<size_t>(Dc4cInternalVariables::EX);
        const auto VC = static_cast<size_t>(Dc4cInternalVariables::VC);
        const auto XI = static_cast<size_t>(Dc4cInternalVariables::XI);
        const auto XD = static_cast<size_t>(Dc4cInternalVariables::XD);
        const auto VR = static_cast<size_t>(Dc4cInternalVariables::VR);
        const auto XF = static_cast<size_t>(Dc4cInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EX] = true;
        tag_[VC] = true;
        tag_[XI] = true;
        tag_[XD] = true;
        tag_[VR] = true;
        tag_[XF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Dc4cExternalVariables::OMEGA);
        const auto IR      = static_cast<size_t>(Dc4cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Dc4cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Dc4cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Dc4cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Dc4cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Dc4cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Dc4cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Dc4cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Dc4cExternalVariables::VSCLOEL);

        ws_indices_[OMEGA]   = ports_.in.template get<Dc4cSignalInputs::speed>().signalVariableIndex();
        ws_indices_[IR]      = ports_.in.template get<Dc4cSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]      = ports_.in.template get<Dc4cSignalInputs::ii>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<Dc4cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<Dc4cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<Dc4cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<Dc4cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<Dc4cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<Dc4cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<Dc4cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Dc4cExternalVariables::OMEGA);
        const auto IR      = static_cast<size_t>(Dc4cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Dc4cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Dc4cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Dc4cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Dc4cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Dc4cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Dc4cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Dc4cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Dc4cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[OMEGA]   = ports_.in.template get<Dc4cSignalInputs::speed>().readSignal();
        ws[IR]      = ports_.in.template get<Dc4cSignalInputs::ir>().readSignal();
        ws[II]      = ports_.in.template get<Dc4cSignalInputs::ii>().readSignal();
        ws[VREF]    = ports_.in.template get<Dc4cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<Dc4cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<Dc4cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<Dc4cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<Dc4cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<Dc4cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<Dc4cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* Dc4c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Dc4c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EX   = static_cast<size_t>(Dc4cInternalVariables::EX);
        const auto VC   = static_cast<size_t>(Dc4cInternalVariables::VC);
        const auto XI   = static_cast<size_t>(Dc4cInternalVariables::XI);
        const auto XD   = static_cast<size_t>(Dc4cInternalVariables::XD);
        const auto VR   = static_cast<size_t>(Dc4cInternalVariables::VR);
        const auto XF   = static_cast<size_t>(Dc4cInternalVariables::XF);
        const auto VPID = static_cast<size_t>(Dc4cInternalVariables::VPID);
        const auto VHV  = static_cast<size_t>(Dc4cInternalVariables::VHV);
        const auto VLV  = static_cast<size_t>(Dc4cInternalVariables::VLV);
        const auto VFE  = static_cast<size_t>(Dc4cInternalVariables::VFE);
        const auto VB   = static_cast<size_t>(Dc4cInternalVariables::VB);
        const auto EFD  = static_cast<size_t>(Dc4cInternalVariables::EFD);

        const auto OMEGA   = static_cast<size_t>(Dc4cExternalVariables::OMEGA);
        const auto IR      = static_cast<size_t>(Dc4cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Dc4cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Dc4cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Dc4cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Dc4cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Dc4cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Dc4cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Dc4cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Dc4cExternalVariables::VSCLOEL);

        const ScalarT ex   = y[EX];
        const ScalarT vc   = y[VC];
        const ScalarT xi   = y[XI];
        const ScalarT xd   = y[XD];
        const ScalarT vr   = y[VR];
        const ScalarT xf   = y[XF];
        const ScalarT vpid = y[VPID];
        const ScalarT vhv  = y[VHV];
        const ScalarT vlv  = y[VLV];
        const ScalarT vfe  = y[VFE];
        const ScalarT vb   = y[VB];
        const ScalarT efd  = y[EFD];

        const ScalarT ex_dot = yp[EX];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xi_dot = yp[XI];
        const ScalarT xd_dot = yp[XD];
        const ScalarT vr_dot = yp[VR];
        const ScalarT xf_dot = yp[XF];

        const ScalarT omega   = ws[OMEGA];
        const ScalarT ir      = this->toComponentBase(ws[IR]);
        const ScalarT ii      = this->toComponentBase(ws[II]);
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

        const ScalarT vf   = Kf_ / Tf_ * (ex - xf);
        const ScalarT ev   = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        const ScalarT upid = Kpr_ * ev + xi + KDR_ / TDR_ * (ev - xd);
        const ScalarT vh   = vpid + uel2_ * vuel_on_ * (Math::max(Ka_ * vpid, Ka_ * vuel) / Ka_ - vpid);
        const ScalarT vl   = vhv + oel2_ * voel_on_ * (Math::min(Ka_ * vhv, Ka_ * voel) / Ka_ - vhv);
        const ScalarT ver  = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei  = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ve   = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);

        f[EX]   = -ex_dot + awmin(ex, (vr * vb - vfe) / Te_, Vemin_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XI]   = -xi_dot + Math::antiwindup(upid, Kir_ * ev, Vrmin_ / Ka_, Vrmax_ / Ka_);
        f[XD]   = -xd_dot + (ev - xd) / TDR_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * vlv - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]   = -xf_dot + (ex - xf) / Tf_;
        f[VPID] = -vpid + Math::clamp(upid, Vrmin_ / Ka_, Vrmax_ / Ka_);
        f[VHV]  = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh, Ka_ * vscluel) / Ka_ - vh);
        f[VLV]  = -vlv + vl + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl, Ka_ * vscloel) / Ka_ - vl);
        f[VFE]  = -vfe + Ke_ * ex + SB_ * Math::qramp(ex - SA_);
        f[VB]   = -vb + Math::min(ve * rectifier(KC1_ * vfe / ve), Vbmax_);
        f[EFD]  = -efd + (ONE<RealT> + spd_on_ * omega) * ex;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative above a fixed lower bound
       *
       * @param[in] x State limited from below.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] xmin Fixed lower bound on @p x.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Dc4c<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
      {
        const ScalarT above = Math::above(x, xmin);
        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Rectifier loading factor
       *
       * Smooth form of the three-mode commutation characteristic. Its pieces meet at the mode boundaries.
       *
       * @param[in] in Normalized field current.
       * @return Rectifier loading factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Dc4c<scalar_type, index_type>::rectifier(ScalarT in)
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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Dc4c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Dc4c");
        const Model::ParameterReader    reader(data, "Dc4c");

        efd_     = initial_values.readReal(InitialValue::efd).value_or(efd_);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_    = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_    = reader.readNonNegative(Params::Kir).value_or(Kir_);
        KDR_    = reader.readReal(Params::KDR).value_or(KDR_);
        TDR_    = reader.readNonNegative(Params::TDR).value_or(TDR_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        Vbmax_  = reader.readReal(Params::Vbmax).value_or(Vbmax_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Dc4c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Dc4cInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Dc4cInternalVariables::VR)]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[static_cast<size_t>(Dc4cInternalVariables::VPID)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Dc4cInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Dc4c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Dc4c: Tr, TDR, Ta, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Dc4c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || TDR_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        TDR_ = std::max(TDR_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * E2_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E2_;
          SB_ = SE1_ * E1_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * E2_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * E2_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }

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
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = Ki_ + kp_re_ * XL_;
        ki_im_            = kp_im_ * XL_;
        if (SW1_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dc4c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dc4c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
