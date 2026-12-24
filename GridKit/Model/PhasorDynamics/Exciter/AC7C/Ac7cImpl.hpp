/**
 * @file Ac7cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC7C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7cData.hpp>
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
       * @brief Construct a AC7C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac7c<scalar_type, index_type>::Ac7c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac7cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac7c<scalar_type, index_type>::~Ac7c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac7cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac7cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac7cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC7C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac7c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac7c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vbmax_ > ZERO<RealT>, "Vbmax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(4), "OEL must be 0, 1, 2, 3, or 4");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(2), "VOS must be 0, 1, or 2");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(SW2_ >= static_cast<IdxT>(1) && SW2_ <= static_cast<IdxT>(2), "SW2 must be 1 or 2");
        checks.check(SW2_ == static_cast<IdxT>(1) || Kr_ > ZERO<RealT>, "Kr must be positive when SW2 is 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac7cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT>) || (ports_.in.template get<Ac7cSignalInputs::ir>().connected() && ports_.in.template get<Ac7cSignalInputs::ii>().connected()), "ir and ii signals are required when the source depends on the terminal current");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac7cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac7cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac7cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac7cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ac7cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac7cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ac7cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ac7cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac7cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac7cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac7cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Ac7cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Ac7cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Ac7cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Ac7cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac7cInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Ac7cInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Ac7cInternalVariables::XD);
        const auto XF    = static_cast<size_t>(Ac7cInternalVariables::XF);
        const auto XA    = static_cast<size_t>(Ac7cInternalVariables::XA);
        const auto VHC   = static_cast<size_t>(Ac7cInternalVariables::VHC);
        const auto UPID  = static_cast<size_t>(Ac7cInternalVariables::UPID);
        const auto VPID  = static_cast<size_t>(Ac7cInternalVariables::VPID);
        const auto VHV2  = static_cast<size_t>(Ac7cInternalVariables::VHV2);
        const auto VA    = static_cast<size_t>(Ac7cInternalVariables::VA);
        const auto VB    = static_cast<size_t>(Ac7cInternalVariables::VB);
        const auto EFE   = static_cast<size_t>(Ac7cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac7cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac7cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac7cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ac7c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT efd{efd_};
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<Ac7cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac7cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac7cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac7cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vfe  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vb   = Math::min(ve1 * rectifier(KC1_ * vfe / ve1), Vbmax_);
        const ScalarT esum = vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh1  = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhc  = ec + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        const ScalarT vhv1 = vhc - ec;
        const ScalarT vps  = vhv1 + vos2_ * vs;
        const ScalarT vl1  = vps + oel2_ * voel_on_ * (Math::min(vps, voel) - vps);
        const ScalarT ev   = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT vsup = sup_on_ * vb + (ONE<RealT> - sup_on_) * Kr_ * efd;
        const ScalarT vlva = vfe / vsup;

        ScalarT amplifier_error{ZERO<RealT>};
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = vlva / Kpa_;
        }

        const ScalarT vlv2 = amplifier_error + KF1_ * efd + KF2_ * vfe;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XR]    = vlv2 - Kpr_ * ev;
        y[XD]    = ev;
        y[XF]    = vfe;
        y[XA]    = vlva - Kpa_ * amplifier_error;
        y[VHC]   = vhc;
        y[UPID]  = vlv2;
        y[VPID]  = vlv2;
        y[VHV2]  = vlv2;
        y[VA]    = vlva;
        y[VB]    = vb;
        y[EFE]   = vfe;
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(KC_ * ifd / ve);
        y[EFD]   = efd_;

        ports_.in.template get<Ac7cSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Ac7cSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Ac7cSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Ac7cSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Ac7cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Ac7cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Ac7cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Ac7cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Ac7cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<Ac7cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<Ac7cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int Ac7c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Ac7cInternalVariables::VE);
        const auto VC = static_cast<size_t>(Ac7cInternalVariables::VC);
        const auto XR = static_cast<size_t>(Ac7cInternalVariables::XR);
        const auto XD = static_cast<size_t>(Ac7cInternalVariables::XD);
        const auto XF = static_cast<size_t>(Ac7cInternalVariables::XF);
        const auto XA = static_cast<size_t>(Ac7cInternalVariables::XA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XR] = true;
        tag_[XD] = true;
        tag_[XF] = true;
        tag_[XA] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Ac7cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac7cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac7cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac7cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac7cExternalVariables::VSCLOEL);

        ws_indices_[OMEGA]   = ports_.in.template get<Ac7cSignalInputs::speed>().signalVariableIndex();
        ws_indices_[IFD]     = ports_.in.template get<Ac7cSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[IR]      = ports_.in.template get<Ac7cSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]      = ports_.in.template get<Ac7cSignalInputs::ii>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<Ac7cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<Ac7cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<Ac7cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<Ac7cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<Ac7cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<Ac7cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<Ac7cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Ac7cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac7cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac7cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac7cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac7cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[OMEGA]   = ports_.in.template get<Ac7cSignalInputs::speed>().readSignal();
        ws[IFD]     = ports_.in.template get<Ac7cSignalInputs::ifd>().readSignal();
        ws[IR]      = ports_.in.template get<Ac7cSignalInputs::ir>().readSignal();
        ws[II]      = ports_.in.template get<Ac7cSignalInputs::ii>().readSignal();
        ws[VREF]    = ports_.in.template get<Ac7cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<Ac7cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<Ac7cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<Ac7cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<Ac7cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<Ac7cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<Ac7cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* Ac7c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac7c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Ac7cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac7cInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Ac7cInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Ac7cInternalVariables::XD);
        const auto XF    = static_cast<size_t>(Ac7cInternalVariables::XF);
        const auto XA    = static_cast<size_t>(Ac7cInternalVariables::XA);
        const auto VHC   = static_cast<size_t>(Ac7cInternalVariables::VHC);
        const auto UPID  = static_cast<size_t>(Ac7cInternalVariables::UPID);
        const auto VPID  = static_cast<size_t>(Ac7cInternalVariables::VPID);
        const auto VHV2  = static_cast<size_t>(Ac7cInternalVariables::VHV2);
        const auto VA    = static_cast<size_t>(Ac7cInternalVariables::VA);
        const auto VB    = static_cast<size_t>(Ac7cInternalVariables::VB);
        const auto EFE   = static_cast<size_t>(Ac7cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac7cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac7cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac7cInternalVariables::EFD);

        const auto OMEGA   = static_cast<size_t>(Ac7cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac7cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac7cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac7cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac7cExternalVariables::VSCLOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xr    = y[XR];
        const ScalarT xd    = y[XD];
        const ScalarT xf    = y[XF];
        const ScalarT xa    = y[XA];
        const ScalarT vhc   = y[VHC];
        const ScalarT upid  = y[UPID];
        const ScalarT vpid  = y[VPID];
        const ScalarT vhv2  = y[VHV2];
        const ScalarT va    = y[VA];
        const ScalarT vb    = y[VB];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xf_dot = yp[XF];
        const ScalarT xa_dot = yp[XA];

        const ScalarT omega   = ws[OMEGA];
        const ScalarT ifd     = ws[IFD];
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

        const ScalarT vf   = KF3_ / Tf_ * (vfe - xf);
        const ScalarT esum = vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        const ScalarT vh1  = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhv1 = vhc - vc;
        const ScalarT vps  = vhv1 + vos2_ * vs;
        const ScalarT vl1  = vps + oel2_ * voel_on_ * (Math::min(vps, voel) - vps);
        const ScalarT ev   = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT vh2  = vpid + uel3_ * vuel_on_ * (Math::max(vpid, vuel) - vpid);
        const ScalarT vl2  = vhv2 + oel3_ * voel_on_ * (Math::min(vhv2, voel) - vhv2);
        const ScalarT vlv2 = vl2 + scl3_ * vscloel_on_ * (Math::min(vl2, vscloel) - vl2);
        const ScalarT ea   = vlv2 - KF1_ * efd - KF2_ * vfe;
        const ScalarT ua   = Kpa_ * ea + xa;
        const ScalarT vlva = va + oel4_ * voel_on_ * (Math::min(va, voel) - va);
        const ScalarT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vsup = sup_on_ * vb + (ONE<RealT> - sup_on_) * Kr_ * efd;

        f[VE]    = -ve_dot + awfe(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vrmin_, Vrmax_);
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[XF]    = -xf_dot + (vfe - xf) / Tf_;
        f[XA]    = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[VHC]   = -vhc + vc + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        f[UPID]  = -upid + Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        f[VPID]  = -vpid + Math::clamp(upid, Vrmin_, Vrmax_);
        f[VHV2]  = -vhv2 + vh2 + scl3_ * vscluel_on_ * (Math::max(vh2, vscluel) - vh2);
        f[VA]    = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VB]    = -vb + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), Vbmax_);
        f[EFE]   = -efe + Math::max(vsup * vlva, -Kl_ * vfe);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(KC_ * ifd / ve);
        f[EFD]   = -efd + (ONE<RealT> + spd_on_ * omega) * vrect;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative of the limited alternator voltage
       *
       * The field-current limit blocks growth when the feedback @p vfe exceeds @p vfemax.
       *
       * @param[in] ve Alternator voltage.
       * @param[in] vfe Exciter field-current feedback.
       * @param[in] f Unconstrained derivative of @p ve.
       * @param[in] vemin Lower limit of @p ve.
       * @param[in] vfemax Upper limit of @p vfe.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ac7c<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
      {
        const ScalarT above = Math::above(ve, vemin);
        const ScalarT below = Math::below(vfe, vfemax);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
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
      __attribute__((always_inline)) inline scalar_type Ac7c<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Ac7c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac7c");
        const Model::ParameterReader    reader(data, "Ac7c");

        efd_     = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_      = initial_values.readReal(InitialValue::ve).value_or(ve_);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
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
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        SW2_    = reader.readInteger(Params::SW2).value_or(SW2_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_    = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_    = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_    = reader.readReal(Params::Kdr).value_or(Kdr_);
        Tdr_    = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_    = reader.readReal(Params::Kia).value_or(Kia_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Kl_     = reader.readNonNegative(Params::Kl).value_or(Kl_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_    = reader.readReal(Params::KF2).value_or(KF2_);
        KF3_    = reader.readReal(Params::KF3).value_or(KF3_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        Vbmax_  = reader.readReal(Params::Vbmax).value_or(Vbmax_);
        Kr_     = reader.readReal(Params::Kr).value_or(Kr_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VE)]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::EFE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VFE)]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VPID)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VA)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac7c: Tr, Tdr, Tf, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tdr_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tdr_ = std::max(Tdr_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);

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

        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(4))
        {
          oel4_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(3))
        {
          scl3_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * Kp_ * std::cos(theta);
        gvi_              = src_on_ * Kp_ * std::sin(theta);
        gir_              = src_on_ * Ki_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = Kp_ - src_on_ * Kp_;
        if (SW2_ == static_cast<IdxT>(1))
        {
          sup_on_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac7c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac7c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
