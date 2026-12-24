/**
 * @file Esac7bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESAC7B exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7bData.hpp>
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
       * @brief Construct a ESAC7B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esac7b<scalar_type, index_type>::Esac7b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esac7bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esac7b<scalar_type, index_type>::~Esac7b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esac7bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esac7bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esac7bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESAC7B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esac7b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esac7b");

        bus_ports_.verify(checks);

        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Esac7bSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Esac7bSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Esac7bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esac7bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esac7bSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Esac7bSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Esac7bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esac7bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esac7bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esac7bSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Esac7bInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Esac7bInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Esac7bInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Esac7bInternalVariables::XD);
        const auto XA    = static_cast<size_t>(Esac7bInternalVariables::XA);
        const auto XF    = static_cast<size_t>(Esac7bInternalVariables::XF);
        const auto EV    = static_cast<size_t>(Esac7bInternalVariables::EV);
        const auto VPID  = static_cast<size_t>(Esac7bInternalVariables::VPID);
        const auto EA    = static_cast<size_t>(Esac7bInternalVariables::EA);
        const auto VA    = static_cast<size_t>(Esac7bInternalVariables::VA);
        const auto VR    = static_cast<size_t>(Esac7bInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(Esac7bInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Esac7bInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Esac7bInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Esac7b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Esac7bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esac7bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT ev  = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT va  = vfe / (Kp_ * ec);

        ScalarT amplifier_error{ZERO<RealT>};
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = va / Kpa_;
        }

        const ScalarT vpid = amplifier_error + KF1_ * efd + KF2_ * vfe;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XR]    = vpid - Kpr_ * ev;
        y[XD]    = ev;
        y[XA]    = va - Kpa_ * amplifier_error;
        y[XF]    = vfe;
        y[EV]    = ev;
        y[VPID]  = vpid;
        y[EA]    = amplifier_error;
        y[VA]    = va;
        y[VR]    = vfe;
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(Kc_ * ifd / ve);
        y[EFD]   = efd_;

        ports_.in.template get<Esac7bSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Esac7bSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Esac7bSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Esac7bSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Esac7bSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Esac7bSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Esac7b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Esac7bInternalVariables::VE);
        const auto VC = static_cast<size_t>(Esac7bInternalVariables::VC);
        const auto XR = static_cast<size_t>(Esac7bInternalVariables::XR);
        const auto XD = static_cast<size_t>(Esac7bInternalVariables::XD);
        const auto XA = static_cast<size_t>(Esac7bInternalVariables::XA);
        const auto XF = static_cast<size_t>(Esac7bInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XR] = true;
        tag_[XD] = true;
        tag_[XA] = true;
        tag_[XF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Esac7bExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Esac7bExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Esac7bExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esac7bExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esac7bExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Esac7bExternalVariables::VOEL);

        ws_indices_[OMEGA] = ports_.in.template get<Esac7bSignalInputs::speed>().signalVariableIndex();
        ws_indices_[IFD]   = ports_.in.template get<Esac7bSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<Esac7bSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]    = ports_.in.template get<Esac7bSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<Esac7bSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<Esac7bSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Esac7bExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Esac7bExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Esac7bExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esac7bExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esac7bExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Esac7bExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Esac7bSignalInputs::speed>().readSignal();
        ws[IFD]   = ports_.in.template get<Esac7bSignalInputs::ifd>().readSignal();
        ws[VREF]  = ports_.in.template get<Esac7bSignalInputs::vref>().readSignal();
        ws[VS]    = ports_.in.template get<Esac7bSignalInputs::vs>().readSignal();
        ws[VUEL]  = ports_.in.template get<Esac7bSignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<Esac7bSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Esac7b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esac7b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Esac7bInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Esac7bInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Esac7bInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Esac7bInternalVariables::XD);
        const auto XA    = static_cast<size_t>(Esac7bInternalVariables::XA);
        const auto XF    = static_cast<size_t>(Esac7bInternalVariables::XF);
        const auto EV    = static_cast<size_t>(Esac7bInternalVariables::EV);
        const auto VPID  = static_cast<size_t>(Esac7bInternalVariables::VPID);
        const auto EA    = static_cast<size_t>(Esac7bInternalVariables::EA);
        const auto VA    = static_cast<size_t>(Esac7bInternalVariables::VA);
        const auto VR    = static_cast<size_t>(Esac7bInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(Esac7bInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Esac7bInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Esac7bInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Esac7bExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Esac7bExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Esac7bExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esac7bExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esac7bExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Esac7bExternalVariables::VOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xr    = y[XR];
        const ScalarT xd    = y[XD];
        const ScalarT xa    = y[XA];
        const ScalarT xf    = y[XF];
        const ScalarT ev    = y[EV];
        const ScalarT vpid  = y[VPID];
        const ScalarT ea    = y[EA];
        const ScalarT va    = y[VA];
        const ScalarT vr    = y[VR];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xf_dot = yp[XF];

        const ScalarT omega = ws[OMEGA];
        const ScalarT ifd   = ws[IFD];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT upid = Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        const ScalarT ua   = Kpa_ * ea + xa;
        const ScalarT vf   = KF3_ / Tf_ * (vfe - xf);

        f[VE]    = -ve_dot + awfe(ve, vfe, (vr - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vrmin_, Vrmax_);
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[XA]    = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[XF]    = -xf_dot + (vfe - xf) / Tf_;
        f[EV]    = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf;
        f[VPID]  = -vpid + Math::clamp(upid, Vrmin_, Vrmax_);
        f[EA]    = -ea + vpid - KF1_ * efd - KF2_ * vfe;
        f[VA]    = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VR]    = -vr + Math::max(Kp_ * ec * va, -Kl_ * vfe);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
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
      __attribute__((always_inline)) inline scalar_type Esac7b<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Esac7b<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Esac7b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esac7b");
        const Model::ParameterReader    reader(data, "Esac7b");

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_    = initial_values.readReal(InitialValue::ve).value_or(ve_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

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
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Kl_     = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_    = reader.readReal(Params::KF2).value_or(KF2_);
        KF3_    = reader.readReal(Params::KF3).value_or(KF3_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esac7b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VE)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esac7b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esac7b: Tr, Tdr, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esac7b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tdr_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tdr_ = std::max(Tdr_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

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

        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esac7b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esac7b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
