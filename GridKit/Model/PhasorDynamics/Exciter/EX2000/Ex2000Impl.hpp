/**
 * @file Ex2000Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EX2000 exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000Data.hpp>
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
       * @brief Construct a EX2000 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ex2000<scalar_type, index_type>::Ex2000(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ex2000InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ex2000<scalar_type, index_type>::~Ex2000()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ex2000InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ex2000ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ex2000SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EX2000 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ex2000<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ex2000");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!FCL_, "the field-current limiter is not modeled; FCL must be false");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ex2000SignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(Krcc_ == ZERO<RealT> || (ports_.in.template get<Ex2000SignalInputs::ir>().connected() && ports_.in.template get<Ex2000SignalInputs::ii>().connected()), "ir and ii signals are required when Krcc is nonzero");
        checks.check(!MinGate2_ || ports_.in.template get<Ex2000SignalInputs::freq>().connected(), "freq signal is required when MinGate2 is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ex2000SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ex2000SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ex2000SignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ex2000SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ex2000SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ex2000SignalInputs::freq>("freq");
        check_attached_signal.template operator()<Ex2000SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ex2000SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ex2000SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ex2000SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::initialize()
      {
        const auto VE   = static_cast<size_t>(Ex2000InternalVariables::VE);
        const auto VC   = static_cast<size_t>(Ex2000InternalVariables::VC);
        const auto XA   = static_cast<size_t>(Ex2000InternalVariables::XA);
        const auto XR   = static_cast<size_t>(Ex2000InternalVariables::XR);
        const auto IQ   = static_cast<size_t>(Ex2000InternalVariables::IQ);
        const auto VSUM = static_cast<size_t>(Ex2000InternalVariables::VSUM);
        const auto VRL  = static_cast<size_t>(Ex2000InternalVariables::VRL);
        const auto EV   = static_cast<size_t>(Ex2000InternalVariables::EV);
        const auto VPI  = static_cast<size_t>(Ex2000InternalVariables::VPI);
        const auto EA   = static_cast<size_t>(Ex2000InternalVariables::EA);
        const auto VA   = static_cast<size_t>(Ex2000InternalVariables::VA);
        const auto VR   = static_cast<size_t>(Ex2000InternalVariables::VR);
        const auto VFE  = static_cast<size_t>(Ex2000InternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Ex2000InternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ex2000: cannot initialize with invalid configuration\n";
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
        const ScalarT freq{freq_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Ex2000SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ex2000SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vfe  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT iq   = (vti * ir - vtr * ii) / ec;
        const ScalarT vsum = vref + vs + vuel_on_ * vuel - Krcc_ * iq;
        const ScalarT vg   = vsum + vhz_on_ * (Math::min(vsum, Kvhz_ * freq) - vsum);
        const ScalarT vrl  = Math::min(vg, Reflimp_);
        const ScalarT ev   = vrl + voel_on_ * voel - ec;
        const ScalarT va   = vfe / (Kp_ * ec);

        ScalarT amplifier_error{ZERO<RealT>};
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = va / Kpa_;
        }

        const ScalarT vpi = amplifier_error + KF1_ * efd + KF2_ * vfe;

        y[VE]   = ve_;
        y[VC]   = ec;
        y[XA]   = va - Kpa_ * amplifier_error;
        y[XR]   = vpi - Kpr_ * ev;
        y[IQ]   = iq;
        y[VSUM] = vsum;
        y[VRL]  = vrl;
        y[EV]   = ev;
        y[VPI]  = vpi;
        y[EA]   = amplifier_error;
        y[VA]   = va;
        y[VR]   = vfe;
        y[VFE]  = vfe;
        y[EFD]  = efd_;

        ports_.in.template get<Ex2000SignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Ex2000SignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Ex2000SignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Ex2000SignalInputs::freq>().writeValue(ScalarT{freq_});
        ports_.in.template get<Ex2000SignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Ex2000SignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Ex2000SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Ex2000SignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Ex2000<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Ex2000InternalVariables::VE);
        const auto VC = static_cast<size_t>(Ex2000InternalVariables::VC);
        const auto XA = static_cast<size_t>(Ex2000InternalVariables::XA);
        const auto XR = static_cast<size_t>(Ex2000InternalVariables::XR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XA] = true;
        tag_[XR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Ex2000ExternalVariables::IFD);
        const auto IR   = static_cast<size_t>(Ex2000ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ex2000ExternalVariables::II);
        const auto FREQ = static_cast<size_t>(Ex2000ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Ex2000ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ex2000ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ex2000ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ex2000ExternalVariables::VOEL);

        ws_indices_[IFD]  = ports_.in.template get<Ex2000SignalInputs::ifd>().signalVariableIndex();
        ws_indices_[IR]   = ports_.in.template get<Ex2000SignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<Ex2000SignalInputs::ii>().signalVariableIndex();
        ws_indices_[FREQ] = ports_.in.template get<Ex2000SignalInputs::freq>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Ex2000SignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Ex2000SignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Ex2000SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Ex2000SignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Ex2000ExternalVariables::IFD);
        const auto IR   = static_cast<size_t>(Ex2000ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ex2000ExternalVariables::II);
        const auto FREQ = static_cast<size_t>(Ex2000ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Ex2000ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ex2000ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ex2000ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ex2000ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ports_.in.template get<Ex2000SignalInputs::ifd>().readSignal();
        ws[IR]   = ports_.in.template get<Ex2000SignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<Ex2000SignalInputs::ii>().readSignal();
        ws[FREQ] = ports_.in.template get<Ex2000SignalInputs::freq>().readSignal();
        ws[VREF] = ports_.in.template get<Ex2000SignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Ex2000SignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Ex2000SignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Ex2000SignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Ex2000<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ex2000<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE   = static_cast<size_t>(Ex2000InternalVariables::VE);
        const auto VC   = static_cast<size_t>(Ex2000InternalVariables::VC);
        const auto XA   = static_cast<size_t>(Ex2000InternalVariables::XA);
        const auto XR   = static_cast<size_t>(Ex2000InternalVariables::XR);
        const auto IQ   = static_cast<size_t>(Ex2000InternalVariables::IQ);
        const auto VSUM = static_cast<size_t>(Ex2000InternalVariables::VSUM);
        const auto VRL  = static_cast<size_t>(Ex2000InternalVariables::VRL);
        const auto EV   = static_cast<size_t>(Ex2000InternalVariables::EV);
        const auto VPI  = static_cast<size_t>(Ex2000InternalVariables::VPI);
        const auto EA   = static_cast<size_t>(Ex2000InternalVariables::EA);
        const auto VA   = static_cast<size_t>(Ex2000InternalVariables::VA);
        const auto VR   = static_cast<size_t>(Ex2000InternalVariables::VR);
        const auto VFE  = static_cast<size_t>(Ex2000InternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Ex2000InternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(Ex2000ExternalVariables::IFD);
        const auto IR   = static_cast<size_t>(Ex2000ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ex2000ExternalVariables::II);
        const auto FREQ = static_cast<size_t>(Ex2000ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Ex2000ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ex2000ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ex2000ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ex2000ExternalVariables::VOEL);

        const ScalarT ve   = y[VE];
        const ScalarT vc   = y[VC];
        const ScalarT xa   = y[XA];
        const ScalarT xr   = y[XR];
        const ScalarT iq   = y[IQ];
        const ScalarT vsum = y[VSUM];
        const ScalarT vrl  = y[VRL];
        const ScalarT ev   = y[EV];
        const ScalarT vpi  = y[VPI];
        const ScalarT ea   = y[EA];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xr_dot = yp[XR];

        const ScalarT ifd  = ws[IFD];
        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT freq = ws[FREQ];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vg  = vsum + vhz_on_ * (Math::min(vsum, Kvhz_ * freq) - vsum);
        const ScalarT upi = Kpr_ * ev + xr;
        const ScalarT ua  = Kpa_ * ea + xa;

        f[VE]   = -ve_dot + awfe(ve, vfe, (vr - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XA]   = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[XR]   = -xr_dot + Math::antiwindup(upi, Kir_ * ev, Vrmin_, Vrmax_);
        f[IQ]   = -iq + (vti * ir - vtr * ii) / ec;
        f[VSUM] = -vsum + vref + vs + vuel_on_ * vuel - Krcc_ * iq;
        f[VRL]  = -vrl + Math::min(vg, Reflimp_);
        f[EV]   = -ev + vrl + voel_on_ * voel - vc;
        f[VPI]  = -vpi + Math::clamp(upi, Vrmin_, Vrmax_);
        f[EA]   = -ea + vpi - KF1_ * efd - KF2_ * vfe;
        f[VA]   = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VR]   = -vr + Math::max(Kp_ * ec * va, -Kl_ * vfe);
        f[VFE]  = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD]  = -efd + ve * rectifier(Kc_ * ifd / ve);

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
      __attribute__((always_inline)) inline scalar_type Ex2000<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Ex2000<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Ex2000<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ex2000");
        const Model::ParameterReader    reader(data, "Ex2000");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_   = initial_values.readReal(InitialValue::ve).value_or(ve_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        FCL_      = reader.readBool(Params::FCL).value_or(FCL_);
        MinGate2_ = reader.readBool(Params::MinGate2).value_or(MinGate2_);
        Kpr_      = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_      = reader.readReal(Params::Kir).value_or(Kir_);
        Vrmax_    = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_    = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpa_      = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_      = reader.readReal(Params::Kia).value_or(Kia_);
        VaMax_    = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_    = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kp_       = reader.readReal(Params::Kp).value_or(Kp_);
        Kl_       = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_   = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Ke_       = reader.readReal(Params::Ke).value_or(Ke_);
        Kc_       = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_       = reader.readReal(Params::Kd).value_or(Kd_);
        KF1_      = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_      = reader.readReal(Params::KF2).value_or(KF2_);
        E1_       = reader.readReal(Params::E1).value_or(E1_);
        SE1_      = reader.readReal(Params::SE1).value_or(SE1_);
        E2_       = reader.readReal(Params::E2).value_or(E2_);
        SE2_      = reader.readReal(Params::SE2).value_or(SE2_);
        Kvhz_     = reader.readReal(Params::Kvhz).value_or(Kvhz_);
        Krcc_     = reader.readReal(Params::Krcc).value_or(Krcc_);
        Tr_       = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Vemin_    = reader.readReal(Params::Vemin).value_or(Vemin_);
        Reflimp_  = reader.readReal(Params::Reflimp).value_or(Reflimp_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VE)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VFE)]; });
        monitor_->set(Variable::vrefl, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VRL)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ex2000: Te and Tr below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::setDerivedParameters()
      {
        if (Te_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);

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

        if (MinGate2_)
        {
          vhz_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ex2000<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ex2000<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
