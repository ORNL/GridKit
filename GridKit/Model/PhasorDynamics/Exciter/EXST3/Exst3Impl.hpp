/**
 * @file Exst3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXST3 exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3/Exst3.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3/Exst3Data.hpp>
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
       * @brief Construct a EXST3 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exst3<scalar_type, index_type>::Exst3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exst3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exst3<scalar_type, index_type>::~Exst3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Exst3InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Exst3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exst3SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXST3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exst3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exst3");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kj_ > ZERO<RealT>, "Kj must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Efdmax_ > ZERO<RealT>, "Efdmax must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Exst3SignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Kir_ == ZERO<RealT> && Kii_ == ZERO<RealT>) || (ports_.in.template get<Exst3SignalInputs::ir>().connected() && ports_.in.template get<Exst3SignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Exst3SignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");
        checks.check(ports_.out.template get<Exst3SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Exst3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exst3SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Exst3SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Exst3SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Exst3SignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Exst3SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Exst3SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Exst3SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Exst3SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::initialize()
      {
        const auto VR  = static_cast<size_t>(Exst3InternalVariables::VR);
        const auto VC  = static_cast<size_t>(Exst3InternalVariables::VC);
        const auto XLL = static_cast<size_t>(Exst3InternalVariables::XLL);
        const auto VI  = static_cast<size_t>(Exst3InternalVariables::VI);
        const auto VB  = static_cast<size_t>(Exst3InternalVariables::VB);
        const auto EF  = static_cast<size_t>(Exst3InternalVariables::EF);
        const auto EFD = static_cast<size_t>(Exst3InternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Exst3: cannot initialize with invalid configuration\n";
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
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exst3SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exst3SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vei = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const ScalarT ver = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);
        const ScalarT vi  = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, ViMin_, ViMax_);
        const ScalarT ef  = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT va  = Kj_ * vi;
        const ScalarT vg  = Math::min(Kg_ * ef, VgMax_);

        y[VR]  = std::clamp(static_cast<RealT>(Ka_ * (va - vg)), Vrmin_, Vrmax_);
        y[VC]  = ec;
        y[XLL] = vi;
        y[VI]  = vi;
        y[VB]  = ve * rectifier(Kc_ * ifd / ve);
        y[EF]  = ef;
        y[EFD] = efd_;

        ports_.in.template get<Exst3SignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Exst3SignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Exst3SignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Exst3SignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Exst3SignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Exst3SignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Exst3SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Exst3SignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Exst3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VR  = static_cast<size_t>(Exst3InternalVariables::VR);
        const auto VC  = static_cast<size_t>(Exst3InternalVariables::VC);
        const auto XLL = static_cast<size_t>(Exst3InternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VR]  = true;
        tag_[VC]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Exst3ExternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(Exst3ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Exst3ExternalVariables::II);
        const auto IFD   = static_cast<size_t>(Exst3ExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Exst3ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exst3ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exst3ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exst3ExternalVariables::VOEL);

        ws_indices_[OMEGA] = ports_.in.template get<Exst3SignalInputs::speed>().signalVariableIndex();
        ws_indices_[IR]    = ports_.in.template get<Exst3SignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]    = ports_.in.template get<Exst3SignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]   = ports_.in.template get<Exst3SignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<Exst3SignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]    = ports_.in.template get<Exst3SignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<Exst3SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<Exst3SignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Exst3ExternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(Exst3ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Exst3ExternalVariables::II);
        const auto IFD   = static_cast<size_t>(Exst3ExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Exst3ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exst3ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exst3ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exst3ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Exst3SignalInputs::speed>().readSignal();
        ws[IR]    = ports_.in.template get<Exst3SignalInputs::ir>().readSignal();
        ws[II]    = ports_.in.template get<Exst3SignalInputs::ii>().readSignal();
        ws[IFD]   = ports_.in.template get<Exst3SignalInputs::ifd>().readSignal();
        ws[VREF]  = ports_.in.template get<Exst3SignalInputs::vref>().readSignal();
        ws[VS]    = ports_.in.template get<Exst3SignalInputs::vs>().readSignal();
        ws[VUEL]  = ports_.in.template get<Exst3SignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<Exst3SignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Exst3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exst3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VR  = static_cast<size_t>(Exst3InternalVariables::VR);
        const auto VC  = static_cast<size_t>(Exst3InternalVariables::VC);
        const auto XLL = static_cast<size_t>(Exst3InternalVariables::XLL);
        const auto VI  = static_cast<size_t>(Exst3InternalVariables::VI);
        const auto VB  = static_cast<size_t>(Exst3InternalVariables::VB);
        const auto EF  = static_cast<size_t>(Exst3InternalVariables::EF);
        const auto EFD = static_cast<size_t>(Exst3InternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Exst3ExternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(Exst3ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Exst3ExternalVariables::II);
        const auto IFD   = static_cast<size_t>(Exst3ExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Exst3ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exst3ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exst3ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exst3ExternalVariables::VOEL);

        const ScalarT vr  = y[VR];
        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT vi  = y[VI];
        const ScalarT vb  = y[VB];
        const ScalarT ef  = y[EF];
        const ScalarT efd = y[EFD];

        const ScalarT vr_dot  = yp[VR];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT omega = ws[OMEGA];
        const ScalarT ir    = this->toComponentBase(ws[IR]);
        const ScalarT ii    = this->toComponentBase(ws[II]);
        const ScalarT ifd   = ws[IFD];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT va  = Kj_ * Math::leadlag(vi, xll, Tc_, Tb_);
        const ScalarT vg  = Math::min(Kg_ * ef, VgMax_);
        const ScalarT ver = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const ScalarT vei = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);

        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * (va - vg) - vr) / Ta_, Vrmin_, Vrmax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XLL] = -xll_dot + (vi - xll) / Tb_;
        f[VI]  = -vi + Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc, ViMin_, ViMax_);
        f[VB]  = -vb + ve * rectifier(Kc_ * ifd / ve);
        f[EF]  = -ef + Math::min(vr * vb, Efdmax_);
        f[EFD] = -efd + (ONE<RealT> + spd_on_ * omega) * ef;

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
      __attribute__((always_inline)) inline scalar_type Exst3<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Exst3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exst3");
        const Model::ParameterReader    reader(data, "Exst3");

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_     = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_     = reader.readReal(Params::ViMin).value_or(ViMin_);
        Kj_        = reader.readReal(Params::Kj).value_or(Kj_);
        Tc_        = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_        = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Ka_        = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Efdmax_    = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        VgMax_     = reader.readReal(Params::VgMax).value_or(VgMax_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Spdmlt_    = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exst3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Exst3InternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Exst3InternalVariables::VR)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Exst3InternalVariables::VB)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(Exst3InternalVariables::VI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exst3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exst3: Tr, Tb, and Ta below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exst3<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        Kpr_              = Kp_ * std::cos(theta);
        Kpi_              = Kp_ * std::sin(theta);
        Kir_              = Ki_ + Kpr_ * Xl_;
        Kii_              = Kpi_ * Xl_;
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst3<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst3<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
