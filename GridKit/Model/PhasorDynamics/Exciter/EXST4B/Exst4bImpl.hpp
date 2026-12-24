/**
 * @file Exst4bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXST4B exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/EXST4B/Exst4b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST4B/Exst4bData.hpp>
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
       * @brief Construct a EXST4B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exst4b<scalar_type, index_type>::Exst4b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exst4bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exst4b<scalar_type, index_type>::~Exst4b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Exst4bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Exst4bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exst4bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXST4B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exst4b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exst4b");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ + Kir_ > ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpm_ + Kim_ > ZERO<RealT>, "Kpm and Kim must not both be zero");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VmMin_ < VmMax_, "VmMin must be less than VmMax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Exst4bSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Kir_src_ == ZERO<RealT> && Kii_src_ == ZERO<RealT>) || (ports_.in.template get<Exst4bSignalInputs::ir>().connected() && ports_.in.template get<Exst4bSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(ports_.out.template get<Exst4bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Exst4bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exst4bSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Exst4bSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Exst4bSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Exst4bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Exst4bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Exst4bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Exst4bSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::initialize()
      {
        const auto XM  = static_cast<size_t>(Exst4bInternalVariables::XM);
        const auto VC  = static_cast<size_t>(Exst4bInternalVariables::VC);
        const auto VA  = static_cast<size_t>(Exst4bInternalVariables::VA);
        const auto XR  = static_cast<size_t>(Exst4bInternalVariables::XR);
        const auto VR  = static_cast<size_t>(Exst4bInternalVariables::VR);
        const auto VM  = static_cast<size_t>(Exst4bInternalVariables::VM);
        const auto VB  = static_cast<size_t>(Exst4bInternalVariables::VB);
        const auto EFD = static_cast<size_t>(Exst4bInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Exst4b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT efd{efd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exst4bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exst4bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vei = Kpr_src_ * vti + Kpi_src_ * vtr + Kir_src_ * ir - Kii_src_ * ii;
        const ScalarT ver = Kpr_src_ * vtr - Kpi_src_ * vti - Kir_src_ * ii - Kii_src_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);
        const ScalarT vb  = Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        const ScalarT vm  = efd / vb;

        ScalarT inner_error{ZERO<RealT>};
        if (Kim_ == ZERO<RealT>)
        {
          inner_error = vm / Kpm_;
        }

        const ScalarT va   = inner_error + Kg_ * efd;
        const ScalarT verr = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;

        y[XM]  = vm - Kpm_ * inner_error;
        y[VC]  = ec;
        y[VA]  = va;
        y[XR]  = va - Kpr_ * verr;
        y[VR]  = va;
        y[VM]  = vm;
        y[VB]  = vb;
        y[EFD] = efd_;

        ports_.in.template get<Exst4bSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Exst4bSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Exst4bSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Exst4bSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Exst4bSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Exst4bSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Exst4bSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Exst4b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XM = static_cast<size_t>(Exst4bInternalVariables::XM);
        const auto VC = static_cast<size_t>(Exst4bInternalVariables::VC);
        const auto VA = static_cast<size_t>(Exst4bInternalVariables::VA);
        const auto XR = static_cast<size_t>(Exst4bInternalVariables::XR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XM] = true;
        tag_[VC] = true;
        tag_[VA] = true;
        tag_[XR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Exst4bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Exst4bExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Exst4bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst4bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst4bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst4bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst4bExternalVariables::VOEL);

        ws_indices_[IR]   = ports_.in.template get<Exst4bSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<Exst4bSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]  = ports_.in.template get<Exst4bSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Exst4bSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Exst4bSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Exst4bSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Exst4bSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Exst4bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Exst4bExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Exst4bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst4bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst4bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst4bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst4bExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<Exst4bSignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<Exst4bSignalInputs::ii>().readSignal();
        ws[IFD]  = ports_.in.template get<Exst4bSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<Exst4bSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Exst4bSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Exst4bSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Exst4bSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Exst4b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exst4b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XM  = static_cast<size_t>(Exst4bInternalVariables::XM);
        const auto VC  = static_cast<size_t>(Exst4bInternalVariables::VC);
        const auto VA  = static_cast<size_t>(Exst4bInternalVariables::VA);
        const auto XR  = static_cast<size_t>(Exst4bInternalVariables::XR);
        const auto VR  = static_cast<size_t>(Exst4bInternalVariables::VR);
        const auto VM  = static_cast<size_t>(Exst4bInternalVariables::VM);
        const auto VB  = static_cast<size_t>(Exst4bInternalVariables::VB);
        const auto EFD = static_cast<size_t>(Exst4bInternalVariables::EFD);

        const auto IR   = static_cast<size_t>(Exst4bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Exst4bExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Exst4bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst4bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst4bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst4bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst4bExternalVariables::VOEL);

        const ScalarT xm  = y[XM];
        const ScalarT vc  = y[VC];
        const ScalarT va  = y[VA];
        const ScalarT xr  = y[XR];
        const ScalarT vr  = y[VR];
        const ScalarT vm  = y[VM];
        const ScalarT vb  = y[VB];
        const ScalarT efd = y[EFD];

        const ScalarT xm_dot = yp[XM];
        const ScalarT vc_dot = yp[VC];
        const ScalarT va_dot = yp[VA];
        const ScalarT xr_dot = yp[XR];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT verr = vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        const ScalarT ur   = Kpr_ * verr + xr;
        const ScalarT em   = va - Kg_ * efd;
        const ScalarT um   = Kpm_ * em + xm;
        const ScalarT ver  = Kpr_src_ * vtr - Kpi_src_ * vti - Kir_src_ * ii - Kii_src_ * ir;
        const ScalarT vei  = Kpr_src_ * vti + Kpi_src_ * vtr + Kir_src_ * ir - Kii_src_ * ii;
        const ScalarT ve   = std::sqrt(ver * ver + vei * vei);

        f[XM]  = -xm_dot + Math::antiwindup(um, Kim_ * em, VmMin_, VmMax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VA]  = -va_dot + (vr - va) / Ta_;
        f[XR]  = -xr_dot + Math::antiwindup(ur, Kir_ * verr, Vrmin_, Vrmax_);
        f[VR]  = -vr + Math::clamp(ur, Vrmin_, Vrmax_);
        f[VM]  = -vm + Math::clamp(um, VmMin_, VmMax_);
        f[VB]  = -vb + Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        f[EFD] = -efd + vm * vb;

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
      __attribute__((always_inline)) inline scalar_type Exst4b<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Exst4b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exst4b");
        const Model::ParameterReader    reader(data, "Exst4b");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_       = reader.readNonNegative(Params::Kpr).value_or(Kpr_);
        Kir_       = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpm_       = reader.readNonNegative(Params::Kpm).value_or(Kpm_);
        Kim_       = reader.readNonNegative(Params::Kim).value_or(Kim_);
        VmMax_     = reader.readReal(Params::VmMax).value_or(VmMax_);
        VmMin_     = reader.readReal(Params::VmMin).value_or(VmMin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exst4b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Exst4bInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Exst4bInternalVariables::VR)]; });
        monitor_->set(Variable::vm, [this]
                      { return y_.getData()[static_cast<size_t>(Exst4bInternalVariables::VM)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Exst4bInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exst4b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exst4b: Tr and Ta below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exst4b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        Kpr_src_          = Kp_ * std::cos(theta);
        Kpi_src_          = Kp_ * std::sin(theta);
        Kir_src_          = Ki_ + Kpr_src_ * Xl_;
        Kii_src_          = Kpi_src_ * Xl_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst4b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst4b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
