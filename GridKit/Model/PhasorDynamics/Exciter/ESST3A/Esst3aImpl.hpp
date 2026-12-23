/**
 * @file Esst3aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST3A exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ESST3A/Esst3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST3A/Esst3aData.hpp>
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
       * @brief Construct a ESST3A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst3a<scalar_type, index_type>::Esst3a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst3aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst3a<scalar_type, index_type>::~Esst3a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst3aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst3aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst3aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST3A configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst3a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst3a");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Km_ > ZERO<RealT>, "Km must be positive");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VmMin_ < VmMax_, "VmMin must be less than VmMax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Esst3aSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Kir_ == ZERO<RealT> && Kii_ == ZERO<RealT>) || (ports_.in.template get<Esst3aSignalInputs::ir>().connected() && ports_.in.template get<Esst3aSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(ports_.out.template get<Esst3aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst3aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst3aSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Esst3aSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Esst3aSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Esst3aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst3aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst3aSignalInputs::vuel>("vuel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::initialize()
      {
        const auto VM  = static_cast<size_t>(Esst3aInternalVariables::VM);
        const auto VC  = static_cast<size_t>(Esst3aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Esst3aInternalVariables::VR);
        const auto XLL = static_cast<size_t>(Esst3aInternalVariables::XLL);
        const auto VI  = static_cast<size_t>(Esst3aInternalVariables::VI);
        const auto VB  = static_cast<size_t>(Esst3aInternalVariables::VB);
        const auto EFD = static_cast<size_t>(Esst3aInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esst3a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Esst3aSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst3aSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst3aSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst3aSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst3aSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        const RealT ir   = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii   = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT ifd  = static_cast<RealT>(ifd_set_);
        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel);
        if (!ret)
        {
          Log::error() << "Esst3a: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst3a: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT ver = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const RealT vei = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const RealT ve  = std::sqrt(ver * ver + vei * vei);
        const RealT vb  = Math::min(ve * static_cast<RealT>(rectifier(static_cast<ScalarT>(Kc_ * ifd / ve))), VbMax_);

        ret = vb > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst3a: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vm = efd / vb;

        ret = vm >= VmMin_ && vm <= VmMax_;
        if (!ret)
        {
          Log::error() << "Esst3a: initial inner regulator output is outside the limits\n";
          return 1;
        }

        const RealT vr = vm / Km_ + Math::min(Kg_ * efd, VgMax_);

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Esst3a: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT xll = vr / Ka_;

        ret = vuel_on_ == ZERO<RealT> || xll > vuel;
        if (!ret)
        {
          Log::error() << "Esst3a: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vi = inverseMax(vr, Ka_ * vuel, vuel_on_) / Ka_;

        ret = vi > ViMin_ && vi < ViMax_;
        if (!ret)
        {
          Log::error() << "Esst3a: initial voltage error is outside the limits\n";
          return 1;
        }

        const RealT vc = ec;

        y[VM]  = vm;
        y[VC]  = vc;
        y[VR]  = vr;
        y[XLL] = xll;
        y[VI]  = vi;
        y[VB]  = vb;

        vref_set_ = inverseClamp(vi, ViMin_, ViMax_) + vc - vs;
        if (auto port = ports_.in.template get<Esst3aSignalInputs::vref>())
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
      int Esst3a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VM  = static_cast<size_t>(Esst3aInternalVariables::VM);
        const auto VC  = static_cast<size_t>(Esst3aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Esst3aInternalVariables::VR);
        const auto XLL = static_cast<size_t>(Esst3aInternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]  = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Esst3aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst3aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst3aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst3aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst3aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst3aExternalVariables::VUEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Esst3aSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Esst3aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst3aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst3aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst3aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst3aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst3aExternalVariables::VUEL);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;

        if (auto port = ports_.in.template get<Esst3aSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst3aSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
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
      const Model::VariableMonitorBase* Esst3a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst3a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VM  = static_cast<size_t>(Esst3aInternalVariables::VM);
        const auto VC  = static_cast<size_t>(Esst3aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Esst3aInternalVariables::VR);
        const auto XLL = static_cast<size_t>(Esst3aInternalVariables::XLL);
        const auto VI  = static_cast<size_t>(Esst3aInternalVariables::VI);
        const auto VB  = static_cast<size_t>(Esst3aInternalVariables::VB);
        const auto EFD = static_cast<size_t>(Esst3aInternalVariables::EFD);

        const auto IR   = static_cast<size_t>(Esst3aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst3aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst3aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst3aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst3aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst3aExternalVariables::VUEL);

        const ScalarT vm  = y[VM];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xll = y[XLL];
        const ScalarT vi  = y[VI];
        const ScalarT vb  = y[VB];
        const ScalarT efd = y[EFD];

        const ScalarT vm_dot  = yp[VM];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vhv = vi + vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vg  = Math::min(Kg_ * efd, VgMax_);
        const ScalarT ver = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const ScalarT vei = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);

        f[VM]  = -vm_dot + Math::antiwindup(vm, (Km_ * (vr - vg) - vm) / Tm_, VmMin_, VmMax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * Math::leadlag(vhv, xll, Tc_, Tb_) - vr) / Ta_, Vrmin_, Vrmax_);
        f[XLL] = -xll_dot + (vhv - xll) / Tb_;
        f[VI]  = -vi + Math::clamp(vref + vs - vc, ViMin_, ViMax_);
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
      __attribute__((always_inline)) inline scalar_type Esst3a<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Esst3a<scalar_type, index_type>::RealT Esst3a<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Esst3a<scalar_type, index_type>::RealT Esst3a<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Esst3a<scalar_type, index_type>::RealT Esst3a<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other + inverseRamp(value - other);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Esst3a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esst3a");

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_     = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_     = reader.readReal(Params::ViMin).value_or(ViMin_);
        Km_        = reader.readReal(Params::Km).value_or(Km_);
        Tc_        = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_        = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Ka_        = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        VgMax_     = reader.readReal(Params::VgMax).value_or(VgMax_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Tm_        = reader.readNonNegative(Params::Tm).value_or(Tm_);
        VmMax_     = reader.readReal(Params::VmMax).value_or(VmMax_);
        VmMin_     = reader.readReal(Params::VmMin).value_or(VmMin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst3a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst3aInternalVariables::EFD)]; });
        monitor_->set(Variable::vm, [this]
                      { return y_.getData()[static_cast<size_t>(Esst3aInternalVariables::VM)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esst3aInternalVariables::VR)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Esst3aInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst3a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst3a: Tr, Tb, Ta, and Tm below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst3a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tm_ < TIME_CONSTANT_MINIMUM)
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
        Tm_ = std::max(Tm_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        Kpr_              = Kp_ * std::cos(theta);
        Kpi_              = Kp_ * std::sin(theta);
        Kir_              = Ki_ + Kpr_ * Xl_;
        Kii_              = Kpi_ * Xl_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst3a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst3a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
