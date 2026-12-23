/**
 * @file Esst2aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST2A exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ESST2A/Esst2a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST2A/Esst2aData.hpp>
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
       * @brief Construct a ESST2A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst2a<scalar_type, index_type>::Esst2a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst2aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst2a<scalar_type, index_type>::~Esst2a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst2a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst2a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst2aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst2aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst2aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST2A configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst2a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst2a");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmax_ > ZERO<RealT>, "Efdmax must be positive");
        checks.check(src_on_ * Kc_ == ZERO<RealT> || ports_.in.template get<Esst2aSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(Ki_ == ZERO<RealT> || (ports_.in.template get<Esst2aSignalInputs::ir>().connected() && ports_.in.template get<Esst2aSignalInputs::ii>().connected()), "ir and ii signals are required when Ki is nonzero");
        checks.check(ports_.out.template get<Esst2aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst2aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst2aSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Esst2aSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Esst2aSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Esst2aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst2aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst2aSignalInputs::vuel>("vuel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esst2a<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(Esst2aInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst2aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Esst2aInternalVariables::VR);
        const auto XF  = static_cast<size_t>(Esst2aInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Esst2aInternalVariables::XLL);
        const auto EV  = static_cast<size_t>(Esst2aInternalVariables::EV);
        const auto VB  = static_cast<size_t>(Esst2aInternalVariables::VB);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esst2a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Esst2aSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst2aSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst2aSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst2aSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst2aSignalInputs::vuel>())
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
          Log::error() << "Esst2a: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst2a: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = efd >= ZERO<RealT> && efd <= Efdmax_;
        if (!ret)
        {
          Log::error() << "Esst2a: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT ver = Kp_ * vtr - Ki_ * ii;
        const RealT vei = Kp_ * vti + Ki_ * ir;
        const RealT ve  = std::sqrt(ver * ver + vei * vei + ONE<RealT> - src_on_);
        const RealT vb  = src_on_ * ve * static_cast<RealT>(rectifier(static_cast<ScalarT>(Kc_ * ifd / ve))) + ONE<RealT> - src_on_;

        ret = vb > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst2a: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vr = Ke_ * efd / vb;

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Esst2a: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT hv_on = (ONE<RealT> - uel_sum_) * vuel_on_;

        ret = hv_on == ZERO<RealT> || vr > Ka_ * vuel;
        if (!ret)
        {
          Log::error() << "Esst2a: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT ev  = inverseMax(vr, Ka_ * vuel, hv_on) / Ka_;
        const RealT xll = ev;
        const RealT xf  = efd;
        const RealT vc  = ec;

        y[VC]  = vc;
        y[VR]  = vr;
        y[XF]  = xf;
        y[XLL] = xll;
        y[EV]  = ev;
        y[VB]  = vb;

        vref_set_ = ev + vc - vs - uel_sum_ * vuel;
        if (auto port = ports_.in.template get<Esst2aSignalInputs::vref>())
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
      int Esst2a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Esst2aInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst2aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Esst2aInternalVariables::VR);
        const auto XF  = static_cast<size_t>(Esst2aInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Esst2aInternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XF]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esst2a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst2a<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Esst2aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst2aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst2aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst2aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst2aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst2aExternalVariables::VUEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Esst2aSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst2a<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Esst2aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst2aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst2aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst2aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst2aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst2aExternalVariables::VUEL);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;

        if (auto port = ports_.in.template get<Esst2aSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst2aSignalInputs::vuel>())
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
      const Model::VariableMonitorBase* Esst2a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst2a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(Esst2aInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst2aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Esst2aInternalVariables::VR);
        const auto XF  = static_cast<size_t>(Esst2aInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Esst2aInternalVariables::XLL);
        const auto EV  = static_cast<size_t>(Esst2aInternalVariables::EV);
        const auto VB  = static_cast<size_t>(Esst2aInternalVariables::VB);

        const auto IR   = static_cast<size_t>(Esst2aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst2aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst2aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst2aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst2aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst2aExternalVariables::VUEL);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xf  = y[XF];
        const ScalarT xll = y[XLL];
        const ScalarT ev  = y[EV];
        const ScalarT vb  = y[VB];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xf_dot  = yp[XF];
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

        const ScalarT vf  = Kf_ / Tf_ * (efd - xf);
        const ScalarT vll = Math::leadlag(ev, xll, Tc_, Tb_);
        const ScalarT vhv = vll + (ONE<RealT> - uel_sum_) * vuel_on_ * (Math::max(Ka_ * vll, Ka_ * vuel) / Ka_ - vll);
        const ScalarT ver = Kp_ * vtr - Ki_ * ii;
        const ScalarT vei = Kp_ * vti + Ki_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei + ONE<RealT> - src_on_);

        f[EFD] = -efd_dot + Math::antiwindup(efd, (vr * vb - Ke_ * efd) / Te_, ZERO<RealT>, Efdmax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * vhv - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]  = -xf_dot + (efd - xf) / Tf_;
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[EV]  = -ev + vref + vs + uel_sum_ * vuel - vc - vf;
        f[VB]  = -vb + src_on_ * ve * rectifier(Kc_ * ifd / ve) + ONE<RealT> - src_on_;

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
      __attribute__((always_inline)) inline scalar_type Esst2a<scalar_type, index_type>::rectifier(ScalarT in)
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
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Esst2a<scalar_type, index_type>::RealT Esst2a<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Esst2a<scalar_type, index_type>::RealT Esst2a<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      void Esst2a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esst2a");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst2a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst2aInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esst2aInternalVariables::VR)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Esst2aInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst2a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst2a: Tr, Ta, Te, Tf, and Tb below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst2a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (UEL_ >= static_cast<IdxT>(2))
        {
          uel_sum_ = ONE<RealT>;
        }
        if (Kp_ != ZERO<RealT> || Ki_ != ZERO<RealT>)
        {
          src_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst2a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst2a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
