/**
 * @file Ac2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC2C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/AC2C/Ac2c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC2C/Ac2cData.hpp>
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
       * @brief Construct a AC2C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac2c<scalar_type, index_type>::Ac2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac2cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac2c<scalar_type, index_type>::~Ac2c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac2c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac2c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac2cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac2cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac2cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC2C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac2c");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kb_ > ZERO<RealT>, "Kb must be positive");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Eefmin_ < Eefmax_, "Eefmin must be less than Eefmax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac2cSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac2cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac2cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac2cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac2cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ac2cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac2cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac2cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac2cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac2cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Ac2cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Ac2cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Ac2cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac2c<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Ac2cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac2cInternalVariables::VC);
        const auto VA    = static_cast<size_t>(Ac2cInternalVariables::VA);
        const auto XLL   = static_cast<size_t>(Ac2cInternalVariables::XLL);
        const auto XF    = static_cast<size_t>(Ac2cInternalVariables::XF);
        const auto EV    = static_cast<size_t>(Ac2cInternalVariables::EV);
        const auto VHV   = static_cast<size_t>(Ac2cInternalVariables::VHV);
        const auto EFE   = static_cast<size_t>(Ac2cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac2cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac2cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac2cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ac2c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<Ac2cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac2cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac2cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac2cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT va{std::clamp(static_cast<RealT>(Ka_ * ev), VaMin_, VaMax_)};
        const ScalarT ub  = Kb_ * (va - Kh_ * vfe);
        const ScalarT vh  = ub + uel2_ * vuel_on_ * (Math::max(ub, vuel) - ub);
        const ScalarT vhv = vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);

        y[VE]    = ve_;
        y[VC]    = ec;
        y[VA]    = va;
        y[XLL]   = ev;
        y[XF]    = vfe;
        y[EV]    = ev;
        y[VHV]   = vhv;
        y[EFE]   = Math::clamp(vlv, Eefmin_, Eefmax_);
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(Kc_ * ifd / ve);
        y[EFD]   = efd_;

        ports_.in.template get<Ac2cSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Ac2cSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Ac2cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Ac2cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Ac2cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Ac2cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Ac2cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<Ac2cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<Ac2cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int Ac2c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(Ac2cInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Ac2cInternalVariables::VC);
        const auto VA  = static_cast<size_t>(Ac2cInternalVariables::VA);
        const auto XLL = static_cast<size_t>(Ac2cInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(Ac2cInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VA]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac2c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac2c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Ac2cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac2cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(Ac2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac2cExternalVariables::VSCLOEL);

        ws_indices_[OMEGA]   = ports_.in.template get<Ac2cSignalInputs::speed>().signalVariableIndex();
        ws_indices_[IFD]     = ports_.in.template get<Ac2cSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<Ac2cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<Ac2cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<Ac2cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<Ac2cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<Ac2cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<Ac2cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<Ac2cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac2c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Ac2cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac2cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(Ac2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac2cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[OMEGA]   = ports_.in.template get<Ac2cSignalInputs::speed>().readSignal();
        ws[IFD]     = ports_.in.template get<Ac2cSignalInputs::ifd>().readSignal();
        ws[VREF]    = ports_.in.template get<Ac2cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<Ac2cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<Ac2cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<Ac2cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<Ac2cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<Ac2cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<Ac2cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* Ac2c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Ac2cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac2cInternalVariables::VC);
        const auto VA    = static_cast<size_t>(Ac2cInternalVariables::VA);
        const auto XLL   = static_cast<size_t>(Ac2cInternalVariables::XLL);
        const auto XF    = static_cast<size_t>(Ac2cInternalVariables::XF);
        const auto EV    = static_cast<size_t>(Ac2cInternalVariables::EV);
        const auto VHV   = static_cast<size_t>(Ac2cInternalVariables::VHV);
        const auto EFE   = static_cast<size_t>(Ac2cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac2cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac2cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac2cInternalVariables::EFD);

        const auto OMEGA   = static_cast<size_t>(Ac2cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac2cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(Ac2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac2cExternalVariables::VSCLOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT va    = y[VA];
        const ScalarT xll   = y[XLL];
        const ScalarT xf    = y[XF];
        const ScalarT ev    = y[EV];
        const ScalarT vhv   = y[VHV];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT va_dot  = yp[VA];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT omega   = ws[OMEGA];
        const ScalarT ifd     = ws[IFD];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ub  = Kb_ * (va - Kh_ * vfe);
        const ScalarT vh  = ub + uel2_ * vuel_on_ * (Math::max(ub, vuel) - ub);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);
        const ScalarT vf  = Kf_ / Tf_ * (vfe - xf);

        f[VE]    = -ve_dot + awfe(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[VA]    = -va_dot + Math::antiwindup(va, (Ka_ * Math::leadlag(ev, xll, Tc_, Tb_) - va) / Ta_, VaMin_, VaMax_);
        f[XLL]   = -xll_dot + (ev - xll) / Tb_;
        f[XF]    = -xf_dot + (vfe - xf) / Tf_;
        f[EV]    = -ev + vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        f[VHV]   = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        f[EFE]   = -efe + Math::clamp(vlv, Eefmin_, Eefmax_);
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
      __attribute__((always_inline)) inline scalar_type Ac2c<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Ac2c<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Ac2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac2c");
        const Model::ParameterReader    reader(data, "Ac2c");

        efd_     = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_      = initial_values.readReal(InitialValue::ve).value_or(ve_);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kb_     = reader.readReal(Params::Kb).value_or(Kb_);
        Eefmax_ = reader.readReal(Params::Eefmax).value_or(Eefmax_);
        Eefmin_ = reader.readReal(Params::Eefmin).value_or(Eefmin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Kh_     = reader.readReal(Params::Kh).value_or(Kh_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac2cInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ac2cInternalVariables::VE)]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac2cInternalVariables::EFE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac2cInternalVariables::VFE)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Ac2cInternalVariables::VA)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac2c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac2c: Tr, Tb, Ta, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac2c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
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
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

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
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac2c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac2c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
