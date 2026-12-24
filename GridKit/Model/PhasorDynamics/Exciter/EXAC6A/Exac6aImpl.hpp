/**
 * @file Exac6aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXAC6A exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC6A/Exac6a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC6A/Exac6aData.hpp>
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
       * @brief Construct a EXAC6A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exac6a<scalar_type, index_type>::Exac6a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exac6aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exac6a<scalar_type, index_type>::~Exac6a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Exac6aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Exac6aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exac6aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXAC6A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exac6a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exac6a");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vhmax_ > ZERO<RealT>, "Vhmax must be positive");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Exac6aSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Exac6aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Exac6aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exac6aSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Exac6aSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Exac6aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Exac6aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Exac6aSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Exac6aSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Exac6aInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Exac6aInternalVariables::VC);
        const auto XA    = static_cast<size_t>(Exac6aInternalVariables::XA);
        const auto XLL   = static_cast<size_t>(Exac6aInternalVariables::XLL);
        const auto XH    = static_cast<size_t>(Exac6aInternalVariables::XH);
        const auto EV    = static_cast<size_t>(Exac6aInternalVariables::EV);
        const auto VA    = static_cast<size_t>(Exac6aInternalVariables::VA);
        const auto VR    = static_cast<size_t>(Exac6aInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(Exac6aInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Exac6aInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Exac6aInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Exac6a: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Exac6aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exac6aSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT ev  = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT xa  = Ka_ * ev;
        const ScalarT xll{std::clamp(static_cast<RealT>(xa), VaMin_, VaMax_)};
        const ScalarT va = Math::clamp(Math::leadlag(xa, xll, Tc_, Tb_), VaMin_, VaMax_);
        const ScalarT vh = Math::clamp(Kh_ * (vfe - Vfelim_), ZERO<RealT>, Vhmax_);

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XA]    = xa;
        y[XLL]   = xll;
        y[XH]    = vh;
        y[EV]    = ev;
        y[VA]    = va;
        y[VR]    = Math::clamp(va - vh, ec * Vrmin_, ec * Vrmax_);
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(Kc_ * ifd / ve);
        y[EFD]   = efd_;

        ports_.in.template get<Exac6aSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Exac6aSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Exac6aSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Exac6aSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Exac6aSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Exac6aSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Exac6a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(Exac6aInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Exac6aInternalVariables::VC);
        const auto XA  = static_cast<size_t>(Exac6aInternalVariables::XA);
        const auto XLL = static_cast<size_t>(Exac6aInternalVariables::XLL);
        const auto XH  = static_cast<size_t>(Exac6aInternalVariables::XH);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XA]  = true;
        tag_[XLL] = true;
        tag_[XH]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Exac6aExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Exac6aExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Exac6aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exac6aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exac6aExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exac6aExternalVariables::VOEL);

        ws_indices_[OMEGA] = ports_.in.template get<Exac6aSignalInputs::speed>().signalVariableIndex();
        ws_indices_[IFD]   = ports_.in.template get<Exac6aSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<Exac6aSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]    = ports_.in.template get<Exac6aSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<Exac6aSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<Exac6aSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Exac6aExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Exac6aExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Exac6aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exac6aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exac6aExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exac6aExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Exac6aSignalInputs::speed>().readSignal();
        ws[IFD]   = ports_.in.template get<Exac6aSignalInputs::ifd>().readSignal();
        ws[VREF]  = ports_.in.template get<Exac6aSignalInputs::vref>().readSignal();
        ws[VS]    = ports_.in.template get<Exac6aSignalInputs::vs>().readSignal();
        ws[VUEL]  = ports_.in.template get<Exac6aSignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<Exac6aSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Exac6a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exac6a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Exac6aInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Exac6aInternalVariables::VC);
        const auto XA    = static_cast<size_t>(Exac6aInternalVariables::XA);
        const auto XLL   = static_cast<size_t>(Exac6aInternalVariables::XLL);
        const auto XH    = static_cast<size_t>(Exac6aInternalVariables::XH);
        const auto EV    = static_cast<size_t>(Exac6aInternalVariables::EV);
        const auto VA    = static_cast<size_t>(Exac6aInternalVariables::VA);
        const auto VR    = static_cast<size_t>(Exac6aInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(Exac6aInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Exac6aInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Exac6aInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Exac6aExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Exac6aExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Exac6aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exac6aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exac6aExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exac6aExternalVariables::VOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xa    = y[XA];
        const ScalarT xll   = y[XLL];
        const ScalarT xh    = y[XH];
        const ScalarT ev    = y[EV];
        const ScalarT va    = y[VA];
        const ScalarT vr    = y[VR];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xh_dot  = yp[XH];

        const ScalarT omega = ws[OMEGA];
        const ScalarT ifd   = ws[IFD];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT v1 = Math::leadlag(Ka_ * ev, xa, Tk_, Ta_);
        const ScalarT vh = Math::clamp(Kh_ * (vfe - Vfelim_), ZERO<RealT>, Vhmax_);
        const ScalarT vf = Math::leadlag(vh, xh, Tj_, Th_);

        f[VE]    = -ve_dot + awmin(ve, (vr - vfe) / Te_, ZERO<RealT>);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XA]    = -xa_dot + (Ka_ * ev - xa) / Ta_;
        f[XLL]   = -xll_dot + Math::antiwindup(xll, (v1 - xll) / Tb_, VaMin_, VaMax_);
        f[XH]    = -xh_dot + (vh - xh) / Th_;
        f[EV]    = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[VA]    = -va + Math::clamp(Math::leadlag(v1, xll, Tc_, Tb_), VaMin_, VaMax_);
        f[VR]    = -vr + Math::clamp(va - vf, ec * Vrmin_, ec * Vrmax_);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
        f[EFD]   = -efd + vrect + omega * vrect;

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
      __attribute__((always_inline)) inline scalar_type Exac6a<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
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
      __attribute__((always_inline)) inline scalar_type Exac6a<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Exac6a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exac6a");
        const Model::ParameterReader    reader(data, "Exac6a");

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_    = initial_values.readReal(InitialValue::ve).value_or(ve_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tk_     = reader.readNonNegative(Params::Tk).value_or(Tk_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kh_     = reader.readNonNegative(Params::Kh).value_or(Kh_);
        Tj_     = reader.readNonNegative(Params::Tj).value_or(Tj_);
        Th_     = reader.readNonNegative(Params::Th).value_or(Th_);
        Vfelim_ = reader.readReal(Params::Vfelim).value_or(Vfelim_);
        Vhmax_  = reader.readReal(Params::Vhmax).value_or(Vhmax_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exac6a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Exac6aInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Exac6aInternalVariables::VE)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Exac6aInternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Exac6aInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Exac6aInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exac6a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exac6a: Tr, Ta, Tb, Te, and Th below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exac6a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Th_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Th_ = std::max(Th_, TIME_CONSTANT_MINIMUM);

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
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exac6a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exac6a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
