/**
 * @file Ac8bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC8B exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/AC8B/Ac8b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC8B/Ac8bData.hpp>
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
       * @brief Construct a AC8B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac8b<scalar_type, index_type>::Ac8b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac8bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac8b<scalar_type, index_type>::~Ac8b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac8b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac8b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac8bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac8bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac8bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC8B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac8b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac8b");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Vpidmin_ < Vpidmax_, "Vpidmin must be less than Vpidmax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac8bSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac8bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac8bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac8bSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac8bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac8bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac8bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac8bSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac8b<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Ac8bInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac8bInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Ac8bInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Ac8bInternalVariables::XD);
        const auto VR    = static_cast<size_t>(Ac8bInternalVariables::VR);
        const auto VPID  = static_cast<size_t>(Ac8bInternalVariables::VPID);
        const auto VFE   = static_cast<size_t>(Ac8bInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac8bInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac8bInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ac8b: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Ac8bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac8bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vfe  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT ev   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT vpid = vfe / Ka_;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XR]    = vpid - Kpr_ * ev;
        y[XD]    = ev;
        y[VR]    = vfe;
        y[VPID]  = vpid;
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(Kc_ * ifd / ve);
        y[EFD]   = efd_;

        ports_.in.template get<Ac8bSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Ac8bSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Ac8bSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Ac8bSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Ac8bSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Ac8b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Ac8bInternalVariables::VE);
        const auto VC = static_cast<size_t>(Ac8bInternalVariables::VC);
        const auto XR = static_cast<size_t>(Ac8bInternalVariables::XR);
        const auto XD = static_cast<size_t>(Ac8bInternalVariables::XD);
        const auto VR = static_cast<size_t>(Ac8bInternalVariables::VR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XR] = true;
        tag_[XD] = true;
        tag_[VR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac8b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac8b<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Ac8bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Ac8bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ac8bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ac8bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ac8bExternalVariables::VOEL);

        ws_indices_[IFD]  = ports_.in.template get<Ac8bSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Ac8bSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Ac8bSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Ac8bSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Ac8bSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac8b<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Ac8bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Ac8bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ac8bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ac8bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ac8bExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ports_.in.template get<Ac8bSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<Ac8bSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Ac8bSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Ac8bSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Ac8bSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Ac8b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac8b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Ac8bInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac8bInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Ac8bInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Ac8bInternalVariables::XD);
        const auto VR    = static_cast<size_t>(Ac8bInternalVariables::VR);
        const auto VPID  = static_cast<size_t>(Ac8bInternalVariables::VPID);
        const auto VFE   = static_cast<size_t>(Ac8bInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac8bInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac8bInternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(Ac8bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Ac8bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ac8bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ac8bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ac8bExternalVariables::VOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xr    = y[XR];
        const ScalarT xd    = y[XD];
        const ScalarT vr    = y[VR];
        const ScalarT vpid  = y[VPID];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xd_dot = yp[XD];
        const ScalarT vr_dot = yp[VR];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ev   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        const ScalarT upid = Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);

        f[VE]    = -ve_dot + awfe(ve, vfe, (vr - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vpidmin_, Vpidmax_);
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[VR]    = -vr_dot + Math::antiwindup(vr, (Ka_ * vpid - vr) / Ta_, Vrmin_, Vrmax_);
        f[VPID]  = -vpid + Math::clamp(upid, Vpidmin_, Vpidmax_);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
        f[EFD]   = -efd + vrect;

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
      __attribute__((always_inline)) inline scalar_type Ac8b<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Ac8b<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Ac8b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac8b");
        const Model::ParameterReader    reader(data, "Ac8b");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_   = initial_values.readReal(InitialValue::ve).value_or(ve_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_      = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_     = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_     = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_     = reader.readReal(Params::Kdr).value_or(Kdr_);
        Tdr_     = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Vpidmax_ = reader.readReal(Params::Vpidmax).value_or(Vpidmax_);
        Vpidmin_ = reader.readReal(Params::Vpidmin).value_or(Vpidmin_);
        Ka_      = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_   = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_   = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kc_      = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_      = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_      = reader.readReal(Params::Ke).value_or(Ke_);
        Te_      = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_  = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_   = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_      = reader.readReal(Params::E1).value_or(E1_);
        SE1_     = reader.readReal(Params::SE1).value_or(SE1_);
        E2_      = reader.readReal(Params::E2).value_or(E2_);
        SE2_     = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac8b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac8bInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ac8bInternalVariables::VE)]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[static_cast<size_t>(Ac8bInternalVariables::VPID)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ac8bInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac8bInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac8b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac8b: Tr, Tdr, Ta, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac8b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tdr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tdr_ = std::max(Tdr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);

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
      scalar_type& Ac8b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac8b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
