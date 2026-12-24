/**
 * @file BpafhImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAFH exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFH/Bpafh.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFH/BpafhData.hpp>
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
       * @brief Construct a BPAFH exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpafh<scalar_type, index_type>::Bpafh(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpafhInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpafh<scalar_type, index_type>::~Bpafh()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpafh<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpafh<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(BpafhInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<BpafhExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpafhSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAFH configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpafh<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpafh");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<BpafhSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check((Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<BpafhSignalInputs::ir>().connected() && ports_.in.template get<BpafhSignalInputs::ii>().connected()), "ir and ii signals are required when Rc or Xc is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<BpafhSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<BpafhSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpafhSignalInputs::ir>("ir");
        check_attached_signal.template operator()<BpafhSignalInputs::ii>("ii");
        check_attached_signal.template operator()<BpafhSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<BpafhSignalInputs::vref>("vref");
        check_attached_signal.template operator()<BpafhSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpafh<scalar_type, index_type>::initialize()
      {
        const auto VE  = static_cast<size_t>(BpafhInternalVariables::VE);
        const auto VC  = static_cast<size_t>(BpafhInternalVariables::VC);
        const auto VA  = static_cast<size_t>(BpafhInternalVariables::VA);
        const auto XLL = static_cast<size_t>(BpafhInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafhInternalVariables::XF);
        const auto EV  = static_cast<size_t>(BpafhInternalVariables::EV);
        const auto VR  = static_cast<size_t>(BpafhInternalVariables::VR);
        const auto VFE = static_cast<size_t>(BpafhInternalVariables::VFE);
        const auto EFD = static_cast<size_t>(BpafhInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Bpafh: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT efd{efd_};
        const ScalarT ve{ve_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT vn    = Kf_ * efd + (Kn_ - Kf_) * Math::ramp(efd - Efdn_);
        const ScalarT ev    = vref + vs - vcmp;
        const ScalarT va_in = Math::max(Ka_ * ev, Ka_ * Klv_ * (Vlv_ - efd));
        const ScalarT va{std::clamp(static_cast<RealT>(va_in), VaMin_, VaMax_)};

        y[VE]  = ve_;
        y[VC]  = vcmp;
        y[VA]  = va;
        y[XLL] = ev;
        y[XF]  = vn;
        y[EV]  = ev;
        y[VR]  = Kr_ * efd * va;
        y[VFE] = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        y[EFD] = efd_;

        ports_.in.template get<BpafhSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<BpafhSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<BpafhSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<BpafhSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<BpafhSignalInputs::vs>().writeValue(ScalarT{vs_});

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
      int Bpafh<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(BpafhInternalVariables::VE);
        const auto VC  = static_cast<size_t>(BpafhInternalVariables::VC);
        const auto VA  = static_cast<size_t>(BpafhInternalVariables::VA);
        const auto XLL = static_cast<size_t>(BpafhInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafhInternalVariables::XF);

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
      int Bpafh<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpafh<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(BpafhExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafhExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafhExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafhExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafhExternalVariables::VS);

        ws_indices_[IR]   = ports_.in.template get<BpafhSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<BpafhSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]  = ports_.in.template get<BpafhSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<BpafhSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<BpafhSignalInputs::vs>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpafh<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(BpafhExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafhExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafhExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafhExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafhExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<BpafhSignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<BpafhSignalInputs::ii>().readSignal();
        ws[IFD]  = ports_.in.template get<BpafhSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<BpafhSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<BpafhSignalInputs::vs>().readSignal();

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
      const Model::VariableMonitorBase* Bpafh<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpafh<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE  = static_cast<size_t>(BpafhInternalVariables::VE);
        const auto VC  = static_cast<size_t>(BpafhInternalVariables::VC);
        const auto VA  = static_cast<size_t>(BpafhInternalVariables::VA);
        const auto XLL = static_cast<size_t>(BpafhInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafhInternalVariables::XF);
        const auto EV  = static_cast<size_t>(BpafhInternalVariables::EV);
        const auto VR  = static_cast<size_t>(BpafhInternalVariables::VR);
        const auto VFE = static_cast<size_t>(BpafhInternalVariables::VFE);
        const auto EFD = static_cast<size_t>(BpafhInternalVariables::EFD);

        const auto IR   = static_cast<size_t>(BpafhExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafhExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafhExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafhExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafhExternalVariables::VS);

        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT va  = y[VA];
        const ScalarT xll = y[XLL];
        const ScalarT xf  = y[XF];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT vfe = y[VFE];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT va_dot  = yp[VA];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT vll   = Math::leadlag(ev, xll, Tc_, Tb_);
        const ScalarT va_in = Math::max(Ka_ * vll, Ka_ * Klv_ * (Vlv_ - efd));
        const ScalarT vn    = Kf_ * efd + (Kn_ - Kf_) * Math::ramp(efd - Efdn_);
        const ScalarT vf    = (vn - xf) / Tf_;

        f[VE]  = -ve_dot + awmin(ve, (vr - vfe) / Te_, ZERO<RealT>);
        f[VC]  = -vc_dot + (vcmp - vc) / Tr_;
        f[VA]  = -va_dot + Math::antiwindup(va, (va_in - va) / Ta_, VaMin_, VaMax_);
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[XF]  = -xf_dot + (vn - xf) / Tf_;
        f[EV]  = -ev + vref + vs - vc - vf;
        f[VR]  = -vr + Kr_ * efd * va;
        f[VFE] = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD] = -efd + ve * rectifier(Kc_ * ifd / ve);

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
      __attribute__((always_inline)) inline scalar_type Bpafh<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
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
      __attribute__((always_inline)) inline scalar_type Bpafh<scalar_type, index_type>::rectifier(ScalarT in)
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
      void Bpafh<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpafh");
        const Model::ParameterReader    reader(data, "Bpafh");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_   = initial_values.readReal(InitialValue::ve).value_or(ve_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Rc_    = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_    = reader.readReal(Params::Xc).value_or(Xc_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        VaMax_ = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_ = reader.readReal(Params::VaMin).value_or(VaMin_);
        Klv_   = reader.readNonNegative(Params::Klv).value_or(Klv_);
        Vlv_   = reader.readReal(Params::Vlv).value_or(Vlv_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kr_    = reader.readReal(Params::Kr).value_or(Kr_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Kn_    = reader.readReal(Params::Kn).value_or(Kn_);
        Efdn_  = reader.readReal(Params::Efdn).value_or(Efdn_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_    = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpafh<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(BpafhInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(BpafhInternalVariables::VE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(BpafhInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(BpafhInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpafh<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpafh: Tr, Tb, Ta, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpafh<scalar_type, index_type>::setDerivedParameters()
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
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafh<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafh<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
