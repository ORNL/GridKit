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
#include <numeric>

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
       * Operating-point feasibility is checked by initialize().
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
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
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

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpafh: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());

        if (auto port = ports_.in.template get<BpafhSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpafhSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpafhSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpafhSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir  = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii  = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT ifd = static_cast<RealT>(ifd_set_);
        const RealT vs  = static_cast<RealT>(vs_set_);

        ret = std::isfinite(efd) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(ifd) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Bpafh: initial values must be finite\n";
          return 1;
        }

        ret = efd > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Bpafh: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(efd, Kc_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const RealT vr  = vfe;
        const RealT va  = vr / (Kr_ * efd);

        ret = va >= VaMin_ && va <= VaMax_;
        if (!ret)
        {
          Log::error() << "Bpafh: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT limiter = Ka_ * Klv_ * (Vlv_ - efd);

        ret = va > limiter;
        if (!ret)
        {
          Log::error() << "Bpafh: minimum field-voltage limiter is active at initialization\n";
          return 1;
        }

        const RealT ev    = inverseMax(va, limiter, ONE<RealT>) / Ka_;
        const RealT xll   = ev;
        const RealT xf    = Kf_ * efd + (Kn_ - Kf_) * Math::ramp(efd - Efdn_);
        const RealT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const RealT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const RealT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const RealT vc    = vcmp;

        y[VE]  = ve;
        y[VC]  = vc;
        y[VA]  = va;
        y[XLL] = xll;
        y[XF]  = xf;
        y[EV]  = ev;
        y[VR]  = vr;
        y[VFE] = vfe;

        vref_set_ = ev + vc - vs;
        if (auto port = ports_.in.template get<BpafhSignalInputs::vref>())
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
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpafh<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(BpafhExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafhExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafhExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafhExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafhExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpafhSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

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

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<BpafhSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafhSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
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
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Bpafh<scalar_type, index_type>::RealT Bpafh<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
      }

      /**
       * @brief Solve the source voltage behind a loaded rectifier
       *
       * Used only by initialize(). Finds the voltage @f$V@f$ with @f$V F_\mathrm{ex}(D/V)@f$ equal to the target.
       *
       * @param[in] target Positive rectifier output voltage.
       * @param[in] drop Nonnegative commutation drop @f$D = K_C I_\mathrm{fd}@f$.
       * @return Source voltage.
       */
      template <typename scalar_type, typename index_type>
      typename Bpafh<scalar_type, index_type>::RealT Bpafh<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
      {
        const RealT upper = std::max(static_cast<RealT>(3.0) * target, static_cast<RealT>(1.5) * drop);
        return bisect(std::max(target, drop), upper, [target, drop](RealT v)
                      { return v * static_cast<RealT>(rectifier(static_cast<ScalarT>(drop / v))) - target; });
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
      typename Bpafh<scalar_type, index_type>::RealT Bpafh<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Bpafh<scalar_type, index_type>::RealT Bpafh<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      void Bpafh<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpafh");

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
