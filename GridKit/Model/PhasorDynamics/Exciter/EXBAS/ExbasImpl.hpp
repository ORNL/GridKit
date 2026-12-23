/**
 * @file ExbasImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXBAS exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/EXBAS/Exbas.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBAS/ExbasData.hpp>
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
       * @brief Construct a EXBAS exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exbas<scalar_type, index_type>::Exbas(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<ExbasInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exbas<scalar_type, index_type>::~Exbas()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(ExbasInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<ExbasExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ExbasSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXBAS configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exbas<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exbas");

        bus_ports_.verify(checks);

        checks.check(Kp_ != ZERO<RealT> || Ki_ != ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<ExbasSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<ExbasSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<ExbasSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<ExbasSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<ExbasSignalInputs::vref>("vref");
        check_attached_signal.template operator()<ExbasSignalInputs::vs>("vs");
        check_attached_signal.template operator()<ExbasSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<ExbasSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::initialize()
      {
        const auto VE  = static_cast<size_t>(ExbasInternalVariables::VE);
        const auto VC  = static_cast<size_t>(ExbasInternalVariables::VC);
        const auto VR  = static_cast<size_t>(ExbasInternalVariables::VR);
        const auto XI  = static_cast<size_t>(ExbasInternalVariables::XI);
        const auto XLL = static_cast<size_t>(ExbasInternalVariables::XLL);
        const auto XFL = static_cast<size_t>(ExbasInternalVariables::XFL);
        const auto XF  = static_cast<size_t>(ExbasInternalVariables::XF);
        const auto EV  = static_cast<size_t>(ExbasInternalVariables::EV);
        const auto EI  = static_cast<size_t>(ExbasInternalVariables::EI);
        const auto VPI = static_cast<size_t>(ExbasInternalVariables::VPI);
        const auto VFE = static_cast<size_t>(ExbasInternalVariables::VFE);
        const auto EFD = static_cast<size_t>(ExbasInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Exbas: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<ExbasSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ExbasSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ExbasSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<ExbasSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT ifd  = static_cast<RealT>(ifd_set_);
        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Exbas: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Exbas: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = efd > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Exbas: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(efd, Kc_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const RealT vr  = vfe;

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Exbas: initial bridge output is outside the limits\n";
          return 1;
        }

        const RealT xfl             = vr;
        const RealT xf              = vr;
        const RealT vpi             = vr / Ka_;
        const RealT xll             = vpi;
        RealT       regulator_input = ZERO<RealT>;
        if (Ki_ == ZERO<RealT>)
        {
          regulator_input = vpi / Kp_;
        }
        const RealT ei = regulator_input;
        const RealT xi = vpi - Kp_ * ei;
        const RealT ev = ei - vs;
        const RealT vc = ec;

        y[VE]  = ve;
        y[VC]  = vc;
        y[VR]  = vr;
        y[XI]  = xi;
        y[XLL] = xll;
        y[XFL] = xfl;
        y[XF]  = xf;
        y[EV]  = ev;
        y[EI]  = ei;
        y[VPI] = vpi;
        y[VFE] = vfe;

        vref_set_ = ev + vc - vuel_on_ * vuel - voel_on_ * voel;
        if (auto port = ports_.in.template get<ExbasSignalInputs::vref>())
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
      int Exbas<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(ExbasInternalVariables::VE);
        const auto VC  = static_cast<size_t>(ExbasInternalVariables::VC);
        const auto VR  = static_cast<size_t>(ExbasInternalVariables::VR);
        const auto XI  = static_cast<size_t>(ExbasInternalVariables::XI);
        const auto XLL = static_cast<size_t>(ExbasInternalVariables::XLL);
        const auto XFL = static_cast<size_t>(ExbasInternalVariables::XFL);
        const auto XF  = static_cast<size_t>(ExbasInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XI]  = true;
        tag_[XLL] = true;
        tag_[XFL] = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(ExbasExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(ExbasExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(ExbasExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(ExbasExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(ExbasExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<ExbasSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(ExbasExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(ExbasExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(ExbasExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(ExbasExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(ExbasExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<ExbasSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ExbasSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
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
      const Model::VariableMonitorBase* Exbas<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exbas<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE  = static_cast<size_t>(ExbasInternalVariables::VE);
        const auto VC  = static_cast<size_t>(ExbasInternalVariables::VC);
        const auto VR  = static_cast<size_t>(ExbasInternalVariables::VR);
        const auto XI  = static_cast<size_t>(ExbasInternalVariables::XI);
        const auto XLL = static_cast<size_t>(ExbasInternalVariables::XLL);
        const auto XFL = static_cast<size_t>(ExbasInternalVariables::XFL);
        const auto XF  = static_cast<size_t>(ExbasInternalVariables::XF);
        const auto EV  = static_cast<size_t>(ExbasInternalVariables::EV);
        const auto EI  = static_cast<size_t>(ExbasInternalVariables::EI);
        const auto VPI = static_cast<size_t>(ExbasInternalVariables::VPI);
        const auto VFE = static_cast<size_t>(ExbasInternalVariables::VFE);
        const auto EFD = static_cast<size_t>(ExbasInternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(ExbasExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(ExbasExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(ExbasExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(ExbasExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(ExbasExternalVariables::VOEL);

        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xi  = y[XI];
        const ScalarT xll = y[XLL];
        const ScalarT xfl = y[XFL];
        const ScalarT xf  = y[XF];
        const ScalarT ev  = y[EV];
        const ScalarT ei  = y[EI];
        const ScalarT vpi = y[VPI];
        const ScalarT vfe = y[VFE];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xfl_dot = yp[XFL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vfl = Math::leadlag(vr, xfl, Tf1_, Tf2_);
        const ScalarT vf  = Kf_ / Tf_ * (vfl - xf);

        f[VE]  = -ve_dot + (vr - vfe) / Te_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * Math::leadlag(vpi, xll, Tc_, Tb_) - vr) / Ta_, Vrmin_, Vrmax_);
        f[XI]  = -xi_dot + Ki_ * ei;
        f[XLL] = -xll_dot + (vpi - xll) / Tb_;
        f[XFL] = -xfl_dot + (vr - xfl) / Tf2_;
        f[XF]  = -xf_dot + (vfl - xf) / Tf_;
        f[EV]  = -ev + vref + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[EI]  = -ei + ev + vs - vf;
        f[VPI] = -vpi + Kp_ * ei + xi;
        f[VFE] = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD] = -efd + ve * rectifier(Kc_ * ifd / ve);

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
      __attribute__((always_inline)) inline scalar_type Exbas<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Exbas<scalar_type, index_type>::RealT Exbas<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Exbas<scalar_type, index_type>::RealT Exbas<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
      {
        const RealT upper = std::max(static_cast<RealT>(3.0) * target, static_cast<RealT>(1.5) * drop);
        return bisect(std::max(target, drop), upper, [target, drop](RealT v)
                      { return v * static_cast<RealT>(rectifier(static_cast<ScalarT>(drop / v))) - target; });
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Exbas<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Exbas");

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kp_    = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_    = reader.readReal(Params::Ki).value_or(Ki_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tf1_   = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_   = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_    = reader.readReal(Params::Kd).value_or(Kd_);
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
      void Exbas<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(ExbasInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(ExbasInternalVariables::VE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(ExbasInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(ExbasInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exbas<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exbas: Tr, Ta, Tb, Tf, Tf2, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exbas<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tf2_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tf2_ = std::max(Tf2_, TIME_CONSTANT_MINIMUM);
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
      scalar_type& Exbas<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exbas<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
