/**
 * @file Esdc2aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESDC2A exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC2A/Esdc2a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC2A/Esdc2aData.hpp>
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
       * @brief Construct a ESDC2A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esdc2a<scalar_type, index_type>::Esdc2a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esdc2aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esdc2a<scalar_type, index_type>::~Esdc2a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esdc2a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esdc2a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esdc2aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esdc2aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esdc2aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESDC2A configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc2a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc2a");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(!Spdmlt_ || ports_.in.template get<Esdc2aSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Esdc2aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esdc2aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esdc2aSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Esdc2aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esdc2aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esdc2aSignalInputs::vuel>("vuel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esdc2a<scalar_type, index_type>::initialize()
      {
        const auto VE  = static_cast<size_t>(Esdc2aInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Esdc2aInternalVariables::VC);
        const auto XA  = static_cast<size_t>(Esdc2aInternalVariables::XA);
        const auto VF  = static_cast<size_t>(Esdc2aInternalVariables::VF);
        const auto XLL = static_cast<size_t>(Esdc2aInternalVariables::XLL);
        const auto VLL = static_cast<size_t>(Esdc2aInternalVariables::VLL);
        const auto VHV = static_cast<size_t>(Esdc2aInternalVariables::VHV);
        const auto VR  = static_cast<size_t>(Esdc2aInternalVariables::VR);
        const auto SE  = static_cast<size_t>(Esdc2aInternalVariables::SE);
        const auto VFE = static_cast<size_t>(Esdc2aInternalVariables::VFE);
        const auto EFD = static_cast<size_t>(Esdc2aInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esdc2a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Esdc2aSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT vs    = static_cast<RealT>(vs_set_);
        const RealT vuel  = static_cast<RealT>(vuel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(omega) && std::isfinite(vs) && std::isfinite(vuel);
        if (!ret)
        {
          Log::error() << "Esdc2a: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esdc2a: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT ve = efd / (ONE<RealT> + spd_on_ * omega);

        ret = !exclim_ || ve >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esdc2a: initial exciter voltage is below its limit\n";
          return 1;
        }

        const RealT se  = SB_ * Math::qramp(ve - SA_);
        const RealT vfe = Ke_ * ve + se;
        const RealT vr  = vfe;

        ret = vr > ec * Vrmin_ && vr < ec * Vrmax_;
        if (!ret)
        {
          Log::error() << "Esdc2a: initial regulator output is outside the limits\n";
          return 1;
        }

        const RealT xa     = inverseClamp(vr, ec * Vrmin_, ec * Vrmax_);
        const RealT vhv    = xa / Ka_;
        const RealT uel_on = (ONE<RealT> - uel_sum_) * vuel_on_;

        ret = uel_on == ZERO<RealT> || vhv > vuel;
        if (!ret)
        {
          Log::error() << "Esdc2a: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vll = inverseMax(Ka_ * vhv, Ka_ * vuel, uel_on) / Ka_;
        const RealT ev  = vll;
        const RealT xll = ev;
        const RealT vf  = ZERO<RealT>;
        const RealT vc  = ec;

        y[VE]  = ve;
        y[VC]  = vc;
        y[XA]  = xa;
        y[VF]  = vf;
        y[XLL] = xll;
        y[VLL] = vll;
        y[VHV] = vhv;
        y[VR]  = vr;
        y[SE]  = se;
        y[VFE] = vfe;

        vref_set_ = ev + vc + vf - vs - uel_sum_ * vuel;
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vref>())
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
      int Esdc2a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(Esdc2aInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Esdc2aInternalVariables::VC);
        const auto XA  = static_cast<size_t>(Esdc2aInternalVariables::XA);
        const auto VF  = static_cast<size_t>(Esdc2aInternalVariables::VF);
        const auto XLL = static_cast<size_t>(Esdc2aInternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XA]  = true;
        tag_[VF]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esdc2a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esdc2a<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Esdc2aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc2aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esdc2aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esdc2aExternalVariables::VUEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esdc2a<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Esdc2aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc2aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esdc2aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esdc2aExternalVariables::VUEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[VREF]  = vref_set_;
        ws[VS]    = vs_set_;
        ws[VUEL]  = vuel_set_;

        if (auto port = ports_.in.template get<Esdc2aSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esdc2aSignalInputs::vuel>())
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
      const Model::VariableMonitorBase* Esdc2a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esdc2a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE  = static_cast<size_t>(Esdc2aInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Esdc2aInternalVariables::VC);
        const auto XA  = static_cast<size_t>(Esdc2aInternalVariables::XA);
        const auto VF  = static_cast<size_t>(Esdc2aInternalVariables::VF);
        const auto XLL = static_cast<size_t>(Esdc2aInternalVariables::XLL);
        const auto VLL = static_cast<size_t>(Esdc2aInternalVariables::VLL);
        const auto VHV = static_cast<size_t>(Esdc2aInternalVariables::VHV);
        const auto VR  = static_cast<size_t>(Esdc2aInternalVariables::VR);
        const auto SE  = static_cast<size_t>(Esdc2aInternalVariables::SE);
        const auto VFE = static_cast<size_t>(Esdc2aInternalVariables::VFE);
        const auto EFD = static_cast<size_t>(Esdc2aInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Esdc2aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc2aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esdc2aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esdc2aExternalVariables::VUEL);

        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT xa  = y[XA];
        const ScalarT vf  = y[VF];
        const ScalarT xll = y[XLL];
        const ScalarT vll = y[VLL];
        const ScalarT vhv = y[VHV];
        const ScalarT vr  = y[VR];
        const ScalarT se  = y[SE];
        const ScalarT vfe = y[VFE];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT vf_dot  = yp[VF];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT omega = ws[OMEGA];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ev    = vref + vs + uel_sum_ * vuel - vc - vf;
        const ScalarT fe    = (vr - vfe) / Te_;
        const ScalarT felim = fe + lim_on_ * (awmin(ve, fe, ZERO<RealT>) - fe);

        f[VE]  = -ve_dot + felim;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XA]  = -xa_dot + awmoving(xa, (Ka_ * vhv - xa) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[VF]  = -vf_dot + (Kf_ * felim - vf) / Tf1_;
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[VLL] = -vll + Math::leadlag(ev, xll, Tc_, Tb_);
        f[VHV] = -vhv + vll + (ONE<RealT> - uel_sum_) * vuel_on_ * (Math::max(Ka_ * vll, Ka_ * vuel) / Ka_ - vll);
        f[VR]  = -vr + Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        f[SE]  = -se + SB_ * Math::qramp(ve - SA_);
        f[VFE] = -vfe + Ke_ * ve + se;
        f[EFD] = -efd + (ONE<RealT> + spd_on_ * omega) * ve;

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
      __attribute__((always_inline)) inline scalar_type Esdc2a<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
      {
        const ScalarT above = Math::above(x, xmin);
        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Esdc2a<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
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
      typename Esdc2a<scalar_type, index_type>::RealT Esdc2a<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Esdc2a<scalar_type, index_type>::RealT Esdc2a<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Esdc2a<scalar_type, index_type>::RealT Esdc2a<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      void Esdc2a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esdc2a");

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        exclim_ = reader.readBool(Params::exclim).value_or(exclim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esdc2a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc2aInternalVariables::EFD)]; });
        monitor_->set(Variable::vc, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc2aInternalVariables::VC)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc2aInternalVariables::VR)]; });
        monitor_->set(Variable::vf, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc2aInternalVariables::VF)]; });
        monitor_->set(Variable::se, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc2aInternalVariables::SE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc2aInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esdc2a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esdc2a: Tr, Ta, Tb, Te, and Tf1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esdc2a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf1_ < TIME_CONSTANT_MINIMUM)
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
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM);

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

        if (UEL_ >= static_cast<IdxT>(2))
        {
          uel_sum_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
        if (exclim_)
        {
          lim_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esdc2a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esdc2a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
