/**
 * @file TexsImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TEXS exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/Texs.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/TexsData.hpp>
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
       * @brief Construct a TEXS exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Texs<scalar_type, index_type>::Texs(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<TexsInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Texs<scalar_type, index_type>::~Texs()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(TexsInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<TexsExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<TexsSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the TEXS configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Texs<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Texs");

        bus_ports_.verify(checks);

        checks.check(Kvp_ != ZERO<RealT> || Kvi_ != ZERO<RealT>, "Kvp and Kvi must not both be zero");
        checks.check(ViMax_ > ZERO<RealT>, "ViMax must be positive");
        checks.check(Kff_ + Km_ > ZERO<RealT>, "the sum of Kff and Km must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(ports_.out.template get<TexsSignalOutputs::efd>().connected(), "efd output signal must be assigned");
        checks.check(ports_.in.template get<TexsSignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        auto check_attached_signal = [&]<TexsSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<TexsSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<TexsSignalInputs::vref>("vref");
        check_attached_signal.template operator()<TexsSignalInputs::vs>("vs");
        check_attached_signal.template operator()<TexsSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<TexsSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::initialize()
      {
        const auto XG   = static_cast<size_t>(TexsInternalVariables::XG);
        const auto VC   = static_cast<size_t>(TexsInternalVariables::VC);
        const auto XD   = static_cast<size_t>(TexsInternalVariables::XD);
        const auto XI   = static_cast<size_t>(TexsInternalVariables::XI);
        const auto EV   = static_cast<size_t>(TexsInternalVariables::EV);
        const auto VPID = static_cast<size_t>(TexsInternalVariables::VPID);
        const auto VA   = static_cast<size_t>(TexsInternalVariables::VA);
        const auto VR   = static_cast<size_t>(TexsInternalVariables::VR);
        const auto EFD  = static_cast<size_t>(TexsInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Texs: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<TexsSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<TexsSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<TexsSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<TexsSignalInputs::voel>())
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
          Log::error() << "Texs: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Texs: initial bus voltage must be nonzero\n";
          return 1;
        }

        vsrc_           = ec;
        const RealT vr  = (efd + Xc_ * ifd) / ec;
        const RealT vlr = Math::ramp(Klr_ * (Kcl_ * Ilr_ - ifd));

        ret = vr < vlr;
        if (!ret)
        {
          Log::error() << "Texs: field-current limiter gate is active at initialization\n";
          return 1;
        }

        const RealT va = inverseMin(vr, vlr, ONE<RealT>);

        ret = va > Vrmin_ && va < Vrmax_;
        if (!ret)
        {
          Log::error() << "Texs: initial converter control voltage is outside the limits\n";
          return 1;
        }

        const RealT xg   = Kg_ * ifd;
        const RealT vpid = (inverseClamp(va, Vrmin_, Vrmax_) + Km_ * xg) / (Kff_ + Km_);

        ret = vpid > Vrmin_ && vpid < Vrmax_;
        if (!ret)
        {
          Log::error() << "Texs: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT upi   = inverseClamp(vpid, Vrmin_, Vrmax_);
        RealT       error = ZERO<RealT>;
        if (Kvi_ == ZERO<RealT>)
        {
          error = upi / Kvp_;
        }
        const RealT ev = error;

        ret = std::abs(ev) < ViMax_;
        if (!ret)
        {
          Log::error() << "Texs: initial voltage error is outside the limits\n";
          return 1;
        }

        const RealT xi = upi - Kvp_ * ev;
        const RealT xd = ev;
        const RealT vc = ec;

        y[XG]   = xg;
        y[VC]   = vc;
        y[XD]   = xd;
        y[XI]   = xi;
        y[EV]   = ev;
        y[VPID] = vpid;
        y[VA]   = va;
        y[VR]   = vr;

        vref_set_ = inverseClamp(ev, -ViMax_, ViMax_) + vc - vs - vuel - voel;
        if (auto port = ports_.in.template get<TexsSignalInputs::vref>())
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
      int Texs<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XG = static_cast<size_t>(TexsInternalVariables::XG);
        const auto VC = static_cast<size_t>(TexsInternalVariables::VC);
        const auto XD = static_cast<size_t>(TexsInternalVariables::XD);
        const auto XI = static_cast<size_t>(TexsInternalVariables::XI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XG] = true;
        tag_[VC] = true;
        tag_[XD] = true;
        tag_[XI] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(TexsExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(TexsExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(TexsExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(TexsExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(TexsExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<TexsSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(TexsExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(TexsExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(TexsExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(TexsExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(TexsExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<TexsSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TexsSignalInputs::voel>())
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
      const Model::VariableMonitorBase* Texs<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Texs<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XG   = static_cast<size_t>(TexsInternalVariables::XG);
        const auto VC   = static_cast<size_t>(TexsInternalVariables::VC);
        const auto XD   = static_cast<size_t>(TexsInternalVariables::XD);
        const auto XI   = static_cast<size_t>(TexsInternalVariables::XI);
        const auto EV   = static_cast<size_t>(TexsInternalVariables::EV);
        const auto VPID = static_cast<size_t>(TexsInternalVariables::VPID);
        const auto VA   = static_cast<size_t>(TexsInternalVariables::VA);
        const auto VR   = static_cast<size_t>(TexsInternalVariables::VR);
        const auto EFD  = static_cast<size_t>(TexsInternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(TexsExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(TexsExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(TexsExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(TexsExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(TexsExternalVariables::VOEL);

        const ScalarT xg   = y[XG];
        const ScalarT vc   = y[VC];
        const ScalarT xd   = y[XD];
        const ScalarT xi   = y[XI];
        const ScalarT ev   = y[EV];
        const ScalarT vpid = y[VPID];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT efd  = y[EFD];

        const ScalarT xg_dot = yp[XG];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xi_dot = yp[XI];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT upi = Kvp_ * ev + xi;
        const ScalarT vlr = Math::ramp(Klr_ * (Kcl_ * Ilr_ - ifd));

        f[XG]   = -xg_dot + (Kg_ * ifd - xg) / Tg_;
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XD]   = -xd_dot + (ev - xd) / Tvd_;
        f[XI]   = -xi_dot + Math::antiwindup(upi, Kvi_ * ev, Vrmin_, Vrmax_);
        f[EV]   = -ev + Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc, -ViMax_, ViMax_);
        f[VPID] = -vpid + Math::clamp(upi, Vrmin_, Vrmax_) + Kvd_ / Tvd_ * (ev - xd);
        f[VA]   = -va + Math::clamp(Kff_ * vpid + Km_ * (vpid - xg), Vrmin_, Vrmax_);
        f[VR]   = -vr + Math::min(va, vlr);
        f[EFD]  = -efd + (flag_on_ * ec + (ONE<RealT> - flag_on_) * vsrc_) * vr - Xc_ * ifd;

        return 0;
      }

      //
      //  Private methods
      //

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
      typename Texs<scalar_type, index_type>::RealT Texs<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Texs<scalar_type, index_type>::RealT Texs<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Texs<scalar_type, index_type>::RealT Texs<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Texs");

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kvp_   = reader.readReal(Params::Kvp).value_or(Kvp_);
        Kvi_   = reader.readReal(Params::Kvi).value_or(Kvi_);
        Kvd_   = reader.readReal(Params::Kvd).value_or(Kvd_);
        Tvd_   = reader.readNonNegative(Params::Tvd).value_or(Tvd_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        Kff_   = reader.readReal(Params::Kff).value_or(Kff_);
        Km_    = reader.readReal(Params::Km).value_or(Km_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kg_    = reader.readReal(Params::Kg).value_or(Kg_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Kcl_   = reader.readReal(Params::Kcl).value_or(Kcl_);
        Klr_   = reader.readReal(Params::Klr).value_or(Klr_);
        Ilr_   = reader.readReal(Params::Ilr).value_or(Ilr_);
        Xc_    = reader.readReal(Params::Xc).value_or(Xc_);
        Flag_  = reader.readBool(Params::Flag).value_or(Flag_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(TexsInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(TexsInternalVariables::VR)]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[static_cast<size_t>(TexsInternalVariables::VPID)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Texs: Tr, Tvd, and Tg below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tvd_ < TIME_CONSTANT_MINIMUM || Tg_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tvd_ = std::max(Tvd_, TIME_CONSTANT_MINIMUM);
        Tg_  = std::max(Tg_, TIME_CONSTANT_MINIMUM);

        if (Flag_)
        {
          flag_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Texs<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Texs<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
