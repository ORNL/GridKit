/**
 * @file SexsgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SEXSGE exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXSGE/Sexsge.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXSGE/SexsgeData.hpp>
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
       * @brief Construct a SEXSGE exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Sexsge<scalar_type, index_type>::Sexsge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<SexsgeInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Sexsge<scalar_type, index_type>::~Sexsge()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(SexsgeInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<SexsgeExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<SexsgeSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the SEXSGE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Sexsge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Sexsge");

        bus_ports_.verify(checks);

        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Kc_ > ZERO<RealT>, "Kc must be positive");
        checks.check(Tc_ > ZERO<RealT>, "Tc must be positive");
        checks.check(Emin_ < Emax_, "Emin must be less than Emax");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        checks.check(ports_.out.template get<SexsgeSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<SexsgeSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<SexsgeSignalInputs::vref>("vref");
        check_attached_signal.template operator()<SexsgeSignalInputs::vs>("vs");
        check_attached_signal.template operator()<SexsgeSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<SexsgeSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::initialize()
      {
        const auto EFDP = static_cast<size_t>(SexsgeInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(SexsgeInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(SexsgeInternalVariables::XLL);
        const auto XI   = static_cast<size_t>(SexsgeInternalVariables::XI);
        const auto EV   = static_cast<size_t>(SexsgeInternalVariables::EV);
        const auto EFD  = static_cast<size_t>(SexsgeInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Sexsge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<SexsgeSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<SexsgeSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<SexsgeSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Sexsge: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Sexsge: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = efd > Efdmin_ && efd < Efdmax_;
        if (!ret)
        {
          Log::error() << "Sexsge: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT efdp = inverseClamp(efd, Efdmin_, Efdmax_);

        ret = efdp >= Emin_ && efdp <= Emax_;
        if (!ret)
        {
          Log::error() << "Sexsge: initial exciter lag output is outside the limits\n";
          return 1;
        }

        const RealT xi  = efdp / K_;
        const RealT ev  = ZERO<RealT>;
        const RealT xll = ev;
        const RealT vc  = ec;

        y[EFDP] = efdp;
        y[VC]   = vc;
        y[XLL]  = xll;
        y[XI]   = xi;
        y[EV]   = ev;

        vref_set_ = ev + vc - vs - vuel - voel;
        if (auto port = ports_.in.template get<SexsgeSignalInputs::vref>())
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
      int Sexsge<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFDP = static_cast<size_t>(SexsgeInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(SexsgeInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(SexsgeInternalVariables::XLL);
        const auto XI   = static_cast<size_t>(SexsgeInternalVariables::XI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XI]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(SexsgeExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SexsgeExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(SexsgeExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(SexsgeExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<SexsgeSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<SexsgeSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<SexsgeSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<SexsgeSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(SexsgeExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SexsgeExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(SexsgeExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(SexsgeExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<SexsgeSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<SexsgeSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<SexsgeSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<SexsgeSignalInputs::voel>())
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
      const Model::VariableMonitorBase* Sexsge<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Sexsge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFDP = static_cast<size_t>(SexsgeInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(SexsgeInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(SexsgeInternalVariables::XLL);
        const auto XI   = static_cast<size_t>(SexsgeInternalVariables::XI);
        const auto EV   = static_cast<size_t>(SexsgeInternalVariables::EV);
        const auto EFD  = static_cast<size_t>(SexsgeInternalVariables::EFD);

        const auto VREF = static_cast<size_t>(SexsgeExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SexsgeExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(SexsgeExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(SexsgeExternalVariables::VOEL);

        const ScalarT efdp = y[EFDP];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xi   = y[XI];
        const ScalarT ev   = y[EV];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xi_dot   = yp[XI];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vll = Math::leadlag(ev, xll, Ta_, Tb_);

        f[EFDP] = -efdp_dot + Math::antiwindup(efdp, (K_ * (Kc_ * vll + xi) - efdp) / Te_, Emin_, Emax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (ev - xll) / Tb_;
        f[XI]   = -xi_dot + Kc_ / Tc_ * vll;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[EFD]  = -efd + Math::clamp(efdp, Efdmin_, Efdmax_);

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
      typename Sexsge<scalar_type, index_type>::RealT Sexsge<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Sexsge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Sexsge");

        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        K_      = reader.readReal(Params::K).value_or(K_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Emin_   = reader.readReal(Params::Emin).value_or(Emin_);
        Emax_   = reader.readReal(Params::Emax).value_or(Emax_);
        Kc_     = reader.readReal(Params::Kc).value_or(Kc_);
        Tc_     = reader.readReal(Params::Tc).value_or(Tc_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Sexsge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(SexsgeInternalVariables::EFD)]; });
        monitor_->set(Variable::efdp, [this]
                      { return y_.getData()[static_cast<size_t>(SexsgeInternalVariables::EFDP)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Sexsge<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Sexsge: Tb, Te, and Tr below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Sexsge<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tb_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Sexsge<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Sexsge<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
