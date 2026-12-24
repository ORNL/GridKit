/**
 * @file Exst1geImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXST1GE exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST1GE/Exst1ge.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST1GE/Exst1geData.hpp>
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
       * @brief Construct a EXST1GE exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exst1ge<scalar_type, index_type>::Exst1ge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exst1geInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exst1ge<scalar_type, index_type>::~Exst1ge()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Exst1geInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Exst1geExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exst1geSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXST1GE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exst1ge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exst1ge");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Xe_ == ZERO<RealT> && Klr_ == ZERO<RealT>) || ports_.in.template get<Exst1geSignalInputs::ifd>().connected(), "ifd signal is required when Kc, Xe, or Klr is nonzero");
        checks.check(ports_.out.template get<Exst1geSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Exst1geSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exst1geSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Exst1geSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Exst1geSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Exst1geSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Exst1geSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::initialize()
      {
        const auto VA   = static_cast<size_t>(Exst1geInternalVariables::VA);
        const auto VC   = static_cast<size_t>(Exst1geInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Exst1geInternalVariables::XLL);
        const auto XF   = static_cast<size_t>(Exst1geInternalVariables::XF);
        const auto XLL1 = static_cast<size_t>(Exst1geInternalVariables::XLL1);
        const auto VI   = static_cast<size_t>(Exst1geInternalVariables::VI);
        const auto EFD  = static_cast<size_t>(Exst1geInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Exst1ge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Exst1geSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Exst1geSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Exst1geSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Exst1geSignalInputs::voel>())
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
          Log::error() << "Exst1ge: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Exst1ge: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_max = ec * Vrmax_ - Kc_ * ifd;
        const RealT efd_min = ec * Vrmin_ - Kc_ * ifd;
        const RealT source  = efd + Xe_ * ifd;

        ret = source > efd_min && source < efd_max;
        if (!ret)
        {
          Log::error() << "Exst1ge: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT va = inverseClamp(source, efd_min, efd_max) + Math::ramp(Klr_ * (ifd - Ilr_));

        ret = va >= VaMin_ && va <= VaMax_;
        if (!ret)
        {
          Log::error() << "Exst1ge: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT vi = va / Ka_;

        ret = vi > ViMin_ && vi < ViMax_;
        if (!ret)
        {
          Log::error() << "Exst1ge: initial voltage error is outside the limits\n";
          return 1;
        }

        const RealT xll  = vi;
        const RealT xll1 = vi;
        const RealT xf   = va;
        const RealT vc   = ec;

        y[VA]   = va;
        y[VC]   = vc;
        y[XLL]  = xll;
        y[XF]   = xf;
        y[XLL1] = xll1;
        y[VI]   = vi;

        vref_set_ = inverseClamp(vi, ViMin_, ViMax_) + vc - vs - vuel_on_ * vuel - voel_on_ * voel;
        if (auto port = ports_.in.template get<Exst1geSignalInputs::vref>())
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
      int Exst1ge<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VA   = static_cast<size_t>(Exst1geInternalVariables::VA);
        const auto VC   = static_cast<size_t>(Exst1geInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Exst1geInternalVariables::XLL);
        const auto XF   = static_cast<size_t>(Exst1geInternalVariables::XF);
        const auto XLL1 = static_cast<size_t>(Exst1geInternalVariables::XLL1);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VA]   = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XF]   = true;
        tag_[XLL1] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Exst1geExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst1geExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst1geExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst1geExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst1geExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Exst1geSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Exst1geExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst1geExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst1geExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst1geExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst1geExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<Exst1geSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Exst1geSignalInputs::voel>())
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
      const Model::VariableMonitorBase* Exst1ge<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exst1ge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VA   = static_cast<size_t>(Exst1geInternalVariables::VA);
        const auto VC   = static_cast<size_t>(Exst1geInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Exst1geInternalVariables::XLL);
        const auto XF   = static_cast<size_t>(Exst1geInternalVariables::XF);
        const auto XLL1 = static_cast<size_t>(Exst1geInternalVariables::XLL1);
        const auto VI   = static_cast<size_t>(Exst1geInternalVariables::VI);
        const auto EFD  = static_cast<size_t>(Exst1geInternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(Exst1geExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst1geExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst1geExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst1geExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst1geExternalVariables::VOEL);

        const ScalarT va   = y[VA];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xf   = y[XF];
        const ScalarT xll1 = y[XLL1];
        const ScalarT vi   = y[VI];
        const ScalarT efd  = y[EFD];

        const ScalarT va_dot   = yp[VA];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xf_dot   = yp[XF];
        const ScalarT xll1_dot = yp[XLL1];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf   = Kf_ / Tf_ * (va - xf);
        const ScalarT vll  = Math::leadlag(vi, xll, Tc_, Tb_);
        const ScalarT vsum = va - Math::ramp(Klr_ * (ifd - Ilr_));

        f[VA]   = -va_dot + Math::antiwindup(va, (Ka_ * Math::leadlag(vll, xll1, Tc1_, Tb1_) - va) / Ta_, VaMin_, VaMax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (vi - xll) / Tb_;
        f[XF]   = -xf_dot + (va - xf) / Tf_;
        f[XLL1] = -xll1_dot + (vll - xll1) / Tb1_;
        f[VI]   = -vi + Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf, ViMin_, ViMax_);
        f[EFD]  = -efd + Math::clamp(vsum, ec * Vrmin_ - Kc_ * ifd, ec * Vrmax_ - Kc_ * ifd) - Xe_ * ifd;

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
      typename Exst1ge<scalar_type, index_type>::RealT Exst1ge<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Exst1ge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Exst1ge");

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_ = reader.readReal(Params::ViMin).value_or(ViMin_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        VaMax_ = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_ = reader.readReal(Params::VaMin).value_or(VaMin_);
        Xe_    = reader.readNonNegative(Params::Xe).value_or(Xe_);
        Ilr_   = reader.readReal(Params::Ilr).value_or(Ilr_);
        Klr_   = reader.readNonNegative(Params::Klr).value_or(Klr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exst1ge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Exst1geInternalVariables::EFD)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Exst1geInternalVariables::VA)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(Exst1geInternalVariables::VI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exst1ge<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exst1ge: Tr, Tb, Ta, Tf, and Tb1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exst1ge<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tb1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst1ge<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst1ge<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
