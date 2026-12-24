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
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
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

        if (!this->verifyAndLog())
        {
          Log::error() << "Exst1ge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exst1geSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exst1geSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT source = efd + Xe_ * ifd;
        const ScalarT va     = source + Math::ramp(Klr_ * (ifd - Ilr_));
        const ScalarT vi     = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, ViMin_, ViMax_);

        y[VA]   = va;
        y[VC]   = ec;
        y[XLL]  = vi;
        y[XF]   = va;
        y[XLL1] = vi;
        y[VI]   = vi;
        y[EFD]  = efd_;

        ports_.in.template get<Exst1geSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Exst1geSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Exst1geSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Exst1geSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Exst1geSignalInputs::voel>().writeValue(ScalarT{voel_});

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
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Exst1geExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst1geExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst1geExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst1geExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst1geExternalVariables::VOEL);

        ws_indices_[IFD]  = ports_.in.template get<Exst1geSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Exst1geSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Exst1geSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Exst1geSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Exst1geSignalInputs::voel>().signalVariableIndex();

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

        ws[IFD]  = ports_.in.template get<Exst1geSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<Exst1geSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Exst1geSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Exst1geSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Exst1geSignalInputs::voel>().readSignal();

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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Exst1ge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exst1ge");
        const Model::ParameterReader    reader(data, "Exst1ge");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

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
