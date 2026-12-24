/**
 * @file Esst6bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST6B exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST6B/Esst6b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST6B/Esst6bData.hpp>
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
       * @brief Construct a ESST6B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst6b<scalar_type, index_type>::Esst6b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst6bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst6b<scalar_type, index_type>::~Esst6b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst6bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst6bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst6bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST6B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst6b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst6b");

        bus_ports_.verify(checks);

        checks.check(Kpa_ > ZERO<RealT> && Kia_ > ZERO<RealT>, "Kpa and Kia must be positive");
        checks.check(Kff_ + Km_ > ZERO<RealT>, "Kff and Km must not both be zero");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(Klr_ == ZERO<RealT> || ports_.in.template get<Esst6bSignalInputs::ifd>().connected(), "ifd signal is required when Klr is nonzero");
        checks.check(ports_.out.template get<Esst6bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst6bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst6bSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Esst6bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst6bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst6bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esst6bSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(Esst6bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst6bInternalVariables::VC);
        const auto XI  = static_cast<size_t>(Esst6bInternalVariables::XI);
        const auto XD  = static_cast<size_t>(Esst6bInternalVariables::XD);
        const auto VG  = static_cast<size_t>(Esst6bInternalVariables::VG);
        const auto EP  = static_cast<size_t>(Esst6bInternalVariables::EP);
        const auto VA  = static_cast<size_t>(Esst6bInternalVariables::VA);
        const auto VR  = static_cast<size_t>(Esst6bInternalVariables::VR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Esst6b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Esst6bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        const ScalarT ev  = vref - ec - oel1_ * voel;
        const ScalarT vhv = ev + vuel_on_ * (Math::max(Kpa_ * ev, Kpa_ * vuel) / Kpa_ - ev);
        const ScalarT ep  = vhv + vs - oel2_ * voel;
        const ScalarT vb  = ONE<RealT> + vt_on_ * (ec - ONE<RealT>);
        const ScalarT vr  = efd / vb;
        const ScalarT vg  = Kg_ * vr * vb;
        const ScalarT va  = (vr + Km_ * vg) / (Kff_ + Km_);

        y[EFD] = efd_;
        y[VC]  = ec;
        y[XI]  = va;
        y[XD]  = ep;
        y[VG]  = vg;
        y[EP]  = ep;
        y[VA]  = va;
        y[VR]  = vr;

        ports_.in.template get<Esst6bSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Esst6bSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Esst6bSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Esst6bSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Esst6bSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Esst6b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Esst6bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst6bInternalVariables::VC);
        const auto XI  = static_cast<size_t>(Esst6bInternalVariables::XI);
        const auto XD  = static_cast<size_t>(Esst6bInternalVariables::XD);
        const auto VG  = static_cast<size_t>(Esst6bInternalVariables::VG);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[XI]  = true;
        tag_[XD]  = true;
        tag_[VG]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Esst6bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst6bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst6bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst6bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst6bExternalVariables::VOEL);

        ws_indices_[IFD]  = ports_.in.template get<Esst6bSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Esst6bSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Esst6bSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Esst6bSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Esst6bSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Esst6bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst6bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst6bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst6bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst6bExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ports_.in.template get<Esst6bSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<Esst6bSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Esst6bSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Esst6bSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Esst6bSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Esst6b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst6b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(Esst6bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst6bInternalVariables::VC);
        const auto XI  = static_cast<size_t>(Esst6bInternalVariables::XI);
        const auto XD  = static_cast<size_t>(Esst6bInternalVariables::XD);
        const auto VG  = static_cast<size_t>(Esst6bInternalVariables::VG);
        const auto EP  = static_cast<size_t>(Esst6bInternalVariables::EP);
        const auto VA  = static_cast<size_t>(Esst6bInternalVariables::VA);
        const auto VR  = static_cast<size_t>(Esst6bInternalVariables::VR);

        const auto IFD  = static_cast<size_t>(Esst6bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst6bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst6bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst6bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst6bExternalVariables::VOEL);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT xi  = y[XI];
        const ScalarT xd  = y[XD];
        const ScalarT vg  = y[VG];
        const ScalarT ep  = y[EP];
        const ScalarT va  = y[VA];
        const ScalarT vr  = y[VR];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xd_dot  = yp[XD];
        const ScalarT vg_dot  = yp[VG];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ev   = vref - vc - oel1_ * voel;
        const ScalarT vhv  = ev + vuel_on_ * (Math::max(Kpa_ * ev, Kpa_ * vuel) / Kpa_ - ev);
        const ScalarT vpid = Kpa_ * ep + xi + Kda_ / Tda_ * (ep - xd);
        const ScalarT vm   = Math::clamp(Kff_ * va + Km_ * (va - vg), Vrmin_, Vrmax_);
        const ScalarT vlr  = Math::max(Klr_ * (Kcl_ * Ilr_ - ifd), Vrmin_);
        const ScalarT vb   = ONE<RealT> + vt_on_ * (ec - ONE<RealT>);

        f[EFD] = -efd_dot + (vr * vb - efd) / Ts_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XI]  = -xi_dot + Math::antiwindup(vpid, Kia_ * ep, VaMin_, VaMax_);
        f[XD]  = -xd_dot + (ep - xd) / Tda_;
        f[VG]  = -vg_dot + (Kg_ * vr * vb - vg) / Tg_;
        f[EP]  = -ep + vhv + vs - oel2_ * voel;
        f[VA]  = -va + Math::clamp(vpid, VaMin_, VaMax_);
        f[VR]  = -vr + vm + lr_on_ * (Math::min(vm, vlr) - vm);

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
      void Esst6b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst6b");
        const Model::ParameterReader    reader(data, "Esst6b");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_    = reader.readReal(Params::Kia).value_or(Kia_);
        Kda_    = reader.readReal(Params::Kda).value_or(Kda_);
        Tda_    = reader.readNonNegative(Params::Tda).value_or(Tda_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kff_    = reader.readNonNegative(Params::Kff).value_or(Kff_);
        Km_     = reader.readNonNegative(Params::Km).value_or(Km_);
        Kg_     = reader.readReal(Params::Kg).value_or(Kg_);
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        VRMult_ = reader.readBool(Params::VRMult).value_or(VRMult_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        Ilr_    = reader.readReal(Params::Ilr).value_or(Ilr_);
        Kcl_    = reader.readReal(Params::Kcl).value_or(Kcl_);
        Klr_    = reader.readNonNegative(Params::Klr).value_or(Klr_);
        Ts_     = reader.readNonNegative(Params::Ts).value_or(Ts_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst6b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst6bInternalVariables::EFD)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Esst6bInternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esst6bInternalVariables::VR)]; });
        monitor_->set(Variable::vg, [this]
                      { return y_.getData()[static_cast<size_t>(Esst6bInternalVariables::VG)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst6b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst6b: Tr, Tda, Tg, and Ts below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst6b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tda_ < TIME_CONSTANT_MINIMUM || Tg_ < TIME_CONSTANT_MINIMUM || Ts_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tda_ = std::max(Tda_, TIME_CONSTANT_MINIMUM);
        Tg_  = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Ts_  = std::max(Ts_, TIME_CONSTANT_MINIMUM);

        if (VRMult_)
        {
          vt_on_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (Klr_ != ZERO<RealT>)
        {
          lr_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst6b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst6b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
