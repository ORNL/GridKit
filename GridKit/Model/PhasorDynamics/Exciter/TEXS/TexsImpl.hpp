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
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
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

        if (!this->verifyAndLog())
        {
          Log::error() << "Texs: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<TexsSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<TexsSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT xg   = Kg_ * ifd;
        const ScalarT ev   = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, -ViMax_, ViMax_);
        vsrc_              = static_cast<RealT>(ec);
        const ScalarT vr   = (efd + Xc_ * ifd) / ec;
        const ScalarT vpid = (vr + Km_ * xg) / (Kff_ + Km_);

        y[XG]   = xg;
        y[VC]   = ec;
        y[XD]   = ev;
        y[XI]   = vpid - Kvp_ * ev;
        y[EV]   = ev;
        y[VPID] = vpid;
        y[VA]   = vr;
        y[VR]   = vr;
        y[EFD]  = efd_;

        ports_.in.template get<TexsSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<TexsSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<TexsSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<TexsSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<TexsSignalInputs::voel>().writeValue(ScalarT{voel_});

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
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(TexsExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(TexsExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(TexsExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(TexsExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(TexsExternalVariables::VOEL);

        ws_indices_[IFD]  = ports_.in.template get<TexsSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<TexsSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<TexsSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<TexsSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<TexsSignalInputs::voel>().signalVariableIndex();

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

        ws[IFD]  = ports_.in.template get<TexsSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<TexsSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<TexsSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<TexsSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<TexsSignalInputs::voel>().readSignal();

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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Texs");
        const Model::ParameterReader    reader(data, "Texs");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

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
