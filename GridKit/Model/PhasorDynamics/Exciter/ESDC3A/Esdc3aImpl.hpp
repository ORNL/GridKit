/**
 * @file Esdc3aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESDC3A exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC3A/Esdc3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC3A/Esdc3aData.hpp>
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
       * @brief Construct a ESDC3A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esdc3a<scalar_type, index_type>::Esdc3a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esdc3aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esdc3a<scalar_type, index_type>::~Esdc3a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esdc3aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esdc3aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esdc3aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESDC3A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc3a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc3a");

        bus_ports_.verify(checks);

        checks.check(Trh_ > ZERO<RealT>, "Trh must be positive");
        checks.check(Kv_ > ZERO<RealT>, "Kv must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(!Spdmlt_ || ports_.in.template get<Esdc3aSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Esdc3aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esdc3aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esdc3aSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Esdc3aSignalInputs::vref>("vref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::initialize()
      {
        const auto VE  = static_cast<size_t>(Esdc3aInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Esdc3aInternalVariables::VC);
        const auto VRH = static_cast<size_t>(Esdc3aInternalVariables::VRH);
        const auto EV  = static_cast<size_t>(Esdc3aInternalVariables::EV);
        const auto VR  = static_cast<size_t>(Esdc3aInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Esdc3aInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Esdc3a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT omega{speed_};
        const ScalarT vref{vref_};

        const ScalarT ev    = vref - ec;
        const ScalarT ve    = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT vr    = Ke_ * ve + SB_ * Math::qramp(ve - SA_);
        const ScalarT lower = Math::below(ev, -Kv_);
        const ScalarT raise = Math::above(ev, Kv_);

        y[VE]  = ve;
        y[VC]  = ec;
        y[VRH] = (vr - raise * Vrmax_ - lower * Vrmin_) / (ONE<RealT> - raise - lower);
        y[EV]  = ev;
        y[VR]  = vr;
        y[EFD] = efd_;

        ports_.in.template get<Esdc3aSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Esdc3aSignalInputs::vref>().writeValue(ScalarT{vref_});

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
      int Esdc3a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(Esdc3aInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Esdc3aInternalVariables::VC);
        const auto VRH = static_cast<size_t>(Esdc3aInternalVariables::VRH);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VRH] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Esdc3aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc3aExternalVariables::VREF);

        ws_indices_[OMEGA] = ports_.in.template get<Esdc3aSignalInputs::speed>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<Esdc3aSignalInputs::vref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Esdc3aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc3aExternalVariables::VREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Esdc3aSignalInputs::speed>().readSignal();
        ws[VREF]  = ports_.in.template get<Esdc3aSignalInputs::vref>().readSignal();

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
      const Model::VariableMonitorBase* Esdc3a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esdc3a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE  = static_cast<size_t>(Esdc3aInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Esdc3aInternalVariables::VC);
        const auto VRH = static_cast<size_t>(Esdc3aInternalVariables::VRH);
        const auto EV  = static_cast<size_t>(Esdc3aInternalVariables::EV);
        const auto VR  = static_cast<size_t>(Esdc3aInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Esdc3aInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Esdc3aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Esdc3aExternalVariables::VREF);

        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT vrh = y[VRH];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vrh_dot = yp[VRH];

        const ScalarT omega = ws[OMEGA];
        const ScalarT vref  = ws[VREF];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT raise = Math::above(ev, Kv_);
        const ScalarT lower = Math::below(ev, -Kv_);
        const ScalarT fe    = (vr - Ke_ * ve - SB_ * Math::qramp(ve - SA_)) / Te_;

        f[VE]  = -ve_dot + fe + lim_on_ * (awmin(ve, fe, ZERO<RealT>) - fe);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VRH] = -vrh_dot + Math::antiwindup(vrh, (Vrmax_ - Vrmin_) / (Kv_ * Trh_) * Math::clamp(ev, -Kv_, Kv_), Vrmin_, Vrmax_);
        f[EV]  = -ev + vref - vc;
        f[VR]  = -vr + vrh + raise * (Vrmax_ - vrh) + lower * (Vrmin_ - vrh);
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
      __attribute__((always_inline)) inline scalar_type Esdc3a<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
      {
        const ScalarT above = Math::above(x, xmin);
        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Esdc3a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esdc3a");
        const Model::ParameterReader    reader(data, "Esdc3a");

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Trh_    = reader.readReal(Params::Trh).value_or(Trh_);
        Kv_     = reader.readReal(Params::Kv).value_or(Kv_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);
        exclim_ = reader.readBool(Params::exclim).value_or(exclim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esdc3a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc3aInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc3aInternalVariables::VE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc3aInternalVariables::VR)]; });
        monitor_->set(Variable::vrh, [this]
                      { return y_.getData()[static_cast<size_t>(Esdc3aInternalVariables::VRH)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esdc3a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esdc3a: Tr and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esdc3a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);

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
      scalar_type& Esdc3a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esdc3a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
