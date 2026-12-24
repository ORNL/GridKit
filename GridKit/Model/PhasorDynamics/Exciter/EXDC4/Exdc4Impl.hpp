/**
 * @file Exdc4Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXDC4 exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC4/Exdc4.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC4/Exdc4Data.hpp>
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
       * @brief Construct a EXDC4 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exdc4<scalar_type, index_type>::Exdc4(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exdc4InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exdc4<scalar_type, index_type>::~Exdc4()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Exdc4InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Exdc4ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exdc4SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXDC4 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exdc4<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exdc4");

        bus_ports_.verify(checks);

        checks.check(Trh_ > ZERO<RealT>, "Trh must be positive");
        checks.check(Kv_ > ZERO<RealT>, "Kv must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Exdc4SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Exdc4SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exdc4SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Exdc4SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Exdc4SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Exdc4SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Exdc4SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::initialize()
      {
        const auto EFDP = static_cast<size_t>(Exdc4InternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Exdc4InternalVariables::VC);
        const auto VRH  = static_cast<size_t>(Exdc4InternalVariables::VRH);
        const auto EV   = static_cast<size_t>(Exdc4InternalVariables::EV);
        const auto VR   = static_cast<size_t>(Exdc4InternalVariables::VR);
        const auto EFD  = static_cast<size_t>(Exdc4InternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Exdc4: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT omega{speed_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exdc4SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exdc4SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT efdp = efd / (ONE<RealT> + omega);
        const ScalarT vr   = Ke_ * efdp + SB_ * Math::qramp(efdp - SA_);
        const ScalarT contact{Math::sigmoid(-Kv_)};

        y[EFDP] = efdp;
        y[VC]   = ec;
        y[VRH]  = (vr - contact * (Vrmax_ + Vrmin_)) / (ONE<RealT> - TWO<RealT> * contact);
        y[EV]   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        y[VR]   = vr;
        y[EFD]  = efd_;

        ports_.in.template get<Exdc4SignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Exdc4SignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Exdc4SignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Exdc4SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Exdc4SignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Exdc4<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFDP = static_cast<size_t>(Exdc4InternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Exdc4InternalVariables::VC);
        const auto VRH  = static_cast<size_t>(Exdc4InternalVariables::VRH);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VC]   = true;
        tag_[VRH]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Exdc4ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Exdc4ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exdc4ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exdc4ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exdc4ExternalVariables::VOEL);

        ws_indices_[OMEGA] = ports_.in.template get<Exdc4SignalInputs::speed>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<Exdc4SignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]    = ports_.in.template get<Exdc4SignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<Exdc4SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<Exdc4SignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Exdc4ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Exdc4ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exdc4ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exdc4ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exdc4ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Exdc4SignalInputs::speed>().readSignal();
        ws[VREF]  = ports_.in.template get<Exdc4SignalInputs::vref>().readSignal();
        ws[VS]    = ports_.in.template get<Exdc4SignalInputs::vs>().readSignal();
        ws[VUEL]  = ports_.in.template get<Exdc4SignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<Exdc4SignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Exdc4<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exdc4<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFDP = static_cast<size_t>(Exdc4InternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Exdc4InternalVariables::VC);
        const auto VRH  = static_cast<size_t>(Exdc4InternalVariables::VRH);
        const auto EV   = static_cast<size_t>(Exdc4InternalVariables::EV);
        const auto VR   = static_cast<size_t>(Exdc4InternalVariables::VR);
        const auto EFD  = static_cast<size_t>(Exdc4InternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Exdc4ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Exdc4ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exdc4ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exdc4ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exdc4ExternalVariables::VOEL);

        const ScalarT efdp = y[EFDP];
        const ScalarT vc   = y[VC];
        const ScalarT vrh  = y[VRH];
        const ScalarT ev   = y[EV];
        const ScalarT vr   = y[VR];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT vrh_dot  = yp[VRH];

        const ScalarT omega = ws[OMEGA];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT raise = Math::above(ev, Kv_);
        const ScalarT lower = Math::below(ev, -Kv_);

        f[EFDP] = -efdp_dot + (vr - Ke_ * efdp - SB_ * Math::qramp(efdp - SA_)) / Te_;
        f[VC]   = -vc_dot + (ec - vc) / TIME_CONSTANT_MINIMUM;
        f[VRH]  = -vrh_dot + Math::antiwindup(vrh, (kr_on_ * (Math::above(ev, Kr_) - Math::below(ev, -Kr_)) + (ONE<RealT> - kr_on_) * ev) / Trh_, Vrmin_, Vrmax_);
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[VR]   = -vr + vrh + raise * (Vrmax_ - vrh) + lower * (Vrmin_ - vrh);
        f[EFD]  = -efd + (ONE<RealT> + omega) * efdp;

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
      void Exdc4<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exdc4");
        const Model::ParameterReader    reader(data, "Exdc4");

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Kr_    = reader.readNonNegative(Params::Kr).value_or(Kr_);
        Trh_   = reader.readReal(Params::Trh).value_or(Trh_);
        Kv_    = reader.readReal(Params::Kv).value_or(Kv_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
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
      void Exdc4<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Exdc4InternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Exdc4InternalVariables::VR)]; });
        monitor_->set(Variable::vrh, [this]
                      { return y_.getData()[static_cast<size_t>(Exdc4InternalVariables::VRH)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exdc4<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exdc4: Te below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exdc4<scalar_type, index_type>::setDerivedParameters()
      {
        if (Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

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

        if (Kr_ > ZERO<RealT>)
        {
          kr_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exdc4<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exdc4<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
