/**
 * @file Exdc2aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXDC2A exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2A/Exdc2a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2A/Exdc2aData.hpp>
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
       * @brief Construct a EXDC2A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exdc2a<scalar_type, index_type>::Exdc2a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exdc2aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exdc2a<scalar_type, index_type>::~Exdc2a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exdc2a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exdc2a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Exdc2aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Exdc2aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exdc2aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXDC2A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exdc2a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exdc2a");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Tf2_ == ZERO<RealT>, "Tf2 must be 0");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Exdc2aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Exdc2aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exdc2aSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Exdc2aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Exdc2aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Exdc2aSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Exdc2aSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exdc2a<scalar_type, index_type>::initialize()
      {
        const auto EFDP = static_cast<size_t>(Exdc2aInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Exdc2aInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Exdc2aInternalVariables::XLL);
        const auto XA   = static_cast<size_t>(Exdc2aInternalVariables::XA);
        const auto XF   = static_cast<size_t>(Exdc2aInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Exdc2aInternalVariables::EV);
        const auto VR   = static_cast<size_t>(Exdc2aInternalVariables::VR);
        const auto VFE  = static_cast<size_t>(Exdc2aInternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Exdc2aInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Exdc2a: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Exdc2aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exdc2aSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT efdp = efd / (ONE<RealT> + omega);
        const ScalarT ev   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT xa{std::clamp(static_cast<RealT>(Ka_ * ev), static_cast<RealT>(ec * Vrmin_), static_cast<RealT>(ec * Vrmax_))};
        const ScalarT saturation = SB_ * Math::qramp(efdp - SA_);

        Keff_ = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Keff_ = static_cast<RealT>((Vrmax_ / static_cast<RealT>(10.0) - saturation) / efdp);
        }

        y[EFDP] = efdp;
        y[VC]   = ec;
        y[XLL]  = ev;
        y[XA]   = xa;
        y[XF]   = efdp;
        y[EV]   = ev;
        y[VR]   = Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        y[VFE]  = Keff_ * efdp + SB_ * Math::qramp(efdp - SA_);
        y[EFD]  = efd_;

        ports_.in.template get<Exdc2aSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Exdc2aSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Exdc2aSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Exdc2aSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Exdc2aSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Exdc2a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFDP = static_cast<size_t>(Exdc2aInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Exdc2aInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Exdc2aInternalVariables::XLL);
        const auto XA   = static_cast<size_t>(Exdc2aInternalVariables::XA);
        const auto XF   = static_cast<size_t>(Exdc2aInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XA]   = true;
        tag_[XF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exdc2a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exdc2a<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Exdc2aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Exdc2aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exdc2aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exdc2aExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exdc2aExternalVariables::VOEL);

        ws_indices_[OMEGA] = ports_.in.template get<Exdc2aSignalInputs::speed>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<Exdc2aSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]    = ports_.in.template get<Exdc2aSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<Exdc2aSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<Exdc2aSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exdc2a<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Exdc2aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Exdc2aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exdc2aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exdc2aExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exdc2aExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Exdc2aSignalInputs::speed>().readSignal();
        ws[VREF]  = ports_.in.template get<Exdc2aSignalInputs::vref>().readSignal();
        ws[VS]    = ports_.in.template get<Exdc2aSignalInputs::vs>().readSignal();
        ws[VUEL]  = ports_.in.template get<Exdc2aSignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<Exdc2aSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Exdc2a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exdc2a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFDP = static_cast<size_t>(Exdc2aInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(Exdc2aInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Exdc2aInternalVariables::XLL);
        const auto XA   = static_cast<size_t>(Exdc2aInternalVariables::XA);
        const auto XF   = static_cast<size_t>(Exdc2aInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Exdc2aInternalVariables::EV);
        const auto VR   = static_cast<size_t>(Exdc2aInternalVariables::VR);
        const auto VFE  = static_cast<size_t>(Exdc2aInternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Exdc2aInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Exdc2aExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Exdc2aExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Exdc2aExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Exdc2aExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Exdc2aExternalVariables::VOEL);

        const ScalarT efdp = y[EFDP];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xa   = y[XA];
        const ScalarT xf   = y[XF];
        const ScalarT ev   = y[EV];
        const ScalarT vr   = y[VR];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xa_dot   = yp[XA];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT omega = ws[OMEGA];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf = Kf_ / Tf1_ * (efdp - xf);

        f[EFDP] = -efdp_dot + (vr - vfe) / Te_;
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (ev - xll) / Tb_;
        f[XA]   = -xa_dot + awmoving(xa, (Ka_ * Math::leadlag(ev, xll, Tc_, Tb_) - xa) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[XF]   = -xf_dot + (efdp - xf) / Tf1_;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf;
        f[VR]   = -vr + Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        f[VFE]  = -vfe + Keff_ * efdp + SB_ * Math::qramp(efdp - SA_);
        f[EFD]  = -efd + (ONE<RealT> + omega) * efdp;

        return 0;
      }

      //
      //  Private methods
      //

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
      __attribute__((always_inline)) inline scalar_type Exdc2a<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Exdc2a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exdc2a");
        const Model::ParameterReader    reader(data, "Exdc2a");

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_   = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_   = reader.readReal(Params::Tf2).value_or(Tf2_);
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
      void Exdc2a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Exdc2aInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Exdc2aInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Exdc2aInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exdc2a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exdc2a: Tr, Ta, Tb, Te, and Tf1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exdc2a<scalar_type, index_type>::setDerivedParameters()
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
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exdc2a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exdc2a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
