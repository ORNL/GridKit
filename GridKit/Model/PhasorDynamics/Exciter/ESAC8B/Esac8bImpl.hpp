/**
 * @file Esac8bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESAC8B exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8B/Esac8b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC8B/Esac8bData.hpp>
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
       * @brief Construct a ESAC8B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esac8b<scalar_type, index_type>::Esac8b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esac8bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esac8b<scalar_type, index_type>::~Esac8b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esac8b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esac8b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esac8bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esac8bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esac8bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESAC8B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esac8b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esac8b");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Esac8bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esac8bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esac8bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esac8bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esac8bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esac8bSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esac8b<scalar_type, index_type>::initialize()
      {
        const auto EFD  = static_cast<size_t>(Esac8bInternalVariables::EFD);
        const auto VC   = static_cast<size_t>(Esac8bInternalVariables::VC);
        const auto XD   = static_cast<size_t>(Esac8bInternalVariables::XD);
        const auto XI   = static_cast<size_t>(Esac8bInternalVariables::XI);
        const auto VR   = static_cast<size_t>(Esac8bInternalVariables::VR);
        const auto EV   = static_cast<size_t>(Esac8bInternalVariables::EV);
        const auto VPID = static_cast<size_t>(Esac8bInternalVariables::VPID);

        if (!this->verifyAndLog())
        {
          Log::error() << "Esac8b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Esac8bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esac8bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ev   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT vr   = Ke_ * efd + SB_ * Math::qramp(efd - SA_);
        const ScalarT vpid = vr / Ka_;

        y[EFD]  = efd_;
        y[VC]   = ec;
        y[XD]   = ev;
        y[XI]   = vpid - Kpr_ * ev;
        y[VR]   = vr;
        y[EV]   = ev;
        y[VPID] = vpid;

        ports_.in.template get<Esac8bSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Esac8bSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Esac8bSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Esac8bSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Esac8b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Esac8bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esac8bInternalVariables::VC);
        const auto XD  = static_cast<size_t>(Esac8bInternalVariables::XD);
        const auto XI  = static_cast<size_t>(Esac8bInternalVariables::XI);
        const auto VR  = static_cast<size_t>(Esac8bInternalVariables::VR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[XD]  = true;
        tag_[XI]  = true;
        tag_[VR]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esac8b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esac8b<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Esac8bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esac8bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esac8bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esac8bExternalVariables::VOEL);

        ws_indices_[VREF] = ports_.in.template get<Esac8bSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Esac8bSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Esac8bSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Esac8bSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esac8b<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Esac8bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esac8bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esac8bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esac8bExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<Esac8bSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Esac8bSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Esac8bSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Esac8bSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Esac8b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esac8b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD  = static_cast<size_t>(Esac8bInternalVariables::EFD);
        const auto VC   = static_cast<size_t>(Esac8bInternalVariables::VC);
        const auto XD   = static_cast<size_t>(Esac8bInternalVariables::XD);
        const auto XI   = static_cast<size_t>(Esac8bInternalVariables::XI);
        const auto VR   = static_cast<size_t>(Esac8bInternalVariables::VR);
        const auto EV   = static_cast<size_t>(Esac8bInternalVariables::EV);
        const auto VPID = static_cast<size_t>(Esac8bInternalVariables::VPID);

        const auto VREF = static_cast<size_t>(Esac8bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esac8bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esac8bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esac8bExternalVariables::VOEL);

        const ScalarT efd  = y[EFD];
        const ScalarT vc   = y[VC];
        const ScalarT xd   = y[XD];
        const ScalarT xi   = y[XI];
        const ScalarT vr   = y[VR];
        const ScalarT ev   = y[EV];
        const ScalarT vpid = y[VPID];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xd_dot  = yp[XD];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT vr_dot  = yp[VR];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        f[EFD]  = -efd_dot + awmin(efd, (vr - Ke_ * efd - SB_ * Math::qramp(efd - SA_)) / Te_, ZERO<RealT>);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XD]   = -xd_dot + (ev - xd) / Td_;
        f[XI]   = -xi_dot + Kir_ * ev;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * vpid - vr) / Ta_, Vrmin_, Vrmax_);
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[VPID] = -vpid + Kpr_ * ev + xi + Kdr_ / Td_ * (ev - xd);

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
      __attribute__((always_inline)) inline scalar_type Esac8b<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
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
      void Esac8b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esac8b");
        const Model::ParameterReader    reader(data, "Esac8b");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_   = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_   = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_   = reader.readReal(Params::Kdr).value_or(Kdr_);
        Td_    = reader.readNonNegative(Params::Td).value_or(Td_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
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
      void Esac8b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esac8bInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esac8bInternalVariables::VR)]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[static_cast<size_t>(Esac8bInternalVariables::VPID)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esac8b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esac8b: Tr, Td, Ta, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esac8b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Td_ = std::max(Td_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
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
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esac8b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esac8b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
