/**
 * @file Pf1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PF1 power factor controller model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF1/Pf1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF1/Pf1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a PF1 power factor controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pf1<scalar_type, index_type>::Pf1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pf1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pf1<scalar_type, index_type>::~Pf1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::allocate()
      {
        const auto VREF = static_cast<size_t>(Pf1InternalVariables::VREF);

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

        const auto signal_size = Utilities::enum_size<Pf1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pf1SignalOutputs::vref>())
        {
          port.link(&y[VREF], &(this->getVariableIndex(static_cast<IdxT>(VREF))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PF1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pf1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pf1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VVTmin_ < VVTmax_, "VVTmin must be less than VVTmax");
        checks.check(VREFmin_ < VREFmax_, "VREFmin must be less than VREFmax");
        checks.check(VADJF_, "VADJF must be true");
        checks.check(TPFC_ == ZERO<RealT>, "TPFC must be 0");
        checks.check(ports_.out.template get<Pf1SignalOutputs::vref>().connected(), "vref output signal must be assigned");
        checks.check(ports_.in.template get<Pf1SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Pf1SignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Pf1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pf1SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Pf1SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Pf1SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Pf1SignalInputs::voel>("voel");
        check_attached_signal.template operator()<Pf1SignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Pf1SignalInputs::pfref>("pfref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::initialize()
      {
        const auto VREF = static_cast<size_t>(Pf1InternalVariables::VREF);
        const auto PT   = static_cast<size_t>(Pf1InternalVariables::PT);
        const auto QT   = static_cast<size_t>(Pf1InternalVariables::QT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pf1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vref = static_cast<RealT>(y[VREF]);
        const RealT vtr  = static_cast<RealT>(Vr());
        const RealT vti  = static_cast<RealT>(Vi());

        if (auto port = ports_.in.template get<Pf1SignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pf1SignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pf1SignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Pf1SignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Pf1SignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
          vscl_on_  = ONE<RealT>;
        }

        const RealT ir   = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii   = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);
        const RealT vscl = static_cast<RealT>(vscl_set_);

        ret = std::isfinite(vref) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vuel) && std::isfinite(voel) && std::isfinite(vscl);
        if (!ret)
        {
          Log::error() << "Pf1: initial values must be finite\n";
          return 1;
        }

        ret = vref >= VREFmin_ && vref <= VREFmax_;
        if (!ret)
        {
          Log::error() << "Pf1: initial voltage reference is outside the limits of the voltage adjuster\n";
          return 1;
        }

        const RealT pt   = vtr * ir + vti * ii;
        const RealT qt   = vti * ir - vtr * ii;
        const RealT st   = std::sqrt(pt * pt + qt * qt + Smin_ * Smin_);
        const RealT pabs = Math::ramp(pt) + Math::ramp(-pt);
        const RealT qabs = Math::ramp(qt) + Math::ramp(-qt);
        const RealT pfn  = qt * qabs / (st * (st + pabs));
        Vua_             = std::max(vuel, ZERO<RealT>) + EPSLIM_;
        Voa_             = voel - EPSLIM_;
        Vsi_             = vscl;

        y[PT] = pt;
        y[QT] = qt;

        pfref_set_ = pfn;
        if (auto port = ports_.in.template get<Pf1SignalInputs::pfref>())
        {
          port.writeValue(pfref_set_);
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
      int Pf1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VREF = static_cast<size_t>(Pf1InternalVariables::VREF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VREF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR    = static_cast<size_t>(Pf1ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Pf1ExternalVariables::II);
        const auto VUEL  = static_cast<size_t>(Pf1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Pf1ExternalVariables::VOEL);
        const auto VSCL  = static_cast<size_t>(Pf1ExternalVariables::VSCL);
        const auto PFREF = static_cast<size_t>(Pf1ExternalVariables::PFREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pf1SignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::pfref>())
        {
          ws_indices_[PFREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR    = static_cast<size_t>(Pf1ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Pf1ExternalVariables::II);
        const auto VUEL  = static_cast<size_t>(Pf1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Pf1ExternalVariables::VOEL);
        const auto VSCL  = static_cast<size_t>(Pf1ExternalVariables::VSCL);
        const auto PFREF = static_cast<size_t>(Pf1ExternalVariables::PFREF);

        auto* ws = ws_.getData();

        ws[IR]    = ir_set_;
        ws[II]    = ii_set_;
        ws[VUEL]  = vuel_set_;
        ws[VOEL]  = voel_set_;
        ws[VSCL]  = vscl_set_;
        ws[PFREF] = pfref_set_;

        if (auto port = ports_.in.template get<Pf1SignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pf1SignalInputs::pfref>())
        {
          ws[PFREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Pf1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pf1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VREF = static_cast<size_t>(Pf1InternalVariables::VREF);
        const auto PT   = static_cast<size_t>(Pf1InternalVariables::PT);
        const auto QT   = static_cast<size_t>(Pf1InternalVariables::QT);

        const auto IR    = static_cast<size_t>(Pf1ExternalVariables::IR);
        const auto II    = static_cast<size_t>(Pf1ExternalVariables::II);
        const auto VUEL  = static_cast<size_t>(Pf1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Pf1ExternalVariables::VOEL);
        const auto VSCL  = static_cast<size_t>(Pf1ExternalVariables::VSCL);
        const auto PFREF = static_cast<size_t>(Pf1ExternalVariables::PFREF);

        const ScalarT vref = y[VREF];
        const ScalarT pt   = y[PT];
        const ScalarT qt   = y[QT];

        const ScalarT vref_dot = yp[VREF];

        const ScalarT ir    = this->toComponentBase(ws[IR]);
        const ScalarT ii    = this->toComponentBase(ws[II]);
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];
        const ScalarT vscl  = ws[VSCL];
        const ScalarT pfref = ws[PFREF];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT st   = std::sqrt(pt * pt + qt * qt + Smin_ * Smin_);
        const ScalarT pabs = Math::ramp(pt) + Math::ramp(-pt);
        const ScalarT qabs = Math::ramp(qt) + Math::ramp(-qt);
        const ScalarT pfn  = qt * qabs / (st * (st + pabs));
        const ScalarT ci   = ONE<RealT> + it_on_ * (Math::above(GI_ * (ir * ir + ii * ii), VITmin_) - ONE<RealT>);
        const ScalarT cv   = Math::inside(ec, VVTmin_, VVTmax_);
        const ScalarT cu   = ONE<RealT> - vuel_on_ * Math::above(vuel, Vua_);
        const ScalarT co   = ONE<RealT> - voel_on_ * Math::below(voel, Voa_);
        const ScalarT cs   = ONE<RealT> - vscl_on_ * Math::outside(vscl, Vsi_ - EPSLIM_, Vsi_ + EPSLIM_);
        const ScalarT en   = ci * cv * cu * co * cs;
        const ScalarT err  = pfref - pfn;
        const ScalarT dir  = en * (Math::above(err, VPFC_BW_) - Math::below(err, -VPFC_BW_));

        f[VREF] = -vref_dot + KS_ * Math::antiwindup(KN_ * vref, dir, KN_ * VREFmin_, KN_ * VREFmax_);
        f[PT]   = -pt + vtr * ir + vti * ii;
        f[QT]   = -qt + vti * ir - vtr * ii;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Pf1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pf1");

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        VADJF_   = reader.readBool(Params::VADJF).value_or(VADJF_);
        Tslew_   = reader.readNonNegative(Params::Tslew).value_or(Tslew_);
        VREFmax_ = reader.readReal(Params::VREFmax).value_or(VREFmax_);
        VREFmin_ = reader.readReal(Params::VREFmin).value_or(VREFmin_);
        Ton_     = reader.readNonNegative(Params::Ton).value_or(Ton_);
        Toff_    = reader.readNonNegative(Params::Toff).value_or(Toff_);
        VITmin_  = reader.readNonNegative(Params::VITmin).value_or(VITmin_);
        VVTmin_  = reader.readNonNegative(Params::VVTmin).value_or(VVTmin_);
        VVTmax_  = reader.readReal(Params::VVTmax).value_or(VVTmax_);
        VPFC_BW_ = reader.readNonNegative(Params::VPFC_BW).value_or(VPFC_BW_);
        TPFC_    = reader.readNonNegative(Params::TPFC).value_or(TPFC_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pf1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vref, [this]
                      { return y_.getData()[static_cast<size_t>(Pf1InternalVariables::VREF)]; });
        monitor_->set(Variable::qt, [this]
                      { return y_.getData()[static_cast<size_t>(Pf1InternalVariables::QT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pf1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pf1: Tslew below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pf1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tslew_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tslew_ = std::max(Tslew_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        it_on_ = static_cast<RealT>(VITmin_ > ZERO<RealT>);
        if (VITmin_ > ZERO<RealT>)
        {
          GI_ = ONE<RealT> / VITmin_;
        }
        EPSLIM_ = static_cast<RealT>(6.0) / Math::MU<RealT>;
        Smin_   = static_cast<RealT>(0.01);
        KN_     = static_cast<RealT>(15.0);
        KS_     = (VREFmax_ - VREFmin_) / Tslew_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pf1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pf1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
