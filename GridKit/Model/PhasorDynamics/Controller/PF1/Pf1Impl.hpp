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
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::initialize()
      {
        const auto VREF = static_cast<size_t>(Pf1InternalVariables::VREF);
        const auto PT   = static_cast<size_t>(Pf1InternalVariables::PT);
        const auto QT   = static_cast<size_t>(Pf1InternalVariables::QT);

        if (!this->verifyAndLog())
        {
          Log::error() << "Pf1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};

        if (ports_.in.template get<Pf1SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Pf1SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Pf1SignalInputs::vscl>().connected())
        {
          vscl_on_ = ONE<RealT>;
        }

        Voa_ = static_cast<RealT>(voel - EPSLIM_);
        Vsi_ = static_cast<RealT>(vscl);
        Vua_ = static_cast<RealT>(std::max(static_cast<RealT>(vuel), ZERO<RealT>) + EPSLIM_);

        y[VREF] = vref_;
        y[PT]   = vtr * ir + vti * ii;
        y[QT]   = vti * ir - vtr * ii;

        ports_.in.template get<Pf1SignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Pf1SignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Pf1SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Pf1SignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Pf1SignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<Pf1SignalInputs::pfref>().writeValue(ScalarT{pfref_});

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
       * @brief Set the system variable indices of the signal inputs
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

        ws_indices_[IR]    = ports_.in.template get<Pf1SignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]    = ports_.in.template get<Pf1SignalInputs::ii>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<Pf1SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<Pf1SignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]  = ports_.in.template get<Pf1SignalInputs::vscl>().signalVariableIndex();
        ws_indices_[PFREF] = ports_.in.template get<Pf1SignalInputs::pfref>().signalVariableIndex();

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

        ws[IR]    = ports_.in.template get<Pf1SignalInputs::ir>().readSignal();
        ws[II]    = ports_.in.template get<Pf1SignalInputs::ii>().readSignal();
        ws[VUEL]  = ports_.in.template get<Pf1SignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<Pf1SignalInputs::voel>().readSignal();
        ws[VSCL]  = ports_.in.template get<Pf1SignalInputs::vscl>().readSignal();
        ws[PFREF] = ports_.in.template get<Pf1SignalInputs::pfref>().readSignal();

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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Pf1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pf1");
        const Model::ParameterReader    reader(data, "Pf1");

        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_  = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        pfref_ = initial_values.readReal(InitialValue::pfref).value_or(pfref_);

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
