/**
 * @file Var1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VAR1 var controller model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR1/Var1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR1/Var1Data.hpp>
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
       * @brief Construct a VAR1 var controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Var1<scalar_type, index_type>::Var1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Var1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Var1<scalar_type, index_type>::~Var1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::allocate()
      {
        const auto VREF = static_cast<size_t>(Var1InternalVariables::VREF);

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

        const auto signal_size = Utilities::enum_size<Var1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Var1SignalOutputs::vref>())
        {
          port.link(&y[VREF], &(this->getVariableIndex(static_cast<IdxT>(VREF))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the VAR1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Var1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Var1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VVTmin_ < VVTmax_, "VVTmin must be less than VVTmax");
        checks.check(VREFmin_ < VREFmax_, "VREFmin must be less than VREFmax");
        checks.check(VADJF_, "VADJF must be true");
        checks.check(TVARC_ == ZERO<RealT>, "TVARC must be 0");
        checks.check(ports_.out.template get<Var1SignalOutputs::vref>().connected(), "vref output signal must be assigned");
        checks.check(ports_.in.template get<Var1SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Var1SignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Var1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Var1SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Var1SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Var1SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Var1SignalInputs::voel>("voel");
        check_attached_signal.template operator()<Var1SignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Var1SignalInputs::qref>("qref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::initialize()
      {
        const auto VREF = static_cast<size_t>(Var1InternalVariables::VREF);
        const auto QT   = static_cast<size_t>(Var1InternalVariables::QT);

        if (!this->verifyAndLog())
        {
          Log::error() << "Var1: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Var1SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Var1SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Var1SignalInputs::vscl>().connected())
        {
          vscl_on_ = ONE<RealT>;
        }

        Voa_ = static_cast<RealT>(voel - EPSLIM_);
        Vsi_ = static_cast<RealT>(vscl);
        Vua_ = static_cast<RealT>(std::max(static_cast<RealT>(vuel), ZERO<RealT>) + EPSLIM_);

        y[VREF] = vref_;
        y[QT]   = vti * ir - vtr * ii;

        ports_.in.template get<Var1SignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Var1SignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Var1SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Var1SignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Var1SignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<Var1SignalInputs::qref>().writeValue(ScalarT{qref_});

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
      int Var1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VREF = static_cast<size_t>(Var1InternalVariables::VREF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VREF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Var1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Var1ExternalVariables::II);
        const auto VUEL = static_cast<size_t>(Var1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Var1ExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Var1ExternalVariables::VSCL);
        const auto QREF = static_cast<size_t>(Var1ExternalVariables::QREF);

        ws_indices_[IR]   = ports_.in.template get<Var1SignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<Var1SignalInputs::ii>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Var1SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Var1SignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL] = ports_.in.template get<Var1SignalInputs::vscl>().signalVariableIndex();
        ws_indices_[QREF] = ports_.in.template get<Var1SignalInputs::qref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Var1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Var1ExternalVariables::II);
        const auto VUEL = static_cast<size_t>(Var1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Var1ExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Var1ExternalVariables::VSCL);
        const auto QREF = static_cast<size_t>(Var1ExternalVariables::QREF);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<Var1SignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<Var1SignalInputs::ii>().readSignal();
        ws[VUEL] = ports_.in.template get<Var1SignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Var1SignalInputs::voel>().readSignal();
        ws[VSCL] = ports_.in.template get<Var1SignalInputs::vscl>().readSignal();
        ws[QREF] = ports_.in.template get<Var1SignalInputs::qref>().readSignal();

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
      const Model::VariableMonitorBase* Var1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Var1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VREF = static_cast<size_t>(Var1InternalVariables::VREF);
        const auto QT   = static_cast<size_t>(Var1InternalVariables::QT);

        const auto IR   = static_cast<size_t>(Var1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Var1ExternalVariables::II);
        const auto VUEL = static_cast<size_t>(Var1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Var1ExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Var1ExternalVariables::VSCL);
        const auto QREF = static_cast<size_t>(Var1ExternalVariables::QREF);

        const ScalarT vref = y[VREF];
        const ScalarT qt   = y[QT];

        const ScalarT vref_dot = yp[VREF];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];
        const ScalarT vscl = ws[VSCL];
        const ScalarT qref = this->toComponentBase(ws[QREF]);

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT ci  = ONE<RealT> + it_on_ * (Math::above(GI_ * (ir * ir + ii * ii), VITmin_) - ONE<RealT>);
        const ScalarT cv  = Math::inside(ec, VVTmin_, VVTmax_);
        const ScalarT cu  = ONE<RealT> - vuel_on_ * Math::above(vuel, Vua_);
        const ScalarT co  = ONE<RealT> - voel_on_ * Math::below(voel, Voa_);
        const ScalarT cs  = ONE<RealT> - vscl_on_ * Math::outside(vscl, Vsi_ - EPSLIM_, Vsi_ + EPSLIM_);
        const ScalarT en  = ci * cv * cu * co * cs;
        const ScalarT err = qref - qt;
        const ScalarT dir = en * (Math::above(err, VVARC_BW_) - Math::below(err, -VVARC_BW_));

        f[VREF] = -vref_dot + KS_ * Math::antiwindup(KN_ * vref, dir, KN_ * VREFmin_, KN_ * VREFmax_);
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
      void Var1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Var1");
        const Model::ParameterReader    reader(data, "Var1");

        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_ = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        qref_ = initial_values.readReal(InitialValue::qref).value_or(qref_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        VADJF_    = reader.readBool(Params::VADJF).value_or(VADJF_);
        Tslew_    = reader.readNonNegative(Params::Tslew).value_or(Tslew_);
        VREFmax_  = reader.readReal(Params::VREFmax).value_or(VREFmax_);
        VREFmin_  = reader.readReal(Params::VREFmin).value_or(VREFmin_);
        Ton_      = reader.readNonNegative(Params::Ton).value_or(Ton_);
        Toff_     = reader.readNonNegative(Params::Toff).value_or(Toff_);
        VITmin_   = reader.readNonNegative(Params::VITmin).value_or(VITmin_);
        VVTmin_   = reader.readNonNegative(Params::VVTmin).value_or(VVTmin_);
        VVTmax_   = reader.readReal(Params::VVTmax).value_or(VVTmax_);
        VVARC_BW_ = reader.readNonNegative(Params::VVARC_BW).value_or(VVARC_BW_);
        TVARC_    = reader.readNonNegative(Params::TVARC).value_or(TVARC_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Var1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vref, [this]
                      { return y_.getData()[static_cast<size_t>(Var1InternalVariables::VREF)]; });
        monitor_->set(Variable::qt, [this]
                      { return y_.getData()[static_cast<size_t>(Var1InternalVariables::QT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Var1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Var1: Tslew below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Var1<scalar_type, index_type>::setDerivedParameters()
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
        KN_     = static_cast<RealT>(15.0);
        KS_     = (VREFmax_ - VREFmin_) / Tslew_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Var1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Var1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
