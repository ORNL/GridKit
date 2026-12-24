/**
 * @file Var2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VAR2 var controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR2/Var2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR2/Var2Data.hpp>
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
       * @brief Construct a VAR2 var controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Var2<scalar_type, index_type>::Var2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Var2InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Var2<scalar_type, index_type>::~Var2()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::allocate()
      {
        const auto VREF = static_cast<size_t>(Var2InternalVariables::VREF);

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

        const auto signal_size = Utilities::enum_size<Var2ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Var2SignalOutputs::vref>())
        {
          port.link(&y[VREF], &(this->getVariableIndex(static_cast<IdxT>(VREF))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the VAR2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Var2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Var2");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VVTmin_ < VVTmax_, "VVTmin must be less than VVTmax");
        checks.check(KPvar_ > ZERO<RealT> || KIvar_ > ZERO<RealT>, "KPvar and KIvar must not both be zero");
        checks.check(VVARLMT_ > ZERO<RealT>, "VVARLMT must be positive");
        checks.check(ports_.out.template get<Var2SignalOutputs::vref>().connected(), "vref output signal must be assigned");
        checks.check(ports_.in.template get<Var2SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Var2SignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Var2SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Var2SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Var2SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Var2SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Var2SignalInputs::voel>("voel");
        check_attached_signal.template operator()<Var2SignalInputs::qref>("qref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::initialize()
      {
        const auto XI   = static_cast<size_t>(Var2InternalVariables::XI);
        const auto QT   = static_cast<size_t>(Var2InternalVariables::QT);
        const auto VREF = static_cast<size_t>(Var2InternalVariables::VREF);

        if (!this->verifyAndLog())
        {
          Log::error() << "Var2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT vref{vref_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Var2SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Var2SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        Voa_   = static_cast<RealT>(voel - EPSLIM_);
        Vrefi_ = static_cast<RealT>(vref);
        Vua_   = static_cast<RealT>(std::max(static_cast<RealT>(vuel), ZERO<RealT>) + EPSLIM_);

        y[XI]   = ZERO<RealT>;
        y[QT]   = vti * ir - vtr * ii;
        y[VREF] = vref_;

        ports_.in.template get<Var2SignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Var2SignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Var2SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Var2SignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Var2SignalInputs::qref>().writeValue(ScalarT{qref_});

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
      int Var2<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XI = static_cast<size_t>(Var2InternalVariables::XI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XI] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Var2ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Var2ExternalVariables::II);
        const auto VUEL = static_cast<size_t>(Var2ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Var2ExternalVariables::VOEL);
        const auto QREF = static_cast<size_t>(Var2ExternalVariables::QREF);

        ws_indices_[IR]   = ports_.in.template get<Var2SignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<Var2SignalInputs::ii>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Var2SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Var2SignalInputs::voel>().signalVariableIndex();
        ws_indices_[QREF] = ports_.in.template get<Var2SignalInputs::qref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Var2ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Var2ExternalVariables::II);
        const auto VUEL = static_cast<size_t>(Var2ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Var2ExternalVariables::VOEL);
        const auto QREF = static_cast<size_t>(Var2ExternalVariables::QREF);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<Var2SignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<Var2SignalInputs::ii>().readSignal();
        ws[VUEL] = ports_.in.template get<Var2SignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Var2SignalInputs::voel>().readSignal();
        ws[QREF] = ports_.in.template get<Var2SignalInputs::qref>().readSignal();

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
      const Model::VariableMonitorBase* Var2<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Var2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XI   = static_cast<size_t>(Var2InternalVariables::XI);
        const auto QT   = static_cast<size_t>(Var2InternalVariables::QT);
        const auto VREF = static_cast<size_t>(Var2InternalVariables::VREF);

        const auto IR   = static_cast<size_t>(Var2ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Var2ExternalVariables::II);
        const auto VUEL = static_cast<size_t>(Var2ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Var2ExternalVariables::VOEL);
        const auto QREF = static_cast<size_t>(Var2ExternalVariables::QREF);

        const ScalarT xi   = y[XI];
        const ScalarT qt   = y[QT];
        const ScalarT vref = y[VREF];

        const ScalarT xi_dot = yp[XI];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];
        const ScalarT qref = this->toComponentBase(ws[QREF]);

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT ci   = ONE<RealT> + it_on_ * (Math::above(GI_ * (ir * ir + ii * ii), VITmin_) - ONE<RealT>);
        const ScalarT cv   = Math::inside(ec, VVTmin_, VVTmax_);
        const ScalarT cu   = ONE<RealT> - vuel_on_ * Math::above(vuel, Vua_);
        const ScalarT co   = ONE<RealT> - voel_on_ * Math::below(voel, Voa_);
        const ScalarT en   = ci * cv * cu * co;
        const ScalarT verr = en * (qref - qt);
        const ScalarT un   = (xi + KPvar_ * verr) / VVARLMT_;

        f[XI]   = -xi_dot + KIvar_ * Math::antiwindup(un, verr, -ONE<RealT>, ONE<RealT>);
        f[QT]   = -qt + vti * ir - vtr * ii;
        f[VREF] = -vref + Vrefi_ + VVARLMT_ * Math::clamp(un, -ONE<RealT>, ONE<RealT>);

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
      void Var2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Var2");
        const Model::ParameterReader    reader(data, "Var2");

        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);
        qref_ = initial_values.readReal(InitialValue::qref).value_or(qref_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        VITmin_  = reader.readNonNegative(Params::VITmin).value_or(VITmin_);
        VVTmin_  = reader.readNonNegative(Params::VVTmin).value_or(VVTmin_);
        VVTmax_  = reader.readReal(Params::VVTmax).value_or(VVTmax_);
        KPvar_   = reader.readNonNegative(Params::KPvar).value_or(KPvar_);
        KIvar_   = reader.readNonNegative(Params::KIvar).value_or(KIvar_);
        VVARLMT_ = reader.readReal(Params::VVARLMT).value_or(VVARLMT_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Var2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vref, [this]
                      { return y_.getData()[static_cast<size_t>(Var2InternalVariables::VREF)]; });
        monitor_->set(Variable::qt, [this]
                      { return y_.getData()[static_cast<size_t>(Var2InternalVariables::QT)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Var2<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        it_on_ = static_cast<RealT>(VITmin_ > ZERO<RealT>);
        if (VITmin_ > ZERO<RealT>)
        {
          GI_ = ONE<RealT> / VITmin_;
        }
        EPSLIM_ = static_cast<RealT>(6.0) / Math::MU<RealT>;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Var2<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Var2<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
