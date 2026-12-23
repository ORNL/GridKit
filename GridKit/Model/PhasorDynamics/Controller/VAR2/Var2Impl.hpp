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
       * Operating-point feasibility is checked by initialize().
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
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::initialize()
      {
        const auto XI   = static_cast<size_t>(Var2InternalVariables::XI);
        const auto QT   = static_cast<size_t>(Var2InternalVariables::QT);
        const auto VREF = static_cast<size_t>(Var2InternalVariables::VREF);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Var2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vref = static_cast<RealT>(y[VREF]);
        const RealT vtr  = static_cast<RealT>(Vr());
        const RealT vti  = static_cast<RealT>(Vi());

        if (auto port = ports_.in.template get<Var2SignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Var2SignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Var2SignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Var2SignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT ir   = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii   = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(vref) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Var2: initial values must be finite\n";
          return 1;
        }

        const RealT xi = ZERO<RealT>;
        const RealT qt = vti * ir - vtr * ii;
        Vrefi_         = vref;
        Vua_           = std::max(vuel, ZERO<RealT>) + EPSLIM_;
        Voa_           = voel - EPSLIM_;

        y[XI] = xi;
        y[QT] = qt;

        qref_set_ = this->toSystemBase(qt);
        if (auto port = ports_.in.template get<Var2SignalInputs::qref>())
        {
          port.writeValue(qref_set_);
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
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Var2ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Var2ExternalVariables::II);
        const auto VUEL = static_cast<size_t>(Var2ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Var2ExternalVariables::VOEL);
        const auto QREF = static_cast<size_t>(Var2ExternalVariables::QREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Var2SignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }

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

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;
        ws[QREF] = qref_set_;

        if (auto port = ports_.in.template get<Var2SignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Var2SignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Var2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Var2");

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
