/**
 * @file Oel4cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL4C limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL4C/Oel4c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL4C/Oel4cData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a OEL4C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel4c<scalar_type, index_type>::Oel4c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Oel4cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Oel4cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Oel4cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Oel4c<scalar_type, index_type>::~Oel4c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Oel4cSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the OEL4C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel4c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel4c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Qref_ > ZERO<RealT>, "Qref must be positive");
        checks.check(TDelay_ == ZERO<RealT>, "TDelay must be 0");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Vmin_ < ZERO<RealT>, "Vmin must be negative");
        checks.check(ports_.out.template get<Oel4cSignalOutputs::voel>().connected(), "voel output signal must be assigned");
        checks.check(ports_.in.template get<Oel4cSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Oel4cSignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Oel4c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};

        const ScalarT qtf  = vti * ir - vtr * ii;
        const ScalarT qerr = Qref_ - qtf;

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(0.01)};
        ScalarT       integral{ZERO<RealT>};
        if (Ki_ > ZERO<RealT>)
        {
          integral = closed - Kp_ * qerr;
        }

        y[XI]   = integral;
        y[QTF]  = qtf;
        y[VOEL] = voel_;

        w[IR] = ScalarT{ir_};
        w[II] = ScalarT{ii_};

        w_.setDataUpdated();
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
      int Oel4c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XI]  = true;
        tag_[QTF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Oel4c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel4c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Oel4c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xi   = y[XI];
        const ScalarT qtf  = y[QTF];
        const ScalarT voel = y[VOEL];

        const ScalarT xi_dot  = yp[XI];
        const ScalarT qtf_dot = yp[QTF];

        const ScalarT ir = this->toComponentBase(w[IR]);
        const ScalarT ii = this->toComponentBase(w[II]);

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT qerr = Qref_ - qtf;
        const ScalarT upi  = xi + Kp_ * qerr;

        f[XI]   = -xi_dot + Ki_ * sharpAntiwindup<ScalarT>(upi, qerr, Vmin_, ZERO<RealT>);
        f[QTF]  = -qtf_dot + (vti * ir - vtr * ii - qtf) / Tq_;
        f[VOEL] = -voel + sharpClamp(upi, Vmin_, ZERO<RealT>);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Oel4c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Oel4c");
        const Model::ParameterReader    reader(data, "Oel4c");

        voel_ = initial_values.requireReal(InitialValue::voel);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Qref_   = reader.readReal(Params::Qref).value_or(Qref_);
        TDelay_ = reader.readNonNegative(Params::TDelay).value_or(TDelay_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel4c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::qt, [this]
                      { return y_.getData()[QTF]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel4c<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        Tq_ = static_cast<RealT>(1.0e-3);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
