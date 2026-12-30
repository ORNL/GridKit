/**
 * @file Ccomp4Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CCOMP4 controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/CCOMP4/Ccomp4.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/CCOMP4/Ccomp4Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a CCOMP4 controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ccomp4<scalar_type, index_type>::Ccomp4(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ccomp4InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ccomp4ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ccomp4CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ccomp4<scalar_type, index_type>::~Ccomp4() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ccomp4<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ccomp4SignalOutputs::ec>())
        {
          port.link(&y[EC], &y_indices[EC]);
        }
        return 0;
      }

      /**
       * @brief Validate the CCOMP4 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ccomp4<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ccomp4");

        checks.check(bus_ports_.template get<Ccomp4Buses::bus>().connected(), "bus port 'bus' is required");
        for (auto unit : Utilities::enum_values<Ccomp4Buses>())
        {
          const auto& port = bus_ports_[unit];
          if (port.connected() && this->parent_ != nullptr && !port.visibleFrom(this->parent_))
          {
            checks.fail(std::format("bus port '{}' connects outside this system and its ancestors", Utilities::enum_name(unit)));
          }
        }

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(ports_.in.template get<Ccomp4SignalInputs::ir>().connected(), "ir signal is required");
        checks.check(ports_.in.template get<Ccomp4SignalInputs::ii>().connected(), "ii signal is required");
        checks.check(ports_.out.template get<Ccomp4SignalOutputs::ec>().connected(), "ec output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ccomp4<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ccomp4: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]            = bus->Vr();
        w[VI]            = bus->Vi();
        const auto& bus2 = unitBus(Ccomp4Buses::bus2);
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();
        const auto& bus3 = unitBus(Ccomp4Buses::bus3);
        w[VR3]           = bus3->Vr();
        w[VI3]           = bus3->Vi();
        const auto& bus4 = unitBus(Ccomp4Buses::bus4);
        w[VR4]           = bus4->Vr();
        w[VI4]           = bus4->Vi();

        w[IR]  = ScalarT{ir_};
        w[II]  = ScalarT{ii_};
        w[IR2] = ScalarT{ir2_};
        w[II2] = ScalarT{ii2_};
        w[IR3] = ScalarT{ir3_};
        w[II3] = ScalarT{ii3_};
        w[IR4] = ScalarT{ir4_};
        w[II4] = ScalarT{ii4_};
        w_.setDataUpdated();

        y[VC] = magnitude(w[VR], w[VI]) - ec_;
        y[EC] = ec_;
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
      int Ccomp4<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VC] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ccomp4<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        const auto& bus2 = unitBus(Ccomp4Buses::bus2);
        bus2.setVoltageIndices(&w_indices[VR2]);
        const auto& bus3 = unitBus(Ccomp4Buses::bus3);
        bus3.setVoltageIndices(&w_indices[VR3]);
        const auto& bus4 = unitBus(Ccomp4Buses::bus4);
        bus4.setVoltageIndices(&w_indices[VR4]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ccomp4<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w    = w_.getData();
        const auto& bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]            = bus->Vr();
        w[VI]            = bus->Vi();
        const auto& bus2 = unitBus(Ccomp4Buses::bus2);
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();
        const auto& bus3 = unitBus(Ccomp4Buses::bus3);
        w[VR3]           = bus3->Vr();
        w[VI3]           = bus3->Vi();
        const auto& bus4 = unitBus(Ccomp4Buses::bus4);
        w[VR4]           = bus4->Vr();
        w[VI4]           = bus4->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ccomp4<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ccomp4<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ccomp4<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vc = y[VC];
        const ScalarT ec = y[EC];

        const ScalarT vc_dot = yp[VC];

        const ScalarT ir  = this->toComponentBase(w[IR]);
        const ScalarT ii  = this->toComponentBase(w[II]);
        const ScalarT ir2 = this->toComponentBase(w[IR2]);
        const ScalarT ii2 = this->toComponentBase(w[II2]);
        const ScalarT ir3 = this->toComponentBase(w[IR3]);
        const ScalarT ii3 = this->toComponentBase(w[II3]);
        const ScalarT ir4 = this->toComponentBase(w[IR4]);
        const ScalarT ii4 = this->toComponentBase(w[II4]);
        const ScalarT vr  = w[VR];
        const ScalarT vi  = w[VI];
        const ScalarT vr2 = w[VR2];
        const ScalarT vi2 = w[VI2];
        const ScalarT vr3 = w[VR3];
        const ScalarT vi3 = w[VI3];
        const ScalarT vr4 = w[VR4];
        const ScalarT vi4 = w[VI4];

        const ScalarT iq1 = reactiveCurrent(vr, vi, ir, ii);
        const ScalarT iq2 = reactiveCurrent(vr2, vi2, ir2, ii2);
        const ScalarT iq3 = reactiveCurrent(vr3, vi3, ir3, ii3);
        const ScalarT iq4 = reactiveCurrent(vr4, vi4, ir4, ii4);
        const ScalarT uc  = Kc_ * (K2_ * iq2 + K3_ * iq3 + K4_ * iq4 - K1_ * iq1);

        f[VC] = -vc_dot + Math::antiwindup(vc, (uc - vc) / T_, Vmin_, Vmax_);
        f[EC] = -ec + magnitude(vr, vi) - vc;

        return 0;
      }

      //
      //  Private methods
      //

      /// Bus of a unit, the terminal bus of the machine when unattached
      template <typename scalar_type, typename index_type>
      const BusPort<scalar_type, index_type>& Ccomp4<scalar_type, index_type>::unitBus(Ccomp4Buses unit) const
      {
        const auto& port = bus_ports_[unit];
        if (port.connected())
        {
          return port;
        }
        return bus_ports_.template get<Ccomp4Buses::bus>();
      }

      /// Terminal voltage magnitude
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ccomp4<scalar_type, index_type>::magnitude(ScalarT vr, ScalarT vi) const
      {
        return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
      }

      /// Reactive component of a terminal current
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ccomp4<scalar_type, index_type>::reactiveCurrent(ScalarT vr, ScalarT vi, ScalarT ir, ScalarT ii) const
      {
        return (vi * ir - vr * ii) * (ONE<RealT> / magnitude(vr, vi));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ccomp4<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ccomp4");
        const Model::ParameterReader    reader(data, "Ccomp4");

        ec_  = initial_values.requireReal(InitialValue::ec);
        ir_  = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_  = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ir2_ = initial_values.readReal(InitialValue::ir2).value_or(ir2_);
        ii2_ = initial_values.readReal(InitialValue::ii2).value_or(ii2_);
        ir3_ = initial_values.readReal(InitialValue::ir3).value_or(ir3_);
        ii3_ = initial_values.readReal(InitialValue::ii3).value_or(ii3_);
        ir4_ = initial_values.readReal(InitialValue::ir4).value_or(ir4_);
        ii4_ = initial_values.readReal(InitialValue::ii4).value_or(ii4_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        K1_   = reader.readReal(Params::K1).value_or(K1_);
        K2_   = reader.readReal(Params::K2).value_or(K2_);
        K3_   = reader.readReal(Params::K3).value_or(K3_);
        K4_   = reader.readReal(Params::K4).value_or(K4_);
        Kc_   = reader.readReal(Params::Kc).value_or(Kc_);
        T_    = reader.readNonNegative(Params::T).value_or(T_);
        Vmax_ = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_ = reader.readReal(Params::Vmin).value_or(Vmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ccomp4<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ec, [this]
                      { return y_.getData()[EC]; });
        monitor_->set(Variable::vc, [this]
                      { return y_.getData()[VC]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ccomp4<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
