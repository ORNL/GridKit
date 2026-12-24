/**
 * @file PfqrgImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PFQRG regulator model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PFQRG/Pfqrg.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PFQRG/PfqrgData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a PFQRG regulator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pfqrg<scalar_type, index_type>::Pfqrg(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<PfqrgInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<PfqrgExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<PfqrgCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Pfqrg<scalar_type, index_type>::~Pfqrg() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<PfqrgSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the PFQRG configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pfqrg<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pfqrg");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(J_ == 0 || J_ == 1, "J must be zero or one");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Max_ > ZERO<RealT>, "Max must be positive");
        checks.check(ports_.in.template get<PfqrgSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<PfqrgSignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Pfqrg: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        y[XI]  = ZERO<RealT>;
        y[VSS] = output_;

        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[QREF]  = ScalarT{qref_};
        w[PFREF] = ScalarT{pfref_};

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
      int Pfqrg<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XI]  = true;
        tag_[VSS] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Pfqrg<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pfqrg<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pfqrg<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xi  = y[XI];
        const ScalarT vss = y[VSS];

        const ScalarT xi_dot  = yp[XI];
        const ScalarT vss_dot = yp[VSS];

        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT qref  = this->toComponentBase(w[QREF]);
        const ScalarT pfref = w[PFREF];

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT pt   = vtr * ir + vti * ii;
        const ScalarT qt   = vti * ir - vtr * ii;
        const ScalarT pa   = std::sqrt(pt * pt + EPS_ * EPS_);
        const ScalarT sa   = std::sqrt(pt * pt + qt * qt + EPS_ * EPS_);
        const ScalarT dt   = qt * std::sqrt(qt * qt + EPS_ * EPS_) / (sa * (sa + pa));
        const ScalarT dref = TWO<RealT> * Math::sigmoid(pfref) - ONE<RealT> - pfref;
        const ScalarT err  = q_on_ * (qref - qt) + (ONE<RealT> - q_on_) * (dref - dt);

        f[XI]  = -xi_dot + Ki_ * err;
        f[VSS] = -vss_dot + (Math::clamp(xi + Kp_ * err, -Max_, Max_) - vss) / Tout_;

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
      void Pfqrg<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pfqrg");
        const Model::ParameterReader    reader(data, "Pfqrg");

        output_ = initial_values.requireReal(InitialValue::output);
        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        qref_   = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfref_  = initial_values.readReal(InitialValue::pfref).value_or(pfref_);

        mva_ = reader.readReal(Params::mva).value_or(mva_);
        J_   = reader.readInteger(Params::J).value_or(J_);
        Kp_  = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_  = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Max_ = reader.readReal(Params::Max).value_or(Max_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pfqrg<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pfqrg<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        q_on_ = static_cast<RealT>(J_ == 1);
        EPS_  = static_cast<RealT>(1.0e-3);
        Tout_ = static_cast<RealT>(1.0e-3);
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
