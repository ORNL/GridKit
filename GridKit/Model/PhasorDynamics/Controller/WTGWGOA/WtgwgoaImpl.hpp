/**
 * @file WtgwgoaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGWGOA controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGWGOA/Wtgwgoa.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGWGOA/WtgwgoaData.hpp>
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
       * @brief Construct a WTGWGOA controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgwgoa<scalar_type, index_type>::Wtgwgoa(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WtgwgoaInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WtgwgoaExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WtgwgoaCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wtgwgoa<scalar_type, index_type>::~Wtgwgoa() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WtgwgoaSignalOutputs::pref>())
        {
          port.link(&y[PREF], &indices[PREF]);
        }
        return 0;
      }

      /**
       * @brief Validate the WTGWGOA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgwgoa<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgwgoa");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Vwgo_ > ZERO<RealT>, "Vwgo must be positive");
        checks.check(rpw1_ > ZERO<RealT> && rpw2_ > ZERO<RealT>, "rpw1 and rpw2 must be positive");
        checks.check(Pwgo2_ >= Pwgo1_, "Pwgo2 must be at least Pwgo1");
        checks.check(ports_.out.template get<WtgwgoaSignalOutputs::pref>().connected(), "pref output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wtgwgoa: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT rec = Math::sigmoid(sharp_ * (ec - Vwgo_ - eps_));
        const ScalarT xt  = Trest_ + Tau_ * rec;
        const ScalarT low = Math::sigmoid(sharp_ * (Vwgo_ - ec));

        y[VTF]  = ec;
        y[XT]   = xt;
        y[PW]   = Pwgo1_ + (ONE<RealT> - low) * (rpw1_ * (Math::ramp(xt) - Math::ramp(xt - T1_)) + rpw2_ * (Math::ramp(xt - T2_) - Math::ramp(xt - Tend_)));
        y[PREF] = pref_;

        w[PREF0] = ScalarT{pref0_};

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
      int Wtgwgoa<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VTF] = true;
        tag_[XT]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wtgwgoa<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgwgoa<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wtgwgoa<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vtf  = y[VTF];
        const ScalarT xt   = y[XT];
        const ScalarT pw   = y[PW];
        const ScalarT pref = y[PREF];

        const ScalarT vtf_dot = yp[VTF];
        const ScalarT xt_dot  = yp[XT];

        const ScalarT pref0 = this->toComponentBase(w[PREF0]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT low  = Math::sigmoid(sharp_ * (Vwgo_ - vtf));
        const ScalarT rec  = Math::sigmoid(sharp_ * (vtf - Vwgo_ - eps_));
        const ScalarT done = Math::sigmoid(pw - pref0);

        f[VTF]  = -vtf_dot + (ec - vtf) / Tfltr_;
        f[XT]   = -xt_dot + (ONE<RealT> - low) * (rec + done * (Trest_ - xt) / Tau_) - low * xt / Tau_;
        f[PW]   = -pw + Pwgo1_ + (ONE<RealT> - low) * (rpw1_ * (Math::ramp(xt) - Math::ramp(xt - T1_)) + rpw2_ * (Math::ramp(xt - T2_) - Math::ramp(xt - Tend_)));
        f[PREF] = -this->toComponentBase(pref) + Math::min(pw, pref0);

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
      void Wtgwgoa<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wtgwgoa");
        const Model::ParameterReader    reader(data, "Wtgwgoa");

        pref_  = initial_values.requireReal(InitialValue::pref);
        pref0_ = initial_values.readReal(InitialValue::pref0).value_or(pref0_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Vwgo_  = reader.readReal(Params::Vwgo).value_or(Vwgo_);
        Pwgo1_ = reader.readNonNegative(Params::Pwgo1).value_or(Pwgo1_);
        rpw1_  = reader.readReal(Params::rpw1).value_or(rpw1_);
        Pwgo2_ = reader.readNonNegative(Params::Pwgo2).value_or(Pwgo2_);
        rpw2_  = reader.readReal(Params::rpw2).value_or(rpw2_);
        Thold_ = reader.readNonNegative(Params::Thold).value_or(Thold_);
        eps_   = reader.readNonNegative(Params::eps).value_or(eps_);
        Tfltr_ = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgwgoa<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pref, [this]
                      { return y_.getData()[PREF]; });
        monitor_->set(Variable::pwgo, [this]
                      { return y_.getData()[PW]; });
        monitor_->set(Variable::vtfilt, [this]
                      { return y_.getData()[VTF]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgwgoa<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WTGWGOA_MANIFEST>({&Tfltr_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        T1_    = (Pwgo2_ - Pwgo1_) / rpw1_;
        T2_    = T1_ + Thold_;
        Tend_  = T2_ + static_cast<RealT>(10.0) / rpw2_;
        Trest_ = Tend_ + static_cast<RealT>(0.2);
        Tau_   = static_cast<RealT>(5.0e-3);
        sharp_ = static_cast<RealT>(15.0);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
