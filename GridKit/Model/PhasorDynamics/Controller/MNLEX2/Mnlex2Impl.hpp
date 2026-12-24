/**
 * @file Mnlex2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MNLEX2 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX2/Mnlex2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX2/Mnlex2Data.hpp>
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
       * @brief Construct a MNLEX2 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Mnlex2<scalar_type, index_type>::Mnlex2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Mnlex2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Mnlex2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Mnlex2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Mnlex2<scalar_type, index_type>::~Mnlex2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Mnlex2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Mnlex2SignalOutputs::vuel>())
        {
          port.link(&y[VUEL], &indices[VUEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the MNLEX2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Mnlex2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Mnlex2");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Km_ > ZERO<RealT>, "Km must be positive");
        checks.check(Melmax_ > ZERO<RealT>, "Melmax must be positive");
        checks.check(Radius_ > ZERO<RealT>, "Radius must be positive");
        checks.check(ports_.out.template get<Mnlex2SignalOutputs::vuel>().connected(), "vuel output signal must be assigned");
        checks.check(ports_.in.template get<Mnlex2SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Mnlex2SignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Mnlex2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Mnlex2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT vuel{vuel_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};

        const ScalarT dq = vti * ir - vtr * ii - Qo_ * ec * ec;
        const ScalarT pt = vtr * ir + vti * ii;
        const ScalarT rc = Radius_ * ec * ec;
        const ScalarT eu = dq * dq + pt * pt - rc * rc;

        y[XM]   = std::clamp(static_cast<RealT>(Km_ * eu), static_cast<RealT>(-closed), static_cast<RealT>(Melmax_ + closed));
        y[XF]   = vuel;
        y[VUEL] = vuel_;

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
      int Mnlex2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XM] = true;
        tag_[XF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Mnlex2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Mnlex2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Mnlex2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Mnlex2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Mnlex2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xm   = y[XM];
        const ScalarT xf   = y[XF];
        const ScalarT vuel = y[VUEL];

        const ScalarT xm_dot = yp[XM];
        const ScalarT xf_dot = yp[XF];

        const ScalarT ir = this->toComponentBase(w[IR]);
        const ScalarT ii = this->toComponentBase(w[II]);

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT pt = vtr * ir + vti * ii;
        const ScalarT dq = vti * ir - vtr * ii - Qo_ * ec * ec;
        const ScalarT rc = Radius_ * ec * ec;
        const ScalarT eu = dq * dq + pt * pt - rc * rc;
        const ScalarT vf = Kf2_ / Tf2_ * (vuel - xf);

        f[XM]   = -xm_dot + Math::antiwindup(xm, (Km_ * (eu - vf) - xm) / Tm_, ZERO<RealT>, Melmax_);
        f[XF]   = -xf_dot + (vuel - xf) / Tf2_;
        f[VUEL] = -vuel + Math::clamp(xm, ZERO<RealT>, Melmax_);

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
      void Mnlex2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Mnlex2");
        const Model::ParameterReader    reader(data, "Mnlex2");

        vuel_ = initial_values.requireReal(InitialValue::vuel);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Kf2_    = reader.readNonNegative(Params::Kf2).value_or(Kf2_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Km_     = reader.readReal(Params::Km).value_or(Km_);
        Tm_     = reader.readNonNegative(Params::Tm).value_or(Tm_);
        Melmax_ = reader.readReal(Params::Melmax).value_or(Melmax_);
        Qo_     = reader.readReal(Params::Qo).value_or(Qo_);
        Radius_ = reader.readReal(Params::Radius).value_or(Radius_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Mnlex2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vuel, [this]
                      { return y_.getData()[VUEL]; });
        monitor_->set(Variable::xm, [this]
                      { return y_.getData()[XM]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Mnlex2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<MNLEX2_MANIFEST>({&Tf2_, &Tm_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
