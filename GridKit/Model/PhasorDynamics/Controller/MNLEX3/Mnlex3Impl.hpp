/**
 * @file Mnlex3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MNLEX3 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX3/Mnlex3.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX3/Mnlex3Data.hpp>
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
       * @brief Construct a MNLEX3 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Mnlex3<scalar_type, index_type>::Mnlex3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Mnlex3InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Mnlex3ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Mnlex3CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Mnlex3<scalar_type, index_type>::~Mnlex3() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Mnlex3SignalOutputs::vuel>())
        {
          port.link(&y[VUEL], &indices[VUEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the MNLEX3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Mnlex3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Mnlex3");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Km_ > ZERO<RealT>, "Km must be positive");
        checks.check(Melmax_ > ZERO<RealT>, "Melmax must be positive");
        checks.check(Kf2_ == ZERO<RealT> || ports_.in.template get<Mnlex3SignalInputs::efd>().connected(), "efd signal is required when Kf2 is nonzero");
        checks.check(ports_.out.template get<Mnlex3SignalOutputs::vuel>().connected(), "vuel output signal must be assigned");
        checks.check(ports_.in.template get<Mnlex3SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Mnlex3SignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Mnlex3: cannot initialize with invalid configuration\n";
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
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT efd{efd_};

        const ScalarT ip = (vtr * ir + vti * ii) / ec;
        const ScalarT iq = (vti * ir - vtr * ii) / ec;
        const ScalarT eu = Qo_ + B_ * ip - iq;

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};

        y[XM]   = std::clamp(static_cast<RealT>(Km_ * eu), static_cast<RealT>(-closed), static_cast<RealT>(Melmax_ + closed));
        y[XF]   = efd;
        y[EU]   = eu;
        y[VUEL] = vuel_;

        w[IR]  = ScalarT{ir_};
        w[II]  = ScalarT{ii_};
        w[EFD] = ScalarT{efd_};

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
      int Mnlex3<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XM] = true;
        tag_[XF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Mnlex3<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Mnlex3<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Mnlex3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xm   = y[XM];
        const ScalarT xf   = y[XF];
        const ScalarT eu   = y[EU];
        const ScalarT vuel = y[VUEL];

        const ScalarT xm_dot = yp[XM];
        const ScalarT xf_dot = yp[XF];

        const ScalarT ir  = this->toComponentBase(w[IR]);
        const ScalarT ii  = this->toComponentBase(w[II]);
        const ScalarT efd = w[EFD];

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT ip = (vtr * ir + vti * ii) / ec;
        const ScalarT iq = (vti * ir - vtr * ii) / ec;
        const ScalarT vf = Kf2_ / Tf2_ * (efd - xf);

        f[XM]   = -xm_dot + Math::antiwindup(xm, (Km_ * (eu - vf) - xm) / Tm_, ZERO<RealT>, Melmax_);
        f[XF]   = -xf_dot + (efd - xf) / Tf2_;
        f[EU]   = -eu + Qo_ + B_ * ip - iq;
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
      void Mnlex3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Mnlex3");
        const Model::ParameterReader    reader(data, "Mnlex3");

        vuel_ = initial_values.requireReal(InitialValue::vuel);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Kf2_    = reader.readNonNegative(Params::Kf2).value_or(Kf2_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Km_     = reader.readReal(Params::Km).value_or(Km_);
        Tm_     = reader.readNonNegative(Params::Tm).value_or(Tm_);
        Melmax_ = reader.readReal(Params::Melmax).value_or(Melmax_);
        Qo_     = reader.readReal(Params::Qo).value_or(Qo_);
        B_      = reader.readReal(Params::B).value_or(B_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Mnlex3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vuel, [this]
                      { return y_.getData()[VUEL]; });
        monitor_->set(Variable::eu, [this]
                      { return y_.getData()[EU]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Mnlex3<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<MNLEX3_MANIFEST>({&Tf2_, &Tm_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
