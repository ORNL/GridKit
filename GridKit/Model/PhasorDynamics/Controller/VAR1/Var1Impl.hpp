/**
 * @file Var1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VAR1 var controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR1/Var1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/VAR1/Var1Data.hpp>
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
       * @brief Construct a VAR1 var controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Var1<scalar_type, index_type>::Var1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Var1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Var1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Var1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Var1<scalar_type, index_type>::~Var1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Var1SignalOutputs::vref>())
        {
          port.link(&y[VREF], &indices[VREF]);
        }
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

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VVTmin_ < VVTmax_, "VVTmin must be less than VVTmax");
        checks.check(VREFmin_ < VREFmax_, "VREFmin must be less than VREFmax");
        checks.check(VADJF_, "VADJF must be true");
        checks.check(TVARC_ == ZERO<RealT>, "TVARC must be 0");
        checks.check(ports_.out.template get<Var1SignalOutputs::vref>().connected(), "vref output signal must be assigned");
        checks.check(ports_.in.template get<Var1SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Var1SignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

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
        if (!this->verifyAndLog())
        {
          Log::error() << "Var1: cannot initialize with invalid configuration\n";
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

        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[VUEL] = ScalarT{vuel_};
        w[VOEL] = ScalarT{voel_};
        w[VSCL] = ScalarT{vscl_};
        w[QREF] = ScalarT{qref_};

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
      int Var1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VREF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Var1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Var1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Var1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vref = y[VREF];
        const ScalarT qt   = y[QT];

        const ScalarT vref_dot = yp[VREF];

        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];
        const ScalarT vscl = w[VSCL];
        const ScalarT qref = this->toComponentBase(w[QREF]);

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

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
       * Omitted parameters keep their defaults. The operating point supplies the required values.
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

        vref_ = initial_values.requireReal(InitialValue::vref);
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
                      { return y_.getData()[VREF]; });
        monitor_->set(Variable::qt, [this]
                      { return y_.getData()[QT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Var1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<VAR1_MANIFEST>({&Tslew_});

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

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
