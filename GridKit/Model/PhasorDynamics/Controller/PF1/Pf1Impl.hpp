/**
 * @file Pf1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PF1 power factor controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF1/Pf1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PF1/Pf1Data.hpp>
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
       * @brief Construct a PF1 power factor controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pf1<scalar_type, index_type>::Pf1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Pf1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Pf1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Pf1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Pf1<scalar_type, index_type>::~Pf1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Pf1SignalOutputs::vref>())
        {
          port.link(&y[VREF], &indices[VREF]);
        }
        return 0;
      }

      /**
       * @brief Validate the PF1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pf1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pf1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VVTmin_ < VVTmax_, "VVTmin must be less than VVTmax");
        checks.check(VREFmin_ < VREFmax_, "VREFmin must be less than VREFmax");
        checks.check(VADJF_, "VADJF must be true");
        checks.check(TPFC_ == ZERO<RealT>, "TPFC must be 0");
        checks.check(ports_.out.template get<Pf1SignalOutputs::vref>().connected(), "vref output signal must be assigned");
        checks.check(ports_.in.template get<Pf1SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Pf1SignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Pf1: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Pf1SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Pf1SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Pf1SignalInputs::vscl>().connected())
        {
          vscl_on_ = ONE<RealT>;
        }

        Voa_ = static_cast<RealT>(voel - EPSLIM_);
        Vsi_ = static_cast<RealT>(vscl);
        Vua_ = static_cast<RealT>(std::max(static_cast<RealT>(vuel), ZERO<RealT>) + EPSLIM_);

        y[VREF] = vref_;
        y[PT]   = vtr * ir + vti * ii;
        y[QT]   = vti * ir - vtr * ii;

        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[VUEL]  = ScalarT{vuel_};
        w[VOEL]  = ScalarT{voel_};
        w[VSCL]  = ScalarT{vscl_};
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
      int Pf1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VREF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Pf1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Pf1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pf1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pf1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vref = y[VREF];
        const ScalarT pt   = y[PT];
        const ScalarT qt   = y[QT];

        const ScalarT vref_dot = yp[VREF];

        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT vuel  = w[VUEL];
        const ScalarT voel  = w[VOEL];
        const ScalarT vscl  = w[VSCL];
        const ScalarT pfref = w[PFREF];

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT st   = std::sqrt(pt * pt + qt * qt + Smin_ * Smin_);
        const ScalarT pabs = Math::ramp(pt) + Math::ramp(-pt);
        const ScalarT qabs = Math::ramp(qt) + Math::ramp(-qt);
        const ScalarT pfn  = qt * qabs / (st * (st + pabs));
        const ScalarT ci   = ONE<RealT> + it_on_ * (Math::above(GI_ * (ir * ir + ii * ii), VITmin_) - ONE<RealT>);
        const ScalarT cv   = Math::inside(ec, VVTmin_, VVTmax_);
        const ScalarT cu   = ONE<RealT> - vuel_on_ * Math::above(vuel, Vua_);
        const ScalarT co   = ONE<RealT> - voel_on_ * Math::below(voel, Voa_);
        const ScalarT cs   = ONE<RealT> - vscl_on_ * Math::outside(vscl, Vsi_ - EPSLIM_, Vsi_ + EPSLIM_);
        const ScalarT en   = ci * cv * cu * co * cs;
        const ScalarT err  = pfref - pfn;
        const ScalarT dir  = en * (Math::above(err, VPFC_BW_) - Math::below(err, -VPFC_BW_));

        f[VREF] = -vref_dot + KS_ * Math::antiwindup(KN_ * vref, dir, KN_ * VREFmin_, KN_ * VREFmax_);
        f[PT]   = -pt + vtr * ir + vti * ii;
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
      void Pf1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pf1");
        const Model::ParameterReader    reader(data, "Pf1");

        vref_  = initial_values.requireReal(InitialValue::vref);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_  = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        pfref_ = initial_values.readReal(InitialValue::pfref).value_or(pfref_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        VADJF_   = reader.readBool(Params::VADJF).value_or(VADJF_);
        Tslew_   = reader.readNonNegative(Params::Tslew).value_or(Tslew_);
        VREFmax_ = reader.readReal(Params::VREFmax).value_or(VREFmax_);
        VREFmin_ = reader.readReal(Params::VREFmin).value_or(VREFmin_);
        Ton_     = reader.readNonNegative(Params::Ton).value_or(Ton_);
        Toff_    = reader.readNonNegative(Params::Toff).value_or(Toff_);
        VITmin_  = reader.readNonNegative(Params::VITmin).value_or(VITmin_);
        VVTmin_  = reader.readNonNegative(Params::VVTmin).value_or(VVTmin_);
        VVTmax_  = reader.readReal(Params::VVTmax).value_or(VVTmax_);
        VPFC_BW_ = reader.readNonNegative(Params::VPFC_BW).value_or(VPFC_BW_);
        TPFC_    = reader.readNonNegative(Params::TPFC).value_or(TPFC_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pf1<scalar_type, index_type>::initializeMonitor()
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
      void Pf1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PF1_MANIFEST>({&Tslew_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        it_on_ = static_cast<RealT>(VITmin_ > ZERO<RealT>);
        if (VITmin_ > ZERO<RealT>)
        {
          GI_ = ONE<RealT> / VITmin_;
        }
        EPSLIM_ = static_cast<RealT>(6.0) / Math::MU<RealT>;
        Smin_   = static_cast<RealT>(0.01);
        KN_     = static_cast<RealT>(15.0);
        KS_     = (VREFmax_ - VREFmin_) / Tslew_;
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
