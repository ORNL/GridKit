/**
 * @file Wt1pbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT1PB controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT1PB/Wt1pb.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT1PB/Wt1pbData.hpp>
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
       * @brief Construct a WT1PB controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt1pb<scalar_type, index_type>::Wt1pb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt1pbInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt1pbExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt1pbCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt1pb<scalar_type, index_type>::~Wt1pb() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt1pb<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt1pbSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &y_indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT1PB configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt1pb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt1pb");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Rmin_ < ZERO<RealT> && Rmax_ > ZERO<RealT>, "Rmin must be negative and Rmax positive");
        checks.check(ZERO<RealT> < Vt1_ && Vt1_ < Vt2_ && Vt2_ < Vt3_ && Vt3_ < Vt4_ && Vt4_ < ONE<RealT>, "Vt1 to Vt4 must increase between 0 and 1");
        checks.check(ports_.out.template get<Wt1pbSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt1pb<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt1pb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w_.setDataUpdated();

        P0_      = this->toComponentBase(pmech_);
        s_power_ = static_cast<RealT>(P0_ >= Pset_);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        y[VTFILT] = ec;
        y[VDIP]   = ec;
        y[XT]     = ZERO<RealT>;
        y[S]      = ZERO<RealT>;
        y[XP]     = P0_;
        y[PMECH]  = pmech_;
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
      int Wt1pb<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VTFILT] = true;
        tag_[VDIP]   = true;
        tag_[XT]     = true;
        tag_[S]      = true;
        tag_[XP]     = true;
        tag_[PMECH]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt1pb<scalar_type, index_type>::setIndices()
      {
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt1pb<scalar_type, index_type>::gather()
      {
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt1pb<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt1pb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt1pb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vtfilt = y[VTFILT];
        const ScalarT vdip   = y[VDIP];
        const ScalarT xt     = y[XT];
        const ScalarT s      = y[S];
        const ScalarT xp     = y[XP];
        const ScalarT pmech  = y[PMECH];

        const ScalarT vtfilt_dot = yp[VTFILT];
        const ScalarT vdip_dot   = yp[VDIP];
        const ScalarT xt_dot     = yp[XT];
        const ScalarT s_dot      = yp[S];
        const ScalarT xp_dot     = yp[XP];
        const ScalarT pmech_dot  = yp[PMECH];

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT ec    = std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
        const ScalarT p     = s_power_ * Math::sigmoid((Vt4_ - vtfilt) / (ONE<RealT> - Vt4_));
        const ScalarT s_dip = ONE<RealT> - Math::below(p, QUARTER<RealT>) * Math::below(s, QUARTER<RealT>);
        const ScalarT vmin  = Math::min(vtfilt, vdip);
        const ScalarT tf    = T4_ + (T3_ - T4_) * Math::below(vdip, Vt3_) + (T2_ - T3_) * Math::below(vdip, Vt2_) + (T1_ - T2_) * Math::below(vdip, Vt1_);
        const ScalarT r     = Math::sigmoid(xt / tf - ONE<RealT>);
        const ScalarT order = P0_ + s * (Pmin_ - P0_);

        f[VTFILT] = -vtfilt_dot + (ec - vtfilt) / Tr_;
        f[VDIP]   = -vdip_dot + ((ONE<RealT> - s_dip) * vtfilt + s_dip * vmin - vdip) / TIMER_RESET_TIME<RealT>;
        f[XT]     = -xt_dot + s_dip - (ONE<RealT> - s_dip) * xt / TIMER_RESET_TIME<RealT>;
        f[S]      = -s_dot + Math::latch(s, p, r) / LATCH_TIME<RealT>;
        f[XP]     = -xp_dot + Math::clamp(order - this->toComponentBase(pmech), Rmin_, Rmax_);
        f[PMECH]  = -pmech_dot + (this->toSystemBase(xp) - pmech) / T_;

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
      void Wt1pb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt1pb");
        const Model::ParameterReader    reader(data, "Wt1pb");

        pmech_ = initial_values.requireReal(InitialValue::pmech);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        Tr_   = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Rmax_ = reader.readReal(Params::Rmax).value_or(Rmax_);
        Rmin_ = reader.readReal(Params::Rmin).value_or(Rmin_);
        T_    = reader.readNonNegative(Params::T).value_or(T_);
        Pmin_ = reader.readReal(Params::Pmin).value_or(Pmin_);
        Pset_ = reader.readReal(Params::Pset).value_or(Pset_);
        Vt1_  = reader.readReal(Params::Vt1).value_or(Vt1_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        Vt2_  = reader.readReal(Params::Vt2).value_or(Vt2_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        Vt3_  = reader.readReal(Params::Vt3).value_or(Vt3_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Vt4_  = reader.readReal(Params::Vt4).value_or(Vt4_);
        T4_   = reader.readNonNegative(Params::T4).value_or(T4_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt1pb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::flag, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::vtfilt, [this]
                      { return y_.getData()[VTFILT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt1pb<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT1PB_MANIFEST>({&Tr_, &T_, &T1_, &T2_, &T3_, &T4_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
