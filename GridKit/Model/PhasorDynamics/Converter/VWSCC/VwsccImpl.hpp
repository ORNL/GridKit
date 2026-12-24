/**
 * @file VwsccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VWSCC converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VWSCC/Vwscc.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VWSCC/VwsccData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a VWSCC converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Vwscc<scalar_type, index_type>::Vwscc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<VwsccInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<VwsccExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<VwsccCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Vwscc<scalar_type, index_type>::~Vwscc() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<VwsccSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<VwsccSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<VwsccSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the VWSCC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Vwscc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Vwscc");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ksvs_ > ZERO<RealT>, "Ksvs must be positive");
        checks.check(Bpmin_ < Bpmax_, "Bpmin must be less than Bpmax");
        checks.check(Bmin_ < Bmax_, "Bmin must be less than Bmax");
        checks.check(Dv_ > ZERO<RealT> || (Bpmin_ < ZERO<RealT> && Bpmax_ > ZERO<RealT>), "Dv = 0 needs a negative Bpmin and a positive Bpmax");
        checks.check(Vemax_ > ZERO<RealT>, "Vemax must be positive");
        checks.check(a_ == ONE<RealT> && b_ == ONE<RealT>, "a and b must be 1");
        checks.check(Tdelay_ == ZERO<RealT>, "Tdelay must be zero; the controller delay is not modeled");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Vwscc: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT qbr{qbranch_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT bsvs = this->toComponentBase(qbr) / (ec * ec);
        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT verr = vref - vin;
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vs), -Ksvs_ * Vemax_, Ksvs_ * Vemax_);

        y[X1]   = vin;
        y[X2]   = ve;
        y[X3]   = ve;
        y[BSVS] = bsvs;
        y[BR]   = ve;
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[QBR]  = qbranch_;

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};

        w_.setDataUpdated();
        auto* h = h_.getData();
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];
        h_.setDataUpdated();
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
      int Vwscc<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = in_service_;
        tag_[X2]   = in_service_;
        tag_[X3]   = in_service_;
        tag_[BSVS] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vwscc<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vwscc<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Vwscc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vwscc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT bsvs = y[BSVS];
        const ScalarT br   = y[BR];
        const ScalarT ir   = y[Y_IR];
        const ScalarT ii   = y[Y_II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT x3_dot   = yp[X3];
        const ScalarT bsvs_dot = yp[BSVS];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT verr = vref - Math::leadlag(vin, x1, Tc_, Ts1_);
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vs), -Ksvs_ * Vemax_, Ksvs_ * Vemax_);
        const ScalarT v1   = Math::leadlag(ve, x2, Ts2_, Ts3_);
        const ScalarT smax = Math::sigmoid(Ksvs_ * (verr - dvhi_));
        const ScalarT smin = Math::sigmoid(Ksvs_ * (dvlo_ - verr));
        const ScalarT bo   = br + smax * (Bpmax_ + Ksd_ * (verr - Dv_) - br) + smin * (Bpmin_ - br);

        f[X1]   = -x1_dot + (vin - x1) / Ts1_;
        f[X2]   = -x2_dot + (ve - x2) / Ts3_;
        f[X3]   = -x3_dot + (v1 - x3) / Ts5_;
        f[BSVS] = -bsvs_dot + Math::antiwindup(bsvs, (bo - bsvs) / Ts6_, Bmin_, Bmax_);
        f[BR]   = -br + Math::leadlag(v1, x3, Ts4_, Ts5_);
        f[Y_IR] = -this->toComponentBase(ir) + vi * bsvs;
        f[Y_II] = -this->toComponentBase(ii) - vr * bsvs;
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vwscc<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
        h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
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
      void Vwscc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Vwscc");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Vwscc");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Ts1_    = reader.readNonNegative(Params::Ts1).value_or(Ts1_);
        Vemax_  = reader.readReal(Params::Vemax).value_or(Vemax_);
        Ts2_    = reader.readNonNegative(Params::Ts2).value_or(Ts2_);
        Ts3_    = reader.readNonNegative(Params::Ts3).value_or(Ts3_);
        a_      = reader.readReal(Params::a).value_or(a_);
        b_      = reader.readReal(Params::b).value_or(b_);
        Ts4_    = reader.readNonNegative(Params::Ts4).value_or(Ts4_);
        Ts5_    = reader.readNonNegative(Params::Ts5).value_or(Ts5_);
        Ksvs_   = reader.readReal(Params::Ksvs).value_or(Ksvs_);
        Ksd_    = reader.readReal(Params::Ksd).value_or(Ksd_);
        Bmax_   = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bpmax_  = reader.readReal(Params::Bpmax).value_or(Bpmax_);
        Bpmin_  = reader.readReal(Params::Bpmin).value_or(Bpmin_);
        Bmin_   = reader.readReal(Params::Bmin).value_or(Bmin_);
        Ts6_    = reader.readNonNegative(Params::Ts6).value_or(Ts6_);
        Dv_     = reader.readNonNegative(Params::Dv).value_or(Dv_);
        Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tdelay_ = reader.readNonNegative(Params::Tdelay).value_or(Tdelay_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Vwscc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[BSVS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Vwscc<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<VWSCC_MANIFEST>({&Ts1_, &Ts3_, &Ts5_, &Ts6_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dvhi_ = Dv_;
        dvlo_ = -Dv_;
        if (Dv_ == ZERO<RealT>)
        {
          dvhi_ = Bpmax_ / Ksvs_;
          dvlo_ = Bpmin_ / Ksvs_;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
