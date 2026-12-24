/**
 * @file SvcwscImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVCWSC converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/Svcwsc.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/SvcwscData.hpp>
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
       * @brief Construct a SVCWSC converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svcwsc<scalar_type, index_type>::Svcwsc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<SvcwscInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<SvcwscExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<SvcwscCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Svcwsc<scalar_type, index_type>::~Svcwsc() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<SvcwscSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<SvcwscSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<SvcwscSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the SVCWSC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svcwsc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svcwsc");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ksvs_ > ZERO<RealT>, "Ksvs must be positive");
        checks.check(Vemin_ < Vemax_, "Vemin must be less than Vemax");
        checks.check(V1min_ < V1max_, "V1min must be less than V1max");
        checks.check(V2min_ < V2max_, "V2min must be less than V2max");
        checks.check(Bpmin_ < Bpmax_, "Bpmin must be less than Bpmax");
        checks.check(Bmin_ < Bmax_, "Bmin must be less than Bmax");
        checks.check(b_ == 0 || b_ == 1, "b must be 0 or 1");
        checks.check(b_ != 0 || (Vemin_ < ZERO<RealT> && Vemax_ > ZERO<RealT> && V1min_ < ZERO<RealT> && V1max_ > ZERO<RealT>), "integral control needs negative Vemin and V1min and positive Vemax and V1max");
        checks.check(Bshunt_ == ZERO<RealT>, "Bshunt must be zero; the switched shunt is not modeled");
        checks.check(V2vcl_ == V1vcl_ && Tdvcl_ == ZERO<RealT>, "V2vcl must equal V1vcl and Tdvcl must be zero; the voltage clamp release logic is not modeled");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Svcwsc: cannot initialize with invalid configuration\n";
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
        const ScalarT vsi1{vsi1_};
        const ScalarT vsi2{vsi2_};

        const ScalarT bsvs = this->toComponentBase(qbr) / (ec * ec) - Bias_;
        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT x5   = Ks1_ * vsi1;
        const ScalarT x7   = Ks2_ * vsi2;
        const ScalarT vst  = x5 + x7;
        const ScalarT verr = vref - vin;
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vs), Ksvs_ * Vemin_, Ksvs_ * Vemax_);
        const ScalarT v1   = Math::clamp(ve, Ksvs_ * V1min_, Ksvs_ * V1max_);

        ScalarT x3 = bsvs;
        if (b_ == 1)
        {
          x3 = v1;
        }

        const ScalarT kvc = Math::above(ec, V1vcl_);

        y[X1]   = vin;
        y[X2]   = ve;
        y[X3]   = x3;
        y[X4]   = bsvs;
        y[X5]   = x5;
        y[X6]   = x5;
        y[X7]   = x7;
        y[X8]   = x7;
        y[X9]   = vst;
        y[VERR] = verr;
        y[VSCS] = ZERO<RealT>;
        y[BR]   = Math::clamp(x3, kvc * Ksvs_ * V2min_, kvc * Ksvs_ * V2max_);
        y[BSVS] = bsvs;
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[QBR]  = qbranch_;

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[VSI1] = ScalarT{vsi1_};
        w[VSI2] = ScalarT{vsi2_};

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
      int Svcwsc<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = in_service_;
        tag_[X2] = in_service_;
        tag_[X3] = in_service_;
        tag_[X4] = in_service_;
        tag_[X5] = in_service_;
        tag_[X6] = in_service_;
        tag_[X7] = in_service_;
        tag_[X8] = in_service_;
        tag_[X9] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::setIndices()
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
      void Svcwsc<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svcwsc<scalar_type, index_type>::scatter()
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
      int Svcwsc<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Svcwsc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svcwsc<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT x4   = y[X4];
        const ScalarT x5   = y[X5];
        const ScalarT x6   = y[X6];
        const ScalarT x7   = y[X7];
        const ScalarT x8   = y[X8];
        const ScalarT x9   = y[X9];
        const ScalarT verr = y[VERR];
        const ScalarT vscs = y[VSCS];
        const ScalarT br   = y[BR];
        const ScalarT bsvs = y[BSVS];
        const ScalarT ir   = y[Y_IR];
        const ScalarT ii   = y[Y_II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];
        const ScalarT x6_dot = yp[X6];
        const ScalarT x7_dot = yp[X7];
        const ScalarT x8_dot = yp[X8];
        const ScalarT x9_dot = yp[X9];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vsi1 = w[VSI1];
        const ScalarT vsi2 = w[VSI2];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT vst  = Math::leadlag(x5, x6, Ts8_, Ts9_) + Math::leadlag(x7, x8, Ts11_, Ts12_);
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vscs + vs), Ksvs_ * Vemin_, Ksvs_ * Vemax_);
        const ScalarT v1   = Math::clamp(Math::leadlag(ve, x2, Ts2_, Ts3_), Ksvs_ * V1min_, Ksvs_ * V1max_);
        const ScalarT kvc  = Math::above(ec, V1vcl_);
        const ScalarT f3   = (v1 - prop_ * x3) / Ts5_;
        const ScalarT smax = Math::sigmoid(Ksvs_ * (verr - dvhi_));
        const ScalarT smin = Math::sigmoid(Ksvs_ * (dvlo_ - verr));
        const ScalarT bo   = br + smax * (Bpmax_ + Ksd_ * (verr - dvhi_) - br) + smin * (Bpmin_ - br);

        f[X1]   = -x1_dot + (vin - x1) / Ts1_;
        f[X2]   = -x2_dot + (ve - x2) / Ts3_;
        f[X3]   = -x3_dot + Math::min(Math::max(f3, (kvc * Ksvs_ * V2min_ - x3) / TIME_CONSTANT_MINIMUM<RealT>), (kvc * Ksvs_ * V2max_ - x3) / TIME_CONSTANT_MINIMUM<RealT>);
        f[X4]   = -x4_dot + Math::antiwindup(x4, (bo - x4) / Ts6_, Bmin_, Bmax_);
        f[X5]   = -x5_dot + (Ks1_ * vsi1 - x5) / Ts7_;
        f[X6]   = -x6_dot + (x5 - x6) / Ts9_;
        f[X7]   = -x7_dot + (Ks2_ * vsi2 - x7) / Ts10_;
        f[X8]   = -x8_dot + (x7 - x8) / Ts12_;
        f[X9]   = -x9_dot + (vst - x9) / Ts14_;
        f[VERR] = -verr + vref - Math::leadlag(vin, x1, Tc_, Ts1_);
        f[VSCS] = -vscs + Math::clamp(Ksvs_ * Ks3_ * Ts13_ / Ts14_ * (vst - x9), -Ksvs_ * Vscsmax_, Ksvs_ * Vscsmax_) / Ksvs_;
        f[BR]   = -br + Math::clamp(x3 + Ts4_ * f3, kvc * Ksvs_ * V2min_, kvc * Ksvs_ * V2max_);
        f[BSVS] = -bsvs + Math::clamp(x4, Bmin_, Bmax_);
        f[Y_IR] = -this->toComponentBase(ir) + vi * (bsvs + Bias_);
        f[Y_II] = -this->toComponentBase(ii) - vr * (bsvs + Bias_);
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svcwsc<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Svcwsc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svcwsc");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Svcwsc");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vsi1_    = initial_values.readReal(InitialValue::vsi1).value_or(vsi1_);
        vsi2_    = initial_values.readReal(InitialValue::vsi2).value_or(vsi2_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        Ts1_     = reader.readNonNegative(Params::Ts1).value_or(Ts1_);
        Vemax_   = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_   = reader.readReal(Params::Vemin).value_or(Vemin_);
        Ts2_     = reader.readNonNegative(Params::Ts2).value_or(Ts2_);
        Ts3_     = reader.readNonNegative(Params::Ts3).value_or(Ts3_);
        Ts4_     = reader.readNonNegative(Params::Ts4).value_or(Ts4_);
        Ts5_     = reader.readNonNegative(Params::Ts5).value_or(Ts5_);
        Ksvs_    = reader.readReal(Params::Ksvs).value_or(Ksvs_);
        Ksd_     = reader.readReal(Params::Ksd).value_or(Ksd_);
        Bmax_    = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bpmax_   = reader.readReal(Params::Bpmax).value_or(Bpmax_);
        Bpmin_   = reader.readReal(Params::Bpmin).value_or(Bpmin_);
        Bmin_    = reader.readReal(Params::Bmin).value_or(Bmin_);
        Ts6_     = reader.readNonNegative(Params::Ts6).value_or(Ts6_);
        Dv_      = reader.readNonNegative(Params::Dv).value_or(Dv_);
        V1max_   = reader.readReal(Params::V1max).value_or(V1max_);
        V1min_   = reader.readReal(Params::V1min).value_or(V1min_);
        V2max_   = reader.readReal(Params::V2max).value_or(V2max_);
        V2min_   = reader.readReal(Params::V2min).value_or(V2min_);
        Xc_      = reader.readReal(Params::Xc).value_or(Xc_);
        Tc_      = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Bshunt_  = reader.readReal(Params::Bshunt).value_or(Bshunt_);
        Bias_    = reader.readReal(Params::Bias).value_or(Bias_);
        Ks1_     = reader.readReal(Params::Ks1).value_or(Ks1_);
        Ts7_     = reader.readNonNegative(Params::Ts7).value_or(Ts7_);
        Ts8_     = reader.readNonNegative(Params::Ts8).value_or(Ts8_);
        Ts9_     = reader.readNonNegative(Params::Ts9).value_or(Ts9_);
        Ts13_    = reader.readNonNegative(Params::Ts13).value_or(Ts13_);
        Ts14_    = reader.readNonNegative(Params::Ts14).value_or(Ts14_);
        Ks3_     = reader.readReal(Params::Ks3).value_or(Ks3_);
        Vscsmax_ = reader.readNonNegative(Params::Vscsmax).value_or(Vscsmax_);
        Ks2_     = reader.readReal(Params::Ks2).value_or(Ks2_);
        Ts10_    = reader.readNonNegative(Params::Ts10).value_or(Ts10_);
        Ts11_    = reader.readNonNegative(Params::Ts11).value_or(Ts11_);
        Ts12_    = reader.readNonNegative(Params::Ts12).value_or(Ts12_);
        b_       = reader.readInteger(Params::b).value_or(b_);
        V1vcl_   = reader.readNonNegative(Params::V1vcl).value_or(V1vcl_);
        V2vcl_   = reader.readNonNegative(Params::V2vcl).value_or(V2vcl_);
        Tdvcl_   = reader.readNonNegative(Params::Tdvcl).value_or(Tdvcl_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svcwsc<scalar_type, index_type>::initializeMonitor()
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
      void Svcwsc<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SVCWSC_MANIFEST>({&Ts1_, &Ts3_, &Ts5_, &Ts6_, &Ts7_, &Ts9_, &Ts14_, &Ts10_, &Ts12_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dvhi_ = Dv_;
        dvlo_ = -Dv_;
        if (Dv_ == ZERO<RealT>)
        {
          dvhi_ = Bpmax_ / Ksvs_;
          dvlo_ = Bpmin_ / Ksvs_;
        }
        if (b_ == 1)
        {
          prop_ = ONE<RealT>;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
