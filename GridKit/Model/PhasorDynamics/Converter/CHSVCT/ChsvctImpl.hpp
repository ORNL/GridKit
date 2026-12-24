/**
 * @file ChsvctImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CHSVCT converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHSVCT/Chsvct.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHSVCT/ChsvctData.hpp>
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
       * @brief Construct a CHSVCT converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Chsvct<scalar_type, index_type>::Chsvct(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<ChsvctInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<ChsvctExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<ChsvctCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Chsvct<scalar_type, index_type>::~Chsvct() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<ChsvctSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<ChsvctSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<ChsvctSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the CHSVCT configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Chsvct<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Chsvct");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(V2_ == V1_ && Td2_ == ZERO<RealT>, "V2 must equal V1 and Td2 must be zero; the voltage clamp release logic is not modeled");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Bfmin_ < Bfmax_, "Bfmin must be less than Bfmax");
        checks.check(Bmin_ < Bmax_, "Bmin must be less than Bmax");
        checks.check(Vsmin_ < Vsmax_, "Vsmin must be less than Vsmax");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Chsvct: cannot initialize with invalid configuration\n";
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
        const ScalarT ismf{ismf_};

        const ScalarT bsvc = this->toComponentBase(qbr) / (ec * ec);
        const ScalarT vin  = ec - Xc_ * ec * this->toSystemBase(bsvc);

        y[X1]   = vin;
        y[X2]   = vin;
        y[X3]   = bsvc;
        y[X4]   = bsvc;
        y[X5]   = ZERO<RealT>;
        y[X6]   = ismf;
        y[X7]   = ZERO<RealT>;
        y[X8]   = ZERO<RealT>;
        y[X9]   = ZERO<RealT>;
        y[X10]  = ZERO<RealT>;
        y[BSVC] = bsvc;
        y[VF]   = vin;
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[QBR]  = qbranch_;

        w[VREF] = ScalarT{vref_};
        w[ISMF] = ScalarT{ismf_};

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
      int Chsvct<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]  = in_service_;
        tag_[X2]  = in_service_;
        tag_[X3]  = in_service_;
        tag_[X4]  = in_service_;
        tag_[X5]  = in_service_;
        tag_[X6]  = in_service_;
        tag_[X7]  = in_service_;
        tag_[X8]  = in_service_;
        tag_[X9]  = in_service_;
        tag_[X10] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::setIndices()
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
      void Chsvct<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Chsvct<scalar_type, index_type>::scatter()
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
      int Chsvct<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Chsvct<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Chsvct<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT x10  = y[X10];
        const ScalarT bsvc = y[BSVC];
        const ScalarT vf   = y[VF];
        const ScalarT ir   = y[Y_IR];
        const ScalarT ii   = y[Y_II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x3_dot  = yp[X3];
        const ScalarT x4_dot  = yp[X4];
        const ScalarT x5_dot  = yp[X5];
        const ScalarT x6_dot  = yp[X6];
        const ScalarT x7_dot  = yp[X7];
        const ScalarT x8_dot  = yp[X8];
        const ScalarT x9_dot  = yp[X9];
        const ScalarT x10_dot = yp[X10];

        const ScalarT vref = w[VREF];
        const ScalarT ismf = w[ISMF];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT vin      = ec - Xc_ * ec * this->toSystemBase(bsvc);
        const ScalarT y1       = Math::leadlag(vin, x1, T1_, T2_);
        const ScalarT y6       = Km_ / Tw_ * (ismf - x6);
        const ScalarT y9       = Math::leadlag(y6 - x8, x9, Tm1_, Tm2_);
        const ScalarT vsmf     = Math::clamp(Math::leadlag(y9, x10, Tm3_, Tm4_), Vsmin_, Vsmax_);
        const ScalarT kvc      = ONE<RealT> - clamp_on_ * Math::below(ec, V1_);
        const ScalarT rate_max = (kvc * Bfmax_ - x3) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT rate_min = (kvc * Bfmin_ - x3) / TIME_CONSTANT_MINIMUM<RealT>;

        f[X1]   = -x1_dot + (vin - x1) / T2_;
        f[X2]   = -x2_dot + (y1 - x2) / T4_;
        f[X3]   = -x3_dot + Math::min(Math::max(K_ * (vref - vf + mod_on_ * vsmf), rate_min), rate_max);
        f[X4]   = -x4_dot + x5 / Td1_;
        f[X5]   = -x5_dot + (pade0_ * (x3 - x4) - pade1_ * x5) / Td1_;
        f[X6]   = -x6_dot + (ismf - x6) / Tw_;
        f[X7]   = -x7_dot + x8 / Td3_;
        f[X8]   = -x8_dot + (pade0_ * (y6 - x7) - pade1_ * x8) / Td3_;
        f[X9]   = -x9_dot + (y6 - x8 - x9) / Tm2_;
        f[X10]  = -x10_dot + (y9 - x10) / Tm4_;
        f[BSVC] = -bsvc + Math::clamp(x3 - x5, Bmin_, Bmax_);
        f[VF]   = -vf + Math::leadlag(y1, x2, T3_, T4_);
        f[Y_IR] = -this->toComponentBase(ir) + vi * bsvc;
        f[Y_II] = -this->toComponentBase(ii) - vr * bsvc;
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Chsvct<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Chsvct<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Chsvct");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Chsvct");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        ismf_    = initial_values.readReal(InitialValue::ismf).value_or(ismf_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Switch_ = reader.readBool(Params::Switch).value_or(Switch_);
        Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
        V1_     = reader.readNonNegative(Params::V1).value_or(V1_);
        V2_     = reader.readNonNegative(Params::V2).value_or(V2_);
        Td2_    = reader.readNonNegative(Params::Td2).value_or(Td2_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_     = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        K_      = reader.readReal(Params::K).value_or(K_);
        Bfmax_  = reader.readReal(Params::Bfmax).value_or(Bfmax_);
        Bfmin_  = reader.readReal(Params::Bfmin).value_or(Bfmin_);
        Td1_    = reader.readNonNegative(Params::Td1).value_or(Td1_);
        Bmax_   = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bmin_   = reader.readReal(Params::Bmin).value_or(Bmin_);
        Km_     = reader.readReal(Params::Km).value_or(Km_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Td3_    = reader.readNonNegative(Params::Td3).value_or(Td3_);
        Tm1_    = reader.readNonNegative(Params::Tm1).value_or(Tm1_);
        Tm2_    = reader.readNonNegative(Params::Tm2).value_or(Tm2_);
        Tm3_    = reader.readNonNegative(Params::Tm3).value_or(Tm3_);
        Tm4_    = reader.readNonNegative(Params::Tm4).value_or(Tm4_);
        Vsmax_  = reader.readReal(Params::Vsmax).value_or(Vsmax_);
        Vsmin_  = reader.readReal(Params::Vsmin).value_or(Vsmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Chsvct<scalar_type, index_type>::initializeMonitor()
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
                      { return y_.getData()[BSVC]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Chsvct<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<CHSVCT_MANIFEST>({&T2_, &T4_, &Td1_, &Tw_, &Td3_, &Tm2_, &Tm4_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        mod_on_   = static_cast<RealT>(Switch_);
        pade0_    = static_cast<RealT>(12.0);
        pade1_    = static_cast<RealT>(6.0);
        clamp_on_ = static_cast<RealT>(V1_ > ZERO<RealT>);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
