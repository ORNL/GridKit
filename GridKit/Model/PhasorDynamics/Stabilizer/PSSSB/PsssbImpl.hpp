/**
 * @file PsssbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSSSB stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSB/Psssb.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSB/PsssbData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a PSSSB stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Psssb<scalar_type, index_type>::Psssb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<PsssbInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<PsssbExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<PsssbCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Psssb<scalar_type, index_type>::~Psssb() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Psssb<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<PsssbSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the PSSSB configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Psssb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Psssb");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(N_ == 0 || (N_ >= 1 && M_ >= 1 && M_ * N_ <= 10), "M and N must be positive with M N at most 10, or N must be zero");
        checks.check(Vstmin_ <= ZERO<RealT> && Vstmax_ >= ZERO<RealT>, "Vstmin must be nonpositive and Vstmax nonnegative");
        checks.check(!Sw1_ || Vtl_ > ZERO<RealT>, "Vtl must be positive when Sw1 is enabled");
        checks.check(ports_.in.template get<PsssbSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<PsssbSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Psssb<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Psssb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT boost{boost_};

        const ScalarT v1  = omega - tw1_on_ * omega;
        const ScalarT v2  = v1 - tw2_on_ * v1;
        const ScalarT v3  = pelec - tw3_on_ * pelec;
        const ScalarT v4  = v3 - tw4_on_ * v3;
        const ScalarT x6  = Ks2_ * v4;
        const ScalarT w0  = v2 + Ks3_ * x6;
        const ScalarT v5  = Ks1_ * (w0 - Ks4_ * x6);
        const ScalarT x19 = sw_on_ * Vk_ * boost;
        Vto_              = static_cast<RealT>(ec);

        y[X1]  = omega;
        y[X2]  = v1;
        y[X3]  = v2;
        y[X4]  = pelec;
        y[X5]  = v3;
        y[X6]  = x6;
        y[X7]  = v5;
        y[X8]  = v5;
        y[X9]  = w0;
        y[X10] = w0;
        y[X11] = w0;
        y[X12] = w0;
        y[X13] = w0;
        y[X14] = w0;
        y[X15] = w0;
        y[X16] = w0;
        y[X17] = w0;
        y[X18] = w0;
        y[X19] = x19;
        y[X20] = x19;
        y[VRT] = w0;
        y[VSS] = output_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[BOOST] = ScalarT{boost_};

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
      int Psssb<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[X3]  = true;
        tag_[X4]  = true;
        tag_[X5]  = true;
        tag_[X6]  = true;
        tag_[X7]  = true;
        tag_[X8]  = true;
        tag_[X9]  = true;
        tag_[X10] = true;
        tag_[X11] = true;
        tag_[X12] = true;
        tag_[X13] = true;
        tag_[X14] = true;
        tag_[X15] = true;
        tag_[X16] = true;
        tag_[X17] = true;
        tag_[X18] = true;
        tag_[X19] = true;
        tag_[X20] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Psssb<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Psssb<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Psssb<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Psssb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Psssb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT x5  = y[X5];
        const ScalarT x6  = y[X6];
        const ScalarT x7  = y[X7];
        const ScalarT x8  = y[X8];
        const ScalarT x9  = y[X9];
        const ScalarT x10 = y[X10];
        const ScalarT x11 = y[X11];
        const ScalarT x12 = y[X12];
        const ScalarT x13 = y[X13];
        const ScalarT x14 = y[X14];
        const ScalarT x15 = y[X15];
        const ScalarT x16 = y[X16];
        const ScalarT x17 = y[X17];
        const ScalarT x18 = y[X18];
        const ScalarT x19 = y[X19];
        const ScalarT x20 = y[X20];
        const ScalarT vrt = y[VRT];
        const ScalarT vss = y[VSS];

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
        const ScalarT x11_dot = yp[X11];
        const ScalarT x12_dot = yp[X12];
        const ScalarT x13_dot = yp[X13];
        const ScalarT x14_dot = yp[X14];
        const ScalarT x15_dot = yp[X15];
        const ScalarT x16_dot = yp[X16];
        const ScalarT x17_dot = yp[X17];
        const ScalarT x18_dot = yp[X18];
        const ScalarT x19_dot = yp[X19];
        const ScalarT x20_dot = yp[X20];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT boost = w[BOOST];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT v1  = omega - tw1_on_ * x1;
        const ScalarT v2  = v1 - tw2_on_ * x2;
        const ScalarT v3  = pelec - tw3_on_ * x4;
        const ScalarT v4  = v3 - tw4_on_ * x5;
        const ScalarT w0  = x3 + Ks3_ * x6;
        const ScalarT w1  = x9 + R1_ * (w0 - x9);
        const ScalarT w2  = x10 + R2_ * (w1 - x10);
        const ScalarT w3  = x11 + R3_ * (w2 - x11);
        const ScalarT w4  = x12 + R4_ * (w3 - x12);
        const ScalarT w5  = x13 + R5_ * (w4 - x13);
        const ScalarT w6  = x14 + R6_ * (w5 - x14);
        const ScalarT w7  = x15 + R7_ * (w6 - x15);
        const ScalarT w8  = x16 + R8_ * (w7 - x16);
        const ScalarT w9  = x17 + R9_ * (w8 - x17);
        const ScalarT w10 = x18 + R10_ * (w9 - x18);
        const ScalarT v5  = Ks1_ * (vrt - Ks4_ * x6);
        const ScalarT v6  = Math::leadlag(v5, x7, T1_, T2_);
        const ScalarT v7  = Math::leadlag(v6, x8, T3_, T4_);
        const ScalarT vb  = sw_on_ * Math::min(x19 - tb_on_ * x20, Vtl_);
        const ScalarT cut = ONE<RealT> + cut_on_ * (Math::inside(ec - Vto_, -Vcutoff_, Vcutoff_) - ONE<RealT>);

        f[X1]  = -x1_dot + (omega - x1) / Tw1_;
        f[X2]  = -x2_dot + (v1 - x2) / Tw2_;
        f[X3]  = -x3_dot + (v2 - x3) / T6_;
        f[X4]  = -x4_dot + (pelec - x4) / Tw3_;
        f[X5]  = -x5_dot + (v3 - x5) / Tw4_;
        f[X6]  = -x6_dot + (Ks2_ * v4 - x6) / T7_;
        f[X7]  = -x7_dot + (v5 - x7) / T2_;
        f[X8]  = -x8_dot + (v6 - x8) / T4_;
        f[X9]  = -x9_dot + (w0 - x9) / T9_;
        f[X10] = -x10_dot + (w1 - x10) / T9_;
        f[X11] = -x11_dot + (w2 - x11) / T9_;
        f[X12] = -x12_dot + (w3 - x12) / T9_;
        f[X13] = -x13_dot + (w4 - x13) / T9_;
        f[X14] = -x14_dot + (w5 - x14) / T9_;
        f[X15] = -x15_dot + (w6 - x15) / T9_;
        f[X16] = -x16_dot + (w7 - x16) / T9_;
        f[X17] = -x17_dot + (w8 - x17) / T9_;
        f[X18] = -x18_dot + (w9 - x18) / T9_;
        f[X19] = -x19_dot + (sw_on_ * Vk_ * boost - x19) / Td1_;
        f[X20] = -x20_dot + (x19 - x20) / Td2_;
        f[VRT] = -vrt + w10;
        f[VSS] = -vss + cut * (Math::clamp(v7, Vstmin_, Vstmax_) + vb);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Lead-to-lag ratio of a ramp-tracking filter stage
       *
       * A ratio of one passes the stage input.
       *
       * @param[in] stage Stage number, from one.
       * @return Lead-to-lag ratio.
       */
      template <typename scalar_type, typename index_type>
      typename Psssb<scalar_type, index_type>::RealT Psssb<scalar_type, index_type>::rampRatio(IdxT stage) const
      {
        if (stage <= N_)
        {
          return T8_ / T9_;
        }
        if (stage <= M_ * N_)
        {
          return ZERO<RealT>;
        }
        return ONE<RealT>;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Psssb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Psssb");
        const Model::ParameterReader    reader(data, "Psssb");

        output_ = initial_values.requireReal(InitialValue::output);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        boost_  = initial_values.readReal(InitialValue::boost).value_or(boost_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        M_       = reader.readInteger(Params::M).value_or(M_);
        N_       = reader.readInteger(Params::N).value_or(N_);
        Tw1_     = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        Tw2_     = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Tw3_     = reader.readNonNegative(Params::Tw3).value_or(Tw3_);
        Tw4_     = reader.readNonNegative(Params::Tw4).value_or(Tw4_);
        T6_      = reader.readNonNegative(Params::T6).value_or(T6_);
        T7_      = reader.readNonNegative(Params::T7).value_or(T7_);
        Ks2_     = reader.readReal(Params::Ks2).value_or(Ks2_);
        Ks3_     = reader.readReal(Params::Ks3).value_or(Ks3_);
        Ks4_     = reader.readReal(Params::Ks4).value_or(Ks4_);
        T8_      = reader.readNonNegative(Params::T8).value_or(T8_);
        T9_      = reader.readNonNegative(Params::T9).value_or(T9_);
        Ks1_     = reader.readReal(Params::Ks1).value_or(Ks1_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);
        Vstmax_  = reader.readReal(Params::Vstmax).value_or(Vstmax_);
        Vstmin_  = reader.readReal(Params::Vstmin).value_or(Vstmin_);
        Sw1_     = reader.readBool(Params::Sw1).value_or(Sw1_);
        Td1_     = reader.readNonNegative(Params::Td1).value_or(Td1_);
        Td2_     = reader.readNonNegative(Params::Td2).value_or(Td2_);
        Vtl_     = reader.readReal(Params::Vtl).value_or(Vtl_);
        Vk_      = reader.readReal(Params::Vk).value_or(Vk_);
        Vcutoff_ = reader.readReal(Params::Vcutoff).value_or(Vcutoff_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Psssb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
        monitor_->set(Variable::vrt, [this]
                      { return y_.getData()[VRT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Psssb<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PSSSB_MANIFEST>({&Tw1_, &Tw2_, &Tw3_, &Tw4_, &T6_, &T7_, &T9_, &T2_, &T4_, &Td1_, &Td2_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        tw1_on_ = static_cast<RealT>(Tw1_ > TIME_CONSTANT_MINIMUM<RealT>);
        tw2_on_ = static_cast<RealT>(Tw2_ > TIME_CONSTANT_MINIMUM<RealT>);
        tw3_on_ = static_cast<RealT>(Tw3_ > TIME_CONSTANT_MINIMUM<RealT>);
        tw4_on_ = static_cast<RealT>(Tw4_ > TIME_CONSTANT_MINIMUM<RealT>);
        R1_     = rampRatio(1);
        R2_     = rampRatio(2);
        R3_     = rampRatio(3);
        R4_     = rampRatio(4);
        R5_     = rampRatio(5);
        R6_     = rampRatio(6);
        R7_     = rampRatio(7);
        R8_     = rampRatio(8);
        R9_     = rampRatio(9);
        R10_    = rampRatio(10);
        sw_on_  = static_cast<RealT>(Sw1_);
        tb_on_  = static_cast<RealT>(Td2_ > TIME_CONSTANT_MINIMUM<RealT>);
        cut_on_ = static_cast<RealT>(Vcutoff_ > ZERO<RealT>);
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
