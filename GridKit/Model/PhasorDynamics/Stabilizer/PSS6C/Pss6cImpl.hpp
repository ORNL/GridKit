/**
 * @file Pss6cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS6C stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS6C/Pss6c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS6C/Pss6cData.hpp>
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
       * @brief Construct a PSS6C stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss6c<scalar_type, index_type>::Pss6c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Pss6cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Pss6cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Pss6cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Pss6c<scalar_type, index_type>::~Pss6c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Pss6cSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the PSS6C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss6c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss6c");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Td_ > ZERO<RealT>, "Td must be positive");
        checks.check(Ti1_ > ZERO<RealT> && Ti2_ > ZERO<RealT> && Ti3_ > ZERO<RealT> && Ti4_ > ZERO<RealT>, "Ti1, Ti2, Ti3, and Ti4 must be positive");
        checks.check(Vsi1min_ < Vsi1max_, "Vsi1min must be less than Vsi1max");
        checks.check(Vsi2min_ < Vsi2max_, "Vsi2min must be less than Vsi2max");
        checks.check(VSTmin_ <= ZERO<RealT> && VSTmax_ >= ZERO<RealT>, "VSTmin must be nonpositive and VSTmax nonnegative");
        checks.check(PSSActivation_ == PSSDeactivation_, "PSSDeactivation must equal PSSActivation");
        checks.check(ports_.in.template get<Pss6cSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Pss6cSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Pss6c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};

        const ScalarT c1 = Math::clamp(pelec, Vsi1min_, Vsi1max_);
        const ScalarT c2 = Math::clamp(omega, Vsi2min_, Vsi2max_);
        const ScalarT x3 = Ks2_ * c2;
        const ScalarT x4 = Ks1_ * c1;
        const ScalarT v1 = c1 - x4;

        y[X1]  = v1;
        y[X2]  = c1;
        y[X3]  = x3;
        y[X4]  = x4;
        y[X5]  = x3;
        y[X6]  = ZERO<RealT>;
        y[X7]  = ZERO<RealT>;
        y[X8]  = ZERO<RealT>;
        y[X9]  = ZERO<RealT>;
        y[X10] = pelec;
        y[VSS] = output_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};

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
      int Pss6c<scalar_type, index_type>::tagDifferentiable()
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
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Pss6c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Pss6c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pss6c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pss6c<scalar_type, index_type>::evaluateInternalResidual(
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

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);

        const ScalarT c1 = Math::clamp(pelec, Vsi1min_, Vsi1max_);
        const ScalarT c2 = Math::clamp(omega, Vsi2min_, Vsi2max_);
        const ScalarT v1 = x2 - x4 - Macc_ / T4_ * (x3 - x5);
        const ScalarT v6 = x1 - v1 - x6 / Ti1_ - x7 / Ti2_ - x8 / Ti3_ - x9 / Ti4_;
        const ScalarT v7 = K0_ * v6 + K1_ / Ti1_ * x6 + K2_ / Ti2_ * x7 + K3_ / Ti3_ * x8 + K4_ / Ti4_ * x9;
        const ScalarT gp = ONE<RealT> + pss_on_ * (Math::above(x10, Pon_) - ONE<RealT>);

        f[X1]  = -x1_dot + (v1 - x1) / Td_;
        f[X2]  = -x2_dot + (c1 - x2) / T1_;
        f[X3]  = -x3_dot + (Ks2_ * c2 - x3) / T2_;
        f[X4]  = -x4_dot + (Ks1_ * x2 - x4) / T3_;
        f[X5]  = -x5_dot + (x3 - x5) / T4_;
        f[X6]  = -x6_dot + v6;
        f[X7]  = -x7_dot + x6 / Ti1_;
        f[X8]  = -x8_dot + Ki3_ / Ti2_ * x7;
        f[X9]  = -x9_dot + Ki4_ / Ti3_ * x8;
        f[X10] = -x10_dot + (pelec - x10) / Tpgfilt_;
        f[VSS] = -vss + gp * Math::clamp(Ks_ * v7, VSTmin_, VSTmax_);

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
      void Pss6c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pss6c");
        const Model::ParameterReader    reader(data, "Pss6c");

        output_ = initial_values.requireReal(InitialValue::output);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_             = reader.readReal(Params::mva).value_or(mva_);
        Ks1_             = reader.readReal(Params::Ks1).value_or(Ks1_);
        T1_              = reader.readNonNegative(Params::T1).value_or(T1_);
        T3_              = reader.readNonNegative(Params::T3).value_or(T3_);
        Ks2_             = reader.readReal(Params::Ks2).value_or(Ks2_);
        Macc_            = reader.readReal(Params::Macc).value_or(Macc_);
        T2_              = reader.readNonNegative(Params::T2).value_or(T2_);
        T4_              = reader.readNonNegative(Params::T4).value_or(T4_);
        Td_              = reader.readReal(Params::Td).value_or(Td_);
        K0_              = reader.readReal(Params::K0).value_or(K0_);
        K1_              = reader.readReal(Params::K1).value_or(K1_);
        K2_              = reader.readReal(Params::K2).value_or(K2_);
        K3_              = reader.readReal(Params::K3).value_or(K3_);
        K4_              = reader.readReal(Params::K4).value_or(K4_);
        Ki3_             = reader.readNonNegative(Params::Ki3).value_or(Ki3_);
        Ki4_             = reader.readNonNegative(Params::Ki4).value_or(Ki4_);
        Ks_              = reader.readReal(Params::Ks).value_or(Ks_);
        Ti1_             = reader.readReal(Params::Ti1).value_or(Ti1_);
        Ti2_             = reader.readReal(Params::Ti2).value_or(Ti2_);
        Ti3_             = reader.readReal(Params::Ti3).value_or(Ti3_);
        Ti4_             = reader.readReal(Params::Ti4).value_or(Ti4_);
        Vsi1max_         = reader.readReal(Params::Vsi1max).value_or(Vsi1max_);
        Vsi1min_         = reader.readReal(Params::Vsi1min).value_or(Vsi1min_);
        Vsi2max_         = reader.readReal(Params::Vsi2max).value_or(Vsi2max_);
        Vsi2min_         = reader.readReal(Params::Vsi2min).value_or(Vsi2min_);
        VSTmax_          = reader.readReal(Params::VSTmax).value_or(VSTmax_);
        VSTmin_          = reader.readReal(Params::VSTmin).value_or(VSTmin_);
        PSSActivation_   = reader.readNonNegative(Params::PSSActivation).value_or(PSSActivation_);
        PSSDeactivation_ = reader.readNonNegative(Params::PSSDeactivation).value_or(PSSDeactivation_);
        Tpgfilt_         = reader.readNonNegative(Params::Tpgfilt).value_or(Tpgfilt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pss6c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss6c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PSS6C_MANIFEST>({&T1_, &T3_, &T2_, &T4_, &Tpgfilt_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        pss_on_ = static_cast<RealT>(PSSActivation_ > ZERO<RealT>);
        Pon_    = PSSActivation_ * static_cast<RealT>(1.0e6) / va_component_base_;
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
