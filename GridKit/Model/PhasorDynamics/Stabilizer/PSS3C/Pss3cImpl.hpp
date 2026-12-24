/**
 * @file Pss3cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS3C stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3C/Pss3c.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS3C/Pss3cData.hpp>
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
       * @brief Construct a PSS3C stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss3c<scalar_type, index_type>::Pss3c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Pss3cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Pss3cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Pss3cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Pss3c<scalar_type, index_type>::~Pss3c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Pss3cSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the PSS3C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss3c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss3c");

        checks.check(A4_ == ZERO<RealT> || A3_ > ZERO<RealT>, "A3 must be positive when A4 is nonzero");
        checks.check(A4_ > ZERO<RealT> || A2_ == ZERO<RealT>, "A2 must be zero when A4 is zero");
        checks.check(A4_ > ZERO<RealT> || A3_ > ZERO<RealT> || A1_ == ZERO<RealT>, "A1 must be zero when A3 and A4 are zero");
        checks.check(A8_ == ZERO<RealT> || A7_ > ZERO<RealT>, "A7 must be positive when A8 is nonzero");
        checks.check(A8_ > ZERO<RealT> || A6_ == ZERO<RealT>, "A6 must be zero when A8 is zero");
        checks.check(A8_ > ZERO<RealT> || A7_ > ZERO<RealT> || A5_ == ZERO<RealT>, "A5 must be zero when A7 and A8 are zero");
        checks.check(Vstmin_ <= ZERO<RealT> && Vstmax_ >= ZERO<RealT>, "Vstmin must be nonpositive and Vstmax nonnegative");
        checks.check(PSSActivation_ == PSSDeactivation_, "PSSDeactivation must equal PSSActivation");
        checks.check(PSSActivation_ == ZERO<RealT> || ports_.in.template get<Pss3cSignalInputs::pelec>().connected(), "pelec signal is required when PSSActivation is nonzero");
        checks.check(ports_.in.template get<Pss3cSignalInputs::input1>().connected(), "input1 input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Pss3c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT input1{input1_};
        const ScalarT input2{input2_};
        const ScalarT pelec{pelec_};

        const ScalarT x3 = K1_ * input1;
        const ScalarT x4 = K2_ * input2;
        const ScalarT v3 = K1_ * input1 - tw1_on_ * x3;
        const ScalarT v4 = K2_ * input2 - tw2_on_ * x4;
        const ScalarT x5 = v3 + v4;
        Pon_             = PSSActivation_ * static_cast<RealT>(1.0e6) / va_system_base_;
        const ScalarT x7 = x5 - tw3_on_ * x5;

        y[X1]  = input1;
        y[X2]  = input2;
        y[X3]  = x3;
        y[X4]  = x4;
        y[X5]  = x5;
        y[X6]  = ZERO<RealT>;
        y[X7]  = x7;
        y[X8]  = ZERO<RealT>;
        y[X9]  = x7;
        y[X10] = pelec;
        y[VSS] = output_;

        w[INPUT1] = ScalarT{input1_};
        w[INPUT2] = ScalarT{input2_};
        w[PELEC]  = ScalarT{pelec_};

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
      int Pss3c<scalar_type, index_type>::tagDifferentiable()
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
      int Pss3c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Pss3c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Pss3c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pss3c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pss3c<scalar_type, index_type>::evaluateInternalResidual(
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

        const ScalarT input1 = w[INPUT1];
        const ScalarT input2 = w[INPUT2];
        const ScalarT pelec  = w[PELEC];

        const ScalarT v3 = K1_ * x1 - tw1_on_ * x3;
        const ScalarT v4 = K2_ * x2 - tw2_on_ * x4;
        const ScalarT v5 = v3 + v4 - tw3_on_ * x5;
        const ScalarT d7 = f12_on_ * x6 + R11_ * (v5 - x7);
        const ScalarT d6 = R12_ * (v5 - x7 - A3_ * x6);
        const ScalarT v6 = x7 + f10_on_ * (v5 - x7) + A1_ * d7 + A2_ * d6;
        const ScalarT d9 = f22_on_ * x8 + R21_ * (v6 - x9);
        const ScalarT d8 = R22_ * (v6 - x9 - A7_ * x8);
        const ScalarT v7 = x9 + f20_on_ * (v6 - x9) + A5_ * d9 + A6_ * d8;
        const ScalarT gp = ONE<RealT> + pss_on_ * (Math::above(x10, Pon_) - ONE<RealT>);

        f[X1]  = -x1_dot + (input1 - x1) / T1_;
        f[X2]  = -x2_dot + (input2 - x2) / T2_;
        f[X3]  = -x3_dot + (K1_ * x1 - x3) / Tw1_;
        f[X4]  = -x4_dot + (K2_ * x2 - x4) / Tw2_;
        f[X5]  = -x5_dot + (v3 + v4 - x5) / Tw3_;
        f[X6]  = -x6_dot + d6;
        f[X7]  = -x7_dot + d7;
        f[X8]  = -x8_dot + d8;
        f[X9]  = -x9_dot + d9;
        f[X10] = -x10_dot + (pelec - x10) / Tpgfilt_;
        f[VSS] = -vss + gp * Math::clamp(v7, Vstmin_, Vstmax_);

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
      void Pss3c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pss3c");
        const Model::ParameterReader    reader(data, "Pss3c");

        output_ = initial_values.requireReal(InitialValue::output);
        input1_ = initial_values.readReal(InitialValue::input1).value_or(input1_);
        input2_ = initial_values.readReal(InitialValue::input2).value_or(input2_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        K1_              = reader.readReal(Params::K1).value_or(K1_);
        T1_              = reader.readNonNegative(Params::T1).value_or(T1_);
        Tw1_             = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        K2_              = reader.readReal(Params::K2).value_or(K2_);
        T2_              = reader.readNonNegative(Params::T2).value_or(T2_);
        Tw2_             = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Tw3_             = reader.readNonNegative(Params::Tw3).value_or(Tw3_);
        A1_              = reader.readReal(Params::A1).value_or(A1_);
        A2_              = reader.readReal(Params::A2).value_or(A2_);
        A3_              = reader.readNonNegative(Params::A3).value_or(A3_);
        A4_              = reader.readNonNegative(Params::A4).value_or(A4_);
        A5_              = reader.readReal(Params::A5).value_or(A5_);
        A6_              = reader.readReal(Params::A6).value_or(A6_);
        A7_              = reader.readNonNegative(Params::A7).value_or(A7_);
        A8_              = reader.readNonNegative(Params::A8).value_or(A8_);
        Vstmax_          = reader.readReal(Params::Vstmax).value_or(Vstmax_);
        Vstmin_          = reader.readReal(Params::Vstmin).value_or(Vstmin_);
        PSSActivation_   = reader.readNonNegative(Params::PSSActivation).value_or(PSSActivation_);
        PSSDeactivation_ = reader.readNonNegative(Params::PSSDeactivation).value_or(PSSDeactivation_);
        Tpgfilt_         = reader.readNonNegative(Params::Tpgfilt).value_or(Tpgfilt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pss3c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss3c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PSS3C_MANIFEST>({&T1_, &Tw1_, &T2_, &Tw2_, &Tw3_, &Tpgfilt_});

        tw1_on_ = static_cast<RealT>(Tw1_ > TIME_CONSTANT_MINIMUM<RealT>);
        tw2_on_ = static_cast<RealT>(Tw2_ > TIME_CONSTANT_MINIMUM<RealT>);
        tw3_on_ = static_cast<RealT>(Tw3_ > TIME_CONSTANT_MINIMUM<RealT>);
        f12_on_ = static_cast<RealT>(A4_ > ZERO<RealT>);
        f10_on_ = static_cast<RealT>(A4_ == ZERO<RealT> && A3_ == ZERO<RealT>);
        if (A4_ > ZERO<RealT>)
        {
          R12_ = ONE<RealT> / A4_;
        }
        if (A4_ == ZERO<RealT> && A3_ > ZERO<RealT>)
        {
          R11_ = ONE<RealT> / A3_;
        }
        f22_on_ = static_cast<RealT>(A8_ > ZERO<RealT>);
        f20_on_ = static_cast<RealT>(A8_ == ZERO<RealT> && A7_ == ZERO<RealT>);
        if (A8_ > ZERO<RealT>)
        {
          R22_ = ONE<RealT> / A8_;
        }
        if (A8_ == ZERO<RealT> && A7_ > ZERO<RealT>)
        {
          R21_ = ONE<RealT> / A7_;
        }
        pss_on_ = static_cast<RealT>(PSSActivation_ > ZERO<RealT>);
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
