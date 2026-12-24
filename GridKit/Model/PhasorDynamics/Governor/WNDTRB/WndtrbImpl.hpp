/**
 * @file WndtrbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WNDTRB governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTRB/Wndtrb.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTRB/WndtrbData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WNDTRB governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wndtrb<scalar_type, index_type>::Wndtrb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WndtrbInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WndtrbExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WndtrbCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wndtrb<scalar_type, index_type>::~Wndtrb() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WndtrbSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the WNDTRB configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wndtrb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wndtrb");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(BPRmx_ > ZERO<RealT>, "BPRmx must be positive");
        checks.check(Pwo_ > ZERO<RealT>, "Pwo must be positive");
        checks.check(ports_.out.template get<WndtrbSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wndtrb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT wref{wref_};

        const ScalarT ew = omega - wref;
        const ScalarT fp = this->toComponentBase(pmech) / Pwo_;

        y[XR]    = ew;
        y[THETA] = std::acos(fp) * static_cast<RealT>(180.0) / std::numbers::pi_v<RealT>;
        y[FP]    = fp;
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
        w[WREF]  = ScalarT{wref_};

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
      int Wndtrb<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XR]    = true;
        tag_[THETA] = true;
        tag_[FP]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wndtrb<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wndtrb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wndtrb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xr    = y[XR];
        const ScalarT theta = y[THETA];
        const ScalarT fp    = y[FP];
        const ScalarT pmech = y[PMECH];

        const ScalarT xr_dot    = yp[XR];
        const ScalarT theta_dot = yp[THETA];
        const ScalarT fp_dot    = yp[FP];

        const ScalarT omega = w[OMEGA];
        const ScalarT wref  = w[WREF];

        const ScalarT ew   = omega - wref;
        const ScalarT rate = Math::slew(Kp_ * Math::leadlag(ew, xr, T1_, T2_), BPRmx_);

        f[XR]    = -xr_dot + (ew - xr) / T2_;
        f[THETA] = -theta_dot + Math::antiwindup(theta, rate, ZERO<RealT>, static_cast<RealT>(90.0));
        f[FP]    = -fp_dot + (std::cos(theta * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0)) - fp) / Ta_;
        f[PMECH] = -this->toComponentBase(pmech) + Pwo_ * fp;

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
      void Wndtrb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wndtrb");
        const Model::ParameterReader    reader(data, "Wndtrb");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        wref_  = initial_values.readReal(InitialValue::wref).value_or(wref_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kp_    = reader.readNonNegative(Params::Kp).value_or(Kp_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        BPRmx_ = reader.readReal(Params::BPRmx).value_or(BPRmx_);
        Pwo_   = reader.readReal(Params::Pwo).value_or(Pwo_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wndtrb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::theta, [this]
                      { return y_.getData()[THETA]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wndtrb<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WNDTRB_MANIFEST>({&Ta_, &T2_});
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
