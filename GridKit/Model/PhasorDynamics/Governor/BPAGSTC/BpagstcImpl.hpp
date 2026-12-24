/**
 * @file BpagstcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAGSTC governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTC/Bpagstc.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTC/BpagstcData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
       * @brief Construct a BPAGSTC governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpagstc<scalar_type, index_type>::Bpagstc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpagstcInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpagstc<scalar_type, index_type>::~Bpagstc()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(BpagstcInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<BpagstcExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpagstcSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAGSTC configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpagstc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpagstc");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pdown_ < ZERO<RealT> && ZERO<RealT> < Pup_, "Pdown must be negative and Pup positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(ftotal_ > ZERO<RealT>, "the turbine fractions must have a positive sum");
        checks.check(ports_.out.template get<BpagstcSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<BpagstcSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpagstcSignalInputs::speed>("speed");
        check_attached_signal.template operator()<BpagstcSignalInputs::pref>("pref");
        check_attached_signal.template operator()<BpagstcSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::initialize()
      {
        const auto PGV   = static_cast<size_t>(BpagstcInternalVariables::PGV);
        const auto XLL   = static_cast<size_t>(BpagstcInternalVariables::XLL);
        const auto Y3    = static_cast<size_t>(BpagstcInternalVariables::Y3);
        const auto Y4    = static_cast<size_t>(BpagstcInternalVariables::Y4);
        const auto Y5    = static_cast<size_t>(BpagstcInternalVariables::Y5);
        const auto Y6    = static_cast<size_t>(BpagstcInternalVariables::Y6);
        const auto PMECH = static_cast<size_t>(BpagstcInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpagstc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<BpagstcSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpagstcSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Bpagstc: initial values must be finite\n";
          return 1;
        }

        const RealT pgv = this->toComponentBase(pmech) / ftotal_;

        ret = pgv >= Pmin_ && pgv <= Pmax_;
        if (!ret)
        {
          Log::error() << "Bpagstc: initial valve power is outside the limits\n";
          return 1;
        }

        const RealT y3  = pgv;
        const RealT y4  = pgv;
        const RealT y5  = pgv;
        const RealT y6  = pgv;
        const RealT xll = K1_ * omega;

        y[PGV] = pgv;
        y[XLL] = xll;
        y[Y3]  = y3;
        y[Y4]  = y4;
        y[Y5]  = y5;
        y[Y6]  = y6;

        pref_set_ = this->toSystemBase(pgv + xll + T3_ * inverseClamp(ZERO<RealT>, Pdown_, Pup_) - paux);
        if (auto port = ports_.in.template get<BpagstcSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }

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
      int Bpagstc<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PGV = static_cast<size_t>(BpagstcInternalVariables::PGV);
        const auto XLL = static_cast<size_t>(BpagstcInternalVariables::XLL);
        const auto Y3  = static_cast<size_t>(BpagstcInternalVariables::Y3);
        const auto Y4  = static_cast<size_t>(BpagstcInternalVariables::Y4);
        const auto Y5  = static_cast<size_t>(BpagstcInternalVariables::Y5);
        const auto Y6  = static_cast<size_t>(BpagstcInternalVariables::Y6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PGV] = true;
        tag_[XLL] = true;
        tag_[Y3]  = true;
        tag_[Y4]  = true;
        tag_[Y5]  = true;
        tag_[Y6]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(BpagstcExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpagstcExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpagstcExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpagstcSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpagstcSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpagstcSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(BpagstcExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpagstcExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpagstcExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<BpagstcSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpagstcSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpagstcSignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bpagstc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bpagstc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PGV   = static_cast<size_t>(BpagstcInternalVariables::PGV);
        const auto XLL   = static_cast<size_t>(BpagstcInternalVariables::XLL);
        const auto Y3    = static_cast<size_t>(BpagstcInternalVariables::Y3);
        const auto Y4    = static_cast<size_t>(BpagstcInternalVariables::Y4);
        const auto Y5    = static_cast<size_t>(BpagstcInternalVariables::Y5);
        const auto Y6    = static_cast<size_t>(BpagstcInternalVariables::Y6);
        const auto PMECH = static_cast<size_t>(BpagstcInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(BpagstcExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(BpagstcExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(BpagstcExternalVariables::PAUX);

        const ScalarT pgv   = y[PGV];
        const ScalarT xll   = y[XLL];
        const ScalarT y3    = y[Y3];
        const ScalarT y4    = y[Y4];
        const ScalarT y5    = y[Y5];
        const ScalarT y6    = y[Y6];
        const ScalarT pmech = y[PMECH];

        const ScalarT pgv_dot = yp[PGV];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT y3_dot  = yp[Y3];
        const ScalarT y4_dot  = yp[Y4];
        const ScalarT y5_dot  = yp[Y5];
        const ScalarT y6_dot  = yp[Y6];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        f[PGV]   = -pgv_dot + Math::antiwindup(pgv, Math::clamp((pref + paux - Math::leadlag(K1_ * omega, xll, T2_, T1_) - pgv) / T3_, Pdown_, Pup_), Pmin_, Pmax_);
        f[XLL]   = -xll_dot + (K1_ * omega - xll) / T1_;
        f[Y3]    = -y3_dot + (pgv - y3) / Tch_;
        f[Y4]    = -y4_dot + (y3 - y4) / Trh1_;
        f[Y5]    = -y5_dot + (y4 - y5) / Trh2_;
        f[Y6]    = -y6_dot + (y5 - y6) / Tco_;
        f[PMECH] = -this->toComponentBase(pmech) + Fvhp_ * y3 + Fhp_ * y4 + Fip_ * y5 + Flp_ * y6;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Bpagstc<scalar_type, index_type>::RealT Bpagstc<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Bpagstc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpagstc");

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        K1_    = reader.readNonNegative(Params::K1).value_or(K1_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Pup_   = reader.readReal(Params::Pup).value_or(Pup_);
        Pdown_ = reader.readReal(Params::Pdown).value_or(Pdown_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tch_   = reader.readNonNegative(Params::Tch).value_or(Tch_);
        Fvhp_  = reader.readReal(Params::Fvhp).value_or(Fvhp_);
        Trh1_  = reader.readNonNegative(Params::Trh1).value_or(Trh1_);
        Fhp_   = reader.readReal(Params::Fhp).value_or(Fhp_);
        Trh2_  = reader.readNonNegative(Params::Trh2).value_or(Trh2_);
        Fip_   = reader.readReal(Params::Fip).value_or(Fip_);
        Tco_   = reader.readNonNegative(Params::Tco).value_or(Tco_);
        Flp_   = reader.readReal(Params::Flp).value_or(Flp_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpagstc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(BpagstcInternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(BpagstcInternalVariables::PGV)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpagstc<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpagstc: T1, T3, Tch, Trh1, Trh2, and Tco below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpagstc<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || Tch_ < TIME_CONSTANT_MINIMUM || Trh1_ < TIME_CONSTANT_MINIMUM || Trh2_ < TIME_CONSTANT_MINIMUM || Tco_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_   = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_   = std::max(T3_, TIME_CONSTANT_MINIMUM);
        Tch_  = std::max(Tch_, TIME_CONSTANT_MINIMUM);
        Trh1_ = std::max(Trh1_, TIME_CONSTANT_MINIMUM);
        Trh2_ = std::max(Trh2_, TIME_CONSTANT_MINIMUM);
        Tco_  = std::max(Tco_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        ftotal_ = Fvhp_ + Fhp_ + Fip_ + Flp_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
