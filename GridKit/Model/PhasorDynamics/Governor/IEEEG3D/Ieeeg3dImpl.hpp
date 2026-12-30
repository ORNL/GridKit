/**
 * @file Ieeeg3dImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG3D governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3D/Ieeeg3d.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3D/Ieeeg3dData.hpp>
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
       * @brief Construct an IEEEG3D governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeeg3d<scalar_type, index_type>::Ieeeg3d(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ieeeg3dInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg3dExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg3dCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieeeg3d<scalar_type, index_type>::~Ieeeg3d() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3d<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Ieeeg3dSignalOutputs::pmech>())
        {
          port.link(&h[PMECH], &h_indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the IEEEG3D configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeeg3d<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeeg3d");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && Uo_ > ZERO<RealT>, "Uc must be negative and Uo positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(A11_ > ZERO<RealT> && A23_ > ZERO<RealT>, "A11 and A23 must be positive");
        checks.check(dbL_ <= ZERO<RealT> && dbH_ >= ZERO<RealT>, "dbL must not be positive and dbH not negative");
        checks.check(ports_.out.template get<Ieeeg3dSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3d<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeeg3d: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        w[OMEGA] = ScalarT{speed_};
        w[PREF]  = ScalarT{pref_};
        w[PAUX]  = ScalarT{paux_};
        w_.setDataUpdated();

        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT g{this->toComponentBase(pmech_) / A23_};
        const ScalarT err = pref + paux - speedError(ScalarT{speed_}) - Rperm_ * g;

        y[XT] = g;
        y[V]  = std::clamp(static_cast<RealT>(err / Tg_), Uc_, Uo_);
        y[G]  = g;
        y[XR] = g;
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[PMECH] = ScalarT{pmech_};
        h_.setDataUpdated();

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
      int Ieeeg3d<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[V]  = true;
        tag_[G]  = true;
        tag_[XR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeeg3d<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ieeeg3d<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ieeeg3d<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeeg3d<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeeg3d<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt = y[XT];
        const ScalarT v  = y[V];
        const ScalarT g  = y[G];
        const ScalarT xr = y[XR];

        const ScalarT xt_dot = yp[XT];
        const ScalarT v_dot  = yp[V];
        const ScalarT g_dot  = yp[G];
        const ScalarT xr_dot = yp[XR];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT err = pref + paux - speedError(omega) - Rperm_ * g - Rtemp_ * (g - xr);

        f[XT] = -xt_dot + (g - xt) / Tlag_;
        f[V]  = -v_dot + Math::antiwindup(v, (err / Tg_ - v) / Tp_, Uc_, Uo_);
        f[G]  = -g_dot + Math::antiwindup(g, Math::clamp(v, Uc_, Uo_), Pmin_, Pmax_);
        f[XR] = -xr_dot + (g - xr) / Tr_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeeg3d<scalar_type, index_type>::evaluateCouplingResidual(const ScalarT* y, ScalarT* h)
      {
        h[PMECH] = this->toSystemBase(A23_ * Math::leadlag(y[G], y[XT], Tlead_, Tlag_));

        return 0;
      }

      //
      //  Private methods
      //

      /// Speed deviation after the deadband
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ieeeg3d<scalar_type, index_type>::speedError(ScalarT omega) const
      {
        return Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3d<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieeeg3d");
        const Model::ParameterReader    reader(data, "Ieeeg3d");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Uo_    = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_    = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        Rperm_ = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_ = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);
        A11_   = reader.readReal(Params::A11).value_or(A11_);
        A13_   = reader.readReal(Params::A13).value_or(A13_);
        A21_   = reader.readReal(Params::A21).value_or(A21_);
        A23_   = reader.readReal(Params::A23).value_or(A23_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3d<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return h_.getData()[PMECH]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::velocity, [this]
                      { return y_.getData()[V]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3d<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<IEEEG3D_MANIFEST>({&Tg_, &Tp_, &Tr_, &Tw_});

        Tlead_ = (A11_ - A13_ * A21_ / A23_) * Tw_;
        Tlag_  = A11_ * Tw_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
