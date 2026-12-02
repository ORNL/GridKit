/**
 * @file HygovImpl.hpp
 * @brief Definition of an optimal power flow hydro turbine-governor.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Governor/HYGOV/Hygov.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      Hygov<scalar_type, index_type>::Hygov(const ModelDataT& data)
        : ComponentT(std::type_identity<Hygov>{}, data.disambiguation_string)
      {
        initializeParameters(data);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygov");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(At_ > ZERO<RealT>, "At must be positive");
        checks.check(Hdam_ > ZERO<RealT>, "Hdam must be positive");
        for (size_t i = 1; i < Gv_.size(); ++i)
        {
          checks.check(Gv_[i - 1] < Gv_[i], "Gv points must be strictly increasing");
          checks.check(Pgv_[i - 1] <= Pgv_[i], "Pgv points must be non-decreasing");
        }
        checks.check(Gv_.front() <= Gmin_, "Gmin must be at or above the first Gv point");
        checks.check(Gmax_ <= Gv_.back(), "Gmax must be at or below the last Gv point");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::tagInequality()
      {
        const auto GATE    = static_cast<size_t>(HygovInternalConstraints::GATE);
        const auto CURVE   = static_cast<size_t>(HygovInternalConstraints::CURVE);
        const auto TURBINE = static_cast<size_t>(HygovInternalConstraints::TURBINE);

        tag_[GATE]    = false;
        tag_[CURVE]   = false;
        tag_[TURBINE] = false;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Hygov<scalar_type, index_type>::initialize()
      {
        const auto G = static_cast<size_t>(HygovInternalVariables::G);

        x_lower_.getData()[G] = Gmin_;
        x_upper_.getData()[G] = Gmax_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Hygov<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                          const ScalarT* external,
                                                          ScalarT*       g) const
      {
        const auto G       = static_cast<size_t>(HygovInternalVariables::G);
        const auto PGV     = static_cast<size_t>(HygovInternalVariables::PGV);
        const auto PREF    = static_cast<size_t>(HygovInternalVariables::PREF);
        const auto PM      = static_cast<size_t>(HygovExternalVariables::PM);
        const auto GATE    = static_cast<size_t>(HygovInternalConstraints::GATE);
        const auto CURVE   = static_cast<size_t>(HygovInternalConstraints::CURVE);
        const auto TURBINE = static_cast<size_t>(HygovInternalConstraints::TURBINE);

        const ScalarT gate = x[G];
        const ScalarT flow = std::sqrt(Hdam_) * x[PGV];

        g[GATE]    = -Rperm_ * gate + x[PREF];
        g[CURVE]   = -x[PGV] + gatePower(gate);
        g[TURBINE] = -this->toComponentBase(external[PM]) + At_ * Hdam_ * (flow - Qnl_);
      }

      /// Gate-to-power curve of the PhasorDynamics model, a sum of smooth linear segments
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] typename Hygov<scalar_type, index_type>::ScalarT
      Hygov<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        return Pgv_[0]
               + Math::linseg(gate, Gv_[0], Gv_[1], Pgv_[1] - Pgv_[0])
               + Math::linseg(gate, Gv_[1], Gv_[2], Pgv_[2] - Pgv_[1])
               + Math::linseg(gate, Gv_[2], Gv_[3], Pgv_[3] - Pgv_[2])
               + Math::linseg(gate, Gv_[3], Gv_[4], Pgv_[4] - Pgv_[3])
               + Math::linseg(gate, Gv_[4], Gv_[5], Pgv_[5] - Pgv_[4]);
      }

      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = PhasorDynamics::Governor::HygovParameters;

        const Model::ParameterReader reader(data, "Hygov");

        Trate_  = reader.readReal(Params::Trate).value_or(Trate_);
        Rperm_  = reader.readReal(Params::Rperm).value_or(Rperm_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        At_     = reader.readReal(Params::At).value_or(At_);
        Qnl_    = reader.readReal(Params::Qnl).value_or(Qnl_);
        Hdam_   = reader.readReal(Params::Hdam).value_or(Hdam_);
        Gv_[0]  = reader.readReal(Params::Gv0).value_or(Gv_[0]);
        Gv_[1]  = reader.readReal(Params::Gv1).value_or(Gv_[1]);
        Gv_[2]  = reader.readReal(Params::Gv2).value_or(Gv_[2]);
        Gv_[3]  = reader.readReal(Params::Gv3).value_or(Gv_[3]);
        Gv_[4]  = reader.readReal(Params::Gv4).value_or(Gv_[4]);
        Gv_[5]  = reader.readReal(Params::Gv5).value_or(Gv_[5]);
        Pgv_[0] = reader.readReal(Params::Pgv0).value_or(Pgv_[0]);
        Pgv_[1] = reader.readReal(Params::Pgv1).value_or(Pgv_[1]);
        Pgv_[2] = reader.readReal(Params::Pgv2).value_or(Pgv_[2]);
        Pgv_[3] = reader.readReal(Params::Pgv3).value_or(Pgv_[3]);
        Pgv_[4] = reader.readReal(Params::Pgv4).value_or(Pgv_[4]);
        Pgv_[5] = reader.readReal(Params::Pgv5).value_or(Pgv_[5]);
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Hygov<scalar_type, index_type>::setDerivedParameters()
      {
        // An all-zero curve means that none is given
        auto is_nonzero = [](RealT value)
        { return value != ZERO<RealT>; };

        const bool curve_supplied = std::any_of(Gv_.begin(), Gv_.end(), is_nonzero)
                                    || std::any_of(Pgv_.begin(), Pgv_.end(), is_nonzero);
        if (!curve_supplied)
        {
          Gv_  = IDENTITY_CURVE;
          Pgv_ = IDENTITY_CURVE;
        }

        this->setComponentBase(MEGA<RealT> * Trate_);
      }
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit
