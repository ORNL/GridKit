/**
 * @file HygovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOV turbine-governor model.
 *
 * See the model notes in `GridKit/Model/Controller/README.md`.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Hygov/Hygov.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Hygov<real_type>::Hygov(const data_type& data)
      {
        using ParameterT = HygovParameters;

        const ParameterReader reader(data, "Hygov");

        Trate_  = reader.readReal(ParameterT::Trate).value_or(Trate_);
        Rperm_  = reader.readReal(ParameterT::Rperm).value_or(Rperm_);
        Rtemp_  = reader.readReal(ParameterT::Rtemp).value_or(Rtemp_);
        Tr_     = reader.readNonNegative(ParameterT::Tr).value_or(Tr_);
        Tf_     = reader.readNonNegative(ParameterT::Tf).value_or(Tf_);
        Tg_     = reader.readNonNegative(ParameterT::Tg).value_or(Tg_);
        Velm_   = reader.readReal(ParameterT::Velm).value_or(Velm_);
        Gmax_   = reader.readReal(ParameterT::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(ParameterT::Gmin).value_or(Gmin_);
        Tw_     = reader.readNonNegative(ParameterT::Tw).value_or(Tw_);
        At_     = reader.readReal(ParameterT::At).value_or(At_);
        Dturb_  = reader.readReal(ParameterT::Dturb).value_or(Dturb_);
        Qnl_    = reader.readReal(ParameterT::Qnl).value_or(Qnl_);
        Tn_     = reader.readReal(ParameterT::Tn).value_or(Tn_);
        Tnp_    = reader.readNonNegative(ParameterT::Tnp).value_or(Tnp_);
        db1_    = reader.readReal(ParameterT::db1).value_or(db1_);
        db2_    = reader.readReal(ParameterT::db2).value_or(db2_);
        Hdam_   = reader.readReal(ParameterT::Hdam).value_or(Hdam_);
        Gv_[0]  = reader.readReal(ParameterT::Gv0).value_or(Gv_[0]);
        Gv_[1]  = reader.readReal(ParameterT::Gv1).value_or(Gv_[1]);
        Gv_[2]  = reader.readReal(ParameterT::Gv2).value_or(Gv_[2]);
        Gv_[3]  = reader.readReal(ParameterT::Gv3).value_or(Gv_[3]);
        Gv_[4]  = reader.readReal(ParameterT::Gv4).value_or(Gv_[4]);
        Gv_[5]  = reader.readReal(ParameterT::Gv5).value_or(Gv_[5]);
        Pgv_[0] = reader.readReal(ParameterT::Pgv0).value_or(Pgv_[0]);
        Pgv_[1] = reader.readReal(ParameterT::Pgv1).value_or(Pgv_[1]);
        Pgv_[2] = reader.readReal(ParameterT::Pgv2).value_or(Pgv_[2]);
        Pgv_[3] = reader.readReal(ParameterT::Pgv3).value_or(Pgv_[3]);
        Pgv_[4] = reader.readReal(ParameterT::Pgv4).value_or(Pgv_[4]);
        Pgv_[5] = reader.readReal(ParameterT::Pgv5).value_or(Pgv_[5]);

        setDerivedParameters();
      }

      template <typename real_type>
      void Hygov<real_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM<RealT> || Tf_ < TIME_CONSTANT_MINIMUM<RealT> || Tg_ < TIME_CONSTANT_MINIMUM<RealT> || Tw_ < TIME_CONSTANT_MINIMUM<RealT> || Tnp_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Hygov: Tr, Tf, Tg, Tw and Tnp below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM<RealT>);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM<RealT>);
        Tg_  = std::max(Tg_, TIME_CONSTANT_MINIMUM<RealT>);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM<RealT>);
        Tnp_ = std::max(Tnp_, TIME_CONSTANT_MINIMUM<RealT>);

        // All points at zero mean that no curve is given
        const auto nonzero = [](RealT value)
        { return value != ZERO<RealT>; };
        if (std::ranges::none_of(Gv_, nonzero) && std::ranges::none_of(Pgv_, nonzero))
        {
          Gv_  = {0.0, 0.2, 0.4, 0.6, 0.8, 1.0};
          Pgv_ = Gv_;
        }
      }

      template <typename real_type>
      ConfigurationChecks Hygov<real_type>::verify() const
      {
        ConfigurationChecks checks("Hygov");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Rtemp_ > ZERO<RealT>, "Rtemp must be positive");
        checks.check(Velm_ >= ZERO<RealT>, "Velm must be non-negative");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(At_ > ZERO<RealT>, "At must be positive");
        checks.check(Dturb_ >= ZERO<RealT>, "Dturb must be non-negative");
        checks.check(Tn_ >= ZERO<RealT>, "Tn must be non-negative");
        checks.check(db1_ >= ZERO<RealT>, "db1 must be non-negative");
        checks.check(db2_ == ZERO<RealT>, "db2 must be zero, since backlash is not supported");
        checks.check(Hdam_ > ZERO<RealT>, "Hdam must be positive");
        for (size_t i = 1; i < Gv_.size(); ++i)
        {
          checks.check(Gv_[i - 1] < Gv_[i], "Gv points must be strictly increasing");
          checks.check(Pgv_[i - 1] <= Pgv_[i], "Pgv points must be non-decreasing");
        }
        checks.check(Pgv_.front() < Pgv_.back(), "Pgv must rise from the first point to the last");
        checks.check(Gv_.front() <= Gmin_ && Gmax_ <= Gv_.back(), "Gmin and Gmax must be within the Gv points");
        return checks;
      }

      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline value_type Hygov<real_type>::gatePower(value_type gate) const
      {
        value_type power = Pgv_[0];
#ifdef __clang__
#pragma clang loop unroll(full)
#endif
        for (size_t i = 1; i < Gv_.size(); ++i)
        {
          power += Math::linseg(gate, Gv_[i - 1], Gv_[i], Pgv_[i] - Pgv_[i - 1]);
        }
        return power;
      }

      /**
       * @brief Initialize Hygov from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] pmech Mechanical power on the system base.
       * @param[in] gate Supplied gate position on the turbine base.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Hygov<real_type>::initialize(RealT* y, const RealT* w, RealT pmech, RealT gate) const
      {
        const RealT omegadb = Math::deadband1(w[OMEGA], -db1_, db1_);

        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (gate < Gmin_ - limit_tolerance || gate > Gmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Hygov: initial gate is outside [Gmin, Gmax]. "
                                        "Check initial dispatch and gate limits\n";
          return -1;
        }

        const RealT pgv = gatePower(gate);

        y[XN]      = omegadb;
        y[XF]      = ZERO<RealT>;
        y[C]       = gate;
        y[G]       = gate;
        y[Q]       = std::sqrt(Hdam_) * pgv;
        y[OMEGADB] = omegadb;
        y[EF]      = ZERO<RealT>;
        y[FC]      = ZERO<RealT>;
        y[RC]      = ZERO<RealT>;
        y[PGV]     = pgv;
        y[H]       = Hdam_;
        y[PMECH]   = pmech;

        return 0;
      }

      /**
       * @brief Evaluate the Hygov equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @param[in] va_system_base System power base in VA.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Hygov<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const value_type xn      = y[XN];
        const value_type xf      = y[XF];
        const value_type c       = y[C];
        const value_type g       = y[G];
        const value_type q       = y[Q];
        const value_type omegadb = y[OMEGADB];
        const value_type ef      = y[EF];
        const value_type fc      = y[FC];
        const value_type rc      = y[RC];
        const value_type pgv     = y[PGV];
        const value_type head    = y[H];
        const value_type omega   = w[OMEGA];
        const value_type pref    = scale * w[PREF];
        const value_type paux    = scale * w[PAUX];

        f[XN]      = -yp[XN] + (omegadb - xn) / Tnp_;
        f[XF]      = -yp[XF] + (ef - xf) / Tf_;
        f[C]       = -yp[C] + Math::antiwindup(c, rc, Gmin_, Gmax_);
        f[G]       = -yp[G] + (c - g) / Tg_;
        f[Q]       = -yp[Q] + (Hdam_ - head) / Tw_;
        f[OMEGADB] = -omegadb + Math::deadband1(omega, -db1_, db1_);
        f[EF]      = -ef + pref + paux - Math::leadlag(omegadb, xn, Tn_, Tnp_) - Rperm_ * c;
        f[FC]      = -fc + (xf / Tr_ + (ef - xf) / Tf_) / Rtemp_;
        f[RC]      = -rc + Math::clamp(fc, -Velm_, Velm_);
        f[PGV]     = -pgv + gatePower(g);
        f[H]       = -q * q + head * pgv * pgv;
        f[PMECH]   = -y[PMECH] + (At_ * head * (q - Qnl_) - Dturb_ * omega * g) / scale;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
