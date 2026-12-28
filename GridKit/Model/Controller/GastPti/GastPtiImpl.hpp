/**
 * @file GastPtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GASTPTI turbine-governor model.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/GASTPTI`.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/GastPti/GastPti.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      GastPti<real_type>::GastPti(const data_type& data)
      {
        using ParameterT = GastPtiParameters;

        const ParameterReader reader(data, "GastPti");

        R_     = reader.readReal(ParameterT::R).value_or(R_);
        T1_    = reader.readNonNegative(ParameterT::T1).value_or(T1_);
        T2_    = reader.readNonNegative(ParameterT::T2).value_or(T2_);
        T3_    = reader.readNonNegative(ParameterT::T3).value_or(T3_);
        At_    = reader.readReal(ParameterT::At).value_or(At_);
        Kt_    = reader.readReal(ParameterT::Kt).value_or(Kt_);
        Vmax_  = reader.readReal(ParameterT::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(ParameterT::Vmin).value_or(Vmin_);
        Dturb_ = reader.readReal(ParameterT::Dturb).value_or(Dturb_);
        Trate_ = reader.readReal(ParameterT::Trate).value_or(Trate_);

        setDerivedParameters();
      }

      template <typename real_type>
      void GastPti<real_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM<RealT> || T2_ < TIME_CONSTANT_MINIMUM<RealT> || T3_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "GastPti: T1, T2 and T3 below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM<RealT>);
        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM<RealT>);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM<RealT>);

        s_valve_ = ZERO<RealT>;
        if (Vmin_ < Vmax_)
        {
          s_valve_ = ONE<RealT>;
        }
      }

      template <typename real_type>
      ConfigurationChecks GastPti<real_type>::verify() const
      {
        ConfigurationChecks checks("GastPti");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(At_ >= ZERO<RealT>, "At must be non-negative");
        checks.check(Kt_ >= ZERO<RealT>, "Kt must be non-negative");
        checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        checks.check(Dturb_ >= ZERO<RealT>, "Dturb must be non-negative");
        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        return checks;
      }

      /**
       * @brief Initialize GastPti from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] pmech Mechanical power on the system base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int GastPti<real_type>::initialize(RealT* y, const RealT* w, RealT pmech, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const RealT xflow           = scale * pmech + Dturb_ * w[OMEGA];
        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (xflow < Vmin_ - limit_tolerance || xflow > Vmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "GastPti: initial fuel flow is outside [Vmin, Vmax]. "
                                        "Check initial dispatch and valve limits\n";
          return -1;
        }

        const RealT vload = scale * w[PREF] - w[OMEGA] / R_;
        const RealT vtemp = At_ + Kt_ * (At_ - xflow);

        y[XVALVE] = xflow;
        y[XFLOW]  = xflow;
        y[XTEMP]  = xflow;
        y[VLOAD]  = vload;
        y[VTEMP]  = vtemp;
        y[VLV]    = Math::min(vload, vtemp);
        y[PMECH]  = pmech;

        return 0;
      }

      /**
       * @brief Evaluate the GastPti equations.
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
      [[gnu::always_inline]] inline int GastPti<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * Trate_);

        const value_type xvalve = y[XVALVE];
        const value_type xflow  = y[XFLOW];
        const value_type xtemp  = y[XTEMP];
        const value_type vload  = y[VLOAD];
        const value_type vtemp  = y[VTEMP];
        const value_type vlv    = y[VLV];
        const value_type omega  = w[OMEGA];
        const value_type pref   = scale * w[PREF];

        f[XVALVE] = -yp[XVALVE] + s_valve_ * Math::antiwindup(xvalve, vlv - xvalve, Vmin_, Vmax_) / T1_;
        f[XFLOW]  = -yp[XFLOW] + (xvalve - xflow) / T2_;
        f[XTEMP]  = -yp[XTEMP] + (xflow - xtemp) / T3_;
        f[VLOAD]  = -vload + pref - omega / R_;
        f[VTEMP]  = -vtemp + At_ + Kt_ * (At_ - xtemp);
        f[VLV]    = -vlv + Math::min(vload, vtemp);
        f[PMECH]  = -y[PMECH] + (xflow - Dturb_ * omega) / scale;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
