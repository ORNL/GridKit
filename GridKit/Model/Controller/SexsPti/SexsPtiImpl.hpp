/**
 * @file SexsPtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SEXS-PTI exciter model.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI`.
 */

#pragma once

#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/SexsPti/SexsPti.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      SexsPti<real_type>::SexsPti(const data_type& data)
      {
        using ParameterT = SexsPtiParameters;

        const ParameterReader reader(data, "SexsPti");

        Ta_     = reader.readReal(ParameterT::Ta).value_or(Ta_);
        Tb_     = reader.readReal(ParameterT::Tb).value_or(Tb_);
        Te_     = reader.readReal(ParameterT::Te).value_or(Te_);
        K_      = reader.readReal(ParameterT::K).value_or(K_);
        Efdmax_ = reader.readReal(ParameterT::Efdmax).value_or(Efdmax_);
        Efdmin_ = reader.readReal(ParameterT::Efdmin).value_or(Efdmin_);
      }

      template <typename real_type>
      ConfigurationChecks SexsPti<real_type>::verify() const
      {
        ConfigurationChecks checks("SexsPti");
        checks.check(Ta_ >= ZERO<RealT>, "Ta must be non-negative");
        checks.check(Tb_ > ZERO<RealT>, "Tb must be positive");
        checks.check(Te_ > ZERO<RealT>, "Te must be positive");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        return checks;
      }

      /**
       * @brief Initialize SexsPti from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] efd Field voltage on the exciter base.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int SexsPti<real_type>::initialize(RealT* y, RealT efd) const
      {
        const RealT limit_tolerance = static_cast<RealT>(4.0) * std::numeric_limits<RealT>::epsilon();
        if (efd < Efdmin_ - limit_tolerance || efd > Efdmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "SexsPti: initial field voltage is outside [Efdmin, Efdmax]. "
                                        "Check initial field voltage and limits\n";
          return -1;
        }

        y[XLL] = efd / K_;
        y[EFD] = efd;
        y[VTR] = efd / K_;

        return 0;
      }

      /**
       * @brief Evaluate the SexsPti equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int SexsPti<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
      {
        const value_type xll  = y[XLL];
        const value_type efd  = y[EFD];
        const value_type vtr  = y[VTR];
        const value_type ec   = w[EC];
        const value_type vref = w[VREF];
        const value_type vs   = w[VS];
        const value_type vuel = w[VUEL];
        const value_type voel = w[VOEL];

        f[XLL] = -yp[XLL] + (vtr - xll) / Tb_;
        f[EFD] = -yp[EFD] + Math::antiwindup(efd, (K_ * Math::leadlag(vtr, xll, Ta_, Tb_) - efd) / Te_, Efdmin_, Efdmax_);
        f[VTR] = -vtr - ec + vref + vs + vuel + voel;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
