/**
 * @file ReecaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a renewable energy electrical control with voltage-dependent current limits.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REECA`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Reeca/Reeca.hpp>
#include <GridKit/Model/Controller/Reecb/ReecbImpl.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Set the derived members of a `Reecb`, and the speed and current limit selections. A current limit of zeros selects none.
       */
      template <typename RealT>
      void Reeca<RealT>::setDerivedParameters()
      {
        ReecbT::setDerivedParameters();

        const auto nonzero = [](RealT value)
        { return std::abs(value) > ZERO<RealT>; };

        p_speed_on = ZERO<RealT>;
        vdl1_on    = ZERO<RealT>;
        vdl2_on    = ZERO<RealT>;
        if (Pflag)
        {
          p_speed_on = ONE<RealT>;
        }
        vdl1_slope = {};
        vdl2_slope = {};
        if (std::ranges::any_of(std::array{Vq1, Iq1, Vq2, Iq2, Vq3, Iq3, Vq4, Iq4}, nonzero))
        {
          vdl1_on    = ONE<RealT>;
          vdl1_slope = {(Iq2 - Iq1) / (Vq2 - Vq1), (Iq3 - Iq2) / (Vq3 - Vq2), (Iq4 - Iq3) / (Vq4 - Vq3)};
        }
        if (std::ranges::any_of(std::array{Vp1, Ip1, Vp2, Ip2, Vp3, Ip3, Vp4, Ip4}, nonzero))
        {
          vdl2_on    = ONE<RealT>;
          vdl2_slope = {(Ip2 - Ip1) / (Vp2 - Vp1), (Ip3 - Ip2) / (Vp3 - Vp2), (Ip4 - Ip3) / (Vp4 - Vp3)};
        }
      }

      /**
       * @brief Check the parameters of a `Reecb`, the delays after a dip and the current limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Reeca<RealT>::verify(ConfigurationChecks& checks) const
      {
        ReecbT::verify(checks);
        checks.check(std::abs(Thld) <= ZERO<RealT>, "Thld must be zero: not supported");
        checks.check(std::abs(Thld2) <= ZERO<RealT>, "Thld2 must be zero: not supported");
        if (vdl1_on > ZERO<RealT>)
        {
          checks.check(Vq1 < Vq2 && Vq2 < Vq3 && Vq3 < Vq4, "Vq points must be strictly increasing");
          checks.check(Iq1 >= ZERO<RealT> && Iq2 >= ZERO<RealT> && Iq3 >= ZERO<RealT> && Iq4 >= ZERO<RealT>, "Iq points must be nonnegative");
        }
        if (vdl2_on > ZERO<RealT>)
        {
          checks.check(Vp1 < Vp2 && Vp2 < Vp3 && Vp3 < Vp4, "Vp points must be strictly increasing");
          checks.check(Ip1 >= ZERO<RealT> && Ip2 >= ZERO<RealT> && Ip3 >= ZERO<RealT> && Ip4 >= ZERO<RealT>, "Ip points must be nonnegative");
        }
      }

      /**
       * @brief Current limit of a voltage, linear between four points and constant beyond them.
       *
       * Each segment rises at its slope between its points, so a limit without points is its first current.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] v Voltage.
       * @param[in] i1 Current at the first point.
       * @param[in] v1 Voltage of the first point.
       * @param[in] v2 Voltage of the second point.
       * @param[in] v3 Voltage of the third point.
       * @param[in] v4 Voltage of the fourth point.
       * @param[in] slope Slopes of the three segments.
       * @return The current limit.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Reeca<RealT>::currentLimit(T v, RealT i1, RealT v1, RealT v2, RealT v3, RealT v4, const std::array<RealT, CURVE_SEGMENTS>& slope)
      {
        return i1
               + slope[0] * (Math::ramp(v - v1) - Math::ramp(v - v2))
               + slope[1] * (Math::ramp(v - v2) - Math::ramp(v - v3))
               + slope[2] * (Math::ramp(v - v3) - Math::ramp(v - v4));
      }

      /**
       * @brief Residuals of a `Reecb`, with the bias of the voltage command, the active-power command times the speed and the current limits of the voltage.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in ReecaInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in ReecaInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Reeca<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        using R = ReecbT;

        const T vt   = u[R::VT_IN];
        const T pe   = u[R::P_IN];
        const T qgen = u[R::Q_IN];

        const T sdip      = Math::inside(vt, this->Vdip, this->Vup);
        const T verr      = Math::deadband2(this->Vref0 - y[R::VMEAS], this->dbd1, this->dbd2);
        const T q_pi      = this->Kqp * y[R::EQ] + y[R::XPIQ];
        const T v_pi      = this->Kvp * y[R::EPIV] + y[R::XPIV];
        const T fpord     = ((ONE<RealT> + p_speed_on * u[OMEGA]) * u[R::PREF] - y[R::PORD]) / this->Tpord;
        // Selected before the factored square, so the inactive path never forms 0 * inf
        const T high      = this->pq_on * y[R::IPCMD] + this->pq_off * y[R::IQCMD];
        const T capacity  = R::sqrtramp(R::circleSquare(this->Imax, high));
        const T iq_circle = this->pq_on * capacity + this->pq_off * this->Imax;
        const T ip_circle = this->pq_on * this->Imax + this->pq_off * capacity;
        const T vdl1      = currentLimit(y[R::VMEAS], Iq1, Vq1, Vq2, Vq3, Vq4, vdl1_slope);
        const T vdl2      = currentLimit(y[R::VMEAS], Ip1, Vp1, Vp2, Vp3, Vp4, vdl2_slope);
        // The smooth minimum can be negative when both limits approach zero.
        const T iq_limit  = vdl1_on * std::max(Math::min(vdl1, iq_circle), T{ZERO<RealT>}) + (ONE<RealT> - vdl1_on) * iq_circle;
        const T ip_limit  = vdl2_on * std::max(Math::min(vdl2, ip_circle), T{ZERO<RealT>}) + (ONE<RealT> - vdl2_on) * ip_circle;

        f[R::VMEAS]  = -yp[R::VMEAS] + (vt - y[R::VMEAS]) / this->Trv;
        f[R::PMEAS]  = -yp[R::PMEAS] + this->q_ref_on * this->pf_on * (pe - y[R::PMEAS]) / this->Tp;
        f[R::XPIQ]   = -yp[R::XPIQ] + sdip * Math::antiwindup(q_pi, this->Kqi * y[R::EQ], this->Vmin, this->Vmax);
        f[R::XPIV]   = -yp[R::XPIV] + sdip * R::awband(v_pi, this->Kvi * y[R::EPIV], iq_limit);
        f[R::QV]     = -yp[R::QV] + this->q_off * sdip * (y[R::QREF] / y[R::VSAFE] - y[R::QV]) / this->Tiq;
        f[R::PORD]   = -yp[R::PORD] + sdip * Math::antiwindup(y[R::PORD], y[R::RPORD], this->Pmin, this->Pmax);
        f[R::VSAFE]  = -y[R::VSAFE] + Math::max(y[R::VMEAS], R::VMEAS_MINIMUM);
        f[R::SDIP]   = -y[R::SDIP] + sdip;
        f[R::IQV]    = -y[R::IQV] + Math::clamp(this->kqv * verr, this->Iql1, this->Iqh1);
        f[R::QREF]   = -y[R::QREF] + this->q_ref_on * (this->pf_on * y[R::PMEAS] * std::tan(u[R::PFAREF]) + this->pf_off * u[R::QEXT]);
        f[R::EQ]     = -y[R::EQ] + this->q_pi_on * (Math::clamp(y[R::QREF], this->Qmin, this->Qmax) - qgen);
        f[R::VPIQ]   = -y[R::VPIQ] + Math::clamp(q_pi, this->Vmin, this->Vmax);
        f[R::EPIV]   = -y[R::EPIV] + this->q_pi_on * y[R::VPIQ] + this->v_ref_on * (Math::clamp(u[R::QEXT], this->Vmin, this->Vmax) + Vref1) - this->q_on * y[R::VMEAS];
        f[R::RPORD]  = -y[R::RPORD] + R::aslew(fpord, this->dPmin, this->dPmax);
        f[R::ILCAP]  = -y[R::ILCAP] + capacity;
        f[R::IQMAX]  = -y[R::IQMAX] + iq_limit;
        f[R::IPMAX]  = -y[R::IPMAX] + ip_limit;
        f[R::IQBASE] = -y[R::IQBASE] + Math::clamp(v_pi, -iq_limit, iq_limit);
        f[R::IQRAW]  = -y[R::IQRAW] + this->q_on * y[R::IQBASE] + this->q_off * y[R::QV] + y[R::IQV];
        f[R::IQCMD]  = -y[R::IQCMD] + Math::clamp(y[R::IQRAW], -iq_limit, iq_limit);
        f[R::IPCMD]  = -y[R::IPCMD] + Math::clamp(y[R::PORD] / y[R::VSAFE], ZERO<RealT>, ip_limit);
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
