/**
 * @file Hyg3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYG3 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYG3/Hyg3.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYG3/Hyg3Data.hpp>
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
       * @brief Construct a HYG3 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hyg3<scalar_type, index_type>::Hyg3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Hyg3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Hyg3<scalar_type, index_type>::~Hyg3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Hyg3InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Hyg3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Hyg3SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the HYG3 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hyg3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hyg3");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Cflag_ == 1 || Cflag_ == static_cast<IdxT>(-1), "Cflag must be 1 or -1");
        checks.check(Relec_ == ZERO<RealT> || ports_.in.template get<Hyg3SignalInputs::pelec>().connected(), "pelec signal is required when Relec is nonzero");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Velclose_ < ZERO<RealT> && ZERO<RealT> < Velopen_, "Velclose must be negative and Velopen positive");
        checks.check(Kg_ > ZERO<RealT>, "Kg must be positive");
        checks.check(Eps_ == ZERO<RealT>, "deadband hysteresis is not modeled; Eps must be zero");
        checks.check(db2_ == ZERO<RealT>, "gate backlash is not modeled; db2 must be zero");
        checks.check(At_ > ZERO<RealT> && H0_ > ZERO<RealT>, "At and H0 must be positive");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be non-decreasing");
        checks.check(Pmin_ >= Gv1_ && (curve_on_ == ZERO<RealT> || Pmax_ <= Gv6_), "Pmin and Pmax must be within the Gv points");
        checks.check(ports_.out.template get<Hyg3SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Hyg3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Hyg3SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Hyg3SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Hyg3SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Hyg3SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::initialize()
      {
        const auto X1    = static_cast<size_t>(Hyg3InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Hyg3InternalVariables::X2);
        const auto XI    = static_cast<size_t>(Hyg3InternalVariables::XI);
        const auto V     = static_cast<size_t>(Hyg3InternalVariables::V);
        const auto G     = static_cast<size_t>(Hyg3InternalVariables::G);
        const auto Q     = static_cast<size_t>(Hyg3InternalVariables::Q);
        const auto XE    = static_cast<size_t>(Hyg3InternalVariables::XE);
        const auto X3    = static_cast<size_t>(Hyg3InternalVariables::X3);
        const auto C     = static_cast<size_t>(Hyg3InternalVariables::C);
        const auto PGV   = static_cast<size_t>(Hyg3InternalVariables::PGV);
        const auto HEAD  = static_cast<size_t>(Hyg3InternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(Hyg3InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Hyg3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Hyg3SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Hyg3SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Hyg3SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(pelec) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Hyg3: initial values must be finite\n";
          return 1;
        }

        const RealT head        = H0_;
        auto        power_error = [&](RealT gate)
        {
          const RealT flow = std::sqrt(H0_) * static_cast<RealT>(gatePower(static_cast<ScalarT>(gate)));
          return At_ * H0_ * (flow - Qnl_) - Dturb_ * omega * gate - this->toComponentBase(pmech);
        };

        ret = power_error(Pmin_) <= ZERO<RealT> && power_error(Pmax_) >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Hyg3: no gate position within the limits gives the initial mechanical power\n";
          return 1;
        }

        const RealT g   = bisect(Pmin_, Pmax_, power_error);
        const RealT pgv = static_cast<RealT>(gatePower(static_cast<ScalarT>(g)));
        const RealT q   = std::sqrt(H0_) * pgv;
        const RealT v   = inverseClamp(ZERO<RealT>, Velclose_, Velopen_);
        const RealT c   = g + v / Kg_;

        ret = c > Pmin_ && c < Pmax_;
        if (!ret)
        {
          Log::error() << "Hyg3: initial governor output is outside the limits\n";
          return 1;
        }

        const RealT xi = inverseClamp(c, Pmin_, Pmax_);

        ret = xi >= Pmin_ && xi <= Pmax_;
        if (!ret)
        {
          Log::error() << "Hyg3: initial integral controller state is outside the limits\n";
          return 1;
        }

        const RealT xe  = pelec;
        const RealT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;
        const RealT x1  = (ONE<RealT> - pid_on_) * wdb;
        const RealT x2  = x1;
        const RealT x3  = ZERO<RealT>;

        y[X1]   = x1;
        y[X2]   = x2;
        y[XI]   = xi;
        y[V]    = v;
        y[G]    = g;
        y[Q]    = q;
        y[XE]   = xe;
        y[X3]   = x3;
        y[C]    = c;
        y[PGV]  = pgv;
        y[HEAD] = head;

        pref_set_ = this->toSystemBase(wdb + Rgate_ * c + Relec_ * xe - paux);
        if (auto port = ports_.in.template get<Hyg3SignalInputs::pref>())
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
      int Hyg3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(Hyg3InternalVariables::X1);
        const auto X2 = static_cast<size_t>(Hyg3InternalVariables::X2);
        const auto XI = static_cast<size_t>(Hyg3InternalVariables::XI);
        const auto V  = static_cast<size_t>(Hyg3InternalVariables::V);
        const auto G  = static_cast<size_t>(Hyg3InternalVariables::G);
        const auto Q  = static_cast<size_t>(Hyg3InternalVariables::Q);
        const auto XE = static_cast<size_t>(Hyg3InternalVariables::XE);
        const auto X3 = static_cast<size_t>(Hyg3InternalVariables::X3);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[XI] = true;
        tag_[V]  = true;
        tag_[G]  = true;
        tag_[Q]  = true;
        tag_[XE] = true;
        tag_[X3] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Hyg3ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Hyg3ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Hyg3ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hyg3ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Hyg3SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Hyg3SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Hyg3SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Hyg3SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Hyg3<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Hyg3ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Hyg3ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Hyg3ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hyg3ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Hyg3SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Hyg3SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Hyg3SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Hyg3SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Hyg3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Hyg3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1    = static_cast<size_t>(Hyg3InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Hyg3InternalVariables::X2);
        const auto XI    = static_cast<size_t>(Hyg3InternalVariables::XI);
        const auto V     = static_cast<size_t>(Hyg3InternalVariables::V);
        const auto G     = static_cast<size_t>(Hyg3InternalVariables::G);
        const auto Q     = static_cast<size_t>(Hyg3InternalVariables::Q);
        const auto XE    = static_cast<size_t>(Hyg3InternalVariables::XE);
        const auto X3    = static_cast<size_t>(Hyg3InternalVariables::X3);
        const auto C     = static_cast<size_t>(Hyg3InternalVariables::C);
        const auto PGV   = static_cast<size_t>(Hyg3InternalVariables::PGV);
        const auto HEAD  = static_cast<size_t>(Hyg3InternalVariables::HEAD);
        const auto PMECH = static_cast<size_t>(Hyg3InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Hyg3ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Hyg3ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Hyg3ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hyg3ExternalVariables::PAUX);

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT xi    = y[XI];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT q     = y[Q];
        const ScalarT xe    = y[XE];
        const ScalarT x3    = y[X3];
        const ScalarT c     = y[C];
        const ScalarT pgv   = y[PGV];
        const ScalarT head  = y[HEAD];
        const ScalarT pmech = y[PMECH];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT xi_dot = yp[XI];
        const ScalarT v_dot  = yp[V];
        const ScalarT g_dot  = yp[G];
        const ScalarT q_dot  = yp[Q];
        const ScalarT xe_dot = yp[XE];
        const ScalarT x3_dot = yp[X3];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;
        const ScalarT ep  = pref + paux - Rgate_ * c - Relec_ * xe;
        const ScalarT d1  = (x1 - x2) / Tf_;
        const ScalarT d2  = (d1 - x3) / Tf_;

        f[X1]    = -x1_dot + (pid_on_ * (ep - wdb) + (ONE<RealT> - pid_on_) * wdb - x1) / Td_;
        f[X2]    = -x2_dot + d1;
        f[XI]    = -xi_dot + Math::antiwindup(xi, Ki_ * (pid_on_ * x1 + (ONE<RealT> - pid_on_) * (ep - x1 - K1_ * d1 - K2_ * d2)), Pmin_, Pmax_);
        f[V]     = -v_dot + Math::antiwindup(v, (Kg_ * (c - g) - v) / Tp_, Velclose_, Velopen_);
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, Velclose_, Velopen_), Pmin_, Pmax_);
        f[Q]     = -q_dot + (H0_ - head) / Tw_;
        f[XE]    = -xe_dot + (pelec - xe) / Tt_;
        f[X3]    = -x3_dot + d2;
        f[C]     = -c + Math::clamp(xi + pid_on_ * (K2_ * x1 + K1_ * d1), Pmin_, Pmax_);
        f[PGV]   = -pgv + gatePower(g);
        f[HEAD]  = -q * q + head * pgv * pgv;
        f[PMECH] = -this->toComponentBase(pmech) + At_ * head * (q - Qnl_) - Dturb_ * omega * g;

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
      typename Hyg3<scalar_type, index_type>::RealT Hyg3<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Hyg3<scalar_type, index_type>::RealT Hyg3<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
      }

      /**
       * @brief Evaluate the gate-to-power curve
       *
       * Sums one smooth linear segment per pair of curve points. The identity curve continues past its last point.
       *
       * @param[in] gate Gate position.
       * @return Turbine power at nominal head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Hyg3<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        return Pgv1_
               + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
               + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
               + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
               + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_)
               + Math::linseg(gate, Gv5_, Gv6_, Pgv6_ - Pgv5_)
               + (ONE<RealT> - curve_on_) * Math::ramp(gate - Gv6_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Hyg3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Hyg3");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Pmax_     = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_     = reader.readReal(Params::Pmin).value_or(Pmin_);
        Cflag_    = reader.readInteger(Params::Cflag).value_or(Cflag_);
        Rgate_    = reader.readReal(Params::Rgate).value_or(Rgate_);
        Relec_    = reader.readReal(Params::Relec).value_or(Relec_);
        Td_       = reader.readNonNegative(Params::Td).value_or(Td_);
        Tf_       = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tp_       = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Velopen_  = reader.readReal(Params::Velopen).value_or(Velopen_);
        Velclose_ = reader.readReal(Params::Velclose).value_or(Velclose_);
        K1_       = reader.readReal(Params::K1).value_or(K1_);
        K2_       = reader.readReal(Params::K2).value_or(K2_);
        Ki_       = reader.readReal(Params::Ki).value_or(Ki_);
        Kg_       = reader.readReal(Params::Kg).value_or(Kg_);
        Tt_       = reader.readNonNegative(Params::Tt).value_or(Tt_);
        db1_      = reader.readNonNegative(Params::db1).value_or(db1_);
        Eps_      = reader.readReal(Params::Eps).value_or(Eps_);
        db2_      = reader.readReal(Params::db2).value_or(db2_);
        Tw_       = reader.readNonNegative(Params::Tw).value_or(Tw_);
        At_       = reader.readReal(Params::At).value_or(At_);
        Dturb_    = reader.readReal(Params::Dturb).value_or(Dturb_);
        Qnl_      = reader.readReal(Params::Qnl).value_or(Qnl_);
        H0_       = reader.readReal(Params::H0).value_or(H0_);
        Gv1_      = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_     = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_      = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_     = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_      = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_     = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_      = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_     = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_      = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_     = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Gv6_      = reader.readReal(Params::Gv6).value_or(Gv6_);
        Pgv6_     = reader.readReal(Params::Pgv6).value_or(Pgv6_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hyg3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Hyg3InternalVariables::PMECH)]; });
        monitor_->set(Variable::governoroutput, [this]
                      { return y_.getData()[static_cast<size_t>(Hyg3InternalVariables::C)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(Hyg3InternalVariables::G)]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[static_cast<size_t>(Hyg3InternalVariables::Q)]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[static_cast<size_t>(Hyg3InternalVariables::HEAD)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Hyg3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Hyg3: Td, Tf, Tp, Tt, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hyg3<scalar_type, index_type>::setDerivedParameters()
      {
        if (Td_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tt_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Td_ = std::max(Td_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tt_ = std::max(Tt_, TIME_CONSTANT_MINIMUM);
        Tw_ = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        if (Cflag_ == 1)
        {
          pid_on_ = ONE<RealT>;
        }
        if (Gv1_ != ZERO<RealT> || Pgv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Pgv5_ != ZERO<RealT> || Gv6_ != ZERO<RealT> || Pgv6_ != ZERO<RealT>)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          Gv2_  = static_cast<RealT>(0.2);
          Pgv2_ = static_cast<RealT>(0.2);
          Gv3_  = static_cast<RealT>(0.4);
          Pgv3_ = static_cast<RealT>(0.4);
          Gv4_  = static_cast<RealT>(0.6);
          Pgv4_ = static_cast<RealT>(0.6);
          Gv5_  = static_cast<RealT>(0.8);
          Pgv5_ = static_cast<RealT>(0.8);
          Gv6_  = static_cast<RealT>(1.0);
          Pgv6_ = static_cast<RealT>(1.0);
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
