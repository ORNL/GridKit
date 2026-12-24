/**
 * @file EsurryImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESURRY exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESURRY/Esurry.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESURRY/EsurryData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a ESURRY exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esurry<scalar_type, index_type>::Esurry(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<EsurryInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esurry<scalar_type, index_type>::~Esurry()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(EsurryInternalVariables::EFD);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<EsurryExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<EsurrySignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESURRY configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esurry<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esurry");

        bus_ports_.verify(checks);

        checks.check(K10_ > ZERO<RealT>, "K10 must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<EsurrySignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<EsurrySignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<EsurrySignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<EsurrySignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<EsurrySignalInputs::speed>("speed");
        check_attached_signal.template operator()<EsurrySignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<EsurrySignalInputs::vref>("vref");
        check_attached_signal.template operator()<EsurrySignalInputs::vs>("vs");
        check_attached_signal.template operator()<EsurrySignalInputs::iref>("iref");
        check_attached_signal.template operator()<EsurrySignalInputs::vuel>("vuel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(EsurryInternalVariables::VE);
        const auto VC    = static_cast<size_t>(EsurryInternalVariables::VC);
        const auto VT1   = static_cast<size_t>(EsurryInternalVariables::VT1);
        const auto XF    = static_cast<size_t>(EsurryInternalVariables::XF);
        const auto X2    = static_cast<size_t>(EsurryInternalVariables::X2);
        const auto X1    = static_cast<size_t>(EsurryInternalVariables::X1);
        const auto EV    = static_cast<size_t>(EsurryInternalVariables::EV);
        const auto VR    = static_cast<size_t>(EsurryInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(EsurryInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(EsurryInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(EsurryInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esurry: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<EsurrySignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<EsurrySignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<EsurrySignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<EsurrySignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT ifd   = static_cast<RealT>(ifd_set_);
        const RealT vs    = static_cast<RealT>(vs_set_);
        const RealT vuel  = static_cast<RealT>(vuel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(omega) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel);
        if (!ret)
        {
          Log::error() << "Esurry: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esurry: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vrect = efd / (ONE<RealT> + spd_on_ * omega);

        ret = vrect > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esurry: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(vrect, Kc_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const RealT vr  = vfe;

        ret = vr > Vrmin_ && vr < Vrmax_;
        if (!ret)
        {
          Log::error() << "Esurry: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT vt1 = vfe;
        const RealT xf  = vt1;
        const RealT ev  = inverseClamp(vr, Vrmin_, Vrmax_) / K10_;
        const RealT x1  = ev;
        const RealT x2  = ev;
        const RealT vc  = ec;

        y[VE]    = ve;
        y[VC]    = vc;
        y[VT1]   = vt1;
        y[XF]    = xf;
        y[X2]    = x2;
        y[X1]    = x1;
        y[EV]    = ev;
        y[VR]    = vr;
        y[VFE]   = vfe;
        y[VRECT] = vrect;

        vref_set_ = ev + vc - vs;
        if (auto port = ports_.in.template get<EsurrySignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        iref_set_ = K16_ * vt1 - vuel;
        if (auto port = ports_.in.template get<EsurrySignalInputs::iref>())
        {
          port.writeValue(iref_set_);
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
      int Esurry<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(EsurryInternalVariables::VE);
        const auto VC  = static_cast<size_t>(EsurryInternalVariables::VC);
        const auto VT1 = static_cast<size_t>(EsurryInternalVariables::VT1);
        const auto XF  = static_cast<size_t>(EsurryInternalVariables::XF);
        const auto X2  = static_cast<size_t>(EsurryInternalVariables::X2);
        const auto X1  = static_cast<size_t>(EsurryInternalVariables::X1);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VT1] = true;
        tag_[XF]  = true;
        tag_[X2]  = true;
        tag_[X1]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(EsurryExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(EsurryExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(EsurryExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(EsurryExternalVariables::VS);
        const auto IREF  = static_cast<size_t>(EsurryExternalVariables::IREF);
        const auto VUEL  = static_cast<size_t>(EsurryExternalVariables::VUEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<EsurrySignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::iref>())
        {
          ws_indices_[IREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(EsurryExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(EsurryExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(EsurryExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(EsurryExternalVariables::VS);
        const auto IREF  = static_cast<size_t>(EsurryExternalVariables::IREF);
        const auto VUEL  = static_cast<size_t>(EsurryExternalVariables::VUEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[IFD]   = ifd_set_;
        ws[VREF]  = vref_set_;
        ws[VS]    = vs_set_;
        ws[IREF]  = iref_set_;
        ws[VUEL]  = vuel_set_;

        if (auto port = ports_.in.template get<EsurrySignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::iref>())
        {
          ws[IREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<EsurrySignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esurry<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esurry<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(EsurryInternalVariables::VE);
        const auto VC    = static_cast<size_t>(EsurryInternalVariables::VC);
        const auto VT1   = static_cast<size_t>(EsurryInternalVariables::VT1);
        const auto XF    = static_cast<size_t>(EsurryInternalVariables::XF);
        const auto X2    = static_cast<size_t>(EsurryInternalVariables::X2);
        const auto X1    = static_cast<size_t>(EsurryInternalVariables::X1);
        const auto EV    = static_cast<size_t>(EsurryInternalVariables::EV);
        const auto VR    = static_cast<size_t>(EsurryInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(EsurryInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(EsurryInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(EsurryInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(EsurryExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(EsurryExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(EsurryExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(EsurryExternalVariables::VS);
        const auto IREF  = static_cast<size_t>(EsurryExternalVariables::IREF);
        const auto VUEL  = static_cast<size_t>(EsurryExternalVariables::VUEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT vt1   = y[VT1];
        const ScalarT xf    = y[XF];
        const ScalarT x2    = y[X2];
        const ScalarT x1    = y[X1];
        const ScalarT ev    = y[EV];
        const ScalarT vr    = y[VR];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vt1_dot = yp[VT1];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x1_dot  = yp[X1];

        const ScalarT omega = ws[OMEGA];
        const ScalarT ifd   = ws[IFD];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT iref  = ws[IREF];
        const ScalarT vuel  = ws[VUEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT v1 = Math::leadlag(ev, x1, Ta_, Tb_);
        const ScalarT v2 = Math::leadlag(v1, x2, Tc_, Td_);
        const ScalarT vf = Kf_ / Tf_ * (vt1 - xf);

        f[VE]    = -ve_dot + awmin(ve, (vr - vfe) / Te_, ZERO<RealT>);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[VT1]   = -vt1_dot + (vfe - vt1) / T1_;
        f[XF]    = -xf_dot + (vt1 - xf) / Tf_;
        f[X2]    = -x2_dot + (v1 - x2) / Td_;
        f[X1]    = -x1_dot + (ev - x1) / Tb_;
        f[EV]    = -ev + vref + vs - vc;
        f[VR]    = -vr + Math::clamp(K10_ * v2 + iref + vuel - K16_ * vt1 - vf, Vrmin_, Vrmax_);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
        f[EFD]   = -efd + vrect + spd_on_ * omega * vrect;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative above a fixed lower bound
       *
       * @param[in] x State limited from below.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] xmin Fixed lower bound on @p x.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Esurry<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
      {
        const ScalarT above = Math::above(x, xmin);
        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Rectifier loading factor
       *
       * Smooth form of the three-mode commutation characteristic. Its pieces meet at the mode boundaries.
       *
       * @param[in] in Normalized field current.
       * @return Rectifier loading factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Esurry<scalar_type, index_type>::rectifier(ScalarT in)
      {
        const RealT   sqrt3 = std::numbers::sqrt3_v<RealT>;
        const RealT   in1   = static_cast<RealT>(0.25) * sqrt3;
        const RealT   in2   = static_cast<RealT>(0.75);
        const ScalarT mode1 = Math::clamp(in, ZERO<RealT>, in1);
        const ScalarT mode2 = Math::clamp(in, in1, in2);
        const ScalarT mode3 = Math::clamp(in, in2, ONE<RealT>);
        return ONE<RealT> - mode1 / sqrt3 + std::sqrt(in2 - mode2 * mode2) - in2 - sqrt3 * (mode3 - in2);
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
      typename Esurry<scalar_type, index_type>::RealT Esurry<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Solve the source voltage behind a loaded rectifier
       *
       * Used only by initialize(). Finds the voltage @f$V@f$ with @f$V F_\mathrm{ex}(D/V)@f$ equal to the target.
       *
       * @param[in] target Positive rectifier output voltage.
       * @param[in] drop Nonnegative commutation drop @f$D = K_C I_\mathrm{fd}@f$.
       * @return Source voltage.
       */
      template <typename scalar_type, typename index_type>
      typename Esurry<scalar_type, index_type>::RealT Esurry<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
      {
        const RealT upper = std::max(static_cast<RealT>(3.0) * target, static_cast<RealT>(1.5) * drop);
        return bisect(std::max(target, drop), upper, [target, drop](RealT v)
                      { return v * static_cast<RealT>(rectifier(static_cast<ScalarT>(drop / v))) - target; });
      }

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
      typename Esurry<scalar_type, index_type>::RealT Esurry<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Esurry<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esurry");

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        K10_    = reader.readReal(Params::K10).value_or(K10_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        K16_    = reader.readReal(Params::K16).value_or(K16_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esurry<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(EsurryInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(EsurryInternalVariables::VE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(EsurryInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(EsurryInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esurry<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esurry: Tr, Tb, Td, T1, Tf, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esurry<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Td_ = std::max(Td_, TIME_CONSTANT_MINIMUM);
        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * E2_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E2_;
          SB_ = SE1_ * E1_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * E2_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * E2_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }

        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esurry<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esurry<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
