/**
 * @file Ggov3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GGOV3 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV3/Ggov3.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV3/Ggov3Data.hpp>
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
       * @brief Construct a GGOV3 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ggov3<scalar_type, index_type>::Ggov3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ggov3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ggov3<scalar_type, index_type>::~Ggov3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ggov3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ggov3<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Ggov3InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Ggov3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ggov3SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the GGOV3 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ggov3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ggov3");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Rselect_ == 1 || Rselect_ == 0 || Rselect_ == static_cast<IdxT>(-1) || Rselect_ == static_cast<IdxT>(-2), "Rselect must be 1, 0, -1 or -2");
        checks.check(Flag_ == 0 || Flag_ == 1, "Flag must be 0 or 1");
        checks.check((Rselect_ != 1 && Kimw_ == ZERO<RealT>) || ports_.in.template get<Ggov3SignalInputs::pelec>().connected(), "pelec signal is required when Rselect is 1 or Kimw is nonzero");
        checks.check(Minerr_ < ZERO<RealT> && ZERO<RealT> < Maxerr_, "Minerr must be negative and Maxerr positive");
        checks.check(Kpgov_ + Kigov_ > ZERO<RealT>, "Kpgov or Kigov must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Rclose_ < ZERO<RealT> && ZERO<RealT> < Ropen_, "Rclose must be negative and Ropen positive");
        checks.check(Kturb_ > ZERO<RealT>, "Kturb must be positive");
        checks.check(Tc_ == ZERO<RealT> || Tb_ > TIME_CONSTANT_MINIMUM, "Tb must be positive when Tc is nonzero");
        checks.check(Tsa_ == ZERO<RealT> || Tsb_ > TIME_CONSTANT_MINIMUM, "Tsb must be positive when Tsa is nonzero");
        checks.check(Teng_ == ZERO<RealT>, "transport delay Teng is not supported");
        checks.check(Ka_ == ZERO<RealT> || Aset_ > ZERO<RealT>, "Aset must be positive when Ka is nonzero");
        checks.check(Tbd_ == ZERO<RealT> && Tcd_ == ZERO<RealT>, "Tbd and Tcd are not supported");
        checks.check(ffa_ <= ZERO<RealT> && ZERO<RealT> <= ffb_, "ffa must be nonpositive and ffb nonnegative");
        checks.check(dnlo_ < ZERO<RealT> && ZERO<RealT> < dnhi_, "dnlo must be negative and dnhi positive");
        checks.check(t1_ == ZERO<RealT> && t2_ == ZERO<RealT> && t3_ == ZERO<RealT> && t4_ == ZERO<RealT> && t5_ == ZERO<RealT> && n1_ == ZERO<RealT> && n2_ == ZERO<RealT> && n3_ == ZERO<RealT> && n4_ == ZERO<RealT> && n5_ == ZERO<RealT>, "speed playback t1 to n5 is not supported");
        checks.check(ports_.out.template get<Ggov3SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Ggov3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ggov3SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Ggov3SignalInputs::paux>("paux");
        check_attached_signal.template operator()<Ggov3SignalInputs::pmwset>("pmwset");
        check_attached_signal.template operator()<Ggov3SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Ggov3SignalInputs::ldref>("ldref");
        check_attached_signal.template operator()<Ggov3SignalInputs::speed>("speed");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ggov3<scalar_type, index_type>::initialize()
      {
        const auto PMEAS  = static_cast<size_t>(Ggov3InternalVariables::PMEAS);
        const auto XD     = static_cast<size_t>(Ggov3InternalVariables::XD);
        const auto XI     = static_cast<size_t>(Ggov3InternalVariables::XI);
        const auto XACT   = static_cast<size_t>(Ggov3InternalVariables::XACT);
        const auto XTURB  = static_cast<size_t>(Ggov3InternalVariables::XTURB);
        const auto XLOAD  = static_cast<size_t>(Ggov3InternalVariables::XLOAD);
        const auto XLDINT = static_cast<size_t>(Ggov3InternalVariables::XLDINT);
        const auto XMW    = static_cast<size_t>(Ggov3InternalVariables::XMW);
        const auto XACC   = static_cast<size_t>(Ggov3InternalVariables::XACC);
        const auto XTEMP  = static_cast<size_t>(Ggov3InternalVariables::XTEMP);
        const auto XTRACK = static_cast<size_t>(Ggov3InternalVariables::XTRACK);
        const auto EG     = static_cast<size_t>(Ggov3InternalVariables::EG);
        const auto FSRN   = static_cast<size_t>(Ggov3InternalVariables::FSRN);
        const auto FSRA   = static_cast<size_t>(Ggov3InternalVariables::FSRA);
        const auto FSRT   = static_cast<size_t>(Ggov3InternalVariables::FSRT);
        const auto FSR    = static_cast<size_t>(Ggov3InternalVariables::FSR);
        const auto PMECH  = static_cast<size_t>(Ggov3InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ggov3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Ggov3SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ggov3SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ggov3SignalInputs::ldref>())
        {
          ldref_set_ = static_cast<RealT>(port.readSignal());
          ldref_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ggov3SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT ldref = this->toComponentBase(static_cast<RealT>(ldref_set_));
        const RealT omega = static_cast<RealT>(omega_set_);

        ret = std::isfinite(pmech) && std::isfinite(paux) && std::isfinite(pelec) && std::isfinite(ldref) && std::isfinite(omega);
        if (!ret)
        {
          Log::error() << "Ggov3: initial values must be finite\n";
          return 1;
        }

        const RealT pmeas = pelec;
        const RealT xacc  = omega;
        const RealT xturb = this->toComponentBase(pmech) + damping_ * omega;
        const RealT xact  = (xturb / Kturb_ + Wfnl_) / (ONE<RealT> + speed_on_ * omega);
        const RealT fsr   = xact + Tact_ * inverseClamp(ZERO<RealT>, Rclose_, Ropen_);

        ret = fsr > Vmin_ && fsr < Vmax_;
        if (!ret)
        {
          Log::error() << "Ggov3: initial governor request is outside the limits\n";
          return 1;
        }

        const RealT flow   = inverseClamp(fsr, Vmin_, Vmax_);
        const RealT xtrack = fsr;
        const RealT fsra   = xtrack + Ka_ * Ta_ * Aset_;

        ret = acc_on_ == ZERO<RealT> || flow < fsra;
        if (!ret)
        {
          Log::error() << "Ggov3: acceleration control is active at initialization\n";
          return 1;
        }

        const RealT fsrl  = inverseMin(flow, fsra, acc_on_);
        const RealT xtemp = xact * (ONE<RealT> + speed_on_ * omega) * std::exp(exponent_ * std::log1p(omega));
        const RealT xload = xtemp;
        const RealT eload = (Ldref_ + ldref_on_ * (ldref - Ldref_) + paux) / Kturb_ + Wfnl_ - xload;

        ret = int_load_ == ZERO<RealT> || eload > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ggov3: load limit is active at initialization\n";
          return 1;
        }

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        RealT xldint = ONE<RealT> + static_cast<RealT>(36.0) / Math::MU<RealT>;
        if (Kpload_ > ZERO<RealT>)
        {
          xldint = fsr;
        }
        else if (int_load_ > ZERO<RealT>)
        {
          xldint = ONE<RealT> + inverseRamp(eload);
        }
        const RealT fsrt = Math::min(xldint + Kpload_ * eload, ONE<RealT>);

        ret = fsrl < fsrt;
        if (!ret)
        {
          Log::error() << "Ggov3: load limit is active at initialization\n";
          return 1;
        }

        const RealT fsrn = inverseMin(fsrl, fsrt, ONE<RealT>);
        RealT       eg   = ZERO<RealT>;
        RealT       xi   = fsrn;
        if (Kpgov_ > ZERO<RealT>)
        {
          xi = fsr;
          eg = (fsrn - xi) / Kpgov_;
        }

        ret = eg < Maxerr_;
        if (!ret)
        {
          Log::error() << "Ggov3: initial governor error is outside the limits\n";
          return 1;
        }

        const RealT xd  = eg;
        const RealT xmw = ZERO<RealT>;
        const RealT yr  = pe_on_ * pmeas + valve_on_ * xact + out_on_ * fsr;

        y[PMEAS]  = pmeas;
        y[XD]     = xd;
        y[XI]     = xi;
        y[XACT]   = xact;
        y[XTURB]  = xturb;
        y[XLOAD]  = xload;
        y[XLDINT] = xldint;
        y[XMW]    = xmw;
        y[XACC]   = xacc;
        y[XTEMP]  = xtemp;
        y[XTRACK] = xtrack;
        y[EG]     = eg;
        y[FSRN]   = fsrn;
        y[FSRA]   = fsra;
        y[FSRT]   = fsrt;
        y[FSR]    = fsr;

        pref_set_ = this->toSystemBase(inverseError(eg) + static_cast<RealT>(filterSpeed(static_cast<ScalarT>(omega))) + R_ * yr - xmw - paux);
        if (auto port = ports_.in.template get<Ggov3SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        pmwset_set_ = this->toSystemBase(pmeas);
        if (auto port = ports_.in.template get<Ggov3SignalInputs::pmwset>())
        {
          port.writeValue(pmwset_set_);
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
      int Ggov3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PMEAS  = static_cast<size_t>(Ggov3InternalVariables::PMEAS);
        const auto XD     = static_cast<size_t>(Ggov3InternalVariables::XD);
        const auto XI     = static_cast<size_t>(Ggov3InternalVariables::XI);
        const auto XACT   = static_cast<size_t>(Ggov3InternalVariables::XACT);
        const auto XTURB  = static_cast<size_t>(Ggov3InternalVariables::XTURB);
        const auto XLOAD  = static_cast<size_t>(Ggov3InternalVariables::XLOAD);
        const auto XLDINT = static_cast<size_t>(Ggov3InternalVariables::XLDINT);
        const auto XMW    = static_cast<size_t>(Ggov3InternalVariables::XMW);
        const auto XACC   = static_cast<size_t>(Ggov3InternalVariables::XACC);
        const auto XTEMP  = static_cast<size_t>(Ggov3InternalVariables::XTEMP);
        const auto XTRACK = static_cast<size_t>(Ggov3InternalVariables::XTRACK);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PMEAS]  = true;
        tag_[XD]     = true;
        tag_[XI]     = true;
        tag_[XACT]   = true;
        tag_[XTURB]  = true;
        tag_[XLOAD]  = true;
        tag_[XLDINT] = true;
        tag_[XMW]    = true;
        tag_[XACC]   = true;
        tag_[XTEMP]  = true;
        tag_[XTRACK] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ggov3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ggov3<scalar_type, index_type>::setSignalIndices()
      {
        const auto PREF   = static_cast<size_t>(Ggov3ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Ggov3ExternalVariables::PAUX);
        const auto PMWSET = static_cast<size_t>(Ggov3ExternalVariables::PMWSET);
        const auto PELEC  = static_cast<size_t>(Ggov3ExternalVariables::PELEC);
        const auto LDREF  = static_cast<size_t>(Ggov3ExternalVariables::LDREF);
        const auto OMEGA  = static_cast<size_t>(Ggov3ExternalVariables::OMEGA);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ggov3SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::pmwset>())
        {
          ws_indices_[PMWSET] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::ldref>())
        {
          ws_indices_[LDREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ggov3<scalar_type, index_type>::evaluateResidual()
      {
        const auto PREF   = static_cast<size_t>(Ggov3ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Ggov3ExternalVariables::PAUX);
        const auto PMWSET = static_cast<size_t>(Ggov3ExternalVariables::PMWSET);
        const auto PELEC  = static_cast<size_t>(Ggov3ExternalVariables::PELEC);
        const auto LDREF  = static_cast<size_t>(Ggov3ExternalVariables::LDREF);
        const auto OMEGA  = static_cast<size_t>(Ggov3ExternalVariables::OMEGA);

        auto* ws = ws_.getData();

        ws[PREF]   = pref_set_;
        ws[PAUX]   = paux_set_;
        ws[PMWSET] = pmwset_set_;
        ws[PELEC]  = pelec_set_;
        ws[LDREF]  = ldref_set_;
        ws[OMEGA]  = omega_set_;

        if (auto port = ports_.in.template get<Ggov3SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::pmwset>())
        {
          ws[PMWSET] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::ldref>())
        {
          ws[LDREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ggov3SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ggov3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ggov3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PMEAS  = static_cast<size_t>(Ggov3InternalVariables::PMEAS);
        const auto XD     = static_cast<size_t>(Ggov3InternalVariables::XD);
        const auto XI     = static_cast<size_t>(Ggov3InternalVariables::XI);
        const auto XACT   = static_cast<size_t>(Ggov3InternalVariables::XACT);
        const auto XTURB  = static_cast<size_t>(Ggov3InternalVariables::XTURB);
        const auto XLOAD  = static_cast<size_t>(Ggov3InternalVariables::XLOAD);
        const auto XLDINT = static_cast<size_t>(Ggov3InternalVariables::XLDINT);
        const auto XMW    = static_cast<size_t>(Ggov3InternalVariables::XMW);
        const auto XACC   = static_cast<size_t>(Ggov3InternalVariables::XACC);
        const auto XTEMP  = static_cast<size_t>(Ggov3InternalVariables::XTEMP);
        const auto XTRACK = static_cast<size_t>(Ggov3InternalVariables::XTRACK);
        const auto EG     = static_cast<size_t>(Ggov3InternalVariables::EG);
        const auto FSRN   = static_cast<size_t>(Ggov3InternalVariables::FSRN);
        const auto FSRA   = static_cast<size_t>(Ggov3InternalVariables::FSRA);
        const auto FSRT   = static_cast<size_t>(Ggov3InternalVariables::FSRT);
        const auto FSR    = static_cast<size_t>(Ggov3InternalVariables::FSR);
        const auto PMECH  = static_cast<size_t>(Ggov3InternalVariables::PMECH);

        const auto PREF   = static_cast<size_t>(Ggov3ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Ggov3ExternalVariables::PAUX);
        const auto PMWSET = static_cast<size_t>(Ggov3ExternalVariables::PMWSET);
        const auto PELEC  = static_cast<size_t>(Ggov3ExternalVariables::PELEC);
        const auto LDREF  = static_cast<size_t>(Ggov3ExternalVariables::LDREF);
        const auto OMEGA  = static_cast<size_t>(Ggov3ExternalVariables::OMEGA);

        const ScalarT pmeas  = y[PMEAS];
        const ScalarT xd     = y[XD];
        const ScalarT xi     = y[XI];
        const ScalarT xact   = y[XACT];
        const ScalarT xturb  = y[XTURB];
        const ScalarT xload  = y[XLOAD];
        const ScalarT xldint = y[XLDINT];
        const ScalarT xmw    = y[XMW];
        const ScalarT xacc   = y[XACC];
        const ScalarT xtemp  = y[XTEMP];
        const ScalarT xtrack = y[XTRACK];
        const ScalarT eg     = y[EG];
        const ScalarT fsrn   = y[FSRN];
        const ScalarT fsra   = y[FSRA];
        const ScalarT fsrt   = y[FSRT];
        const ScalarT fsr    = y[FSR];
        const ScalarT pmech  = y[PMECH];

        const ScalarT pmeas_dot  = yp[PMEAS];
        const ScalarT xd_dot     = yp[XD];
        const ScalarT xi_dot     = yp[XI];
        const ScalarT xact_dot   = yp[XACT];
        const ScalarT xturb_dot  = yp[XTURB];
        const ScalarT xload_dot  = yp[XLOAD];
        const ScalarT xldint_dot = yp[XLDINT];
        const ScalarT xmw_dot    = yp[XMW];
        const ScalarT xacc_dot   = yp[XACC];
        const ScalarT xtemp_dot  = yp[XTEMP];
        const ScalarT xtrack_dot = yp[XTRACK];

        const ScalarT pref   = this->toComponentBase(ws[PREF]);
        const ScalarT paux   = this->toComponentBase(ws[PAUX]);
        const ScalarT pmwset = this->toComponentBase(ws[PMWSET]);
        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT ldref  = this->toComponentBase(ws[LDREF]);
        const ScalarT omega  = ws[OMEGA];

        const ScalarT wper  = filterSpeed(omega);
        const ScalarT yr    = pe_on_ * pmeas + valve_on_ * xact + out_on_ * fsr;
        const ScalarT lref  = Ldref_ + ldref_on_ * (ldref - Ldref_);
        const ScalarT dg    = Kdgov_ / Tdgov_ * (eg - xd);
        const ScalarT accel = (omega - xacc) / Ta_;
        const ScalarT fuel  = xact * (ONE<RealT> + speed_on_ * omega);
        const ScalarT texh  = fuel * std::exp(exponent_ * std::log1p(omega));
        const ScalarT eload = (lref + paux) / Kturb_ + Wfnl_ - xload;
        const ScalarT pfuel = Kturb_ * (fuel - Wfnl_);
        const ScalarT fsrl  = Math::min(fsrn, fsrt);

        f[PMEAS]  = -pmeas_dot + (pelec - pmeas) / Tpelec_;
        f[XD]     = -xd_dot + (eg - xd) / Tdgov_;
        f[XI]     = -xi_dot + rate_gov_ * (fsr - xi) + Math::antiwindup(fsrn, int_gov_ * eg, Vmin_, Vmax_);
        f[XACT]   = -xact_dot + Math::clamp((fsr - xact) / Tact_, Rclose_, Ropen_);
        f[XTURB]  = -xturb_dot + (pfuel - xturb) / Tb_;
        f[XLOAD]  = -xload_dot + (Math::leadlag(texh, xtemp, Tsa_, Tsb_) - xload) / Tfload_;
        f[XLDINT] = -xldint_dot + rate_load_ * (fsr - xldint) + int_load_ * (eload - Math::ramp(xldint - ONE<RealT>));
        f[XMW]    = -xmw_dot + Math::antiwindup(freq_system_base_ * xmw, freq_system_base_ * Kimw_ * (pmwset - pmeas), static_cast<RealT>(-1.1) * freq_system_base_ * R_, static_cast<RealT>(1.1) * freq_system_base_ * R_) / freq_system_base_;
        f[XACC]   = -xacc_dot + accel;
        f[XTEMP]  = -xtemp_dot + (texh - xtemp) / Tsb_;
        f[XTRACK] = -xtrack_dot + (fsr - xtrack) / Ta_;
        f[EG]     = -eg + limitError(pref + paux + xmw - wper - R_ * yr);
        f[FSRN]   = -fsrn + Kpgov_ * eg + xi + dg;
        f[FSRA]   = -fsra + xtrack + Ka_ * Ta_ * (Aset_ - accel);
        f[FSRT]   = -fsrt + Math::min(xldint + Kpload_ * eload, ONE<RealT>);
        f[FSR]    = -fsr + Math::clamp(fsrl - acc_on_ * Math::ramp(fsrl - fsra), Vmin_, Vmax_);
        f[PMECH]  = -this->toComponentBase(pmech) + Math::leadlag(pfuel, xturb, Tc_, Tb_) - damping_ * omega;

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
      typename Ggov3<scalar_type, index_type>::RealT Ggov3<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Ggov3<scalar_type, index_type>::RealT Ggov3<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Ggov3<scalar_type, index_type>::RealT Ggov3<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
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
      typename Ggov3<scalar_type, index_type>::RealT Ggov3<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Apply the deadband and the limits to the governor error
       *
       * Evaluated on the system frequency base.
       *
       * @param[in] error Governor error.
       * @return Limited governor error.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ggov3<scalar_type, index_type>::limitError(ScalarT error) const
      {
        const RealT band = freq_system_base_ * Db_;
        return Math::clamp(Math::deadband2(freq_system_base_ * error, -band, band), freq_system_base_ * Minerr_, freq_system_base_ * Maxerr_) / freq_system_base_;
      }

      /**
       * @brief Invert the deadband and the limits of the governor error
       *
       * Used only by initialize(). A value at rounding maps to the center of the deadband.
       *
       * @param[in] value Limited governor error strictly inside its limits.
       * @return Governor error whose limited value equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Ggov3<scalar_type, index_type>::RealT Ggov3<scalar_type, index_type>::inverseError(RealT value) const
      {
        const RealT rounding = static_cast<RealT>(1.0e3) * std::numeric_limits<RealT>::epsilon();
        if (std::abs(value) <= rounding)
        {
          return ZERO<RealT>;
        }
        const RealT reach = Db_ + Maxerr_ - Minerr_ + ONE<RealT>;
        return bisect(-reach, reach, [this, value](RealT error)
                      { return static_cast<RealT>(limitError(static_cast<ScalarT>(error))) - value; });
      }

      /**
       * @brief Apply the nonlinear speed filter and its limits
       *
       * Evaluated on the system frequency base.
       *
       * @param[in] omega Machine speed deviation.
       * @return Perceived speed deviation.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ggov3<scalar_type, index_type>::filterSpeed(ScalarT omega) const
      {
        const ScalarT speed    = freq_system_base_ * omega;
        const ScalarT filtered = ffc_ * speed + (ONE<RealT> - ffc_) * Math::deadband2(speed, freq_system_base_ * ffa_, freq_system_base_ * ffb_);
        return Math::clamp(filtered, freq_system_base_ * dnlo_, freq_system_base_ * dnhi_) / freq_system_base_;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ggov3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ggov3");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Rselect_ = reader.readInteger(Params::Rselect).value_or(Rselect_);
        Flag_    = reader.readInteger(Params::Flag).value_or(Flag_);
        R_       = reader.readNonNegative(Params::R).value_or(R_);
        Tpelec_  = reader.readNonNegative(Params::Tpelec).value_or(Tpelec_);
        Maxerr_  = reader.readReal(Params::Maxerr).value_or(Maxerr_);
        Minerr_  = reader.readReal(Params::Minerr).value_or(Minerr_);
        Kpgov_   = reader.readNonNegative(Params::Kpgov).value_or(Kpgov_);
        Kigov_   = reader.readNonNegative(Params::Kigov).value_or(Kigov_);
        Kdgov_   = reader.readNonNegative(Params::Kdgov).value_or(Kdgov_);
        Tdgov_   = reader.readNonNegative(Params::Tdgov).value_or(Tdgov_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        Tact_    = reader.readNonNegative(Params::Tact).value_or(Tact_);
        Kturb_   = reader.readReal(Params::Kturb).value_or(Kturb_);
        Wfnl_    = reader.readReal(Params::Wfnl).value_or(Wfnl_);
        Tb_      = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_      = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Teng_    = reader.readReal(Params::Teng).value_or(Teng_);
        Tfload_  = reader.readNonNegative(Params::Tfload).value_or(Tfload_);
        Kpload_  = reader.readNonNegative(Params::Kpload).value_or(Kpload_);
        Kiload_  = reader.readNonNegative(Params::Kiload).value_or(Kiload_);
        Ldref_   = reader.readReal(Params::Ldref).value_or(Ldref_);
        Dm_      = reader.readReal(Params::Dm).value_or(Dm_);
        Ropen_   = reader.readReal(Params::Ropen).value_or(Ropen_);
        Rclose_  = reader.readReal(Params::Rclose).value_or(Rclose_);
        Kimw_    = reader.readNonNegative(Params::Kimw).value_or(Kimw_);
        Aset_    = reader.readReal(Params::Aset).value_or(Aset_);
        Ka_      = reader.readNonNegative(Params::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Db_      = reader.readNonNegative(Params::Db).value_or(Db_);
        Tsa_     = reader.readNonNegative(Params::Tsa).value_or(Tsa_);
        Tsb_     = reader.readNonNegative(Params::Tsb).value_or(Tsb_);
        Rup_     = reader.readReal(Params::Rup).value_or(Rup_);
        Rdown_   = reader.readReal(Params::Rdown).value_or(Rdown_);
        Tbd_     = reader.readReal(Params::Tbd).value_or(Tbd_);
        Tcd_     = reader.readReal(Params::Tcd).value_or(Tcd_);
        ffa_     = reader.readReal(Params::ffa).value_or(ffa_);
        ffb_     = reader.readReal(Params::ffb).value_or(ffb_);
        ffc_     = reader.readNonNegative(Params::ffc).value_or(ffc_);
        dnrate_  = reader.readReal(Params::dnrate).value_or(dnrate_);
        dnhi_    = reader.readReal(Params::dnhi).value_or(dnhi_);
        dnlo_    = reader.readReal(Params::dnlo).value_or(dnlo_);
        t1_      = reader.readReal(Params::t1).value_or(t1_);
        t2_      = reader.readReal(Params::t2).value_or(t2_);
        t3_      = reader.readReal(Params::t3).value_or(t3_);
        t4_      = reader.readReal(Params::t4).value_or(t4_);
        t5_      = reader.readReal(Params::t5).value_or(t5_);
        n1_      = reader.readReal(Params::n1).value_or(n1_);
        n2_      = reader.readReal(Params::n2).value_or(n2_);
        n3_      = reader.readReal(Params::n3).value_or(n3_);
        n4_      = reader.readReal(Params::n4).value_or(n4_);
        n5_      = reader.readReal(Params::n5).value_or(n5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ggov3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::PMECH)]; });
        monitor_->set(Variable::pelec_meas, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::PMEAS)]; });
        monitor_->set(Variable::xd, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XD)]; });
        monitor_->set(Variable::xi, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XI)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XACT)]; });
        monitor_->set(Variable::turbine_ll, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XTURB)]; });
        monitor_->set(Variable::load_limiter, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XLOAD)]; });
        monitor_->set(Variable::load_int, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XLDINT)]; });
        monitor_->set(Variable::mw_control, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XMW)]; });
        monitor_->set(Variable::accel_control, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XACC)]; });
        monitor_->set(Variable::temp_ll, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::XTEMP)]; });
        monitor_->set(Variable::fsrn, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::FSRN)]; });
        monitor_->set(Variable::fsra, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::FSRA)]; });
        monitor_->set(Variable::fsrt, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::FSRT)]; });
        monitor_->set(Variable::fsr, [this]
                      { return y_.getData()[static_cast<size_t>(Ggov3InternalVariables::FSR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ggov3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ggov3: Tpelec, Tdgov, Tact, Tb, Tfload, Ta, and Tsb below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ggov3<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tpelec_ < TIME_CONSTANT_MINIMUM || Tdgov_ < TIME_CONSTANT_MINIMUM || Tact_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tfload_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tsb_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tpelec_ = std::max(Tpelec_, TIME_CONSTANT_MINIMUM);
        Tdgov_  = std::max(Tdgov_, TIME_CONSTANT_MINIMUM);
        Tact_   = std::max(Tact_, TIME_CONSTANT_MINIMUM);
        Tb_     = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tfload_ = std::max(Tfload_, TIME_CONSTANT_MINIMUM);
        Ta_     = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tsb_    = std::max(Tsb_, TIME_CONSTANT_MINIMUM);

        if (Rselect_ == 1)
        {
          pe_on_ = ONE<RealT>;
        }
        if (Rselect_ == static_cast<IdxT>(-1))
        {
          valve_on_ = ONE<RealT>;
        }
        if (Rselect_ == static_cast<IdxT>(-2))
        {
          out_on_ = ONE<RealT>;
        }
        if (Flag_ == 1)
        {
          speed_on_ = ONE<RealT>;
        }
        if (Ka_ > ZERO<RealT>)
        {
          acc_on_ = ONE<RealT>;
        }
        if (Kpgov_ > ZERO<RealT>)
        {
          rate_gov_ = Kigov_ / Kpgov_;
        }
        else
        {
          int_gov_ = Kigov_;
        }
        if (Kpload_ > ZERO<RealT>)
        {
          rate_load_ = Kiload_ / Kpload_;
        }
        else
        {
          int_load_ = Kiload_;
        }
        damping_  = std::max(Dm_, ZERO<RealT>);
        exponent_ = std::min(Dm_, ZERO<RealT>);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
