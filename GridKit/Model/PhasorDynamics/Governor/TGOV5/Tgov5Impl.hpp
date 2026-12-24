/**
 * @file Tgov5Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV5 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV5/Tgov5.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV5/Tgov5Data.hpp>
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
       * @brief Construct a TGOV5 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov5<scalar_type, index_type>::Tgov5(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Tgov5InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Tgov5<scalar_type, index_type>::~Tgov5()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::allocate()
      {
        const auto PMECH   = static_cast<size_t>(Tgov5InternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Tgov5InternalVariables::PMECHLP);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Tgov5ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Tgov5SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }
        if (auto port = ports_.out.template get<Tgov5SignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &(this->getVariableIndex(static_cast<IdxT>(PMECHLP))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the TGOV5 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov5<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov5");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Vmin_ <= Vmax_, "Vmin must not exceed Vmax");
        checks.check(khp_ > ZERO<RealT>, "K1 + K3 + K5 + K7 must be positive");
        checks.check(Rmin_ < ZERO<RealT> && ZERO<RealT> < Rmax_, "Rmin must be negative and Rmax positive");
        checks.check(Lmin_ <= Lmax_, "Lmin must not exceed Lmax");
        checks.check(Cmin_ < Cmax_, "Cmin must be less than Cmax");
        checks.check(Td_ == ZERO<RealT>, "fuel transport delay Td is not supported");
        checks.check(B_ == ZERO<RealT> || ports_.in.template get<Tgov5SignalInputs::freq>().connected(), "freq signal is required when B is nonzero");
        checks.check(Kmw_ == ZERO<RealT> || ports_.in.template get<Tgov5SignalInputs::pelec>().connected(), "pelec signal is required when Kmw is nonzero");
        checks.check(ports_.out.template get<Tgov5SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Tgov5SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Tgov5SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Tgov5SignalInputs::freq>("freq");
        check_attached_signal.template operator()<Tgov5SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Tgov5SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Tgov5SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::initialize()
      {
        const auto VALVE   = static_cast<size_t>(Tgov5InternalVariables::VALVE);
        const auto XLL     = static_cast<size_t>(Tgov5InternalVariables::XLL);
        const auto MS      = static_cast<size_t>(Tgov5InternalVariables::MS);
        const auto P5      = static_cast<size_t>(Tgov5InternalVariables::P5);
        const auto P6      = static_cast<size_t>(Tgov5InternalVariables::P6);
        const auto P7      = static_cast<size_t>(Tgov5InternalVariables::P7);
        const auto PMEAS   = static_cast<size_t>(Tgov5InternalVariables::PMEAS);
        const auto PO      = static_cast<size_t>(Tgov5InternalVariables::PO);
        const auto XF      = static_cast<size_t>(Tgov5InternalVariables::XF);
        const auto XW      = static_cast<size_t>(Tgov5InternalVariables::XW);
        const auto XC      = static_cast<size_t>(Tgov5InternalVariables::XC);
        const auto XI      = static_cast<size_t>(Tgov5InternalVariables::XI);
        const auto PD      = static_cast<size_t>(Tgov5InternalVariables::PD);
        const auto PMECH   = static_cast<size_t>(Tgov5InternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Tgov5InternalVariables::PMECHLP);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Tgov5: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Tgov5SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Tgov5SignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Tgov5SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Tgov5SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT freq  = static_cast<RealT>(freq_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(freq) && std::isfinite(pelec) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Tgov5: initial values must be finite\n";
          return 1;
        }

        const RealT ms = this->toComponentBase(pmech) / khp_;

        ret = ms > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Tgov5: initial steam flow must be positive\n";
          return 1;
        }

        const RealT p5       = ms;
        const RealT p6       = ms;
        const RealT p7       = ms;
        const RealT pmechlp  = this->toSystemBase(klp_ * ms);
        const RealT xll      = K_ * omega;
        const RealT pmeas    = pelec;
        const RealT offset   = B_ * (freq - ONE<RealT>) +Kmw_ * pmeas + inverseClamp(ZERO<RealT>, elo_, ehi_);
        const RealT lead     = xll + T3_ * inverseClamp(ZERO<RealT>, Uc_, Uo_);
        const auto  demanded = [this, ms, lead, offset](RealT pressure)
        { return offset + Kl_ * (ms / pressure + lead); };

        RealT pt = Psp_;
        if (Psp_ == ZERO<RealT>)
        {
          const RealT upper = ONE<RealT> + std::abs(C3_ + K13_ * demanded(ONE<RealT>));
          pt                = bisect(ZERO<RealT>, upper, [this, &demanded](RealT pressure)
                      { return pressure - C3_ - K13_ * demanded(pressure); });
        }

        ret = pt > static_cast<RealT>(0.01);
        if (!ret)
        {
          Log::error() << "Tgov5: initial throttle pressure must be positive\n";
          return 1;
        }

        const RealT valve = ms / pt;

        ret = valve >= Vmin_ && valve <= Vmax_;
        if (!ret)
        {
          Log::error() << "Tgov5: initial valve position is outside the limits\n";
          return 1;
        }

        const RealT po = valve + lead;

        ret = po >= Lmin_ && po <= Lmax_;
        if (!ret)
        {
          Log::error() << "Tgov5: initial load reference is outside the limits\n";
          return 1;
        }

        const RealT demand = demanded(pt);
        pset_              = C3_;
        if (Psp_ > ZERO<RealT>)
        {
          pset_ = Psp_ - K13_ * demand;
        }
        const RealT pd   = (pt + C1_ * ms * ms) / (ONE<RealT> + K9_ * ms * ms);
        const RealT xf   = ms;
        const RealT xw   = ms;
        const RealT xc   = ZERO<RealT>;
        const RealT fuel = ms - K10_ * ms - K11_ * (demand - B_ * (freq - ONE<RealT>) );

        ret = fuel > Cmin_ && fuel < Cmax_;
        if (!ret)
        {
          Log::error() << "Tgov5: initial pressure controller output is outside the limits\n";
          return 1;
        }

        const RealT xi = inverseClamp(fuel, Cmin_, Cmax_);

        y[VALVE]   = valve;
        y[XLL]     = xll;
        y[MS]      = ms;
        y[P5]      = p5;
        y[P6]      = p6;
        y[P7]      = p7;
        y[PMEAS]   = pmeas;
        y[PO]      = po;
        y[XF]      = xf;
        y[XW]      = xw;
        y[XC]      = xc;
        y[XI]      = xi;
        y[PD]      = pd;
        y[PMECHLP] = pmechlp;

        pref_set_ = this->toSystemBase(demand - paux);
        if (auto port = ports_.in.template get<Tgov5SignalInputs::pref>())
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
      int Tgov5<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VALVE = static_cast<size_t>(Tgov5InternalVariables::VALVE);
        const auto XLL   = static_cast<size_t>(Tgov5InternalVariables::XLL);
        const auto MS    = static_cast<size_t>(Tgov5InternalVariables::MS);
        const auto P5    = static_cast<size_t>(Tgov5InternalVariables::P5);
        const auto P6    = static_cast<size_t>(Tgov5InternalVariables::P6);
        const auto P7    = static_cast<size_t>(Tgov5InternalVariables::P7);
        const auto PMEAS = static_cast<size_t>(Tgov5InternalVariables::PMEAS);
        const auto PO    = static_cast<size_t>(Tgov5InternalVariables::PO);
        const auto XF    = static_cast<size_t>(Tgov5InternalVariables::XF);
        const auto XW    = static_cast<size_t>(Tgov5InternalVariables::XW);
        const auto XC    = static_cast<size_t>(Tgov5InternalVariables::XC);
        const auto XI    = static_cast<size_t>(Tgov5InternalVariables::XI);
        const auto PD    = static_cast<size_t>(Tgov5InternalVariables::PD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VALVE] = true;
        tag_[XLL]   = true;
        tag_[MS]    = true;
        tag_[P5]    = true;
        tag_[P6]    = true;
        tag_[P7]    = true;
        tag_[PMEAS] = true;
        tag_[PO]    = true;
        tag_[XF]    = true;
        tag_[XW]    = true;
        tag_[XC]    = true;
        tag_[XI]    = true;
        tag_[PD]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Tgov5ExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(Tgov5ExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(Tgov5ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Tgov5ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Tgov5ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Tgov5SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Tgov5ExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(Tgov5ExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(Tgov5ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Tgov5ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Tgov5ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[FREQ]  = freq_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Tgov5SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov5SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Tgov5<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Tgov5<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto VALVE   = static_cast<size_t>(Tgov5InternalVariables::VALVE);
        const auto XLL     = static_cast<size_t>(Tgov5InternalVariables::XLL);
        const auto MS      = static_cast<size_t>(Tgov5InternalVariables::MS);
        const auto P5      = static_cast<size_t>(Tgov5InternalVariables::P5);
        const auto P6      = static_cast<size_t>(Tgov5InternalVariables::P6);
        const auto P7      = static_cast<size_t>(Tgov5InternalVariables::P7);
        const auto PMEAS   = static_cast<size_t>(Tgov5InternalVariables::PMEAS);
        const auto PO      = static_cast<size_t>(Tgov5InternalVariables::PO);
        const auto XF      = static_cast<size_t>(Tgov5InternalVariables::XF);
        const auto XW      = static_cast<size_t>(Tgov5InternalVariables::XW);
        const auto XC      = static_cast<size_t>(Tgov5InternalVariables::XC);
        const auto XI      = static_cast<size_t>(Tgov5InternalVariables::XI);
        const auto PD      = static_cast<size_t>(Tgov5InternalVariables::PD);
        const auto PMECH   = static_cast<size_t>(Tgov5InternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Tgov5InternalVariables::PMECHLP);

        const auto OMEGA = static_cast<size_t>(Tgov5ExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(Tgov5ExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(Tgov5ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Tgov5ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Tgov5ExternalVariables::PAUX);

        const ScalarT valve   = y[VALVE];
        const ScalarT xll     = y[XLL];
        const ScalarT ms      = y[MS];
        const ScalarT p5      = y[P5];
        const ScalarT p6      = y[P6];
        const ScalarT p7      = y[P7];
        const ScalarT pmeas   = y[PMEAS];
        const ScalarT po      = y[PO];
        const ScalarT xf      = y[XF];
        const ScalarT xw      = y[XW];
        const ScalarT xc      = y[XC];
        const ScalarT xi      = y[XI];
        const ScalarT pd      = y[PD];
        const ScalarT pmech   = y[PMECH];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xll_dot   = yp[XLL];
        const ScalarT ms_dot    = yp[MS];
        const ScalarT p5_dot    = yp[P5];
        const ScalarT p6_dot    = yp[P6];
        const ScalarT p7_dot    = yp[P7];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT po_dot    = yp[PO];
        const ScalarT xf_dot    = yp[XF];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xc_dot    = yp[XC];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT pd_dot    = yp[PD];

        const ScalarT omega = ws[OMEGA];
        const ScalarT freq  = ws[FREQ];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT demand  = pref + paux;
        const ScalarT desired = demand - B_ * (freq - ONE<RealT>);
        const ScalarT psp     = K13_ * demand + pset_;
        const ScalarT pt      = pd - ms * ms * (C1_ - K9_ * pd);
        const ScalarT pe      = psp - pt;
        const ScalarT bias    = (C2_ + K12_ * psp * po) * Math::deadband2(pe, -DeltaPe_, DeltaPe_);
        const ScalarT yc      = Math::leadlag(pe, xc, Tr_, Tr1_);
        const ScalarT uc      = Ki_ * Ti_ * yc + xi;

        f[VALVE]   = -valve_dot + Math::antiwindup(valve, Math::clamp((po - Math::leadlag(K_ * omega, xll, T2_, T1_) - valve) / T3_, Uc_, Uo_), Vmin_, Vmax_);
        f[XLL]     = -xll_dot + (K_ * omega - xll) / T1_;
        f[MS]      = -ms_dot + (valve * pt - ms) / T4_;
        f[P5]      = -p5_dot + (ms - p5) / T5_;
        f[P6]      = -p6_dot + (p5 - p6) / T6_;
        f[P7]      = -p7_dot + (p6 - p7) / T7_;
        f[PMEAS]   = -pmeas_dot + (pelec - pmeas) / Tmw_;
        f[PO]      = -po_dot + K14_ * Math::antiwindup(po, Math::clamp(desired - bias - Kmw_ * pmeas - Kl_ * po, elo_, ehi_), Lmin_, Lmax_);
        f[XF]      = -xf_dot + (Math::clamp(uc, Cmin_, Cmax_) + K11_ * desired + K10_ * ms - xf) / Tf_;
        f[XW]      = -xw_dot + (xf - xw) / Tw_;
        f[XC]      = -xc_dot + (pe - xc) / Tr1_;
        f[XI]      = -xi_dot + Ki_ * Math::antiwindup(uc, yc, Cmin_, Cmax_);
        f[PD]      = -pd_dot + (xw - ms) / Cb_;
        f[PMECH]   = -this->toComponentBase(pmech) + K1_ * ms + K3_ * p5 + K5_ * p6 + K7_ * p7;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + K2_ * ms + K4_ * p5 + K6_ * p6 + K8_ * p7;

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
      typename Tgov5<scalar_type, index_type>::RealT Tgov5<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Tgov5<scalar_type, index_type>::RealT Tgov5<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Tgov5<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Tgov5");

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        K_       = reader.readNonNegative(Params::K).value_or(K_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        Uo_      = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_      = reader.readReal(Params::Uc).value_or(Uc_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);
        K1_      = reader.readReal(Params::K1).value_or(K1_);
        K2_      = reader.readReal(Params::K2).value_or(K2_);
        T5_      = reader.readNonNegative(Params::T5).value_or(T5_);
        K3_      = reader.readReal(Params::K3).value_or(K3_);
        K4_      = reader.readReal(Params::K4).value_or(K4_);
        T6_      = reader.readNonNegative(Params::T6).value_or(T6_);
        K5_      = reader.readReal(Params::K5).value_or(K5_);
        K6_      = reader.readReal(Params::K6).value_or(K6_);
        T7_      = reader.readNonNegative(Params::T7).value_or(T7_);
        K7_      = reader.readReal(Params::K7).value_or(K7_);
        K8_      = reader.readReal(Params::K8).value_or(K8_);
        K9_      = reader.readNonNegative(Params::K9).value_or(K9_);
        K10_     = reader.readReal(Params::K10).value_or(K10_);
        K11_     = reader.readReal(Params::K11).value_or(K11_);
        K12_     = reader.readReal(Params::K12).value_or(K12_);
        K13_     = reader.readNonNegative(Params::K13).value_or(K13_);
        K14_     = reader.readNonNegative(Params::K14).value_or(K14_);
        Rmax_    = reader.readReal(Params::Rmax).value_or(Rmax_);
        Rmin_    = reader.readReal(Params::Rmin).value_or(Rmin_);
        Lmax_    = reader.readReal(Params::Lmax).value_or(Lmax_);
        Lmin_    = reader.readReal(Params::Lmin).value_or(Lmin_);
        C1_      = reader.readNonNegative(Params::C1).value_or(C1_);
        C2_      = reader.readReal(Params::C2).value_or(C2_);
        C3_      = reader.readReal(Params::C3).value_or(C3_);
        B_       = reader.readReal(Params::B).value_or(B_);
        Cb_      = reader.readNonNegative(Params::Cb).value_or(Cb_);
        Ki_      = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Ti_      = reader.readNonNegative(Params::Ti).value_or(Ti_);
        Tr_      = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tr1_     = reader.readNonNegative(Params::Tr1).value_or(Tr1_);
        Cmax_    = reader.readReal(Params::Cmax).value_or(Cmax_);
        Cmin_    = reader.readReal(Params::Cmin).value_or(Cmin_);
        Td_      = reader.readReal(Params::Td).value_or(Td_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tw_      = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Psp_     = reader.readNonNegative(Params::Psp).value_or(Psp_);
        Tmw_     = reader.readNonNegative(Params::Tmw).value_or(Tmw_);
        Kl_      = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Kmw_     = reader.readNonNegative(Params::Kmw).value_or(Kmw_);
        DeltaPe_ = reader.readNonNegative(Params::DeltaPe).value_or(DeltaPe_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov5<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov5InternalVariables::PMECH)]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov5InternalVariables::PMECHLP)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov5InternalVariables::VALVE)]; });
        monitor_->set(Variable::reference, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov5InternalVariables::PO)]; });
        monitor_->set(Variable::drum, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov5InternalVariables::PD)]; });
        monitor_->set(Variable::steamflow, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov5InternalVariables::MS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Tgov5<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Tgov5: T1, T3, T4, T5, T6, T7, Cb, Tr1, Tf, Tw, and Tmw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov5<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM || T7_ < TIME_CONSTANT_MINIMUM || Cb_ < TIME_CONSTANT_MINIMUM || Tr1_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM || Tmw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_  = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_  = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_  = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T5_  = std::max(T5_, TIME_CONSTANT_MINIMUM);
        T6_  = std::max(T6_, TIME_CONSTANT_MINIMUM);
        T7_  = std::max(T7_, TIME_CONSTANT_MINIMUM);
        Cb_  = std::max(Cb_, TIME_CONSTANT_MINIMUM);
        Tr1_ = std::max(Tr1_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);
        Tmw_ = std::max(Tmw_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        khp_ = K1_ + K3_ + K5_ + K7_;
        klp_ = K2_ + K4_ + K6_ + K8_;
        if (K14_ > ZERO<RealT>)
        {
          elo_ = Rmin_ / K14_;
          ehi_ = Rmax_ / K14_;
        }
        else
        {
          elo_ = Rmin_;
          ehi_ = Rmax_;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
