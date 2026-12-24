/**
 * @file Ccbt1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CCBT1 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CCBT1/Ccbt1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CCBT1/Ccbt1Data.hpp>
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
       * @brief Construct a CCBT1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ccbt1<scalar_type, index_type>::Ccbt1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ccbt1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ccbt1<scalar_type, index_type>::~Ccbt1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ccbt1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ccbt1<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Ccbt1InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Ccbt1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ccbt1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CCBT1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ccbt1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ccbt1");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(data_ == 0 && ref_ == 0 && flag_ == 0, "data, ref and flag must be 0");
        checks.check(dref_ == ZERO<RealT>, "load ramp dref is not supported");
        checks.check(vmin_ < vmax_, "vmin must be less than vmax");
        checks.check(ah_ <= ONE<RealT>, "ah must not exceed 1");
        checks.check(kpgov_ > ZERO<RealT> || kigov_ > ZERO<RealT>, "kpgov or kigov must be positive");
        checks.check(on4_ > ZERO<RealT>, "kp4 or ki4 must be positive");
        checks.check(min4_ < max4_, "min4 must be less than max4");
        checks.check(on1_ == ZERO<RealT> || (min1_ <= max1_ && rmin1_ < ZERO<RealT> && ZERO<RealT> < rmax1_), "controller 1 needs min1 <= max1 and rmin1 < 0 < rmax1");
        checks.check(on2_ == ZERO<RealT> || (min2_ <= max2_ && rmin2_ < ZERO<RealT> && ZERO<RealT> < rmax2_), "controller 2 needs min2 <= max2 and rmin2 < 0 < rmax2");
        checks.check(on3_ == ZERO<RealT> || (min3_ <= max3_ && rmin3_ < ZERO<RealT> && ZERO<RealT> < rmax3_), "controller 3 needs min3 <= max3 and rmin3 < 0 < rmax3");
        checks.check(on4_ == ZERO<RealT> || (min4_ <= max4_ && rmin4_ < ZERO<RealT> && ZERO<RealT> < rmax4_), "controller 4 needs min4 <= max4 and rmin4 < 0 < rmax4");
        checks.check(on5_ == ZERO<RealT> || (min5_ <= max5_ && rmin5_ < ZERO<RealT> && ZERO<RealT> < rmax5_), "controller 5 needs min5 <= max5 and rmin5 < 0 < rmax5");
        checks.check(on6_ == ZERO<RealT> || (min6_ <= max6_ && rmin6_ < ZERO<RealT> && ZERO<RealT> < rmax6_), "controller 6 needs min6 <= max6 and rmin6 < 0 < rmax6");
        checks.check(on7_ == ZERO<RealT> || min7_ <= max7_, "min7 must not exceed max7");
        checks.check(gv1_ < ONE<RealT> && gvb1_ < ONE<RealT> && (gv1_ == ZERO<RealT> || gvb1_ > ZERO<RealT>), "gv1 must be 0 or gv1 and gvb1 must lie between 0 and 1");
        checks.check(h1_ <= h2_, "h1 must not exceed h2");
        checks.check(rpelec_ == ZERO<RealT> || ports_.in.template get<Ccbt1SignalInputs::pelec>().connected(), "pelec signal is required when rpelec is nonzero");
        checks.check(ports_.out.template get<Ccbt1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Ccbt1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ccbt1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ccbt1SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Ccbt1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Ccbt1SignalInputs::wref>("wref");
        check_attached_signal.template operator()<Ccbt1SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ccbt1<scalar_type, index_type>::initialize()
      {
        const auto PRH   = static_cast<size_t>(Ccbt1InternalVariables::PRH);
        const auto VALVE = static_cast<size_t>(Ccbt1InternalVariables::VALVE);
        const auto X1    = static_cast<size_t>(Ccbt1InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Ccbt1InternalVariables::X2);
        const auto X3    = static_cast<size_t>(Ccbt1InternalVariables::X3);
        const auto X4    = static_cast<size_t>(Ccbt1InternalVariables::X4);
        const auto X5    = static_cast<size_t>(Ccbt1InternalVariables::X5);
        const auto X6    = static_cast<size_t>(Ccbt1InternalVariables::X6);
        const auto Y1    = static_cast<size_t>(Ccbt1InternalVariables::Y1);
        const auto Y2    = static_cast<size_t>(Ccbt1InternalVariables::Y2);
        const auto Y3    = static_cast<size_t>(Ccbt1InternalVariables::Y3);
        const auto Y4    = static_cast<size_t>(Ccbt1InternalVariables::Y4);
        const auto Y5    = static_cast<size_t>(Ccbt1InternalVariables::Y5);
        const auto Y6    = static_cast<size_t>(Ccbt1InternalVariables::Y6);
        const auto X7    = static_cast<size_t>(Ccbt1InternalVariables::X7);
        const auto XF    = static_cast<size_t>(Ccbt1InternalVariables::XF);
        const auto XW    = static_cast<size_t>(Ccbt1InternalVariables::XW);
        const auto PDRUM = static_cast<size_t>(Ccbt1InternalVariables::PDRUM);
        const auto XPLM  = static_cast<size_t>(Ccbt1InternalVariables::XPLM);
        const auto PMEAS = static_cast<size_t>(Ccbt1InternalVariables::PMEAS);
        const auto XG    = static_cast<size_t>(Ccbt1InternalVariables::XG);
        const auto ROOT  = static_cast<size_t>(Ccbt1InternalVariables::ROOT);
        const auto FLOW  = static_cast<size_t>(Ccbt1InternalVariables::FLOW);
        const auto PMECH = static_cast<size_t>(Ccbt1InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ccbt1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Ccbt1SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ccbt1SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ccbt1SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(pelec) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Ccbt1: initial values must be finite\n";
          return 1;
        }

        const RealT prh = this->toComponentBase(pmech);

        ret = prh > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ccbt1: initial mechanical power must be positive\n";
          return 1;
        }

        RealT press = p0_;
        if (prh > h2_)
        {
          press = p2_;
        }
        else if (prh > h1_)
        {
          press = p1_ + (p2_ - p1_) * (prh - h1_) / (h2_ - h1_);
        }
        else if (h1_ > ZERO<RealT>)
        {
          press = p0_ + (p1_ - p0_) * prh / h1_;
        }

        ret = press > static_cast<RealT>(0.01);
        if (!ret)
        {
          Log::error() << "Ccbt1: initial steam pressure must be positive\n";
          return 1;
        }

        pressref_        = press;
        const RealT flow = prh / press;
        const RealT root = static_cast<RealT>(sqrtramp(static_cast<ScalarT>(press)));
        const RealT area = flow / root;

        ret = area < static_cast<RealT>(flowArea(static_cast<ScalarT>(vmax_))) && area > static_cast<RealT>(flowArea(static_cast<ScalarT>(vmin_)));
        if (!ret)
        {
          Log::error() << "Ccbt1: initial valve position is outside the limits\n";
          return 1;
        }

        const RealT valve  = bisect(vmin_, vmax_, [this, area](RealT x)
                                   { return static_cast<RealT>(flowArea(static_cast<ScalarT>(x))) - area; });
        const RealT pdrum  = press + kp_ * flow * flow;
        const RealT xf     = flow;
        const RealT xw     = flow;
        const RealT pmeas  = pelec;
        const RealT xplm   = kplm_ * (press - plmref_ * pressref_);
        RealT       shift1 = ZERO<RealT>;
        RealT       x1     = ZERO<RealT>;
        RealT       y1     = ZERO<RealT>;
        if (on1_ > ZERO<RealT>)
        {
          shift1 = Ty_ * inverseClamp(ZERO<RealT>, rmin1_, rmax1_);
          y1     = Math::clamp(ZERO<RealT>, min1_, max1_) - shift1;
        }
        RealT shift2 = ZERO<RealT>;
        RealT x2     = ZERO<RealT>;
        RealT y2     = ZERO<RealT>;
        if (on2_ > ZERO<RealT>)
        {
          shift2 = Ty_ * inverseClamp(ZERO<RealT>, rmin2_, rmax2_);
          y2     = Math::clamp(ZERO<RealT>, min2_, max2_) - shift2;
        }
        RealT shift3 = ZERO<RealT>;
        RealT x3     = ZERO<RealT>;
        RealT y3     = ZERO<RealT>;
        if (on3_ > ZERO<RealT>)
        {
          shift3 = Ty_ * inverseClamp(ZERO<RealT>, rmin3_, rmax3_);
          y3     = Math::clamp(ZERO<RealT>, min3_, max3_) - shift3;
        }
        RealT shift4 = ZERO<RealT>;
        RealT x4     = ZERO<RealT>;
        RealT y4     = ZERO<RealT>;
        if (on4_ > ZERO<RealT>)
        {
          shift4 = Ty_ * inverseClamp(ZERO<RealT>, rmin4_, rmax4_);
          y4     = Math::clamp(ZERO<RealT>, min4_, max4_) - shift4;
        }
        RealT shift5 = ZERO<RealT>;
        RealT x5     = ZERO<RealT>;
        RealT y5     = ZERO<RealT>;
        if (on5_ > ZERO<RealT>)
        {
          shift5 = Ty_ * inverseClamp(ZERO<RealT>, rmin5_, rmax5_);
          y5     = Math::clamp(ZERO<RealT>, min5_, max5_) - shift5;
        }
        RealT shift6 = ZERO<RealT>;
        RealT x6     = ZERO<RealT>;
        RealT y6     = ZERO<RealT>;
        if (on6_ > ZERO<RealT>)
        {
          shift6 = Ty_ * inverseClamp(ZERO<RealT>, rmin6_, rmax6_);
          y6     = Math::clamp(ZERO<RealT>, min6_, max6_) - shift6;
        }
        const RealT fuel = flow + shift4;

        ret = fuel > min4_ && fuel < max4_;
        if (!ret)
        {
          Log::error() << "Ccbt1: initial fuel demand is outside the limits of the boiler fuel controller\n";
          return 1;
        }

        y4           = flow;
        x4           = inverseClamp(fuel, min4_, max4_);
        RealT demand = flow;
        if (ki4_ == ZERO<RealT>)
        {
          demand += x4 / kp4_;
          x4      = ZERO<RealT>;
        }
        bias_         = flow;
        bool supplied = false;
        if (kp7_ > ZERO<RealT>)
        {
          const RealT feed = demand - y2 - y3;
          supplied         = feed > min7_ && feed < max7_;
          if (supplied)
          {
            bias_ = flow - inverseClamp(feed, min7_, max7_) / kp7_;
          }
        }
        else
        {
          const RealT rest = on7_ * Math::clamp(ZERO<RealT>, min7_, max7_);
          if (ki3_ > ZERO<RealT>)
          {
            y3       = demand - y2 - rest;
            supplied = y3 + shift3 > min3_ && y3 + shift3 < max3_;
            if (supplied)
            {
              x3 = inverseClamp(y3 + shift3, min3_, max3_);
            }
          }
          else
          {
            y2       = demand - y3 - rest;
            supplied = ki2_ > ZERO<RealT> && y2 + shift2 > min2_ && y2 + shift2 < max2_;
            if (supplied)
            {
              x2 = inverseClamp(y2 + shift2, min2_, max2_);
            }
          }
        }

        ret = supplied;
        if (!ret)
        {
          Log::error() << "Ccbt1: no boiler controller can supply the initial fuel demand within its limits\n";
          return 1;
        }

        const RealT x7 = flow - bias_;
        vbias_         = valve - y6;

        ret = valve > vmin_ && valve < vmax_;
        if (!ret)
        {
          Log::error() << "Ccbt1: initial valve position is outside the limits\n";
          return 1;
        }

        RealT xg   = inverseClamp(valve, vmin_, vmax_);
        RealT gerr = ZERO<RealT>;
        if (kigov_ == ZERO<RealT>)
        {
          gerr = xg / kpgov_;
          xg   = ZERO<RealT>;
        }

        y[PRH]   = prh;
        y[VALVE] = valve;
        y[X1]    = x1;
        y[X2]    = x2;
        y[X3]    = x3;
        y[X4]    = x4;
        y[X5]    = x5;
        y[X6]    = x6;
        y[Y1]    = y1;
        y[Y2]    = y2;
        y[Y3]    = y3;
        y[Y4]    = y4;
        y[Y5]    = y5;
        y[Y6]    = y6;
        y[X7]    = x7;
        y[XF]    = xf;
        y[XW]    = xw;
        y[PDRUM] = pdrum;
        y[XPLM]  = xplm;
        y[PMEAS] = pmeas;
        y[XG]    = xg;
        y[ROOT]  = root;
        y[FLOW]  = flow;

        pref_set_ = this->toSystemBase(prh - paux - kb_ * Math::deadband2(-omega, -dbd_, dbd_) - y6);
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        wref_set_ = gerr + omega + rvalve_ * valve + rpelec_ * pmeas + y1 - y5 - Math::clamp(xplm, -ONE<RealT>, ZERO<RealT>);
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::wref>())
        {
          port.writeValue(wref_set_);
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
      int Ccbt1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PRH   = static_cast<size_t>(Ccbt1InternalVariables::PRH);
        const auto VALVE = static_cast<size_t>(Ccbt1InternalVariables::VALVE);
        const auto X1    = static_cast<size_t>(Ccbt1InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Ccbt1InternalVariables::X2);
        const auto X3    = static_cast<size_t>(Ccbt1InternalVariables::X3);
        const auto X4    = static_cast<size_t>(Ccbt1InternalVariables::X4);
        const auto X5    = static_cast<size_t>(Ccbt1InternalVariables::X5);
        const auto X6    = static_cast<size_t>(Ccbt1InternalVariables::X6);
        const auto Y1    = static_cast<size_t>(Ccbt1InternalVariables::Y1);
        const auto Y2    = static_cast<size_t>(Ccbt1InternalVariables::Y2);
        const auto Y3    = static_cast<size_t>(Ccbt1InternalVariables::Y3);
        const auto Y4    = static_cast<size_t>(Ccbt1InternalVariables::Y4);
        const auto Y5    = static_cast<size_t>(Ccbt1InternalVariables::Y5);
        const auto Y6    = static_cast<size_t>(Ccbt1InternalVariables::Y6);
        const auto X7    = static_cast<size_t>(Ccbt1InternalVariables::X7);
        const auto XF    = static_cast<size_t>(Ccbt1InternalVariables::XF);
        const auto XW    = static_cast<size_t>(Ccbt1InternalVariables::XW);
        const auto PDRUM = static_cast<size_t>(Ccbt1InternalVariables::PDRUM);
        const auto XPLM  = static_cast<size_t>(Ccbt1InternalVariables::XPLM);
        const auto PMEAS = static_cast<size_t>(Ccbt1InternalVariables::PMEAS);
        const auto XG    = static_cast<size_t>(Ccbt1InternalVariables::XG);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PRH]   = true;
        tag_[VALVE] = true;
        tag_[X1]    = true;
        tag_[X2]    = true;
        tag_[X3]    = true;
        tag_[X4]    = true;
        tag_[X5]    = true;
        tag_[X6]    = true;
        tag_[Y1]    = true;
        tag_[Y2]    = true;
        tag_[Y3]    = true;
        tag_[Y4]    = true;
        tag_[Y5]    = true;
        tag_[Y6]    = true;
        tag_[X7]    = true;
        tag_[XF]    = true;
        tag_[XW]    = true;
        tag_[PDRUM] = true;
        tag_[XPLM]  = true;
        tag_[PMEAS] = true;
        tag_[XG]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ccbt1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ccbt1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Ccbt1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Ccbt1ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Ccbt1ExternalVariables::PREF);
        const auto WREF  = static_cast<size_t>(Ccbt1ExternalVariables::WREF);
        const auto PAUX  = static_cast<size_t>(Ccbt1ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::wref>())
        {
          ws_indices_[WREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ccbt1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Ccbt1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Ccbt1ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Ccbt1ExternalVariables::PREF);
        const auto WREF  = static_cast<size_t>(Ccbt1ExternalVariables::WREF);
        const auto PAUX  = static_cast<size_t>(Ccbt1ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;
        ws[WREF]  = wref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Ccbt1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::wref>())
        {
          ws[WREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ccbt1SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Ccbt1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ccbt1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PRH   = static_cast<size_t>(Ccbt1InternalVariables::PRH);
        const auto VALVE = static_cast<size_t>(Ccbt1InternalVariables::VALVE);
        const auto X1    = static_cast<size_t>(Ccbt1InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Ccbt1InternalVariables::X2);
        const auto X3    = static_cast<size_t>(Ccbt1InternalVariables::X3);
        const auto X4    = static_cast<size_t>(Ccbt1InternalVariables::X4);
        const auto X5    = static_cast<size_t>(Ccbt1InternalVariables::X5);
        const auto X6    = static_cast<size_t>(Ccbt1InternalVariables::X6);
        const auto Y1    = static_cast<size_t>(Ccbt1InternalVariables::Y1);
        const auto Y2    = static_cast<size_t>(Ccbt1InternalVariables::Y2);
        const auto Y3    = static_cast<size_t>(Ccbt1InternalVariables::Y3);
        const auto Y4    = static_cast<size_t>(Ccbt1InternalVariables::Y4);
        const auto Y5    = static_cast<size_t>(Ccbt1InternalVariables::Y5);
        const auto Y6    = static_cast<size_t>(Ccbt1InternalVariables::Y6);
        const auto X7    = static_cast<size_t>(Ccbt1InternalVariables::X7);
        const auto XF    = static_cast<size_t>(Ccbt1InternalVariables::XF);
        const auto XW    = static_cast<size_t>(Ccbt1InternalVariables::XW);
        const auto PDRUM = static_cast<size_t>(Ccbt1InternalVariables::PDRUM);
        const auto XPLM  = static_cast<size_t>(Ccbt1InternalVariables::XPLM);
        const auto PMEAS = static_cast<size_t>(Ccbt1InternalVariables::PMEAS);
        const auto XG    = static_cast<size_t>(Ccbt1InternalVariables::XG);
        const auto ROOT  = static_cast<size_t>(Ccbt1InternalVariables::ROOT);
        const auto FLOW  = static_cast<size_t>(Ccbt1InternalVariables::FLOW);
        const auto PMECH = static_cast<size_t>(Ccbt1InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Ccbt1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Ccbt1ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Ccbt1ExternalVariables::PREF);
        const auto WREF  = static_cast<size_t>(Ccbt1ExternalVariables::WREF);
        const auto PAUX  = static_cast<size_t>(Ccbt1ExternalVariables::PAUX);

        const ScalarT prh   = y[PRH];
        const ScalarT valve = y[VALVE];
        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT x3    = y[X3];
        const ScalarT x4    = y[X4];
        const ScalarT x5    = y[X5];
        const ScalarT x6    = y[X6];
        const ScalarT y1    = y[Y1];
        const ScalarT y2    = y[Y2];
        const ScalarT y3    = y[Y3];
        const ScalarT y4    = y[Y4];
        const ScalarT y5    = y[Y5];
        const ScalarT y6    = y[Y6];
        const ScalarT x7    = y[X7];
        const ScalarT xf    = y[XF];
        const ScalarT xw    = y[XW];
        const ScalarT pdrum = y[PDRUM];
        const ScalarT xplm  = y[XPLM];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xg    = y[XG];
        const ScalarT root  = y[ROOT];
        const ScalarT flow  = y[FLOW];
        const ScalarT pmech = y[PMECH];

        const ScalarT prh_dot   = yp[PRH];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT x1_dot    = yp[X1];
        const ScalarT x2_dot    = yp[X2];
        const ScalarT x3_dot    = yp[X3];
        const ScalarT x4_dot    = yp[X4];
        const ScalarT x5_dot    = yp[X5];
        const ScalarT x6_dot    = yp[X6];
        const ScalarT y1_dot    = yp[Y1];
        const ScalarT y2_dot    = yp[Y2];
        const ScalarT y3_dot    = yp[Y3];
        const ScalarT y4_dot    = yp[Y4];
        const ScalarT y5_dot    = yp[Y5];
        const ScalarT y6_dot    = yp[Y6];
        const ScalarT x7_dot    = yp[X7];
        const ScalarT xf_dot    = yp[XF];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT pdrum_dot = yp[PDRUM];
        const ScalarT xplm_dot  = yp[XPLM];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xg_dot    = yp[XG];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT wref  = ws[WREF];
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT press = pdrum - kp_ * flow * flow;
        const ScalarT power = ah_ * press * flow + (ONE<RealT> - ah_) * prh;
        const ScalarT perr  = pressref_ - press;
        const ScalarT lerr  = pref + paux + kb_ * Math::deadband2(-omega, -dbd_, dbd_) + y6 - power;
        const ScalarT verr  = valve - vbias_ - y6;
        const ScalarT feed  = on7_ * Math::clamp(kp7_ * (flow - bias_) + kd7_ / td7_ * (flow - bias_ - x7), min7_, max7_);
        const ScalarT ferr  = y2 + y3 + feed - xf;
        const ScalarT gerr  = wref - omega - rvalve_ * valve - rpelec_ * pmeas - y1 + y5 + Math::clamp(xplm, -ONE<RealT>, ZERO<RealT>);
        const ScalarT ug    = kpgov_ * gerr + xg;
        const ScalarT u1    = kp1_ * perr + x1;
        const ScalarT u2    = kp2_ * perr + x2;
        const ScalarT u3    = kp3_ * lerr + x3;
        const ScalarT u4    = kp4_ * ferr + x4;
        const ScalarT u5    = kp5_ * lerr + x5;
        const ScalarT u6    = kp6_ * verr + x6;

        f[PRH]   = -prh_dot + (press * flow - prh) / trh_;
        f[VALVE] = -valve_dot + (Math::clamp(ug, vmin_, vmax_) - valve) / tg_;
        f[X1]    = -x1_dot + ki1_ * Ty_ * Math::antiwindup(u1, perr / Ty_, min1_, max1_);
        f[X2]    = -x2_dot + ki2_ * Ty_ * Math::antiwindup(u2, perr / Ty_, min2_, max2_);
        f[X3]    = -x3_dot + ki3_ * Ty_ * Math::antiwindup(u3, lerr / Ty_, min3_, max3_);
        f[X4]    = -x4_dot + ki4_ * Ty_ * Math::antiwindup(u4, ferr / Ty_, min4_, max4_);
        f[X5]    = -x5_dot + ki5_ * Ty_ * Math::antiwindup(u5, lerr / Ty_, min5_, max5_);
        f[X6]    = -x6_dot + ki6_ * Ty_ * Math::antiwindup(u6, verr / Ty_, min6_, max6_);
        f[Y1]    = -y1_dot + on1_ * Math::clamp((Math::clamp(u1, min1_, max1_) - y1) / Ty_, rmin1_, rmax1_);
        f[Y2]    = -y2_dot + on2_ * Math::clamp((Math::clamp(u2, min2_, max2_) - y2) / Ty_, rmin2_, rmax2_);
        f[Y3]    = -y3_dot + on3_ * Math::clamp((Math::clamp(u3, min3_, max3_) - y3) / Ty_, rmin3_, rmax3_);
        f[Y4]    = -y4_dot + on4_ * Math::clamp((Math::clamp(u4, min4_, max4_) - y4) / Ty_, rmin4_, rmax4_);
        f[Y5]    = -y5_dot + on5_ * Math::clamp((Math::clamp(u5, min5_, max5_) - y5) / Ty_, rmin5_, rmax5_);
        f[Y6]    = -y6_dot + on6_ * Math::clamp((Math::clamp(u6, min6_, max6_) - y6) / Ty_, rmin6_, rmax6_);
        f[X7]    = -x7_dot + (flow - bias_ - x7) / td7_;
        f[XF]    = -xf_dot + (y4 - xf) / tf_;
        f[XW]    = -xw_dot + (xf - xw) / tw_;
        f[PDRUM] = -pdrum_dot + (xw - flow) / td_;
        f[XPLM]  = -xplm_dot + (kplm_ * (press - plmref_ * pressref_) - xplm) / Tplm_;
        f[PMEAS] = -pmeas_dot + (pelec - pmeas) / tpelec_;
        f[XG]    = -xg_dot + kigov_ * Ty_ * Math::antiwindup(ug, gerr / Ty_, vmin_, vmax_);
        f[ROOT]  = -root + sqrtramp(press);
        f[FLOW]  = -flow + flowArea(valve) * root;
        f[PMECH] = -this->toComponentBase(pmech) + power;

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
      typename Ccbt1<scalar_type, index_type>::RealT Ccbt1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Ccbt1<scalar_type, index_type>::RealT Ccbt1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Smooth nonnegative square root
       *
       * Differentiable at zero pressure.
       *
       * @param[in] x Argument.
       * @return Square root of the positive part of @p x.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ccbt1<scalar_type, index_type>::sqrtramp(ScalarT x)
      {
        const RealT   width  = ONE<RealT> / Math::MU<RealT>;
        const RealT   knee   = static_cast<RealT>(1.0e-6);
        const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
        return hinged / std::sqrt(hinged + width * width);
      }

      /**
       * @brief Evaluate the valve characteristic
       *
       * Two linear segments that meet at the breakpoint.
       *
       * @param[in] valve Valve position.
       * @return Flow area.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ccbt1<scalar_type, index_type>::flowArea(ScalarT valve) const
      {
        return slope1_ * valve + (slope2_ - slope1_) * Math::ramp(valve - gv1_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ccbt1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ccbt1");

        Trate_  = reader.readReal(Params::Trate).value_or(Trate_);
        data_   = reader.readInteger(Params::data).value_or(data_);
        rvalve_ = reader.readNonNegative(Params::rvalve).value_or(rvalve_);
        rpelec_ = reader.readNonNegative(Params::rpelec).value_or(rpelec_);
        tpelec_ = reader.readNonNegative(Params::tpelec).value_or(tpelec_);
        tg_     = reader.readNonNegative(Params::tg).value_or(tg_);
        kpgov_  = reader.readNonNegative(Params::kpgov).value_or(kpgov_);
        kigov_  = reader.readNonNegative(Params::kigov).value_or(kigov_);
        vmax_   = reader.readReal(Params::vmax).value_or(vmax_);
        vmin_   = reader.readReal(Params::vmin).value_or(vmin_);
        ah_     = reader.readNonNegative(Params::ah).value_or(ah_);
        trh_    = reader.readNonNegative(Params::trh).value_or(trh_);
        ref_    = reader.readInteger(Params::ref).value_or(ref_);
        kp1_    = reader.readNonNegative(Params::kp1).value_or(kp1_);
        ki1_    = reader.readNonNegative(Params::ki1).value_or(ki1_);
        max1_   = reader.readReal(Params::max1).value_or(max1_);
        min1_   = reader.readReal(Params::min1).value_or(min1_);
        rmax1_  = reader.readReal(Params::rmax1).value_or(rmax1_);
        rmin1_  = reader.readReal(Params::rmin1).value_or(rmin1_);
        kp2_    = reader.readNonNegative(Params::kp2).value_or(kp2_);
        ki2_    = reader.readNonNegative(Params::ki2).value_or(ki2_);
        max2_   = reader.readReal(Params::max2).value_or(max2_);
        min2_   = reader.readReal(Params::min2).value_or(min2_);
        rmax2_  = reader.readReal(Params::rmax2).value_or(rmax2_);
        rmin2_  = reader.readReal(Params::rmin2).value_or(rmin2_);
        kp3_    = reader.readNonNegative(Params::kp3).value_or(kp3_);
        ki3_    = reader.readNonNegative(Params::ki3).value_or(ki3_);
        max3_   = reader.readReal(Params::max3).value_or(max3_);
        min3_   = reader.readReal(Params::min3).value_or(min3_);
        rmax3_  = reader.readReal(Params::rmax3).value_or(rmax3_);
        rmin3_  = reader.readReal(Params::rmin3).value_or(rmin3_);
        kp4_    = reader.readNonNegative(Params::kp4).value_or(kp4_);
        ki4_    = reader.readNonNegative(Params::ki4).value_or(ki4_);
        max4_   = reader.readReal(Params::max4).value_or(max4_);
        min4_   = reader.readReal(Params::min4).value_or(min4_);
        rmax4_  = reader.readReal(Params::rmax4).value_or(rmax4_);
        rmin4_  = reader.readReal(Params::rmin4).value_or(rmin4_);
        kp5_    = reader.readNonNegative(Params::kp5).value_or(kp5_);
        ki5_    = reader.readNonNegative(Params::ki5).value_or(ki5_);
        max5_   = reader.readReal(Params::max5).value_or(max5_);
        min5_   = reader.readReal(Params::min5).value_or(min5_);
        rmax5_  = reader.readReal(Params::rmax5).value_or(rmax5_);
        rmin5_  = reader.readReal(Params::rmin5).value_or(rmin5_);
        kp6_    = reader.readNonNegative(Params::kp6).value_or(kp6_);
        ki6_    = reader.readNonNegative(Params::ki6).value_or(ki6_);
        max6_   = reader.readReal(Params::max6).value_or(max6_);
        min6_   = reader.readReal(Params::min6).value_or(min6_);
        rmax6_  = reader.readReal(Params::rmax6).value_or(rmax6_);
        rmin6_  = reader.readReal(Params::rmin6).value_or(rmin6_);
        kp7_    = reader.readNonNegative(Params::kp7).value_or(kp7_);
        kd7_    = reader.readNonNegative(Params::kd7).value_or(kd7_);
        max7_   = reader.readReal(Params::max7).value_or(max7_);
        min7_   = reader.readReal(Params::min7).value_or(min7_);
        td7_    = reader.readNonNegative(Params::td7).value_or(td7_);
        kplm_   = reader.readNonNegative(Params::kplm).value_or(kplm_);
        plmref_ = reader.readNonNegative(Params::plmref).value_or(plmref_);
        tf_     = reader.readNonNegative(Params::tf).value_or(tf_);
        tw_     = reader.readNonNegative(Params::tw).value_or(tw_);
        td_     = reader.readNonNegative(Params::td).value_or(td_);
        kp_     = reader.readNonNegative(Params::kp).value_or(kp_);
        kb_     = reader.readNonNegative(Params::kb).value_or(kb_);
        dbd_    = reader.readNonNegative(Params::dbd).value_or(dbd_);
        flag_   = reader.readInteger(Params::flag).value_or(flag_);
        dref_   = reader.readReal(Params::dref).value_or(dref_);
        gv1_    = reader.readNonNegative(Params::gv1).value_or(gv1_);
        gvb1_   = reader.readNonNegative(Params::gvb1).value_or(gvb1_);
        p0_     = reader.readNonNegative(Params::p0).value_or(p0_);
        h1_     = reader.readNonNegative(Params::h1).value_or(h1_);
        p1_     = reader.readNonNegative(Params::p1).value_or(p1_);
        h2_     = reader.readNonNegative(Params::h2).value_or(h2_);
        p2_     = reader.readNonNegative(Params::p2).value_or(p2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ccbt1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Ccbt1InternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Ccbt1InternalVariables::VALVE)]; });
        monitor_->set(Variable::drum, [this]
                      { return y_.getData()[static_cast<size_t>(Ccbt1InternalVariables::PDRUM)]; });
        monitor_->set(Variable::fuel, [this]
                      { return y_.getData()[static_cast<size_t>(Ccbt1InternalVariables::XF)]; });
        monitor_->set(Variable::steam, [this]
                      { return y_.getData()[static_cast<size_t>(Ccbt1InternalVariables::XW)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ccbt1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ccbt1: tpelec, tg, trh, td7, tf, tw, and td below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ccbt1<scalar_type, index_type>::setDerivedParameters()
      {
        if (tpelec_ < TIME_CONSTANT_MINIMUM || tg_ < TIME_CONSTANT_MINIMUM || trh_ < TIME_CONSTANT_MINIMUM || td7_ < TIME_CONSTANT_MINIMUM || tf_ < TIME_CONSTANT_MINIMUM || tw_ < TIME_CONSTANT_MINIMUM || td_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        tpelec_ = std::max(tpelec_, TIME_CONSTANT_MINIMUM);
        tg_     = std::max(tg_, TIME_CONSTANT_MINIMUM);
        trh_    = std::max(trh_, TIME_CONSTANT_MINIMUM);
        td7_    = std::max(td7_, TIME_CONSTANT_MINIMUM);
        tf_     = std::max(tf_, TIME_CONSTANT_MINIMUM);
        tw_     = std::max(tw_, TIME_CONSTANT_MINIMUM);
        td_     = std::max(td_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(Trate_ * static_cast<RealT>(1.0e6));

        Ty_   = static_cast<RealT>(0.01);
        Tplm_ = static_cast<RealT>(50.0);
        on1_  = static_cast<RealT>(kp1_ > ZERO<RealT> || ki1_ > ZERO<RealT>);
        on2_  = static_cast<RealT>(kp2_ > ZERO<RealT> || ki2_ > ZERO<RealT>);
        on3_  = static_cast<RealT>(kp3_ > ZERO<RealT> || ki3_ > ZERO<RealT>);
        on4_  = static_cast<RealT>(kp4_ > ZERO<RealT> || ki4_ > ZERO<RealT>);
        on5_  = static_cast<RealT>(kp5_ > ZERO<RealT> || ki5_ > ZERO<RealT>);
        on6_  = static_cast<RealT>(kp6_ > ZERO<RealT> || ki6_ > ZERO<RealT>);
        on7_  = static_cast<RealT>(kp7_ > ZERO<RealT> || kd7_ > ZERO<RealT>);
        if (gv1_ > ZERO<RealT>)
        {
          slope1_ = gvb1_ / gv1_;
          slope2_ = (ONE<RealT> - gvb1_) / (ONE<RealT> - gv1_);
        }
        else
        {
          slope1_ = ONE<RealT>;
          slope2_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
