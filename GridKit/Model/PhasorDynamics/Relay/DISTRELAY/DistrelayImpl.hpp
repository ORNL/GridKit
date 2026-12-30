/**
 * @file DistrelayImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DISTRELAY relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/DISTRELAY/Distrelay.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/DISTRELAY/DistrelayData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a DISTRELAY relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Distrelay<scalar_type, index_type>::Distrelay(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<DistrelayInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<DistrelayExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<DistrelayCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Distrelay<scalar_type, index_type>::~Distrelay() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Distrelay<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<DistrelaySignalOutputs::trip>())
        {
          port.link(&y[S1], &y_indices[S1]);
        }
        if (auto port = ports_.out.template get<DistrelaySignalOutputs::transfer>())
        {
          port.link(&y[S2], &y_indices[S2]);
        }
        if (auto port = ports_.out.template get<DistrelaySignalOutputs::za1>())
        {
          port.link(&y[ZA1], &y_indices[ZA1]);
        }
        if (auto port = ports_.out.template get<DistrelaySignalOutputs::za2>())
        {
          port.link(&y[ZA2], &y_indices[ZA2]);
        }
        if (auto port = ports_.out.template get<DistrelaySignalOutputs::za3>())
        {
          port.link(&y[ZA3], &y_indices[ZA3]);
        }
        return 0;
      }

      /**
       * @brief Validate the DISTRELAY configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Distrelay<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Distrelay");

        bus_ports_.verify(checks, this->parent_);

        checks.check(kv_ > ZERO<RealT>, "kv must be positive");
        checks.check(Notrip_ <= 1 && UseLoadEncroach_ <= 1, "Notrip and UseLoadEncroach must be 0 or 1");
        checks.check(TransferType_ <= 4, "TransferType must be 0, 1, 2, 3, or 4");
        checks.check(RecloseWithFault_ == 1, "RecloseWithFault must be 1");
        checks.check(DirectReclose_ >= ZERO<RealT> && TransferReclose_ >= ZERO<RealT>, "DirectReclose and TransferReclose must be non-negative");
        checks.check(T1_ < ZERO<RealT> || Shape1_ <= 3, "Shape1 must be 0, 1, 2, or 3");
        checks.check(T1_ < ZERO<RealT> || ZoneDir1_ <= 1, "ZoneDir1 must be 0 or 1");
        checks.check(T1_ < ZERO<RealT> || Wt1_ > ZERO<RealT>, "Wt1 must be positive");
        checks.check(T1_ < ZERO<RealT> || (ZERO<RealT> < InternalAng1_ && InternalAng1_ < static_cast<RealT>(180.0)), "InternalAng1 must be between 0 and 180");
        checks.check(T1_ < ZERO<RealT> || Shape1_ != 1 || Rb1_ > ZERO<RealT>, "Rb1 must be positive for a rectangle");
        checks.check(T1_ < ZERO<RealT> || Shape1_ != 1 || std::fmod(Angle1_, static_cast<RealT>(180.0)) != ZERO<RealT>, "Angle1 must not be a multiple of 180 for a rectangle");
        checks.check(T2_ < ZERO<RealT> || Shape2_ <= 3, "Shape2 must be 0, 1, 2, or 3");
        checks.check(T2_ < ZERO<RealT> || ZoneDir2_ <= 1, "ZoneDir2 must be 0 or 1");
        checks.check(T2_ < ZERO<RealT> || Wt2_ > ZERO<RealT>, "Wt2 must be positive");
        checks.check(T2_ < ZERO<RealT> || (ZERO<RealT> < InternalAng2_ && InternalAng2_ < static_cast<RealT>(180.0)), "InternalAng2 must be between 0 and 180");
        checks.check(T2_ < ZERO<RealT> || Shape2_ != 1 || Rb2_ > ZERO<RealT>, "Rb2 must be positive for a rectangle");
        checks.check(T2_ < ZERO<RealT> || Shape2_ != 1 || std::fmod(Angle2_, static_cast<RealT>(180.0)) != ZERO<RealT>, "Angle2 must not be a multiple of 180 for a rectangle");
        checks.check(T3_ < ZERO<RealT> || Shape3_ <= 3, "Shape3 must be 0, 1, 2, or 3");
        checks.check(T3_ < ZERO<RealT> || ZoneDir3_ <= 1, "ZoneDir3 must be 0 or 1");
        checks.check(T3_ < ZERO<RealT> || Wt3_ > ZERO<RealT>, "Wt3 must be positive");
        checks.check(T3_ < ZERO<RealT> || (ZERO<RealT> < InternalAng3_ && InternalAng3_ < static_cast<RealT>(180.0)), "InternalAng3 must be between 0 and 180");
        checks.check(T3_ < ZERO<RealT> || Shape3_ != 1 || Rb3_ > ZERO<RealT>, "Rb3 must be positive for a rectangle");
        checks.check(T3_ < ZERO<RealT> || Shape3_ != 1 || std::fmod(Angle3_, static_cast<RealT>(180.0)) != ZERO<RealT>, "Angle3 must not be a multiple of 180 for a rectangle");
        checks.check(T4_ < ZERO<RealT> || Shape4_ <= 3, "Shape4 must be 0, 1, 2, or 3");
        checks.check(T4_ < ZERO<RealT> || ZoneDir4_ <= 1, "ZoneDir4 must be 0 or 1");
        checks.check(T4_ < ZERO<RealT> || Wt4_ > ZERO<RealT>, "Wt4 must be positive");
        checks.check(T4_ < ZERO<RealT> || (ZERO<RealT> < InternalAng4_ && InternalAng4_ < static_cast<RealT>(180.0)), "InternalAng4 must be between 0 and 180");
        checks.check(T4_ < ZERO<RealT> || Shape4_ != 1 || Rb4_ > ZERO<RealT>, "Rb4 must be positive for a rectangle");
        checks.check(T4_ < ZERO<RealT> || Shape4_ != 1 || std::fmod(Angle4_, static_cast<RealT>(180.0)) != ZERO<RealT>, "Angle4 must not be a multiple of 180 for a rectangle");
        checks.check(isBlinder(BlindType0_), "BlindType0 must be 0, 1, -1, 2, or -2");
        checks.check(isBlinder(BlindType1_), "BlindType1 must be 0, 1, -1, 2, or -2");
        checks.check(isBlinder(BlindType2_), "BlindType2 must be 0, 1, -1, 2, or -2");
        checks.check(isBlinder(BlindType3_), "BlindType3 must be 0, 1, -1, 2, or -2");
        checks.check(Rf_ > ZERO<RealT> && Rr_ > ZERO<RealT>, "Rf and Rr must be positive");
        checks.check(NLAF_ <= PLAF_ && PLAF_ <= NLAF_ + static_cast<RealT>(180.0), "PLAF must be 0 to 180 above NLAF");
        checks.check(PLAR_ <= NLAR_ && NLAR_ <= PLAR_ + static_cast<RealT>(180.0), "NLAR must be 0 to 180 above PLAR");
        checks.check(trip_ == ZERO<RealT> || DirectReclose_ == ZERO<RealT>, "trip must be 0 if DirectReclose is positive");
        checks.check(transfer_ == ZERO<RealT> || TransferReclose_ == ZERO<RealT>, "transfer must be 0 if TransferReclose is positive");
        checks.check(za1_ == ZERO<RealT> && za2_ == ZERO<RealT> && za3_ == ZERO<RealT>, "za1, za2, and za3 must be 0");
        checks.check(ports_.in.template get<DistrelaySignalInputs::ir>().connected(), "ir signal is required");
        checks.check(ports_.in.template get<DistrelaySignalInputs::ii>().connected(), "ii signal is required");
        checks.check(ports_.out.template get<DistrelaySignalOutputs::trip>().connected(), "trip output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Distrelay<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Distrelay: cannot initialize with invalid configuration\n";
          return 1;
        }

        // The derived constants use the system bases
        setDerivedParameters();

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[IR]  = ScalarT{ir_};
        w[II]  = ScalarT{ii_};
        w[ZB1] = ScalarT{zb1_};
        w[ZB2] = ScalarT{zb2_};
        w[ZB3] = ScalarT{zb3_};
        w_.setDataUpdated();

        y[X1]  = ZERO<RealT>;
        y[X2]  = ZERO<RealT>;
        y[X3]  = ZERO<RealT>;
        y[X4]  = ZERO<RealT>;
        y[XB1] = ZERO<RealT>;
        y[XB2] = ZERO<RealT>;
        y[XC1] = ZERO<RealT>;
        y[XC2] = ZERO<RealT>;
        y[S1]  = trip_;
        y[S2]  = transfer_;
        y[ZA1] = za1_;
        y[ZA2] = za2_;
        y[ZA3] = za3_;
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
      int Distrelay<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[X3]  = true;
        tag_[X4]  = true;
        tag_[XB1] = true;
        tag_[XB2] = true;
        tag_[XC1] = true;
        tag_[XC2] = true;
        tag_[S1]  = true;
        tag_[S2]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Distrelay<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Distrelay<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Distrelay<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Distrelay<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Distrelay<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT xb1 = y[XB1];
        const ScalarT xb2 = y[XB2];
        const ScalarT xc1 = y[XC1];
        const ScalarT xc2 = y[XC2];
        const ScalarT s1  = y[S1];
        const ScalarT s2  = y[S2];
        const ScalarT za1 = y[ZA1];
        const ScalarT za2 = y[ZA2];
        const ScalarT za3 = y[ZA3];

        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x3_dot  = yp[X3];
        const ScalarT x4_dot  = yp[X4];
        const ScalarT xb1_dot = yp[XB1];
        const ScalarT xb2_dot = yp[XB2];
        const ScalarT xc1_dot = yp[XC1];
        const ScalarT xc2_dot = yp[XC2];
        const ScalarT s1_dot  = yp[S1];
        const ScalarT s2_dot  = yp[S2];

        const ScalarT ir  = w[IR];
        const ScalarT ii  = w[II];
        const ScalarT zb1 = w[ZB1];
        const ScalarT zb2 = w[ZB2];
        const ScalarT zb3 = w[ZB3];
        const ScalarT vr  = w[VR];
        const ScalarT vi  = w[VI];

        const ScalarT p   = -(vr * ir + vi * ii);
        const ScalarT q   = vr * ii - vi * ir;
        const ScalarT s   = std::sqrt(p * p + q * q + EPS_S * EPS_S);
        const ScalarT ec2 = vr * vr + vi * vi;
        const ScalarT im2 = ir * ir + ii * ii;

        const ScalarT outside = (ONE<RealT> - loadRegion(p, q, s, ec2, im2, 0)) * (ONE<RealT> - loadRegion(p, q, s, ec2, im2, 1));
        const ScalarT allowed = ONE<RealT> - s_load_ * (ONE<RealT> - outside);
        const ScalarT p1      = pickup(p, q, s, ec2, im2, 0) * allowed;
        const ScalarT p2      = pickup(p, q, s, ec2, im2, 1) * allowed;
        const ScalarT p3      = pickup(p, q, s, ec2, im2, 2) * allowed;
        const ScalarT p4      = pickup(p, q, s, ec2, im2, 3) * allowed;

        const ScalarT pb = blinder(p, q, s, im2, 0) * blinder(p, q, s, im2, 1) * blinder(p, q, s, im2, 2) * blinder(p, q, s, im2, 3);
        const ScalarT z1 = pb * Math::sigmoid(x1 - ONE<RealT>);
        const ScalarT z2 = pb * Math::sigmoid(x2 - ONE<RealT>);
        const ScalarT z3 = pb * Math::sigmoid(x3 - ONE<RealT>);
        const ScalarT z4 = pb * Math::sigmoid(x4 - ONE<RealT>);

        const ScalarT g    = s_step_ + s_pott_ * zb2 + s_putt_ * zb1 + s_dcb_ * (ONE<RealT> - zb3);
        const ScalarT rest = (ONE<RealT> - z1) * (ONE<RealT> - g * z2) * (ONE<RealT> - s_step_ * z3) * (ONE<RealT> - s_step_ * z4);
        const ScalarT a    = ONE<RealT> - rest;
        const ScalarT a1   = Math::sigmoid(xb1 - TWO<RealT>);
        const ScalarT a2   = Math::sigmoid(xb2 - TWO<RealT>);
        const ScalarT b1   = reclosing(xc1, 0);
        const ScalarT b2   = reclosing(xc2, 1);

        f[X1]  = -x1_dot + Math::antiwindup(x1, timerRate(p1, x1, time_[0]), ZERO<RealT>, ONE<RealT>);
        f[X2]  = -x2_dot + Math::antiwindup(x2, timerRate(p2, x2, time_[1]), ZERO<RealT>, ONE<RealT>);
        f[X3]  = -x3_dot + Math::antiwindup(x3, timerRate(p3, x3, time_[2]), ZERO<RealT>, ONE<RealT>);
        f[X4]  = -x4_dot + Math::antiwindup(x4, timerRate(p4, x4, time_[3]), ZERO<RealT>, ONE<RealT>);
        f[XB1] = -xb1_dot + Math::antiwindup(xb1, breakerRate(a, b1, xb1, 0), ZERO<RealT>, TWO<RealT>);
        f[XB2] = -xb2_dot + Math::antiwindup(xb2, breakerRate(a, b2, xb2, 1), ZERO<RealT>, TWO<RealT>);
        f[XC1] = -xc1_dot + Math::antiwindup(xc1, clockRate(a1, xc1, 0), ZERO<RealT>, reclose_time_[0] + TWO<RealT> * RECLOSE_WINDOW);
        f[XC2] = -xc2_dot + Math::antiwindup(xc2, clockRate(a2, xc2, 1), ZERO<RealT>, reclose_time_[1] + TWO<RealT> * RECLOSE_WINDOW);
        f[S1]  = -s1_dot + Math::latch(s1, s_trip_ * a1, b1) / LATCH_TIME<RealT>;
        f[S2]  = -s2_dot + Math::latch(s2, s_trip_ * a2, b2) / LATCH_TIME<RealT>;
        f[ZA1] = -za1 + z1;
        f[ZA2] = -za2 + z2;
        f[ZA3] = -za3 + z3;

        return 0;
      }

      //
      //  Private methods
      //

      /// Whether a blinder type is known
      template <typename scalar_type, typename index_type>
      bool Distrelay<scalar_type, index_type>::isBlinder(IdxT type)
      {
        return type <= 2 || type == static_cast<IdxT>(-1) || type == static_cast<IdxT>(-2);
      }

      /// Indicator of the apparent impedance inside zone `k` without load encroachment
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Distrelay<scalar_type, index_type>::pickup(ScalarT p, ScalarT q, ScalarT s, ScalarT ec2, ScalarT im2, size_t k) const
      {
        const ScalarT along  = p * cos_[k] + q * sin_[k];
        const ScalarT normal = q * cos_[k] - p * sin_[k];

        const ScalarT reach = r_[k] * r_[k] * im2;
        const ScalarT dist  = ec2 + c_[k] * c_[k] * im2 - TWO<RealT> * c_[k] * along;
        const ScalarT bulge = kappa_[k] * (std::sqrt(normal * normal + EPS_S * EPS_S) - EPS_S);
        const ScalarT lens  = Math::sigmoid((reach - dist + bulge - EPS_S) / (dist + reach + EPS_S));

        const ScalarT offset    = along - c_[k] * im2;
        const ScalarT da        = offset * offset + EPS_S * EPS_S;
        const ScalarT dn        = normal * normal + EPS_S * EPS_S;
        const ScalarT ra        = reach * reach;
        const ScalarT rn        = b_[k] * b_[k] * im2 * im2;
        const ScalarT rectangle = Math::sigmoid((ra - da) / (da + ra)) * Math::sigmoid((rn - dn) / (dn + rn));

        const ScalarT reactance = Math::sigmoid((sign_[k] * (q - width_[k] * im2) - EPS_S) / s);

        const ScalarT shape    = lens_[k] * lens + rectangle_[k] * rectangle + reactance_[k] * reactance;
        const ScalarT forward  = ONE<RealT> - directional_[k] * (ONE<RealT> - Math::sigmoid(along / s));
        const ScalarT detected = ONE<RealT> - detector_[k] * (ONE<RealT> - Math::sigmoid(threshold_[k] * im2 - ONE<RealT>));
        return used_[k] * shape * forward * detected;
      }

      /// Indicator of the apparent impedance inside the forward or reverse load region
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Distrelay<scalar_type, index_type>::loadRegion(ScalarT p, ScalarT q, ScalarT s, ScalarT ec2, ScalarT im2, size_t l) const
      {
        const ScalarT reach = load_[l] * load_[l] * im2;
        const ScalarT below = Math::sigmoid((p * sin_upper_[l] - q * cos_upper_[l]) / s);
        const ScalarT above = Math::sigmoid((q * cos_lower_[l] - p * sin_lower_[l]) / s);
        return Math::sigmoid((ec2 - reach) / (ec2 + reach + EPS_S)) * below * above;
      }

      /// Indicator of the apparent impedance on the trip side of blinder `i`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Distrelay<scalar_type, index_type>::blinder(ScalarT p, ScalarT q, ScalarT s, ScalarT im2, size_t i) const
      {
        return ONE<RealT> - blinds_[i] * (ONE<RealT> - Math::sigmoid((nu_r_[i] * p + nu_x_[i] * q - nu_0_[i] * im2) / s));
      }

      /// Rate of a normalized timer that resets when it is not started
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Distrelay<scalar_type, index_type>::timerRate(ScalarT started, ScalarT x, RealT time) const
      {
        return started / time - (ONE<RealT> - started) * x / TIMER_RESET_TIME<RealT>;
      }

      /// Rate of breaker timer `j`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Distrelay<scalar_type, index_type>::breakerRate(ScalarT a, ScalarT b, ScalarT xb, size_t j) const
      {
        const ScalarT zb   = Math::sigmoid(xb - ONE<RealT>);
        const ScalarT rate = (ONE<RealT> - zb) * timerRate(a, xb, LATCH_TIME<RealT>) + zb / breaker_time_[j];
        return (ONE<RealT> - b) * rate - b * xb / TIMER_RESET_TIME<RealT>;
      }

      /// Reclosing command `j`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Distrelay<scalar_type, index_type>::reclosing(ScalarT xc, size_t j) const
      {
        return recloses_[j] * Math::inside(xc, reclose_time_[j], reclose_time_[j] + RECLOSE_WINDOW);
      }

      /// Rate of reclosing clock `j`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Distrelay<scalar_type, index_type>::clockRate(ScalarT opened, ScalarT xc, size_t j) const
      {
        return recloses_[j] * (ONE<RealT> - (ONE<RealT> - opened) * Math::below(xc / reclose_time_[j], HALF<RealT>));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Distrelay<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Distrelay");
        const Model::ParameterReader    reader(data, "Distrelay");

        trip_     = initial_values.readReal(InitialValue::trip).value_or(trip_);
        transfer_ = initial_values.readReal(InitialValue::transfer).value_or(transfer_);
        za1_      = initial_values.readReal(InitialValue::za1).value_or(za1_);
        za2_      = initial_values.readReal(InitialValue::za2).value_or(za2_);
        za3_      = initial_values.readReal(InitialValue::za3).value_or(za3_);
        ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
        zb1_      = initial_values.readReal(InitialValue::zb1).value_or(zb1_);
        zb2_      = initial_values.readReal(InitialValue::zb2).value_or(zb2_);
        zb3_      = initial_values.readReal(InitialValue::zb3).value_or(zb3_);

        kv_               = reader.readReal(Params::kv).value_or(kv_);
        Notrip_           = reader.readInteger(Params::Notrip).value_or(Notrip_);
        TransferType_     = reader.readInteger(Params::TransferType).value_or(TransferType_);
        UseLoadEncroach_  = reader.readInteger(Params::UseLoadEncroach).value_or(UseLoadEncroach_);
        RecloseWithFault_ = reader.readInteger(Params::RecloseWithFault).value_or(RecloseWithFault_);
        DirectTrip_       = reader.readReal(Params::DirectTrip).value_or(DirectTrip_);
        DirectReclose_    = reader.readReal(Params::DirectReclose).value_or(DirectReclose_);
        TransferTrip_     = reader.readReal(Params::TransferTrip).value_or(TransferTrip_);
        TransferReclose_  = reader.readReal(Params::TransferReclose).value_or(TransferReclose_);
        Shape1_           = reader.readInteger(Params::Shape1).value_or(Shape1_);
        ZoneDir1_         = reader.readInteger(Params::ZoneDir1).value_or(ZoneDir1_);
        Angle1_           = reader.readReal(Params::Angle1).value_or(Angle1_);
        Wt1_              = reader.readReal(Params::Wt1).value_or(Wt1_);
        Rr1_              = reader.readReal(Params::Rr1).value_or(Rr1_);
        InternalAng1_     = reader.readReal(Params::InternalAng1).value_or(InternalAng1_);
        Rb1_              = reader.readReal(Params::Rb1).value_or(Rb1_);
        T1_               = reader.readReal(Params::T1).value_or(T1_);
        IThres1_          = reader.readReal(Params::IThres1).value_or(IThres1_);
        Shape2_           = reader.readInteger(Params::Shape2).value_or(Shape2_);
        ZoneDir2_         = reader.readInteger(Params::ZoneDir2).value_or(ZoneDir2_);
        Angle2_           = reader.readReal(Params::Angle2).value_or(Angle2_);
        Wt2_              = reader.readReal(Params::Wt2).value_or(Wt2_);
        Rr2_              = reader.readReal(Params::Rr2).value_or(Rr2_);
        InternalAng2_     = reader.readReal(Params::InternalAng2).value_or(InternalAng2_);
        Rb2_              = reader.readReal(Params::Rb2).value_or(Rb2_);
        T2_               = reader.readReal(Params::T2).value_or(T2_);
        IThres2_          = reader.readReal(Params::IThres2).value_or(IThres2_);
        Shape3_           = reader.readInteger(Params::Shape3).value_or(Shape3_);
        ZoneDir3_         = reader.readInteger(Params::ZoneDir3).value_or(ZoneDir3_);
        Angle3_           = reader.readReal(Params::Angle3).value_or(Angle3_);
        Wt3_              = reader.readReal(Params::Wt3).value_or(Wt3_);
        Rr3_              = reader.readReal(Params::Rr3).value_or(Rr3_);
        InternalAng3_     = reader.readReal(Params::InternalAng3).value_or(InternalAng3_);
        Rb3_              = reader.readReal(Params::Rb3).value_or(Rb3_);
        T3_               = reader.readReal(Params::T3).value_or(T3_);
        IThres3_          = reader.readReal(Params::IThres3).value_or(IThres3_);
        Shape4_           = reader.readInteger(Params::Shape4).value_or(Shape4_);
        ZoneDir4_         = reader.readInteger(Params::ZoneDir4).value_or(ZoneDir4_);
        Angle4_           = reader.readReal(Params::Angle4).value_or(Angle4_);
        Wt4_              = reader.readReal(Params::Wt4).value_or(Wt4_);
        Rr4_              = reader.readReal(Params::Rr4).value_or(Rr4_);
        InternalAng4_     = reader.readReal(Params::InternalAng4).value_or(InternalAng4_);
        Rb4_              = reader.readReal(Params::Rb4).value_or(Rb4_);
        T4_               = reader.readReal(Params::T4).value_or(T4_);
        IThres4_          = reader.readReal(Params::IThres4).value_or(IThres4_);
        BlindType0_       = reader.readInteger(Params::BlindType0).value_or(BlindType0_);
        BlindInt0_        = reader.readReal(Params::BlindInt0).value_or(BlindInt0_);
        BlindRot0_        = reader.readReal(Params::BlindRot0).value_or(BlindRot0_);
        BlindType1_       = reader.readInteger(Params::BlindType1).value_or(BlindType1_);
        BlindInt1_        = reader.readReal(Params::BlindInt1).value_or(BlindInt1_);
        BlindRot1_        = reader.readReal(Params::BlindRot1).value_or(BlindRot1_);
        BlindType2_       = reader.readInteger(Params::BlindType2).value_or(BlindType2_);
        BlindInt2_        = reader.readReal(Params::BlindInt2).value_or(BlindInt2_);
        BlindRot2_        = reader.readReal(Params::BlindRot2).value_or(BlindRot2_);
        BlindType3_       = reader.readInteger(Params::BlindType3).value_or(BlindType3_);
        BlindInt3_        = reader.readReal(Params::BlindInt3).value_or(BlindInt3_);
        BlindRot3_        = reader.readReal(Params::BlindRot3).value_or(BlindRot3_);
        Rf_               = reader.readReal(Params::Rf).value_or(Rf_);
        Rr_               = reader.readReal(Params::Rr).value_or(Rr_);
        PLAF_             = reader.readReal(Params::PLAF).value_or(PLAF_);
        NLAF_             = reader.readReal(Params::NLAF).value_or(NLAF_);
        PLAR_             = reader.readReal(Params::PLAR).value_or(PLAR_);
        NLAR_             = reader.readReal(Params::NLAR).value_or(NLAR_);
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Distrelay<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S1]; });
        monitor_->set(Variable::transfer, [this]
                      { return y_.getData()[S2]; });
        monitor_->set(Variable::alarm, [this]
                      { return Math::sigmoid(y_.getData()[XB1] - TWO<RealT>); });
        monitor_->set(Variable::x1, [this]
                      { return y_.getData()[X1]; });
        monitor_->set(Variable::x2, [this]
                      { return y_.getData()[X2]; });
        monitor_->set(Variable::x3, [this]
                      { return y_.getData()[X3]; });
        monitor_->set(Variable::x4, [this]
                      { return y_.getData()[X4]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Distrelay<scalar_type, index_type>::setDerivedParameters()
      {
        s_trip_ = static_cast<RealT>(Notrip_ == 0);
        s_load_ = static_cast<RealT>(UseLoadEncroach_ == 1);
        s_step_ = static_cast<RealT>(TransferType_ == 0);
        s_pott_ = static_cast<RealT>(TransferType_ == 2);
        s_putt_ = static_cast<RealT>(TransferType_ == 3);
        s_dcb_  = static_cast<RealT>(TransferType_ == 4);

        const RealT degree = std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        const RealT v_base = static_cast<RealT>(1.0e3) * kv_;
        const RealT i_base = va_system_base_ / (std::numbers::sqrt3_v<RealT> * v_base);
        const RealT z_base = v_base * v_base / va_system_base_;

        const std::array<IdxT, 4>  shape{Shape1_, Shape2_, Shape3_, Shape4_};
        const std::array<IdxT, 4>  reversed{ZoneDir1_, ZoneDir2_, ZoneDir3_, ZoneDir4_};
        const std::array<RealT, 4> angle{Angle1_, Angle2_, Angle3_, Angle4_};
        const std::array<RealT, 4> total{Wt1_, Wt2_, Wt3_, Wt4_};
        const std::array<RealT, 4> reverse{Rr1_, Rr2_, Rr3_, Rr4_};
        const std::array<RealT, 4> internal{InternalAng1_, InternalAng2_, InternalAng3_, InternalAng4_};
        const std::array<RealT, 4> resistive{Rb1_, Rb2_, Rb3_, Rb4_};
        const std::array<RealT, 4> times{T1_, T2_, T3_, T4_};
        const std::array<RealT, 4> current{IThres1_, IThres2_, IThres3_, IThres4_};
        for (size_t k = 0; k < shape.size(); ++k)
        {
          time_[k] = ONE<RealT>;
          used_[k] = static_cast<RealT>(times[k] >= ZERO<RealT>);
          if (times[k] >= ZERO<RealT>)
          {
            time_[k] = times[k];
            floorTimeConstants<DISTRELAY_MANIFEST>({&time_[k]});
          }

          lens_[k]        = static_cast<RealT>(shape[k] == 0 || shape[k] == 3);
          rectangle_[k]   = static_cast<RealT>(shape[k] == 1);
          reactance_[k]   = static_cast<RealT>(shape[k] == 2);
          directional_[k] = static_cast<RealT>(reverse[k] <= ZERO<RealT> && (shape[k] == 1 || (shape[k] == 0 && internal[k] >= static_cast<RealT>(90.0))));

          sign_[k]  = ONE<RealT> - TWO<RealT> * static_cast<RealT>(reversed[k]);
          cos_[k]   = sign_[k] * std::cos(degree * angle[k]);
          sin_[k]   = sign_[k] * std::sin(degree * angle[k]);
          width_[k] = total[k] / z_base;
          r_[k]     = HALF<RealT> * width_[k];
          c_[k]     = r_[k] - reverse[k] / z_base;
          if (shape[k] == 3)
          {
            c_[k] = ZERO<RealT>;
          }
          kappa_[k] = ZERO<RealT>;
          if (shape[k] == 0 && times[k] >= ZERO<RealT>)
          {
            kappa_[k] = width_[k] * std::cos(degree * internal[k]) / std::sin(degree * internal[k]);
          }
          b_[k] = resistive[k] * std::abs(std::sin(degree * angle[k])) / z_base;

          detector_[k]  = static_cast<RealT>(current[k] > ZERO<RealT>);
          threshold_[k] = ONE<RealT>;
          if (current[k] > ZERO<RealT>)
          {
            threshold_[k] = (i_base / current[k]) * (i_base / current[k]);
          }
        }

        const std::array<IdxT, 4>  type{BlindType0_, BlindType1_, BlindType2_, BlindType3_};
        const std::array<RealT, 4> intercept{BlindInt0_, BlindInt1_, BlindInt2_, BlindInt3_};
        const std::array<RealT, 4> rotation{BlindRot0_, BlindRot1_, BlindRot2_, BlindRot3_};
        for (size_t i = 0; i < type.size(); ++i)
        {
          const bool  above = type[i] == 1 || type[i] == 2;
          const bool  on_x  = type[i] == 1 || type[i] == static_cast<IdxT>(-1);
          const RealT side  = TWO<RealT> * static_cast<RealT>(above) - ONE<RealT>;

          blinds_[i] = static_cast<RealT>(type[i] != 0);
          nu_r_[i]   = side * std::sin(degree * rotation[i]);
          nu_x_[i]   = -side * std::cos(degree * rotation[i]);
          nu_0_[i]   = nu_r_[i] * intercept[i] / z_base;
          if (on_x)
          {
            nu_r_[i] = -nu_r_[i];
            nu_x_[i] = -nu_x_[i];
            nu_0_[i] = nu_x_[i] * intercept[i] / z_base;
          }
        }

        const std::array<RealT, 2> impedance{Rf_, Rr_};
        const std::array<RealT, 2> upper{PLAF_, NLAR_};
        const std::array<RealT, 2> lower{NLAF_, PLAR_};
        for (size_t l = 0; l < impedance.size(); ++l)
        {
          load_[l]      = impedance[l] / z_base;
          cos_upper_[l] = std::cos(degree * upper[l]);
          sin_upper_[l] = std::sin(degree * upper[l]);
          cos_lower_[l] = std::cos(degree * lower[l]);
          sin_lower_[l] = std::sin(degree * lower[l]);
        }

        const std::array<RealT, 2> trip_cycles{DirectTrip_, TransferTrip_};
        const std::array<RealT, 2> reclose_cycles{DirectReclose_, TransferReclose_};
        for (size_t j = 0; j < trip_cycles.size(); ++j)
        {
          recloses_[j]     = static_cast<RealT>(reclose_cycles[j] > ZERO<RealT>);
          breaker_time_[j] = trip_cycles[j] / freq_system_base_;
          floorTimeConstants<DISTRELAY_MANIFEST>({&breaker_time_[j]});
          reclose_time_[j] = std::max(reclose_cycles[j] / freq_system_base_, TIME_CONSTANT_MINIMUM<RealT>);
        }
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
