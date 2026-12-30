/**
 * @file TiocrsImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TIOCRS relay model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/TIOCRS/Tiocrs.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/TIOCRS/TiocrsData.hpp>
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
       * @brief Construct a TIOCRS relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tiocrs<scalar_type, index_type>::Tiocrs(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<TiocrsInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<TiocrsExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<TiocrsCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Tiocrs<scalar_type, index_type>::~Tiocrs() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tiocrs<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<TiocrsSignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }
        return 0;
      }

      /**
       * @brief Validate the TIOCRS configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tiocrs<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tiocrs");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Monitor_ == 0 || Monitor_ == 1, "Monitor must be 0 or 1");
        checks.check(t3trip_ == 0, "t3trip must be 0");
        checks.check(0 <= direct_ && direct_ <= 2, "direct must be 0, 1, or 2");
        checks.check(ThresholdCurrent_ > ZERO<RealT>, "ThresholdCurrent must be positive");
        checks.check(Tdm_ > ZERO<RealT> && ResetTime_ > ZERO<RealT>, "Tdm and ResetTime must be positive");
        checks.check(kv_ > ZERO<RealT>, "kv must be positive");
        checks.check(1 <= CurveType_ && CurveType_ <= 3, "CurveType must be 1, 2, or 3");
        checks.check(CurveType_ == 3 || (A_ > ZERO<RealT> && p_ > ZERO<RealT>), "A and p must be positive if CurveType is 1 or 2");
        checks.check(CurveType_ != 1 || B_ >= ZERO<RealT>, "B must be non-negative if CurveType is 1");
        checks.check(CurveType_ != 3 || (C_ < ONE<RealT> && shortestTripTime() > ZERO<RealT>), "C must be less than 1 and the trip time positive if CurveType is 3");
        checks.check(0 <= func_ && func_ <= 3, "func must be 0, 1, 2, or 3");
        checks.check(Rf_ > ZERO<RealT> && Rr_ > ZERO<RealT>, "Rf and Rr must be positive");
        checks.check(NLAF_ <= PLAF_ && PLAF_ - NLAF_ <= static_cast<RealT>(180.0), "PLAF must exceed NLAF by 0 to 180 degrees");
        checks.check(PLAR_ <= NLAR_ && NLAR_ - PLAR_ <= static_cast<RealT>(180.0), "NLAR must exceed PLAR by 0 to 180 degrees");
        checks.check(ports_.in.template get<TiocrsSignalInputs::ir>().connected(), "ir signal is required");
        checks.check(ports_.in.template get<TiocrsSignalInputs::ii>().connected(), "ii signal is required");
        checks.check(ports_.out.template get<TiocrsSignalOutputs::trip>().connected(), "trip output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Tiocrs<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tiocrs: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[IR] = ScalarT{ir_};
        w[II] = ScalarT{ii_};
        w_.setDataUpdated();

        const RealT impedance = va_system_base_ / (static_cast<RealT>(1.0e6) * kv_ * kv_);
        pickup_               = std::numbers::sqrt3_v<RealT> * static_cast<RealT>(1.0e3) * kv_ * ThresholdCurrent_ / va_system_base_;
        z_forward_            = impedance * Rf_;
        z_reverse_            = impedance * Rr_;

        y[X] = ZERO<RealT>;
        y[S] = trip_;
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
      int Tiocrs<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X] = true;
        tag_[S] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tiocrs<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Tiocrs<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Tiocrs<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tiocrs<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tiocrs<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x = y[X];
        const ScalarT s = y[S];

        const ScalarT x_dot = yp[X];
        const ScalarT s_dot = yp[S];

        const ScalarT ir = w[IR];
        const ScalarT ii = w[II];
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT pline   = -(vr * ir + vi * ii);
        const ScalarT qline   = -(vi * ir - vr * ii);
        const ScalarT sline   = std::sqrt(pline * pline + qline * qline + EPSILON_S * EPSILON_S);
        const ScalarT forward = ONE<RealT> - directional_ * (ONE<RealT> - Math::sigmoid((pline * cos_char_ + qline * sin_char_) / sline));

        const ScalarT i2      = ir * ir + ii * ii;
        const ScalarT v2      = vr * vr + vi * vi;
        const ScalarT load_f  = insideZone(v2, z_forward_ * z_forward_ * i2, (pline * sin_plaf_ - qline * cos_plaf_) / sline, (qline * cos_nlaf_ - pline * sin_nlaf_) / sline);
        const ScalarT load_r  = insideZone(v2, z_reverse_ * z_reverse_ * i2, (qline * cos_plar_ - pline * sin_plar_) / sline, (pline * sin_nlar_ - qline * cos_nlar_) / sline);
        const ScalarT blocked = encroachment_ * (ONE<RealT> - (ONE<RealT> - load_f) * (ONE<RealT> - load_r));

        const ScalarT d  = forward * (ONE<RealT> - blocked) * i2 / (pickup_ * pickup_) - ONE<RealT>;
        const ScalarT p  = Math::sigmoid(d);
        const ScalarT m  = Math::min(std::sqrt(ONE<RealT> + p * d), M_MAX);
        const ScalarT k  = std::exp(p_ * std::log(m)) - ONE<RealT>;
        const ScalarT v  = ONE<RealT> / (m - iac_ * C_);
        const ScalarT tm = A_ + ieee_ * B_ * k + iac_ * v * (B_ + v * (D_ + v * E_));
        const ScalarT r  = ((ONE<RealT> - iac_) * k + iac_) / tm;
        const ScalarT z  = Math::sigmoid(x - ONE<RealT>);
        const ScalarT fx = z / BreakerTime_ + (ONE<RealT> - z) * (p * r + (ONE<RealT> - p) * d * x / (ResetTime_ * std::sqrt(x * x + DELTA_X * DELTA_X))) / Tdm_;

        f[X] = -x_dot + Math::antiwindup(x, fx, ZERO<RealT>, TWO<RealT>);
        f[S] = -s_dot + Math::latch(s, trips_ * alarm(x), ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      //
      //  Private methods
      //

      /// Smallest trip time of the IAC curve up to the largest multiple of the pickup current
      template <typename scalar_type, typename index_type>
      typename Tiocrs<scalar_type, index_type>::RealT Tiocrs<scalar_type, index_type>::shortestTripTime() const
      {
        const RealT lower = ONE<RealT> / (M_MAX - C_);
        const RealT upper = ONE<RealT> / (ONE<RealT> - C_);
        const RealT three = static_cast<RealT>(3.0);
        const RealT root  = std::sqrt(std::max(D_ * D_ - three * B_ * E_, ZERO<RealT>));

        std::array<RealT, 4> points{lower, upper, upper, upper};
        if (E_ != ZERO<RealT>)
        {
          points[2] = std::clamp((-D_ - root) / (three * E_), lower, upper);
          points[3] = std::clamp((-D_ + root) / (three * E_), lower, upper);
        }
        else if (D_ != ZERO<RealT>)
        {
          points[2] = std::clamp(-B_ / (TWO<RealT> * D_), lower, upper);
        }

        RealT shortest = std::numeric_limits<RealT>::max();
        for (const RealT v : points)
        {
          shortest = std::min(shortest, A_ + v * (B_ + v * (D_ + v * E_)));
        }
        return shortest;
      }

      /// Trip command before the monitor flag
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tiocrs<scalar_type, index_type>::alarm(ScalarT x) const
      {
        return Math::sigmoid(x - TWO<RealT>);
      }

      /// Load inside an impedance circle and between its positive and negative angles
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tiocrs<scalar_type, index_type>::insideZone(ScalarT v2, ScalarT zi2, ScalarT positive, ScalarT negative) const
      {
        return Math::sigmoid((v2 - zi2) / (v2 + zi2 + EPSILON_S)) * Math::sigmoid(positive) * Math::sigmoid(negative);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Tiocrs<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Tiocrs");
        const Model::ParameterReader    reader(data, "Tiocrs");

        trip_ = initial_values.readReal(InitialValue::trip).value_or(trip_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);

        kv_               = reader.readReal(Params::kv).value_or(kv_);
        Monitor_          = reader.readInteger(Params::Monitor).value_or(Monitor_);
        CurveType_        = reader.readInteger(Params::CurveType).value_or(CurveType_);
        ThresholdCurrent_ = reader.readReal(Params::ThresholdCurrent).value_or(ThresholdCurrent_);
        BreakerTime_      = reader.readNonNegative(Params::BreakerTime).value_or(BreakerTime_);
        Tdm_              = reader.readReal(Params::Tdm).value_or(Tdm_);
        ResetTime_        = reader.readNonNegative(Params::ResetTime).value_or(ResetTime_);
        p_                = reader.readReal(Params::p).value_or(p_);
        A_                = reader.readReal(Params::A).value_or(A_);
        B_                = reader.readReal(Params::B).value_or(B_);
        C_                = reader.readReal(Params::C).value_or(C_);
        D_                = reader.readReal(Params::D).value_or(D_);
        E_                = reader.readReal(Params::E).value_or(E_);
        t3trip_           = reader.readInteger(Params::t3trip).value_or(t3trip_);
        direct_           = reader.readInteger(Params::direct).value_or(direct_);
        CharAng_          = reader.readReal(Params::CharAng).value_or(CharAng_);
        func_             = reader.readInteger(Params::func).value_or(func_);
        Rf_               = reader.readReal(Params::Rf).value_or(Rf_);
        Rr_               = reader.readReal(Params::Rr).value_or(Rr_);
        PLAF_             = reader.readReal(Params::PLAF).value_or(PLAF_);
        NLAF_             = reader.readReal(Params::NLAF).value_or(NLAF_);
        PLAR_             = reader.readReal(Params::PLAR).value_or(PLAR_);
        NLAR_             = reader.readReal(Params::NLAR).value_or(NLAR_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tiocrs<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::alarm, [this]
                      { return alarm(y_.getData()[X]); });
        monitor_->set(Variable::im, [this]
                      { return std::sqrt(w_.getData()[IR] * w_.getData()[IR] + w_.getData()[II] * w_.getData()[II]); });
        monitor_->set(Variable::x, [this]
                      { return y_.getData()[X]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tiocrs<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TIOCRS_MANIFEST>({&BreakerTime_});

        trips_        = static_cast<RealT>(Monitor_ == 1);
        directional_  = static_cast<RealT>(direct_ != 0);
        encroachment_ = static_cast<RealT>(func_ >= 2);
        ieee_         = static_cast<RealT>(CurveType_ == 1);
        iac_          = static_cast<RealT>(CurveType_ == 3);

        const RealT radians = std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        cos_char_           = std::cos(radians * CharAng_);
        sin_char_           = std::sin(radians * CharAng_);
        cos_plaf_           = std::cos(radians * PLAF_);
        sin_plaf_           = std::sin(radians * PLAF_);
        cos_nlaf_           = std::cos(radians * NLAF_);
        sin_nlaf_           = std::sin(radians * NLAF_);
        cos_plar_           = std::cos(radians * PLAR_);
        sin_plar_           = std::sin(radians * PLAR_);
        cos_nlar_           = std::cos(radians * NLAR_);
        sin_nlar_           = std::sin(radians * NLAR_);
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
