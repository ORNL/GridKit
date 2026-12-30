/**
 * @file OoslenImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OOSLEN relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/OOSLEN/Ooslen.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/OOSLEN/OoslenData.hpp>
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
       * @brief Construct an OOSLEN relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ooslen<scalar_type, index_type>::Ooslen(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<OoslenInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<OoslenExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<OoslenCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ooslen<scalar_type, index_type>::~Ooslen() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ooslen<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<OoslenSignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }
        return 0;
      }

      /**
       * @brief Validate the OOSLEN configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ooslen<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ooslen");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Type_ == 0 || Type_ == 1 || Type_ == 10 || Type_ == 11, "Type must be 0, 1, 10, or 11");
        checks.check(Rf1_ + Rr1_ > ZERO<RealT> && Wt1_ >= ZERO<RealT>, "Rf1 + Rr1 must be positive and Wt1 non-negative");
        checks.check(Rf2_ + Rr2_ > ZERO<RealT> && Wt2_ >= ZERO<RealT>, "Rf2 + Rr2 must be positive and Wt2 non-negative");
        checks.check(Rf3_ + Rr3_ > ZERO<RealT> && Wt3_ >= ZERO<RealT>, "Rf3 + Rr3 must be positive and Wt3 non-negative");
        checks.check(ports_.in.template get<OoslenSignalInputs::ir>().connected(), "ir signal is required");
        checks.check(ports_.in.template get<OoslenSignalInputs::ii>().connected(), "ii signal is required");
        checks.check(ports_.out.template get<OoslenSignalOutputs::trip>().connected(), "trip output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ooslen<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ooslen: cannot initialize with invalid configuration\n";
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

        y[X1] = ZERO<RealT>;
        y[X2] = ZERO<RealT>;
        y[X3] = ZERO<RealT>;
        y[Y1] = ZERO<RealT>;
        y[Y2] = ZERO<RealT>;
        y[SB] = ZERO<RealT>;
        y[XB] = ZERO<RealT>;
        y[S]  = trip_;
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
      int Ooslen<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[Y1] = true;
        tag_[Y2] = true;
        tag_[SB] = true;
        tag_[XB] = true;
        tag_[S]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ooslen<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ooslen<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ooslen<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ooslen<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ooslen<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1 = y[X1];
        const ScalarT x2 = y[X2];
        const ScalarT x3 = y[X3];
        const ScalarT y1 = y[Y1];
        const ScalarT y2 = y[Y2];
        const ScalarT sb = y[SB];
        const ScalarT xb = y[XB];
        const ScalarT s  = y[S];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT y1_dot = yp[Y1];
        const ScalarT y2_dot = yp[Y2];
        const ScalarT sb_dot = yp[SB];
        const ScalarT xb_dot = yp[XB];
        const ScalarT s_dot  = yp[S];

        const ScalarT ir = w[IR];
        const ScalarT ii = w[II];
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT p   = -(vr * ir + vi * ii);
        const ScalarT q   = vr * ii - vi * ir;
        const ScalarT ec2 = vr * vr + vi * vi;
        const ScalarT im2 = ir * ir + ii * ii;
        const ScalarT p1  = pickup(p, q, ec2, im2, 0);
        const ScalarT p2  = pickup(p, q, ec2, im2, 1);
        const ScalarT p3  = pickup(p, q, ec2, im2, 2);
        const ScalarT q2  = p2 * (ONE<RealT> - (ONE<RealT> - s_whole_) * p1);
        const ScalarT q3  = p3 * (ONE<RealT> - (ONE<RealT> - s_whole_) * p2);
        const ScalarT z1  = Math::sigmoid(x1 - ONE<RealT>);
        const ScalarT z2  = Math::sigmoid(x2 - ONE<RealT>);
        const ScalarT z3  = Math::sigmoid(x3 - ONE<RealT>);
        const ScalarT zb  = Math::sigmoid(xb - ONE<RealT>);
        const ScalarT a1  = s_outward_ * z1 + (ONE<RealT> - s_outward_) * z3;
        const ScalarT a2  = y1 * z2 * (ONE<RealT> - s_outward_ * p1);
        const ScalarT a   = y2 * (s_outward_ * z3 * (ONE<RealT> - p2) + (ONE<RealT> - s_outward_) * z1);

        f[X1] = -x1_dot + Math::antiwindup(x1, timerRate(p1, x1, T1_), ZERO<RealT>, ONE<RealT>);
        f[X2] = -x2_dot + Math::antiwindup(x2, timerRate(q2, x2, T2_), ZERO<RealT>, ONE<RealT>);
        f[X3] = -x3_dot + Math::antiwindup(x3, timerRate(q3, x3, T3_), ZERO<RealT>, ONE<RealT>);
        f[Y1] = -y1_dot + Math::latch(y1, a1, ONE<RealT> - p3) / LATCH_TIME<RealT>;
        f[Y2] = -y2_dot + Math::latch(y2, a2, ONE<RealT> - p3) / LATCH_TIME<RealT>;
        f[SB] = -sb_dot + Math::latch(sb, a, ScalarT{0}) / LATCH_TIME<RealT>;
        f[XB] = -xb_dot + Math::antiwindup(xb, timerRate(sb, xb, Tcb_), ZERO<RealT>, ONE<RealT>);
        f[S]  = -s_dot + Math::latch(s, s_trip_ * zb, ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      //
      //  Private methods
      //

      /// Indicator of the apparent impedance inside zone `k`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ooslen<scalar_type, index_type>::pickup(ScalarT p, ScalarT q, ScalarT ec2, ScalarT im2, size_t k) const
      {
        const ScalarT along  = p * cos_[k] + q * sin_[k];
        const ScalarT normal = q * cos_[k] - p * sin_[k];
        const ScalarT reach  = r_[k] * r_[k] * im2;
        const ScalarT dist   = ec2 + c_[k] * c_[k] * im2 - TWO<RealT> * c_[k] * along;
        const ScalarT width  = kappa_[k] * (std::sqrt(normal * normal + EPS_S * EPS_S) - EPS_S);

        return Math::sigmoid((reach - dist + width - EPS_S) / (dist + reach + EPS_S));
      }

      /// Rate of a normalized timer that resets when it is not started
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ooslen<scalar_type, index_type>::timerRate(ScalarT started, ScalarT x, RealT time) const
      {
        return started / time - (ONE<RealT> - started) * x / TIMER_RESET_TIME<RealT>;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ooslen<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ooslen");
        const Model::ParameterReader    reader(data, "Ooslen");

        trip_ = initial_values.readReal(InitialValue::trip).value_or(trip_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);

        NoTrip_ = reader.readInteger(Params::NoTrip).value_or(NoTrip_);
        Type_   = reader.readInteger(Params::Type).value_or(Type_);
        Tcb_    = reader.readNonNegative(Params::Tcb).value_or(Tcb_);
        Ang1_   = reader.readReal(Params::Ang1).value_or(Ang1_);
        Rf1_    = reader.readReal(Params::Rf1).value_or(Rf1_);
        Rr1_    = reader.readReal(Params::Rr1).value_or(Rr1_);
        Wt1_    = reader.readReal(Params::Wt1).value_or(Wt1_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        Ang2_   = reader.readReal(Params::Ang2).value_or(Ang2_);
        Rf2_    = reader.readReal(Params::Rf2).value_or(Rf2_);
        Rr2_    = reader.readReal(Params::Rr2).value_or(Rr2_);
        Wt2_    = reader.readReal(Params::Wt2).value_or(Wt2_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        Ang3_   = reader.readReal(Params::Ang3).value_or(Ang3_);
        Rf3_    = reader.readReal(Params::Rf3).value_or(Rf3_);
        Rr3_    = reader.readReal(Params::Rr3).value_or(Rr3_);
        Wt3_    = reader.readReal(Params::Wt3).value_or(Wt3_);
        T3_     = reader.readNonNegative(Params::T3).value_or(T3_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ooslen<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::alarm, [this]
                      { return Math::sigmoid(y_.getData()[XB] - ONE<RealT>); });
        monitor_->set(Variable::x1, [this]
                      { return y_.getData()[X1]; });
        monitor_->set(Variable::x2, [this]
                      { return y_.getData()[X2]; });
        monitor_->set(Variable::x3, [this]
                      { return y_.getData()[X3]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ooslen<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<OOSLEN_MANIFEST>({&Tcb_, &T1_, &T2_, &T3_});

        s_trip_    = static_cast<RealT>(static_cast<std::make_signed_t<IdxT>>(NoTrip_) <= 0);
        s_outward_ = static_cast<RealT>(Type_ == 0 || Type_ == 10);
        s_whole_   = static_cast<RealT>(Type_ == 10 || Type_ == 11);

        const RealT                degree = std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        const std::array<RealT, 3> angle{Ang1_, Ang2_, Ang3_};
        const std::array<RealT, 3> forward{Rf1_, Rf2_, Rf3_};
        const std::array<RealT, 3> reverse{Rr1_, Rr2_, Rr3_};
        const std::array<RealT, 3> total{Wt1_, Wt2_, Wt3_};
        for (size_t k = 0; k < angle.size(); ++k)
        {
          cos_[k]   = std::cos(degree * angle[k]);
          sin_[k]   = std::sin(degree * angle[k]);
          r_[k]     = HALF<RealT> * (forward[k] + reverse[k]);
          c_[k]     = HALF<RealT> * (forward[k] - reverse[k]);
          kappa_[k] = ZERO<RealT>;
          if (total[k] > ZERO<RealT>)
          {
            kappa_[k] = HALF<RealT> * total[k] - TWO<RealT> * r_[k] * r_[k] / total[k];
          }
        }
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
