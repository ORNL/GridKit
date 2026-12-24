/**
 * @file UhrsgImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the UHRSG governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UHRSG/Uhrsg.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UHRSG/UhrsgData.hpp>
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
       * @brief Construct a UHRSG governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Uhrsg<scalar_type, index_type>::Uhrsg(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<UhrsgInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Uhrsg<scalar_type, index_type>::~Uhrsg()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(UhrsgInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<UhrsgExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<UhrsgSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the UHRSG configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Uhrsg<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Uhrsg");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Pgt1_ < Pgt2_ && Pgt2_ < Pgt3_ && Pgt3_ < Pgt4_ && Pgt4_ < Pgt5_ && Pgt5_ < Pgt6_ && Pgt6_ < Pgt7_, "Pgt points must be strictly increasing");
        checks.check(Qgt1_ <= Qgt2_ && Qgt2_ <= Qgt3_ && Qgt3_ <= Qgt4_ && Qgt4_ <= Qgt5_ && Qgt5_ <= Qgt6_ && Qgt6_ <= Qgt7_, "Qgt points must be nondecreasing");
        checks.check(Kp_ > ZERO<RealT> && Ki_ > ZERO<RealT>, "Kp and Ki must be positive");
        checks.check(Pref_ > ZERO<RealT>, "Pref must be positive");
        checks.check(MVABase_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(ports_.out.template get<UhrsgSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<UhrsgSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<UhrsgSignalInputs::psource1>("psource1");
        check_attached_signal.template operator()<UhrsgSignalInputs::psource2>("psource2");
        check_attached_signal.template operator()<UhrsgSignalInputs::psource3>("psource3");
        check_attached_signal.template operator()<UhrsgSignalInputs::psource4>("psource4");
        check_attached_signal.template operator()<UhrsgSignalInputs::psource5>("psource5");
        check_attached_signal.template operator()<UhrsgSignalInputs::psource6>("psource6");
        check_attached_signal.template operator()<UhrsgSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(UhrsgInternalVariables::XT);
        const auto VALVE = static_cast<size_t>(UhrsgInternalVariables::VALVE);
        const auto PD    = static_cast<size_t>(UhrsgInternalVariables::PD);
        const auto XI    = static_cast<size_t>(UhrsgInternalVariables::XI);
        const auto PGAS  = static_cast<size_t>(UhrsgInternalVariables::PGAS);
        const auto PT    = static_cast<size_t>(UhrsgInternalVariables::PT);
        const auto PMECH = static_cast<size_t>(UhrsgInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Uhrsg: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource1>())
        {
          psource1_set_ = static_cast<RealT>(port.readSignal());
          psource1_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource2>())
        {
          psource2_set_ = static_cast<RealT>(port.readSignal());
          psource2_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource3>())
        {
          psource3_set_ = static_cast<RealT>(port.readSignal());
          psource3_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource4>())
        {
          psource4_set_ = static_cast<RealT>(port.readSignal());
          psource4_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource5>())
        {
          psource5_set_ = static_cast<RealT>(port.readSignal());
          psource5_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource6>())
        {
          psource6_set_ = static_cast<RealT>(port.readSignal());
          psource6_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<UhrsgSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT psource1 = this->toComponentBase(static_cast<RealT>(psource1_set_));
        const RealT psource2 = this->toComponentBase(static_cast<RealT>(psource2_set_));
        const RealT psource3 = this->toComponentBase(static_cast<RealT>(psource3_set_));
        const RealT psource4 = this->toComponentBase(static_cast<RealT>(psource4_set_));
        const RealT psource5 = this->toComponentBase(static_cast<RealT>(psource5_set_));
        const RealT psource6 = this->toComponentBase(static_cast<RealT>(psource6_set_));
        const RealT paux     = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(psource1) && std::isfinite(psource2) && std::isfinite(psource3) && std::isfinite(psource4) && std::isfinite(psource5) && std::isfinite(psource6) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Uhrsg: initial values must be finite\n";
          return 1;
        }

        const RealT xt = this->toComponentBase(pmech);

        ret = xt > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Uhrsg: initial mechanical power must be positive\n";
          return 1;
        }

        const RealT shut  = bisect(ZERO<RealT>, ONE<RealT>, [this, xt, paux](RealT d)
                                  { return xt - (ONE<RealT> - d) * (Pref_ - paux + pressureMargin(d)); });
        const RealT valve = ONE<RealT> - shut;

        ret = valve > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Uhrsg: no steady steam valve position exists\n";
          return 1;
        }

        const RealT xi     = valve;
        const RealT pt     = xt / valve;
        const RealT qsteam = xt + Bv_ * std::sqrt(Math::ramp(pt));
        const RealT pd     = pt + Km_ * qsteam * qsteam;
        const RealT pgas   = gas_scale_ * (psource1_on_ * psource1 + psource2_on_ * psource2 + psource3_on_ * psource3 + psource4_on_ * psource4 + psource5_on_ * psource5 + psource6_on_ * psource6);
        qimb_              = qsteam - Qs_ - static_cast<RealT>(exhaustHeat(static_cast<ScalarT>(pgas)));

        y[XT]    = xt;
        y[VALVE] = valve;
        y[PD]    = pd;
        y[XI]    = xi;
        y[PGAS]  = pgas;
        y[PT]    = pt;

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
      int Uhrsg<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT    = static_cast<size_t>(UhrsgInternalVariables::XT);
        const auto VALVE = static_cast<size_t>(UhrsgInternalVariables::VALVE);
        const auto PD    = static_cast<size_t>(UhrsgInternalVariables::PD);
        const auto XI    = static_cast<size_t>(UhrsgInternalVariables::XI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]    = true;
        tag_[VALVE] = true;
        tag_[PD]    = true;
        tag_[XI]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::setSignalIndices()
      {
        const auto PSOURCE1 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE1);
        const auto PSOURCE2 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE2);
        const auto PSOURCE3 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE3);
        const auto PSOURCE4 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE4);
        const auto PSOURCE5 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE5);
        const auto PSOURCE6 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE6);
        const auto PAUX     = static_cast<size_t>(UhrsgExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource1>())
        {
          ws_indices_[PSOURCE1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource2>())
        {
          ws_indices_[PSOURCE2] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource3>())
        {
          ws_indices_[PSOURCE3] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource4>())
        {
          ws_indices_[PSOURCE4] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource5>())
        {
          ws_indices_[PSOURCE5] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource6>())
        {
          ws_indices_[PSOURCE6] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Uhrsg<scalar_type, index_type>::evaluateResidual()
      {
        const auto PSOURCE1 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE1);
        const auto PSOURCE2 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE2);
        const auto PSOURCE3 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE3);
        const auto PSOURCE4 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE4);
        const auto PSOURCE5 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE5);
        const auto PSOURCE6 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE6);
        const auto PAUX     = static_cast<size_t>(UhrsgExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[PSOURCE1] = psource1_set_;
        ws[PSOURCE2] = psource2_set_;
        ws[PSOURCE3] = psource3_set_;
        ws[PSOURCE4] = psource4_set_;
        ws[PSOURCE5] = psource5_set_;
        ws[PSOURCE6] = psource6_set_;
        ws[PAUX]     = paux_set_;

        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource1>())
        {
          ws[PSOURCE1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource2>())
        {
          ws[PSOURCE2] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource3>())
        {
          ws[PSOURCE3] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource4>())
        {
          ws[PSOURCE4] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource5>())
        {
          ws[PSOURCE5] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::psource6>())
        {
          ws[PSOURCE6] = port.readSignal();
        }
        if (auto port = ports_.in.template get<UhrsgSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Uhrsg<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Uhrsg<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(UhrsgInternalVariables::XT);
        const auto VALVE = static_cast<size_t>(UhrsgInternalVariables::VALVE);
        const auto PD    = static_cast<size_t>(UhrsgInternalVariables::PD);
        const auto XI    = static_cast<size_t>(UhrsgInternalVariables::XI);
        const auto PGAS  = static_cast<size_t>(UhrsgInternalVariables::PGAS);
        const auto PT    = static_cast<size_t>(UhrsgInternalVariables::PT);
        const auto PMECH = static_cast<size_t>(UhrsgInternalVariables::PMECH);

        const auto PSOURCE1 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE1);
        const auto PSOURCE2 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE2);
        const auto PSOURCE3 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE3);
        const auto PSOURCE4 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE4);
        const auto PSOURCE5 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE5);
        const auto PSOURCE6 = static_cast<size_t>(UhrsgExternalVariables::PSOURCE6);
        const auto PAUX     = static_cast<size_t>(UhrsgExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT valve = y[VALVE];
        const ScalarT pd    = y[PD];
        const ScalarT xi    = y[XI];
        const ScalarT pgas  = y[PGAS];
        const ScalarT pt    = y[PT];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot    = yp[XT];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT pd_dot    = yp[PD];
        const ScalarT xi_dot    = yp[XI];

        const ScalarT psource1 = this->toComponentBase(ws[PSOURCE1]);
        const ScalarT psource2 = this->toComponentBase(ws[PSOURCE2]);
        const ScalarT psource3 = this->toComponentBase(ws[PSOURCE3]);
        const ScalarT psource4 = this->toComponentBase(ws[PSOURCE4]);
        const ScalarT psource5 = this->toComponentBase(ws[PSOURCE5]);
        const ScalarT psource6 = this->toComponentBase(ws[PSOURCE6]);
        const ScalarT paux     = this->toComponentBase(ws[PAUX]);

        const ScalarT qt     = valve * pt;
        const ScalarT qsteam = qt + Bv_ * std::sqrt(Math::ramp(pt));
        const ScalarT ep     = pt - Pref_ + paux;
        const ScalarT uv     = Math::clamp(Kp_ * ep + xi, ZERO<RealT>, ONE<RealT>);

        f[XT]    = -xt_dot + (qt - xt) / Td_;
        f[VALVE] = -valve_dot + (uv - valve) / Tv_;
        f[PD]    = -pd_dot + (exhaustHeat(pgas) + Qs_ + qimb_ - qsteam) / Tdrum_;
        f[XI]    = -xi_dot + Ki_ / Kp_ * (uv - xi);
        f[PGAS]  = -pgas + gas_scale_ * (psource1_on_ * psource1 + psource2_on_ * psource2 + psource3_on_ * psource3 + psource4_on_ * psource4 + psource5_on_ * psource5 + psource6_on_ * psource6);
        f[PT]    = -pt + pd - Km_ * qsteam * qsteam;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(qt, xt, Tn_, Td_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the heat curve of the gas turbine power
       *
       * Sum of six linear segments, or the identity when no curve is supplied.
       *
       * @param[in] power Gas turbine power.
       * @return Exhaust heat.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Uhrsg<scalar_type, index_type>::exhaustHeat(ScalarT power) const
      {
        const ScalarT curve = Qgt1_
                              + Math::linseg(power, Pgt1_, Pgt2_, Qgt2_ - Qgt1_)
                              + Math::linseg(power, Pgt2_, Pgt3_, Qgt3_ - Qgt2_)
                              + Math::linseg(power, Pgt3_, Pgt4_, Qgt4_ - Qgt3_)
                              + Math::linseg(power, Pgt4_, Pgt5_, Qgt5_ - Qgt4_)
                              + Math::linseg(power, Pgt5_, Pgt6_, Qgt6_ - Qgt5_)
                              + Math::linseg(power, Pgt6_, Pgt7_, Qgt7_ - Qgt6_);
        return power + curve_on_ * (curve - power);
      }

      /**
       * @brief Pressure error at which the controller rests a given distance below full opening
       *
       * Used only by initialize().
       *
       * @param[in] shortfall One minus the valve position.
       * @return Pressure error.
       */
      template <typename scalar_type, typename index_type>
      typename Uhrsg<scalar_type, index_type>::RealT Uhrsg<scalar_type, index_type>::pressureMargin(RealT shortfall) const
      {
        const RealT mu = Math::MU<RealT>;
        return (std::log(-std::expm1(-mu * (ONE<RealT> - shortfall))) - std::log(-std::expm1(-mu * shortfall))) / (mu * Kp_);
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
      typename Uhrsg<scalar_type, index_type>::RealT Uhrsg<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      void Uhrsg<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Uhrsg");

        Pgt1_  = reader.readReal(Params::Pgt1).value_or(Pgt1_);
        Qgt1_  = reader.readReal(Params::Qgt1).value_or(Qgt1_);
        Pgt2_  = reader.readReal(Params::Pgt2).value_or(Pgt2_);
        Qgt2_  = reader.readReal(Params::Qgt2).value_or(Qgt2_);
        Pgt3_  = reader.readReal(Params::Pgt3).value_or(Pgt3_);
        Qgt3_  = reader.readReal(Params::Qgt3).value_or(Qgt3_);
        Pgt4_  = reader.readReal(Params::Pgt4).value_or(Pgt4_);
        Qgt4_  = reader.readReal(Params::Qgt4).value_or(Qgt4_);
        Pgt5_  = reader.readReal(Params::Pgt5).value_or(Pgt5_);
        Qgt5_  = reader.readReal(Params::Qgt5).value_or(Qgt5_);
        Pgt6_  = reader.readReal(Params::Pgt6).value_or(Pgt6_);
        Qgt6_  = reader.readReal(Params::Qgt6).value_or(Qgt6_);
        Pgt7_  = reader.readReal(Params::Pgt7).value_or(Pgt7_);
        Qgt7_  = reader.readReal(Params::Qgt7).value_or(Qgt7_);
        Tdrum_ = reader.readNonNegative(Params::Tdrum).value_or(Tdrum_);
        Km_    = reader.readNonNegative(Params::Km).value_or(Km_);
        Tv_    = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Kp_    = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_    = reader.readReal(Params::Ki).value_or(Ki_);
        Tn_    = reader.readNonNegative(Params::Tn).value_or(Tn_);
        Td_    = reader.readNonNegative(Params::Td).value_or(Td_);
        Qs_    = reader.readNonNegative(Params::Qs).value_or(Qs_);
        Bv_    = reader.readNonNegative(Params::Bv).value_or(Bv_);
        Pref_  = reader.readReal(Params::Pref).value_or(Pref_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        MVABase_ = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Uhrsg<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(UhrsgInternalVariables::PMECH)]; });
        monitor_->set(Variable::pressure, [this]
                      { return y_.getData()[static_cast<size_t>(UhrsgInternalVariables::PT)]; });
        monitor_->set(Variable::drum, [this]
                      { return y_.getData()[static_cast<size_t>(UhrsgInternalVariables::PD)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(UhrsgInternalVariables::VALVE)]; });
        monitor_->set(Variable::imbalance, [this]
                      { return qimb_; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Uhrsg<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Uhrsg: Tdrum, Tv, and Td below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Uhrsg<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tdrum_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tdrum_ = std::max(Tdrum_, TIME_CONSTANT_MINIMUM);
        Tv_    = std::max(Tv_, TIME_CONSTANT_MINIMUM);
        Td_    = std::max(Td_, TIME_CONSTANT_MINIMUM);

        const bool curve_supplied = Pgt1_ != ZERO<RealT> || Pgt2_ != ZERO<RealT> || Pgt3_ != ZERO<RealT> || Pgt4_ != ZERO<RealT> || Pgt5_ != ZERO<RealT> || Pgt6_ != ZERO<RealT> || Pgt7_ != ZERO<RealT>
                                    || Qgt1_ != ZERO<RealT> || Qgt2_ != ZERO<RealT> || Qgt3_ != ZERO<RealT> || Qgt4_ != ZERO<RealT> || Qgt5_ != ZERO<RealT> || Qgt6_ != ZERO<RealT> || Qgt7_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          Pgt2_ = static_cast<RealT>(0.16666666666666666);
          Pgt3_ = static_cast<RealT>(0.3333333333333333);
          Pgt4_ = static_cast<RealT>(0.5);
          Pgt5_ = static_cast<RealT>(0.6666666666666666);
          Pgt6_ = static_cast<RealT>(0.8333333333333334);
          Pgt7_ = static_cast<RealT>(1.0);
        }
        gas_scale_ = va_component_base_ / (MVABase_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
