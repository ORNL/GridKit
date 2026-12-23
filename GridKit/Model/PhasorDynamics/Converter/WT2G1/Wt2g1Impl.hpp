/**
 * @file Wt2g1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT2G1 induction generator model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT2G1 induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt2g1<scalar_type, index_type>::Wt2g1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt2g1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt2g1<scalar_type, index_type>::~Wt2g1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Wt2g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt2g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt2g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt2g1InternalVariables::QBR);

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
        h_.resize(2);
        h_.setToZero();

        const auto signal_size = Utilities::enum_size<Wt2g1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Wt2g1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT2G1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt2g1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt2g1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xa_ > ZERO<RealT> && Xm_ > ZERO<RealT> && X1_ > ZERO<RealT>, "Xa, Xm, and X1 must be positive");
        checks.check(R_Rot_Mach_ > ZERO<RealT> && R_Rot_Mach_ <= R_Rot_Max_, "R_Rot_Mach must be positive and must not exceed R_Rot_Max");
        checks.check(Power_Ref_1_ <= Power_Ref_2_ && Power_Ref_2_ <= Power_Ref_3_ && Power_Ref_3_ <= Power_Ref_4_ && Power_Ref_4_ <= Power_Ref_5_, "Power_Ref_1 to Power_Ref_5 must not decrease");
        checks.check(Slip_1_ < Slip_2_ && Slip_2_ < Slip_3_ && Slip_3_ < Slip_4_ && Slip_4_ < Slip_5_, "Slip_1 to Slip_5 must be increasing");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");

        auto check_attached_signal = [&]<Wt2g1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt2g1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Wt2g1SignalInputs::rext>("rext");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::initialize()
      {
        const auto EPR = static_cast<size_t>(Wt2g1InternalVariables::EPR);
        const auto EPI = static_cast<size_t>(Wt2g1InternalVariables::EPI);
        const auto IR  = static_cast<size_t>(Wt2g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt2g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt2g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt2g1InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt2g1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
        if (!ret)
        {
          Log::error() << "Wt2g1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt2g1: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        const RealT p   = this->toComponentBase(pbr);

        ret = p > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt2g1: initial active power must be delivered to the bus\n";
          return 1;
        }

        const RealT kappa    = Xp_ / dX_;
        auto        mismatch = [&](RealT value) -> RealT
        {
          const RealT drop = (ONE<RealT> + kappa) * value + kappa * SB_ * Math::qramp(value - SA_);
          const RealT turn = Xp_ * p / value;
          return drop * drop + turn * turn - ec * ec;
        };

        const RealT lowest = std::sqrt(Xp_ * p / (ONE<RealT> + kappa));

        ret = mismatch(lowest) < ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wt2g1: initial active power must be below the pull-out power\n";
          return 1;
        }

        const RealT ep  = bisect(lowest, ec / (ONE<RealT> + kappa), mismatch);
        const RealT a   = p * dX_ / (ep * ep);
        const RealT dr  = ONE<RealT> + kappa * (ONE<RealT> + SB_ * Math::qramp(ep - SA_) / ep);
        const RealT di  = kappa * a;
        const RealT d2  = dr * dr + di * di;
        const RealT epr = (vr * dr - vi * di) / d2;
        const RealT epi = (vi * dr + vr * di) / d2;
        const RealT igr = (epi - vi) / Xp_;
        const RealT igi = (vr - epr) / Xp_;
        Bsh_            = (this->toComponentBase(qbr) - (vi * igr - vr * igi)) / (ec * ec);

        ret = p > powerSlip(Slip_1_) && p < powerSlip(Slip_5_);
        if (!ret)
        {
          Log::error() << "Wt2g1: initial active power is outside the power-slip curve\n";
          return 1;
        }

        const RealT slip  = bisect(Slip_1_, Slip_5_, [this, p](RealT value)
                                  { return powerSlip(value) - p; });
        const RealT rotor = slip * Xr_ / a;

        ret = rotor >= R_Rot_Mach_ && rotor <= R_Rot_Max_;
        if (!ret)
        {
          Log::error() << "Wt2g1: initial rotor resistance is outside R_Rot_Mach and R_Rot_Max\n";
          return 1;
        }

        y[EPR] = epr;
        y[EPI] = epi;
        y[IR]  = ir;
        y[II]  = ii;
        y[PBR] = pbr;
        y[QBR] = qbr;

        omega_set_ = slip;
        if (auto port = ports_.in.template get<Wt2g1SignalInputs::speed>())
        {
          port.writeValue(omega_set_);
        }
        rext_set_ = rotor - R_Rot_Mach_;
        if (auto port = ports_.in.template get<Wt2g1SignalInputs::rext>())
        {
          port.writeValue(rext_set_);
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
      int Wt2g1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EPR = static_cast<size_t>(Wt2g1InternalVariables::EPR);
        const auto EPI = static_cast<size_t>(Wt2g1InternalVariables::EPI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EPR] = true;
        tag_[EPI] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Wt2g1ExternalVariables::OMEGA);
        const auto REXT  = static_cast<size_t>(Wt2g1ExternalVariables::REXT);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt2g1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt2g1SignalInputs::rext>())
        {
          ws_indices_[REXT] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Wt2g1ExternalVariables::OMEGA);
        const auto REXT  = static_cast<size_t>(Wt2g1ExternalVariables::REXT);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[REXT]  = rext_set_;

        if (auto port = ports_.in.template get<Wt2g1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt2g1SignalInputs::rext>())
        {
          ws[REXT] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt2g1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt2g1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EPR = static_cast<size_t>(Wt2g1InternalVariables::EPR);
        const auto EPI = static_cast<size_t>(Wt2g1InternalVariables::EPI);
        const auto IR  = static_cast<size_t>(Wt2g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt2g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt2g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt2g1InternalVariables::QBR);

        const auto OMEGA = static_cast<size_t>(Wt2g1ExternalVariables::OMEGA);
        const auto REXT  = static_cast<size_t>(Wt2g1ExternalVariables::REXT);

        const ScalarT epr = y[EPR];
        const ScalarT epi = y[EPI];
        const ScalarT ir  = y[IR];
        const ScalarT ii  = y[II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT epr_dot = yp[EPR];
        const ScalarT epi_dot = yp[EPI];

        const ScalarT omega = ws[OMEGA];
        const ScalarT rext  = ws[REXT];

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT igr  = (epi - vi) / Xp_;
        const ScalarT igi  = (vr - epr) / Xp_;
        const ScalarT ep   = std::sqrt(epr * epr + epi * epi + std::numeric_limits<RealT>::epsilon());
        const ScalarT ksat = ONE<RealT> + SB_ * Math::qramp(ep - SA_) / ep;
        const ScalarT rho  = (R_Rot_Mach_ + rext) / Xr_;

        f[EPR] = -epr_dot + w0 * (-rho * (ksat * epr - dX_ * igi) - omega * epi);
        f[EPI] = -epi_dot + w0 * (-rho * (ksat * epi + dX_ * igr) + omega * epr);
        f[IR]  = -this->toComponentBase(ir) + igr + Bsh_ * vi;
        f[II]  = -this->toComponentBase(ii) + igi - Bsh_ * vr;
        f[PBR] = -pbr + vr * ir + vi * ii;
        f[QBR] = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt2g1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Wt2g1InternalVariables::IR);
        const auto II = static_cast<size_t>(Wt2g1InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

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
      typename Wt2g1<scalar_type, index_type>::RealT Wt2g1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Power reference of the power-slip curve
       *
       * Used only by initialize().
       *
       * @param[in] slip Generator speed deviation.
       * @return Power reference on component base.
       */
      template <typename scalar_type, typename index_type>
      typename Wt2g1<scalar_type, index_type>::RealT Wt2g1<scalar_type, index_type>::powerSlip(RealT slip) const
      {
        return Power_Ref_1_
               + Math::linseg((slip - Slip_1_) / (Slip_2_ - Slip_1_), ZERO<RealT>, ONE<RealT>, Power_Ref_2_ - Power_Ref_1_)
               + Math::linseg((slip - Slip_2_) / (Slip_3_ - Slip_2_), ZERO<RealT>, ONE<RealT>, Power_Ref_3_ - Power_Ref_2_)
               + Math::linseg((slip - Slip_3_) / (Slip_4_ - Slip_3_), ZERO<RealT>, ONE<RealT>, Power_Ref_4_ - Power_Ref_3_)
               + Math::linseg((slip - Slip_4_) / (Slip_5_ - Slip_4_), ZERO<RealT>, ONE<RealT>, Power_Ref_5_ - Power_Ref_4_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt2g1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt2g1");
        const Model::ParameterReader    reader(data, "Wt2g1");

        ir_          = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_          = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_         = reader.readReal(Params::mva).value_or(mva_);
        Xa_          = reader.readReal(Params::Xa).value_or(Xa_);
        Xm_          = reader.readReal(Params::Xm).value_or(Xm_);
        X1_          = reader.readReal(Params::X1).value_or(X1_);
        R_Rot_Mach_  = reader.readReal(Params::R_Rot_Mach).value_or(R_Rot_Mach_);
        R_Rot_Max_   = reader.readReal(Params::R_Rot_Max).value_or(R_Rot_Max_);
        E1_          = reader.readReal(Params::E1).value_or(E1_);
        SE1_         = reader.readNonNegative(Params::SE1).value_or(SE1_);
        E2_          = reader.readReal(Params::E2).value_or(E2_);
        SE2_         = reader.readNonNegative(Params::SE2).value_or(SE2_);
        Power_Ref_1_ = reader.readReal(Params::Power_Ref_1).value_or(Power_Ref_1_);
        Power_Ref_2_ = reader.readReal(Params::Power_Ref_2).value_or(Power_Ref_2_);
        Power_Ref_3_ = reader.readReal(Params::Power_Ref_3).value_or(Power_Ref_3_);
        Power_Ref_4_ = reader.readReal(Params::Power_Ref_4).value_or(Power_Ref_4_);
        Power_Ref_5_ = reader.readReal(Params::Power_Ref_5).value_or(Power_Ref_5_);
        Slip_1_      = reader.readReal(Params::Slip_1).value_or(Slip_1_);
        Slip_2_      = reader.readReal(Params::Slip_2).value_or(Slip_2_);
        Slip_3_      = reader.readReal(Params::Slip_3).value_or(Slip_3_);
        Slip_4_      = reader.readReal(Params::Slip_4).value_or(Slip_4_);
        Slip_5_      = reader.readReal(Params::Slip_5).value_or(Slip_5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt2g1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Wt2g1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Wt2g1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Wt2g1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Wt2g1InternalVariables::QBR)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt2g1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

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

        Xr_ = X1_ + Xm_;
        Xp_ = Xa_ + X1_ * Xm_ / Xr_;
        dX_ = Xm_ * Xm_ / Xr_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt2g1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt2g1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt2g1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt2g1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
