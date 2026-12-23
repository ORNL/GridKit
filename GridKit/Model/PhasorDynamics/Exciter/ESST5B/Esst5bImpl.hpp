/**
 * @file Esst5bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST5B exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5bData.hpp>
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
       * @brief Construct a ESST5B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst5b<scalar_type, index_type>::Esst5b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst5bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst5b<scalar_type, index_type>::~Esst5b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst5bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst5bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst5bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST5B configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst5b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst5b");

        bus_ports_.verify(checks);

        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Esst5bSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<Esst5bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst5bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst5bSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Esst5bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst5bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst5bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esst5bSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::initialize()
      {
        const auto XE  = static_cast<size_t>(Esst5bInternalVariables::XE);
        const auto VC  = static_cast<size_t>(Esst5bInternalVariables::VC);
        const auto X1  = static_cast<size_t>(Esst5bInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Esst5bInternalVariables::X2);
        const auto XU1 = static_cast<size_t>(Esst5bInternalVariables::XU1);
        const auto XU2 = static_cast<size_t>(Esst5bInternalVariables::XU2);
        const auto XO1 = static_cast<size_t>(Esst5bInternalVariables::XO1);
        const auto XO2 = static_cast<size_t>(Esst5bInternalVariables::XO2);
        const auto ER  = static_cast<size_t>(Esst5bInternalVariables::ER);
        const auto VR  = static_cast<size_t>(Esst5bInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Esst5bInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esst5b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Esst5bSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst5bSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst5bSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Esst5bSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT ifd  = static_cast<RealT>(ifd_set_);
        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Esst5b: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst5b: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_min = ec * Vrmin_;
        const RealT efd_max = ec * Vrmax_;

        ret = efd > efd_min && efd < efd_max;
        if (!ret)
        {
          Log::error() << "Esst5b: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT xe = inverseClamp(efd, efd_min, efd_max);
        const RealT vr = xe + Kc_ * ifd;

        ret = vr > Vrmin_ && vr < Vrmax_;
        if (!ret)
        {
          Log::error() << "Esst5b: initial regulator output is outside the limits\n";
          return 1;
        }

        const RealT x2 = inverseClamp(vr, Vrmin_, Vrmax_);

        ret = x2 > Vrmin_ && x2 < Vrmax_;
        if (!ret)
        {
          Log::error() << "Esst5b: initial lead-lag output is outside the limits\n";
          return 1;
        }

        const RealT er  = inverseClamp(x2, Vrmin_, Vrmax_);
        const RealT x1  = er;
        const RealT xu1 = er;
        const RealT xo1 = er;
        const RealT xu2 = x2;
        const RealT xo2 = x2;
        const RealT vlv = er - Kr_ * vs;

        ret = voel_on_ == ZERO<RealT> || vlv < Kr_ * voel;
        if (!ret)
        {
          Log::error() << "Esst5b: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv = inverseMin(vlv, Kr_ * voel, voel_on_);

        ret = vuel_on_ == ZERO<RealT> || vhv > Kr_ * vuel;
        if (!ret)
        {
          Log::error() << "Esst5b: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT ek = inverseMax(vhv, Kr_ * vuel, vuel_on_);
        const RealT vc = ec;

        y[XE]  = xe;
        y[VC]  = vc;
        y[X1]  = x1;
        y[X2]  = x2;
        y[XU1] = xu1;
        y[XU2] = xu2;
        y[XO1] = xo1;
        y[XO2] = xo2;
        y[ER]  = er;
        y[VR]  = vr;

        vref_set_ = ek / Kr_ + vc;
        if (auto port = ports_.in.template get<Esst5bSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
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
      int Esst5b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XE  = static_cast<size_t>(Esst5bInternalVariables::XE);
        const auto VC  = static_cast<size_t>(Esst5bInternalVariables::VC);
        const auto X1  = static_cast<size_t>(Esst5bInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Esst5bInternalVariables::X2);
        const auto XU1 = static_cast<size_t>(Esst5bInternalVariables::XU1);
        const auto XU2 = static_cast<size_t>(Esst5bInternalVariables::XU2);
        const auto XO1 = static_cast<size_t>(Esst5bInternalVariables::XO1);
        const auto XO2 = static_cast<size_t>(Esst5bInternalVariables::XO2);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE]  = true;
        tag_[VC]  = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[XU1] = true;
        tag_[XU2] = true;
        tag_[XO1] = true;
        tag_[XO2] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Esst5bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst5bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst5bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst5bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst5bExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Esst5bSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Esst5bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst5bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst5bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst5bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst5bExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<Esst5bSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst5bSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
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
      const Model::VariableMonitorBase* Esst5b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst5b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XE  = static_cast<size_t>(Esst5bInternalVariables::XE);
        const auto VC  = static_cast<size_t>(Esst5bInternalVariables::VC);
        const auto X1  = static_cast<size_t>(Esst5bInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Esst5bInternalVariables::X2);
        const auto XU1 = static_cast<size_t>(Esst5bInternalVariables::XU1);
        const auto XU2 = static_cast<size_t>(Esst5bInternalVariables::XU2);
        const auto XO1 = static_cast<size_t>(Esst5bInternalVariables::XO1);
        const auto XO2 = static_cast<size_t>(Esst5bInternalVariables::XO2);
        const auto ER  = static_cast<size_t>(Esst5bInternalVariables::ER);
        const auto VR  = static_cast<size_t>(Esst5bInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Esst5bInternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(Esst5bExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst5bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst5bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst5bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst5bExternalVariables::VOEL);

        const ScalarT xe  = y[XE];
        const ScalarT vc  = y[VC];
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT xu1 = y[XU1];
        const ScalarT xu2 = y[XU2];
        const ScalarT xo1 = y[XO1];
        const ScalarT xo2 = y[XO2];
        const ScalarT er  = y[ER];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT xe_dot  = yp[XE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT xu1_dot = yp[XU1];
        const ScalarT xu2_dot = yp[XU2];
        const ScalarT xo1_dot = yp[XO1];
        const ScalarT xo2_dot = yp[XO2];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ek      = Kr_ * (vref - vc);
        const ScalarT vhv     = ek + vuel_on_ * (Math::max(ek, Kr_ * vuel) - ek);
        const ScalarT so      = voel_on_ * Math::sigmoid(vhv - Kr_ * voel);
        const ScalarT su      = (ONE<RealT> - so) * vuel_on_ * Math::sigmoid(Kr_ * vuel - ek);
        const ScalarT v1      = Math::clamp(Math::leadlag(er, x1, Tc1_, Tb1_), Vrmin_, Vrmax_);
        const ScalarT vu1     = Math::clamp(Math::leadlag(er, xu1, Tuc1_, Tub1_), Vrmin_, Vrmax_);
        const ScalarT vo1     = Math::clamp(Math::leadlag(er, xo1, Toc1_, Tob1_), Vrmin_, Vrmax_);
        const ScalarT v2      = Math::leadlag(v1, x2, Tc2_, Tb2_);
        const ScalarT vu2     = Math::leadlag(vu1, xu2, Tuc2_, Tub2_);
        const ScalarT vo2     = Math::leadlag(vo1, xo2, Toc2_, Tob2_);
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT efd_max = ec * Vrmax_;

        f[XE]  = -xe_dot + antiwindupMoving(xe, (vr - Kc_ * ifd - xe) / T1_, efd_min, efd_max);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[X1]  = -x1_dot + Math::antiwindup(x1, (er - x1) / Tb1_, Vrmin_, Vrmax_);
        f[X2]  = -x2_dot + Math::antiwindup(x2, (v1 - x2) / Tb2_, Vrmin_, Vrmax_);
        f[XU1] = -xu1_dot + Math::antiwindup(xu1, (er - xu1) / Tub1_, Vrmin_, Vrmax_);
        f[XU2] = -xu2_dot + Math::antiwindup(xu2, (vu1 - xu2) / Tub2_, Vrmin_, Vrmax_);
        f[XO1] = -xo1_dot + Math::antiwindup(xo1, (er - xo1) / Tob1_, Vrmin_, Vrmax_);
        f[XO2] = -xo2_dot + Math::antiwindup(xo2, (vo1 - xo2) / Tob2_, Vrmin_, Vrmax_);
        f[ER]  = -er + vhv + voel_on_ * (Math::min(vhv, Kr_ * voel) - vhv) + Kr_ * vs;
        f[VR]  = -vr + Math::clamp(v2 + so * (vo2 - v2) + su * (vu2 - v2), Vrmin_, Vrmax_);
        f[EFD] = -efd + Math::clamp(xe, efd_min, efd_max);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * Same rule as Math::antiwindup(), for limits that depend on the solution.
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Esst5b<scalar_type, index_type>::antiwindupMoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::sigmoid(x - lower);
        const ScalarT below = Math::sigmoid(upper - x);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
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
      typename Esst5b<scalar_type, index_type>::RealT Esst5b<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Esst5b<scalar_type, index_type>::RealT Esst5b<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth high-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, above @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Esst5b<scalar_type, index_type>::RealT Esst5b<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other + inverseRamp(value - other);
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
      typename Esst5b<scalar_type, index_type>::RealT Esst5b<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esst5b");

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kr_    = reader.readReal(Params::Kr).value_or(Kr_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc2_   = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_   = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Toc1_  = reader.readNonNegative(Params::Toc1).value_or(Toc1_);
        Tob1_  = reader.readNonNegative(Params::Tob1).value_or(Tob1_);
        Toc2_  = reader.readNonNegative(Params::Toc2).value_or(Toc2_);
        Tob2_  = reader.readNonNegative(Params::Tob2).value_or(Tob2_);
        Tuc1_  = reader.readNonNegative(Params::Tuc1).value_or(Tuc1_);
        Tub1_  = reader.readNonNegative(Params::Tub1).value_or(Tub1_);
        Tuc2_  = reader.readNonNegative(Params::Tuc2).value_or(Tuc2_);
        Tub2_  = reader.readNonNegative(Params::Tub2).value_or(Tub2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst5bInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esst5bInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst5b: Tr, T1, Tb1, Tb2, Tob1, Tob2, Tub1, and Tub2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM || Tb1_ < TIME_CONSTANT_MINIMUM || Tb2_ < TIME_CONSTANT_MINIMUM || Tob1_ < TIME_CONSTANT_MINIMUM || Tob2_ < TIME_CONSTANT_MINIMUM || Tub1_ < TIME_CONSTANT_MINIMUM || Tub2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_   = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        T1_   = std::max(T1_, TIME_CONSTANT_MINIMUM);
        Tb1_  = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        Tb2_  = std::max(Tb2_, TIME_CONSTANT_MINIMUM);
        Tob1_ = std::max(Tob1_, TIME_CONSTANT_MINIMUM);
        Tob2_ = std::max(Tob2_, TIME_CONSTANT_MINIMUM);
        Tub1_ = std::max(Tub1_, TIME_CONSTANT_MINIMUM);
        Tub2_ = std::max(Tub2_, TIME_CONSTANT_MINIMUM);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst5b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst5b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
