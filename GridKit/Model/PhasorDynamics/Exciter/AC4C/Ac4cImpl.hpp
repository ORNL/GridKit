/**
 * @file Ac4cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC4C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC4C/Ac4c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC4C/Ac4cData.hpp>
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
       * @brief Construct a AC4C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac4c<scalar_type, index_type>::Ac4c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac4cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac4c<scalar_type, index_type>::~Ac4c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac4c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac4c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac4cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac4cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac4cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC4C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac4c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac4c");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Ac4cSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<Ac4cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac4cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac4cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac4cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac4cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac4cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac4cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Ac4cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Ac4cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Ac4cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ac4c<scalar_type, index_type>::initialize()
      {
        const auto VR  = static_cast<size_t>(Ac4cInternalVariables::VR);
        const auto VC  = static_cast<size_t>(Ac4cInternalVariables::VC);
        const auto XLL = static_cast<size_t>(Ac4cInternalVariables::XLL);
        const auto VI  = static_cast<size_t>(Ac4cInternalVariables::VI);
        const auto VHV = static_cast<size_t>(Ac4cInternalVariables::VHV);
        const auto EFD = static_cast<size_t>(Ac4cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ac4c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Ac4cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac4cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac4cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac4cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscloel>())
        {
          vscloel_set_ = static_cast<RealT>(port.readSignal());
          vscloel_on_  = ONE<RealT>;
        }

        const RealT ifd     = static_cast<RealT>(ifd_set_);
        const RealT vs      = static_cast<RealT>(vs_set_);
        const RealT vuel    = static_cast<RealT>(vuel_set_);
        const RealT voel    = static_cast<RealT>(voel_set_);
        const RealT vscl    = static_cast<RealT>(vscl_set_);
        const RealT vscluel = static_cast<RealT>(vscluel_set_);
        const RealT vscloel = static_cast<RealT>(vscloel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel) && std::isfinite(vscl) && std::isfinite(vscluel) && std::isfinite(vscloel);
        if (!ret)
        {
          Log::error() << "Ac4c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac4c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT ceiling = Vrmax_ - Kc_ * ifd;

        ret = efd > Vrmin_ && efd < ceiling;
        if (!ret)
        {
          Log::error() << "Ac4c: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT vr      = inverseClamp(efd, Vrmin_, ceiling);
        const RealT vlv     = vr / Ka_;
        const RealT sclo_on = scl2_ * vscloel_on_;
        const RealT oel_on  = oel2_ * voel_on_;
        const RealT sclu_on = scl2_ * vscluel_on_;
        const RealT uel_on  = uel2_ * vuel_on_;

        ret = sclo_on == ZERO<RealT> || vlv < vscloel;
        if (!ret)
        {
          Log::error() << "Ac4c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl = inverseMin(vlv, vscloel, sclo_on);

        ret = oel_on == ZERO<RealT> || vl < voel;
        if (!ret)
        {
          Log::error() << "Ac4c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv = inverseMin(vl, voel, oel_on);

        ret = sclu_on == ZERO<RealT> || vhv > vscluel;
        if (!ret)
        {
          Log::error() << "Ac4c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh = inverseMax(vhv, vscluel, sclu_on);

        ret = uel_on == ZERO<RealT> || vh > vuel;
        if (!ret)
        {
          Log::error() << "Ac4c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vi = inverseMax(vh, vuel, uel_on);

        ret = vi > ViMin_ && vi < ViMax_;
        if (!ret)
        {
          Log::error() << "Ac4c: initial voltage error is outside the limits\n";
          return 1;
        }

        const RealT xll = vi;
        const RealT ev  = inverseClamp(vi, ViMin_, ViMax_);
        const RealT vc  = ec;

        y[VR]  = vr;
        y[VC]  = vc;
        y[XLL] = xll;
        y[VI]  = vi;
        y[VHV] = vhv;

        vref_set_ = ev + vc - vs - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vref>())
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
      int Ac4c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VR  = static_cast<size_t>(Ac4cInternalVariables::VR);
        const auto VC  = static_cast<size_t>(Ac4cInternalVariables::VC);
        const auto XLL = static_cast<size_t>(Ac4cInternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VR]  = true;
        tag_[VC]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac4c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac4c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD     = static_cast<size_t>(Ac4cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(Ac4cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac4cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac4cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac4cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac4cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac4cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac4cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ac4cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac4c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD     = static_cast<size_t>(Ac4cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(Ac4cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac4cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac4cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac4cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac4cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac4cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac4cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IFD]     = ifd_set_;
        ws[VREF]    = vref_set_;
        ws[VS]      = vs_set_;
        ws[VUEL]    = vuel_set_;
        ws[VOEL]    = voel_set_;
        ws[VSCL]    = vscl_set_;
        ws[VSCLUEL] = vscluel_set_;
        ws[VSCLOEL] = vscloel_set_;

        if (auto port = ports_.in.template get<Ac4cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac4cSignalInputs::vscloel>())
        {
          ws[VSCLOEL] = port.readSignal();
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
      const Model::VariableMonitorBase* Ac4c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac4c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VR  = static_cast<size_t>(Ac4cInternalVariables::VR);
        const auto VC  = static_cast<size_t>(Ac4cInternalVariables::VC);
        const auto XLL = static_cast<size_t>(Ac4cInternalVariables::XLL);
        const auto VI  = static_cast<size_t>(Ac4cInternalVariables::VI);
        const auto VHV = static_cast<size_t>(Ac4cInternalVariables::VHV);
        const auto EFD = static_cast<size_t>(Ac4cInternalVariables::EFD);

        const auto IFD     = static_cast<size_t>(Ac4cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(Ac4cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac4cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac4cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac4cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac4cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac4cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac4cExternalVariables::VSCLOEL);

        const ScalarT vr  = y[VR];
        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT vi  = y[VI];
        const ScalarT vhv = y[VHV];
        const ScalarT efd = y[EFD];

        const ScalarT vr_dot  = yp[VR];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT ifd     = ws[IFD];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vsum = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT vll  = Math::leadlag(vi, xll, Tc_, Tb_);
        const ScalarT vh   = vll + uel2_ * vuel_on_ * (Math::max(vll, vuel) - vll);
        const ScalarT vl   = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv  = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);

        f[VR]  = -vr_dot + (Ka_ * vlv - vr) / Ta_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XLL] = -xll_dot + (vi - xll) / Tb_;
        f[VI]  = -vi + Math::clamp(vsum, ViMin_, ViMax_);
        f[VHV] = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        f[EFD] = -efd + Math::clamp(vr, Vrmin_, Vrmax_ - Kc_ * ifd);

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
      typename Ac4c<scalar_type, index_type>::RealT Ac4c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Ac4c<scalar_type, index_type>::RealT Ac4c<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Ac4c<scalar_type, index_type>::RealT Ac4c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Ac4c<scalar_type, index_type>::RealT Ac4c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Ac4c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ac4c");

        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_   = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_ = reader.readReal(Params::ViMin).value_or(ViMin_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac4c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac4cInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ac4cInternalVariables::VR)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(Ac4cInternalVariables::VI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac4c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac4c: Tr, Tb, and Ta below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac4c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);

        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac4c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac4c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
