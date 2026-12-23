/**
 * @file Esst7bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST7B exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7bData.hpp>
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
       * @brief Construct a ESST7B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst7b<scalar_type, index_type>::Esst7b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst7bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst7b<scalar_type, index_type>::~Esst7b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst7bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst7bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST7B configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst7b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst7b");

        bus_ports_.verify(checks);

        checks.check(Kpa_ > ZERO<RealT>, "Kpa must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(ports_.out.template get<Esst7bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst7bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst7bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst7bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst7bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esst7bSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Esst7bSignalInputs::vscl>("vscl");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst7bInternalVariables::VC);
        const auto XG  = static_cast<size_t>(Esst7bInternalVariables::XG);
        const auto XLL = static_cast<size_t>(Esst7bInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(Esst7bInternalVariables::XF);
        const auto VRF = static_cast<size_t>(Esst7bInternalVariables::VRF);
        const auto VPI = static_cast<size_t>(Esst7bInternalVariables::VPI);
        const auto VR  = static_cast<size_t>(Esst7bInternalVariables::VR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esst7b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Esst7bSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst7bSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Esst7bSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Esst7bSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);
        const RealT vscl = static_cast<RealT>(vscl_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel) && std::isfinite(vscl);
        if (!ret)
        {
          Log::error() << "Esst7b: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst7b: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_min = ec * Vrmin_;
        const RealT efd_max = ec * Vrmax_;
        const RealT vr      = efd;

        ret = vr > efd_min && vr < efd_max;
        if (!ret)
        {
          Log::error() << "Esst7b: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT vhv2    = inverseClamp(vr, efd_min, efd_max);
        const RealT uel_out = uel3_ * vuel_on_;
        const RealT oel_out = oel3_ * voel_on_;

        ret = uel_out == ZERO<RealT> || vhv2 > vuel;
        if (!ret)
        {
          Log::error() << "Esst7b: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vlv2 = inverseMax(vhv2, vuel, uel_out);

        ret = oel_out == ZERO<RealT> || vlv2 < voel;
        if (!ret)
        {
          Log::error() << "Esst7b: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vpi    = inverseMin(vlv2, voel, oel_out);
        const RealT xf     = Kia_ * vr;
        const RealT xll    = vpi - xf;
        const RealT vlv    = xll;
        const RealT vp_min = efd_min - Kh_ * xf;
        const RealT vp_max = efd_max - Kl_ * xf;

        ret = vlv > vp_min && vlv < vp_max;
        if (!ret)
        {
          Log::error() << "Esst7b: initial regulator output is outside the gate limits\n";
          return 1;
        }

        const RealT vhv = inverseMin(vlv, vp_max, ONE<RealT>);

        ret = vhv > vp_min;
        if (!ret)
        {
          Log::error() << "Esst7b: initial regulator output is outside the gate limits\n";
          return 1;
        }

        const RealT vp  = inverseMax(vhv, vp_min, ONE<RealT>);
        const RealT vc  = ec;
        const RealT xg  = vc;
        const RealT vrf = vp / Kpa_ + vc - vs;

        ret = vrf > Vmin_ && vrf < Vmax_;
        if (!ret)
        {
          Log::error() << "Esst7b: initial reference signal is outside the limits\n";
          return 1;
        }

        const RealT vhv1    = inverseClamp(vrf, Vmin_, Vmax_);
        const RealT uel_ref = uel2_ * vuel_on_;
        const RealT oel_ref = oel2_ * voel_on_;

        ret = uel_ref == ZERO<RealT> || vhv1 > vuel;
        if (!ret)
        {
          Log::error() << "Esst7b: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vlv1 = inverseMax(vhv1, vuel, uel_ref);

        ret = oel_ref == ZERO<RealT> || vlv1 < voel;
        if (!ret)
        {
          Log::error() << "Esst7b: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vsum = inverseMin(vlv1, voel, oel_ref);

        y[VC]  = vc;
        y[XG]  = xg;
        y[XLL] = xll;
        y[XF]  = xf;
        y[VRF] = vrf;
        y[VPI] = vpi;
        y[VR]  = vr;

        vref_set_ = vsum - vscl - uel1_ * vuel - oel1_ * voel;
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vref>())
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
      int Esst7b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst7bInternalVariables::VC);
        const auto XG  = static_cast<size_t>(Esst7bInternalVariables::XG);
        const auto XLL = static_cast<size_t>(Esst7bInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(Esst7bInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[XG]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Esst7bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst7bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst7bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst7bExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Esst7bExternalVariables::VSCL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Esst7bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst7bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst7bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst7bExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Esst7bExternalVariables::VSCL);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;
        ws[VSCL] = vscl_set_;

        if (auto port = ports_.in.template get<Esst7bSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst7bSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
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
      const Model::VariableMonitorBase* Esst7b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst7b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst7bInternalVariables::VC);
        const auto XG  = static_cast<size_t>(Esst7bInternalVariables::XG);
        const auto XLL = static_cast<size_t>(Esst7bInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(Esst7bInternalVariables::XF);
        const auto VRF = static_cast<size_t>(Esst7bInternalVariables::VRF);
        const auto VPI = static_cast<size_t>(Esst7bInternalVariables::VPI);
        const auto VR  = static_cast<size_t>(Esst7bInternalVariables::VR);

        const auto VREF = static_cast<size_t>(Esst7bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst7bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst7bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst7bExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Esst7bExternalVariables::VSCL);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT xg  = y[XG];
        const ScalarT xll = y[XLL];
        const ScalarT xf  = y[XF];
        const ScalarT vrf = y[VRF];
        const ScalarT vpi = y[VPI];
        const ScalarT vr  = y[VR];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xg_dot  = yp[XG];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];
        const ScalarT vscl = ws[VSCL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vsum    = vref + vscl + uel1_ * vuel + oel1_ * voel;
        const ScalarT vlv1    = vsum + oel2_ * voel_on_ * (Math::min(vsum, voel) - vsum);
        const ScalarT vhv1    = vlv1 + uel2_ * vuel_on_ * (Math::max(vlv1, vuel) - vlv1);
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT efd_max = ec * Vrmax_;
        const ScalarT vp      = Kpa_ * (vrf + vs - Math::leadlag(vc, xg, Tg_, Tf_));
        const ScalarT vhv     = Math::max(vp, efd_min - Kh_ * xf);
        const ScalarT vlv     = Math::min(vhv, efd_max - Kl_ * xf);
        const ScalarT vlv2    = vpi + oel3_ * voel_on_ * (Math::min(vpi, voel) - vpi);
        const ScalarT vhv2    = vlv2 + uel3_ * vuel_on_ * (Math::max(vlv2, vuel) - vlv2);

        f[EFD] = -efd_dot + (vr - efd) / Ts_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XG]  = -xg_dot + (vc - xg) / Tf_;
        f[XLL] = -xll_dot + (vlv - xll) / Tb_;
        f[XF]  = -xf_dot + (Kia_ * vr - xf) / Tia_;
        f[VRF] = -vrf + Math::clamp(vhv1, Vmin_, Vmax_);
        f[VPI] = -vpi + Math::leadlag(vlv, xll, Tc_, Tb_) + xf;
        f[VR]  = -vr + Math::clamp(vhv2, efd_min, efd_max);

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
      typename Esst7b<scalar_type, index_type>::RealT Esst7b<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Esst7b<scalar_type, index_type>::RealT Esst7b<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Esst7b<scalar_type, index_type>::RealT Esst7b<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Esst7b<scalar_type, index_type>::RealT Esst7b<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Esst7b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esst7b");

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_   = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_   = reader.readNonNegative(Params::Kia).value_or(Kia_);
        Tia_   = reader.readNonNegative(Params::Tia).value_or(Tia_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Kl_    = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Kh_    = reader.readNonNegative(Params::Kh).value_or(Kh_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        Ts_    = reader.readNonNegative(Params::Ts).value_or(Ts_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::EFD)]; });
        monitor_->set(Variable::vrf, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::VRF)]; });
        monitor_->set(Variable::vpi, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::VPI)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst7b: Tr, Tia, Tb, Tf, and Ts below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tia_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Ts_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tia_ = std::max(Tia_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Ts_  = std::max(Ts_, TIME_CONSTANT_MINIMUM);

        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst7b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst7b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
