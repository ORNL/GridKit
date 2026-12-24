/**
 * @file BpaedImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAED exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAED/Bpaed.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAED/BpaedData.hpp>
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
       * @brief Construct a BPAED exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpaed<scalar_type, index_type>::Bpaed(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpaedInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpaed<scalar_type, index_type>::~Bpaed()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpaed<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpaed<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(BpaedInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<BpaedExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpaedSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAED configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpaed<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpaed");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Ke_ > ZERO<RealT>, "Ke must be positive");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Ki_ == ZERO<RealT> || (ports_.in.template get<BpaedSignalInputs::ir>().connected() && ports_.in.template get<BpaedSignalInputs::ii>().connected()), "ir and ii signals are required when Ki is nonzero");
        checks.check(ports_.out.template get<BpaedSignalOutputs::efd>().connected(), "efd output signal must be assigned");
        checks.check(ports_.in.template get<BpaedSignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        auto check_attached_signal = [&]<BpaedSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpaedSignalInputs::ir>("ir");
        check_attached_signal.template operator()<BpaedSignalInputs::ii>("ii");
        check_attached_signal.template operator()<BpaedSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<BpaedSignalInputs::vref>("vref");
        check_attached_signal.template operator()<BpaedSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpaed<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(BpaedInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(BpaedInternalVariables::VC);
        const auto VA  = static_cast<size_t>(BpaedInternalVariables::VA);
        const auto VR  = static_cast<size_t>(BpaedInternalVariables::VR);
        const auto XF  = static_cast<size_t>(BpaedInternalVariables::XF);
        const auto EV  = static_cast<size_t>(BpaedInternalVariables::EV);
        const auto VX  = static_cast<size_t>(BpaedInternalVariables::VX);
        const auto VB  = static_cast<size_t>(BpaedInternalVariables::VB);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpaed: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<BpaedSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpaedSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpaedSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpaedSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir  = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii  = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT ifd = static_cast<RealT>(ifd_set_);
        const RealT vs  = static_cast<RealT>(vs_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(ifd) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Bpaed: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Bpaed: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vthr  = Kp_ * vtr - Ki_ * ii;
        const RealT vthi  = Kp_ * vti + Ki_ * ir;
        const RealT vdrop = static_cast<RealT>(0.78) * ifd;

        ret = vthr * vthr + vthi * vthi > vdrop * vdrop;
        if (!ret)
        {
          Log::error() << "Bpaed: initial field current exceeds the source capability\n";
          return 1;
        }

        const RealT vx  = std::sqrt(Math::ramp(vthr * vthr + vthi * vthi - vdrop * vdrop) + std::numeric_limits<RealT>::epsilon());
        const RealT src = Math::above(vthr * vthr + vthi * vthi, vdrop * vdrop);
        const RealT vb  = Ke_ * efd / src;

        ret = vb > ZERO<RealT> && vb < VbMax_;
        if (!ret)
        {
          Log::error() << "Bpaed: initial exciter input is outside the limits\n";
          return 1;
        }

        const RealT vr = inverseClamp(vb, ZERO<RealT>, VbMax_) - vx;

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Bpaed: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT va = vr;
        const RealT ev = va / Ka_;
        const RealT xf = efd;
        const RealT vc = ec;

        y[VC] = vc;
        y[VA] = va;
        y[VR] = vr;
        y[XF] = xf;
        y[EV] = ev;
        y[VX] = vx;
        y[VB] = vb;

        vref_set_ = ev + vc - vs;
        if (auto port = ports_.in.template get<BpaedSignalInputs::vref>())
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
      int Bpaed<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(BpaedInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(BpaedInternalVariables::VC);
        const auto VA  = static_cast<size_t>(BpaedInternalVariables::VA);
        const auto VR  = static_cast<size_t>(BpaedInternalVariables::VR);
        const auto XF  = static_cast<size_t>(BpaedInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[VA]  = true;
        tag_[VR]  = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpaed<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpaed<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(BpaedExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpaedExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpaedExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpaedExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpaedExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpaedSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpaed<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(BpaedExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpaedExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpaedExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpaedExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpaedExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<BpaedSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpaedSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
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
      const Model::VariableMonitorBase* Bpaed<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpaed<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(BpaedInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(BpaedInternalVariables::VC);
        const auto VA  = static_cast<size_t>(BpaedInternalVariables::VA);
        const auto VR  = static_cast<size_t>(BpaedInternalVariables::VR);
        const auto XF  = static_cast<size_t>(BpaedInternalVariables::XF);
        const auto EV  = static_cast<size_t>(BpaedInternalVariables::EV);
        const auto VX  = static_cast<size_t>(BpaedInternalVariables::VX);
        const auto VB  = static_cast<size_t>(BpaedInternalVariables::VB);

        const auto IR   = static_cast<size_t>(BpaedExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpaedExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpaedExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpaedExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpaedExternalVariables::VS);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT va  = y[VA];
        const ScalarT vr  = y[VR];
        const ScalarT xf  = y[XF];
        const ScalarT ev  = y[EV];
        const ScalarT vx  = y[VX];
        const ScalarT vb  = y[VB];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT va_dot  = yp[VA];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vf    = Kf_ / Tf_ * (efd - xf);
        const ScalarT vthr  = Kp_ * vtr - Ki_ * ii;
        const ScalarT vthi  = Kp_ * vti + Ki_ * ir;
        const ScalarT vdrop = static_cast<RealT>(0.78) * ifd;
        const ScalarT src   = Math::above(vthr * vthr + vthi * vthi, vdrop * vdrop);

        f[EFD] = -efd_dot + (src * vb - Ke_ * efd) / Te_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VA]  = -va_dot + (Ka_ * ev - va) / Ta_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (va - vr) / Ta1_, Vrmin_, Vrmax_);
        f[XF]  = -xf_dot + (efd - xf) / Tf_;
        f[EV]  = -ev + vref + vs - vc - vf;
        f[VX]  = -vx + std::sqrt(Math::ramp(vthr * vthr + vthi * vthi - vdrop * vdrop) + std::numeric_limits<RealT>::epsilon());
        f[VB]  = -vb + Math::clamp(vr + vx, ZERO<RealT>, VbMax_);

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
      typename Bpaed<scalar_type, index_type>::RealT Bpaed<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Bpaed<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpaed");

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Ta1_   = reader.readNonNegative(Params::Ta1).value_or(Ta1_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kp_    = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_    = reader.readNonNegative(Params::Ki).value_or(Ki_);
        VbMax_ = reader.readReal(Params::VbMax).value_or(VbMax_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpaed<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(BpaedInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(BpaedInternalVariables::VR)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(BpaedInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpaed<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpaed: Tr, Ta, Ta1, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpaed<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Ta1_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Ta1_ = std::max(Ta1_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpaed<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpaed<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
