/**
 * @file St1cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST1C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1cData.hpp>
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
       * @brief Construct a ST1C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St1c<scalar_type, index_type>::St1c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St1cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St1c<scalar_type, index_type>::~St1c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St1cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St1cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St1cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST1C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St1c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St1c");

        bus_ports_.verify(checks);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(2), "VOS must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Klr_ == ZERO<RealT>) || ports_.in.template get<St1cSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Klr is nonzero");
        checks.check(ports_.out.template get<St1cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St1cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St1cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<St1cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St1cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St1cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St1cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St1cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St1cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St1cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::initialize()
      {
        const auto VA   = static_cast<size_t>(St1cInternalVariables::VA);
        const auto VC   = static_cast<size_t>(St1cInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(St1cInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(St1cInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(St1cInternalVariables::XF);
        const auto VI   = static_cast<size_t>(St1cInternalVariables::VI);
        const auto VHV2 = static_cast<size_t>(St1cInternalVariables::VHV2);
        const auto VLV2 = static_cast<size_t>(St1cInternalVariables::VLV2);
        const auto VHV3 = static_cast<size_t>(St1cInternalVariables::VHV3);
        const auto VLV3 = static_cast<size_t>(St1cInternalVariables::VLV3);
        const auto EFD  = static_cast<size_t>(St1cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "St1c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<St1cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St1cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St1cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St1cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St1cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St1cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St1cSignalInputs::vscloel>())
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
          Log::error() << "St1c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "St1c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_max = ec * Vrmax_ - Kc_ * ifd;
        const RealT efd_min = ec * Vrmin_;

        ret = efd > efd_min && efd < efd_max;
        if (!ret)
        {
          Log::error() << "St1c: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT vlv3     = inverseMin(inverseMax(efd, efd_min, ONE<RealT>), efd_max, ONE<RealT>);
        const RealT sclo_on3 = scl3_ * vscloel_on_;
        const RealT oel_on3  = oel3_ * voel_on_;

        ret = sclo_on3 == ZERO<RealT> || vlv3 < vscloel;
        if (!ret)
        {
          Log::error() << "St1c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl3 = inverseMin(vlv3, vscloel, sclo_on3);

        ret = oel_on3 == ZERO<RealT> || vl3 < voel;
        if (!ret)
        {
          Log::error() << "St1c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv3     = inverseMin(vl3, voel, oel_on3);
        const RealT sclu_on3 = scl3_ * vscluel_on_;
        const RealT uel_on3  = uel3_ * vuel_on_;

        ret = sclu_on3 == ZERO<RealT> || vhv3 > vscluel;
        if (!ret)
        {
          Log::error() << "St1c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh3 = inverseMax(vhv3, vscluel, sclu_on3);

        ret = uel_on3 == ZERO<RealT> || vh3 > vuel;
        if (!ret)
        {
          Log::error() << "St1c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vsum = inverseMax(vh3, vuel, uel_on3);
        const RealT va   = vsum - vos2_ * vs + Klr_ * Math::ramp(ifd - Ilr_);

        ret = va >= VaMin_ && va <= VaMax_;
        if (!ret)
        {
          Log::error() << "St1c: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT vlv2     = va / Ka_;
        const RealT xll      = vlv2;
        const RealT xll1     = xll;
        const RealT sclo_on2 = scl2_ * vscloel_on_;
        const RealT oel_on2  = oel2_ * voel_on_;

        ret = sclo_on2 == ZERO<RealT> || vlv2 < vscloel;
        if (!ret)
        {
          Log::error() << "St1c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl2 = inverseMin(Ka_ * vlv2, Ka_ * vscloel, sclo_on2) / Ka_;

        ret = oel_on2 == ZERO<RealT> || vl2 < voel;
        if (!ret)
        {
          Log::error() << "St1c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv2     = inverseMin(Ka_ * vl2, Ka_ * voel, oel_on2) / Ka_;
        const RealT sclu_on2 = scl2_ * vscluel_on_;
        const RealT uel_on2  = uel2_ * vuel_on_;

        ret = sclu_on2 == ZERO<RealT> || vhv2 > vscluel;
        if (!ret)
        {
          Log::error() << "St1c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh2 = inverseMax(Ka_ * vhv2, Ka_ * vscluel, sclu_on2) / Ka_;

        ret = uel_on2 == ZERO<RealT> || vh2 > vuel;
        if (!ret)
        {
          Log::error() << "St1c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vi = inverseMax(Ka_ * vh2, Ka_ * vuel, uel_on2) / Ka_;

        ret = vi > ViMin_ && vi < ViMax_;
        if (!ret)
        {
          Log::error() << "St1c: initial voltage error is outside the limits\n";
          return 1;
        }

        const RealT xf = vlv3;
        const RealT vc = ec;

        y[VA]   = va;
        y[VC]   = vc;
        y[XLL]  = xll;
        y[XLL1] = xll1;
        y[XF]   = xf;
        y[VI]   = vi;
        y[VHV2] = vhv2;
        y[VLV2] = vlv2;
        y[VHV3] = vhv3;
        y[VLV3] = vlv3;

        vref_set_ = inverseClamp(vi, ViMin_, ViMax_) + vc - vos1_ * vs - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<St1cSignalInputs::vref>())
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
      int St1c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VA   = static_cast<size_t>(St1cInternalVariables::VA);
        const auto VC   = static_cast<size_t>(St1cInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(St1cInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(St1cInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(St1cInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VA]   = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XLL1] = true;
        tag_[XF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD     = static_cast<size_t>(St1cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St1cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St1cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St1cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St1cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St1cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St1cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St1cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<St1cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD     = static_cast<size_t>(St1cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St1cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St1cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St1cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St1cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St1cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St1cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St1cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IFD]     = ifd_set_;
        ws[VREF]    = vref_set_;
        ws[VS]      = vs_set_;
        ws[VUEL]    = vuel_set_;
        ws[VOEL]    = voel_set_;
        ws[VSCL]    = vscl_set_;
        ws[VSCLUEL] = vscluel_set_;
        ws[VSCLOEL] = vscloel_set_;

        if (auto port = ports_.in.template get<St1cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St1cSignalInputs::vscloel>())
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
      const Model::VariableMonitorBase* St1c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St1c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VA   = static_cast<size_t>(St1cInternalVariables::VA);
        const auto VC   = static_cast<size_t>(St1cInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(St1cInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(St1cInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(St1cInternalVariables::XF);
        const auto VI   = static_cast<size_t>(St1cInternalVariables::VI);
        const auto VHV2 = static_cast<size_t>(St1cInternalVariables::VHV2);
        const auto VLV2 = static_cast<size_t>(St1cInternalVariables::VLV2);
        const auto VHV3 = static_cast<size_t>(St1cInternalVariables::VHV3);
        const auto VLV3 = static_cast<size_t>(St1cInternalVariables::VLV3);
        const auto EFD  = static_cast<size_t>(St1cInternalVariables::EFD);

        const auto IFD     = static_cast<size_t>(St1cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St1cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St1cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St1cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St1cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St1cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St1cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St1cExternalVariables::VSCLOEL);

        const ScalarT va   = y[VA];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xll1 = y[XLL1];
        const ScalarT xf   = y[XF];
        const ScalarT vi   = y[VI];
        const ScalarT vhv2 = y[VHV2];
        const ScalarT vlv2 = y[VLV2];
        const ScalarT vhv3 = y[VHV3];
        const ScalarT vlv3 = y[VLV3];
        const ScalarT efd  = y[EFD];

        const ScalarT va_dot   = yp[VA];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xll1_dot = yp[XLL1];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT ifd     = ws[IFD];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf   = Kf_ / Tf_ * (vlv3 - xf);
        const ScalarT vh2  = vi + uel2_ * vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Ka_ * vhv2, Ka_ * voel) / Ka_ - vhv2);
        const ScalarT vll  = Math::leadlag(vlv2, xll, Tc_, Tb_);
        const ScalarT vsum = va + vos2_ * vs - Klr_ * Math::ramp(ifd - Ilr_);
        const ScalarT vh3  = vsum + uel3_ * vuel_on_ * (Math::max(vsum, vuel) - vsum);
        const ScalarT vl3  = vhv3 + oel3_ * voel_on_ * (Math::min(vhv3, voel) - vhv3);

        f[VA]   = -va_dot + Math::antiwindup(va, (Ka_ * Math::leadlag(vll, xll1, Tc1_, Tb1_) - va) / Ta_, VaMin_, VaMax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (vlv2 - xll) / Tb_;
        f[XLL1] = -xll1_dot + (vll - xll1) / Tb1_;
        f[XF]   = -xf_dot + (vlv3 - xf) / Tf_;
        f[VI]   = -vi + Math::clamp(vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf, ViMin_, ViMax_);
        f[VHV2] = -vhv2 + vh2 + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh2, Ka_ * vscluel) / Ka_ - vh2);
        f[VLV2] = -vlv2 + vl2 + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl2, Ka_ * vscloel) / Ka_ - vl2);
        f[VHV3] = -vhv3 + vh3 + scl3_ * vscluel_on_ * (Math::max(vh3, vscluel) - vh3);
        f[VLV3] = -vlv3 + vl3 + scl3_ * vscloel_on_ * (Math::min(vl3, vscloel) - vl3);
        f[EFD]  = -efd + Math::max(Math::min(vlv3, ec * Vrmax_ - Kc_ * ifd), ec * Vrmin_);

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
      typename St1c<scalar_type, index_type>::RealT St1c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename St1c<scalar_type, index_type>::RealT St1c<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename St1c<scalar_type, index_type>::RealT St1c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename St1c<scalar_type, index_type>::RealT St1c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void St1c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "St1c");

        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_   = reader.readInteger(Params::SCL).value_or(SCL_);
        VOS_   = reader.readInteger(Params::VOS).value_or(VOS_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_ = reader.readReal(Params::ViMin).value_or(ViMin_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        VaMax_ = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_ = reader.readReal(Params::VaMin).value_or(VaMin_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Klr_   = reader.readNonNegative(Params::Klr).value_or(Klr_);
        Ilr_   = reader.readReal(Params::Ilr).value_or(Ilr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::EFD)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::VA)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::VI)]; });
        monitor_->set(Variable::vlv, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::VLV3)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St1c: Tr, Tb, Tb1, Ta, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tb1_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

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
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(3))
        {
          scl3_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St1c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St1c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
