/**
 * @file St7cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST7C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST7C/St7c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST7C/St7cData.hpp>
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
       * @brief Construct a ST7C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St7c<scalar_type, index_type>::St7c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St7cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St7c<scalar_type, index_type>::~St7c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St7c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St7c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St7cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St7cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St7cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST7C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St7c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St7c");

        bus_ports_.verify(checks);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(Kpa_ > ZERO<RealT>, "Kpa must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(ports_.out.template get<St7cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St7cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St7cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St7cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St7cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St7cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St7cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St7cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St7cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int St7c<scalar_type, index_type>::initialize()
      {
        const auto XE   = static_cast<size_t>(St7cInternalVariables::XE);
        const auto VC   = static_cast<size_t>(St7cInternalVariables::VC);
        const auto XG   = static_cast<size_t>(St7cInternalVariables::XG);
        const auto XLL  = static_cast<size_t>(St7cInternalVariables::XLL);
        const auto XF   = static_cast<size_t>(St7cInternalVariables::XF);
        const auto VHV2 = static_cast<size_t>(St7cInternalVariables::VHV2);
        const auto VFB  = static_cast<size_t>(St7cInternalVariables::VFB);
        const auto VPI  = static_cast<size_t>(St7cInternalVariables::VPI);
        const auto VHV3 = static_cast<size_t>(St7cInternalVariables::VHV3);
        const auto EFD  = static_cast<size_t>(St7cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "St7c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<St7cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St7cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St7cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St7cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<St7cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<St7cSignalInputs::vscloel>())
        {
          vscloel_set_ = static_cast<RealT>(port.readSignal());
          vscloel_on_  = ONE<RealT>;
        }

        const RealT vs      = static_cast<RealT>(vs_set_);
        const RealT vuel    = static_cast<RealT>(vuel_set_);
        const RealT voel    = static_cast<RealT>(voel_set_);
        const RealT vscl    = static_cast<RealT>(vscl_set_);
        const RealT vscluel = static_cast<RealT>(vscluel_set_);
        const RealT vscloel = static_cast<RealT>(vscloel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel) && std::isfinite(vscl) && std::isfinite(vscluel) && std::isfinite(vscloel);
        if (!ret)
        {
          Log::error() << "St7c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "St7c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_min = ec * Vrmin_;
        const RealT efd_max = ec * Vrmax_;

        ret = efd > efd_min && efd < efd_max;
        if (!ret)
        {
          Log::error() << "St7c: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT xe       = inverseClamp(efd, efd_min, efd_max);
        const RealT vlv3     = xe;
        const RealT sclo_on3 = scl3_ * vscloel_on_;
        const RealT oel_on3  = oel3_ * voel_on_;

        ret = sclo_on3 == ZERO<RealT> || vlv3 < vscloel;
        if (!ret)
        {
          Log::error() << "St7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl3 = inverseMin(vlv3, vscloel, sclo_on3);

        ret = oel_on3 == ZERO<RealT> || vl3 < voel;
        if (!ret)
        {
          Log::error() << "St7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv3     = inverseMin(vl3, voel, oel_on3);
        const RealT sclu_on3 = scl3_ * vscluel_on_;
        const RealT uel_on3  = uel3_ * vuel_on_;

        ret = sclu_on3 == ZERO<RealT> || vhv3 > vscluel;
        if (!ret)
        {
          Log::error() << "St7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh3 = inverseMax(vhv3, vscluel, sclu_on3);

        ret = uel_on3 == ZERO<RealT> || vh3 > vuel;
        if (!ret)
        {
          Log::error() << "St7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vpi    = inverseMax(vh3, vuel, uel_on3);
        const RealT xf     = Kia_ * efd;
        const RealT xll    = vpi - xf;
        const RealT vlv    = xll;
        const RealT vp_min = efd_min - Kh_ * xf;
        const RealT vp_max = efd_max - Kl_ * xf;

        ret = vlv > vp_min && vlv < vp_max;
        if (!ret)
        {
          Log::error() << "St7c: initial regulator output is outside the gate limits\n";
          return 1;
        }

        const RealT vhv = inverseMin(vlv, vp_max, ONE<RealT>);

        ret = vhv > vp_min;
        if (!ret)
        {
          Log::error() << "St7c: initial regulator output is outside the gate limits\n";
          return 1;
        }

        const RealT vp  = inverseMax(vhv, vp_min, ONE<RealT>);
        const RealT vc  = ec;
        const RealT xg  = vc;
        const RealT vfb = vp / Kpa_ + vc - vs;

        ret = vfb > Vmin_ && vfb < Vmax_;
        if (!ret)
        {
          Log::error() << "St7c: initial reference signal is outside the limits\n";
          return 1;
        }

        const RealT vlv2     = inverseClamp(vfb, Vmin_, Vmax_);
        const RealT sclo_on2 = scl2_ * vscloel_on_;
        const RealT oel_on2  = oel2_ * voel_on_;

        ret = sclo_on2 == ZERO<RealT> || vlv2 < vscloel;
        if (!ret)
        {
          Log::error() << "St7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl2 = inverseMin(Kpa_ * vlv2, Kpa_ * vscloel, sclo_on2) / Kpa_;

        ret = oel_on2 == ZERO<RealT> || vl2 < voel;
        if (!ret)
        {
          Log::error() << "St7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv2     = inverseMin(Kpa_ * vl2, Kpa_ * voel, oel_on2) / Kpa_;
        const RealT sclu_on2 = scl2_ * vscluel_on_;
        const RealT uel_on2  = uel2_ * vuel_on_;

        ret = sclu_on2 == ZERO<RealT> || vhv2 > vscluel;
        if (!ret)
        {
          Log::error() << "St7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh2 = inverseMax(Kpa_ * vhv2, Kpa_ * vscluel, sclu_on2) / Kpa_;

        ret = uel_on2 == ZERO<RealT> || vh2 > vuel;
        if (!ret)
        {
          Log::error() << "St7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vsum = inverseMax(Kpa_ * vh2, Kpa_ * vuel, uel_on2) / Kpa_;

        y[XE]   = xe;
        y[VC]   = vc;
        y[XG]   = xg;
        y[XLL]  = xll;
        y[XF]   = xf;
        y[VHV2] = vhv2;
        y[VFB]  = vfb;
        y[VPI]  = vpi;
        y[VHV3] = vhv3;

        vref_set_ = vsum - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<St7cSignalInputs::vref>())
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
      int St7c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XE  = static_cast<size_t>(St7cInternalVariables::XE);
        const auto VC  = static_cast<size_t>(St7cInternalVariables::VC);
        const auto XG  = static_cast<size_t>(St7cInternalVariables::XG);
        const auto XLL = static_cast<size_t>(St7cInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(St7cInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE]  = true;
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
      int St7c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St7c<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF    = static_cast<size_t>(St7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St7cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<St7cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St7c<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF    = static_cast<size_t>(St7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St7cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[VREF]    = vref_set_;
        ws[VS]      = vs_set_;
        ws[VUEL]    = vuel_set_;
        ws[VOEL]    = voel_set_;
        ws[VSCL]    = vscl_set_;
        ws[VSCLUEL] = vscluel_set_;
        ws[VSCLOEL] = vscloel_set_;

        if (auto port = ports_.in.template get<St7cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<St7cSignalInputs::vscloel>())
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
      const Model::VariableMonitorBase* St7c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St7c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XE   = static_cast<size_t>(St7cInternalVariables::XE);
        const auto VC   = static_cast<size_t>(St7cInternalVariables::VC);
        const auto XG   = static_cast<size_t>(St7cInternalVariables::XG);
        const auto XLL  = static_cast<size_t>(St7cInternalVariables::XLL);
        const auto XF   = static_cast<size_t>(St7cInternalVariables::XF);
        const auto VHV2 = static_cast<size_t>(St7cInternalVariables::VHV2);
        const auto VFB  = static_cast<size_t>(St7cInternalVariables::VFB);
        const auto VPI  = static_cast<size_t>(St7cInternalVariables::VPI);
        const auto VHV3 = static_cast<size_t>(St7cInternalVariables::VHV3);
        const auto EFD  = static_cast<size_t>(St7cInternalVariables::EFD);

        const auto VREF    = static_cast<size_t>(St7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St7cExternalVariables::VSCLOEL);

        const ScalarT xe   = y[XE];
        const ScalarT vc   = y[VC];
        const ScalarT xg   = y[XG];
        const ScalarT xll  = y[XLL];
        const ScalarT xf   = y[XF];
        const ScalarT vhv2 = y[VHV2];
        const ScalarT vfb  = y[VFB];
        const ScalarT vpi  = y[VPI];
        const ScalarT vhv3 = y[VHV3];
        const ScalarT efd  = y[EFD];

        const ScalarT xe_dot  = yp[XE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xg_dot  = yp[XG];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vsum = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl;
        const ScalarT vh2  = vsum + uel2_ * vuel_on_ * (Math::max(Kpa_ * vsum, Kpa_ * vuel) / Kpa_ - vsum);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Kpa_ * vhv2, Kpa_ * voel) / Kpa_ - vhv2);
        const ScalarT vlv2 = vl2 + scl2_ * vscloel_on_ * (Math::min(Kpa_ * vl2, Kpa_ * vscloel) / Kpa_ - vl2);
        const ScalarT vp   = Kpa_ * (vfb + vs - Math::leadlag(vc, xg, Tg_, Tf_));
        const ScalarT vhv  = Math::max(vp, ec * Vrmin_ - Kh_ * xf);
        const ScalarT vlv  = Math::min(vhv, ec * Vrmax_ - Kl_ * xf);
        const ScalarT vh3  = vpi + uel3_ * vuel_on_ * (Math::max(vpi, vuel) - vpi);
        const ScalarT vl3  = vhv3 + oel3_ * voel_on_ * (Math::min(vhv3, voel) - vhv3);

        f[XE]   = -xe_dot + awmoving(xe, (vl3 + scl3_ * vscloel_on_ * (Math::min(vl3, vscloel) - vl3) - xe) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XG]   = -xg_dot + (vc - xg) / Tf_;
        f[XLL]  = -xll_dot + (vlv - xll) / Tb_;
        f[XF]   = -xf_dot + (Kia_ * efd - xf) / Tia_;
        f[VHV2] = -vhv2 + vh2 + scl2_ * vscluel_on_ * (Math::max(Kpa_ * vh2, Kpa_ * vscluel) / Kpa_ - vh2);
        f[VFB]  = -vfb + Math::clamp(vlv2, Vmin_, Vmax_);
        f[VPI]  = -vpi + Math::leadlag(vlv, xll, Tc_, Tb_) + xf;
        f[VHV3] = -vhv3 + vh3 + scl3_ * vscluel_on_ * (Math::max(vh3, vscluel) - vh3);
        f[EFD]  = -efd + Math::clamp(xe, ec * Vrmin_, ec * Vrmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type St7c<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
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
      typename St7c<scalar_type, index_type>::RealT St7c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename St7c<scalar_type, index_type>::RealT St7c<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename St7c<scalar_type, index_type>::RealT St7c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename St7c<scalar_type, index_type>::RealT St7c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void St7c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "St7c");

        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_   = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        Kpa_   = reader.readReal(Params::Kpa).value_or(Kpa_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kh_    = reader.readNonNegative(Params::Kh).value_or(Kh_);
        Kl_    = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Kia_   = reader.readNonNegative(Params::Kia).value_or(Kia_);
        Tia_   = reader.readNonNegative(Params::Tia).value_or(Tia_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St7c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St7cInternalVariables::EFD)]; });
        monitor_->set(Variable::vfb, [this]
                      { return y_.getData()[static_cast<size_t>(St7cInternalVariables::VFB)]; });
        monitor_->set(Variable::vpi, [this]
                      { return y_.getData()[static_cast<size_t>(St7cInternalVariables::VPI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St7c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St7c: Tr, Tf, Tb, Tia, and Ta below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St7c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tia_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tia_ = std::max(Tia_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);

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
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St7c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St7c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
