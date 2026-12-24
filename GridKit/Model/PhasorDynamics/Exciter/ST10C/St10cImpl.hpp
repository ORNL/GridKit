/**
 * @file St10cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST10C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST10C/St10c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST10C/St10cData.hpp>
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
       * @brief Construct a ST10C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St10c<scalar_type, index_type>::St10c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St10cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St10c<scalar_type, index_type>::~St10c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St10c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St10c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St10cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St10cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St10cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST10C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St10c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St10c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(3), "VOS must be 0, 1, 2, or 3");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(TC1_ > ZERO<RealT>, "TC1 must be positive");
        checks.check(TUC1_ > ZERO<RealT>, "TUC1 must be positive");
        checks.check(TOC1_ > ZERO<RealT>, "TOC1 must be positive");
        checks.check(VRmin_ < VRmax_, "VRmin must be less than VRmax");
        checks.check(VRSmin_ < VRSmax_, "VRSmin must be less than VRSmax");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Kp_ > ZERO<RealT> || (sw_on_ == ONE<RealT> && KI_ > ZERO<RealT>), "Kp must be positive, or KI when SW1 is 1");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(sw_on_ == ZERO<RealT> || (ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<St10cSignalInputs::ir>().connected() && ports_.in.template get<St10cSignalInputs::ii>().connected()), "ir and ii signals are required when KI or Kp and XL are nonzero");
        checks.check(KC_ == ZERO<RealT> || ports_.in.template get<St10cSignalInputs::ifd>().connected(), "ifd signal is required when KC is nonzero");
        checks.check(ports_.out.template get<St10cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St10cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St10cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<St10cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<St10cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<St10cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St10cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St10cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St10cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St10cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St10cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St10cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St10c<scalar_type, index_type>::initialize()
      {
        const auto VAS  = static_cast<size_t>(St10cInternalVariables::VAS);
        const auto VC   = static_cast<size_t>(St10cInternalVariables::VC);
        const auto X1   = static_cast<size_t>(St10cInternalVariables::X1);
        const auto X2   = static_cast<size_t>(St10cInternalVariables::X2);
        const auto XRS1 = static_cast<size_t>(St10cInternalVariables::XRS1);
        const auto XRS2 = static_cast<size_t>(St10cInternalVariables::XRS2);
        const auto XU1  = static_cast<size_t>(St10cInternalVariables::XU1);
        const auto XU2  = static_cast<size_t>(St10cInternalVariables::XU2);
        const auto XO1  = static_cast<size_t>(St10cInternalVariables::XO1);
        const auto XO2  = static_cast<size_t>(St10cInternalVariables::XO2);
        const auto XLIM = static_cast<size_t>(St10cInternalVariables::XLIM);
        const auto VHV2 = static_cast<size_t>(St10cInternalVariables::VHV2);
        const auto VLV2 = static_cast<size_t>(St10cInternalVariables::VLV2);
        const auto VR   = static_cast<size_t>(St10cInternalVariables::VR);
        const auto VHV3 = static_cast<size_t>(St10cInternalVariables::VHV3);
        const auto VB   = static_cast<size_t>(St10cInternalVariables::VB);
        const auto EFD  = static_cast<size_t>(St10cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "St10c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT efd{efd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<St10cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St10cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St10cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St10cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vei  = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ver  = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT ve   = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);
        const ScalarT vb   = Math::min(ve * rectifier(KC_ * ifd / ve), VbMax_);
        const ScalarT ev   = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh2  = ev + uel2_ * vuel_on_ * (Math::max(Kr_ * ev, Kr_ * vuel) / Kr_ - ev);
        const ScalarT vhv2 = vh2 + scl2_ * vscluel_on_ * (Math::max(Kr_ * vh2, Kr_ * vscluel) / Kr_ - vh2);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Kr_ * vhv2, Kr_ * voel) / Kr_ - vhv2);
        const ScalarT vlv2 = vl2 + scl2_ * vscloel_on_ * (Math::min(Kr_ * vl2, Kr_ * vscloel) / Kr_ - vl2);
        const ScalarT vas  = efd / vb;
        const ScalarT xrs2 = Kr_ * vos3_ * vs;
        const ScalarT xrs1 = Math::clamp(xrs2, -vrs2_max_, vrs2_max_);
        const ScalarT vlv3 = vas - Math::clamp(xrs1, VRSmin_, VRSmax_);
        const ScalarT so   = oel2_ * voel_on_ * Math::sigmoid(Kr_ * (vhv2 - voel));
        const ScalarT so3  = oel3_ * voel_on_ * Math::sigmoid(vlv3 - voel);
        const ScalarT su   = (ONE<RealT> - so) * uel2_ * vuel_on_ * Math::sigmoid(Kr_ * (vuel - ev));
        const ScalarT su3  = uel3_ * vuel_on_ * Math::sigmoid(vuel - vlv3);
        const ScalarT xlim = ONE<RealT> - (ONE<RealT> - so - su) * (ONE<RealT> - so3) * (ONE<RealT> - su3);
        const ScalarT er   = Kr_ * (vlv2 + (vos1_ + vos2_ * (ONE<RealT> - xlim)) * vs);
        const ScalarT x2{std::clamp(static_cast<RealT>(er), -v2_max_, v2_max_)};
        const ScalarT v2 = Math::clamp(Math::leadlag(er, x2, TC2_, TB2_), -v2_max_, v2_max_);
        const ScalarT xu2{std::clamp(static_cast<RealT>(er), -vu2_max_, vu2_max_)};
        const ScalarT xo2{std::clamp(static_cast<RealT>(er), -vo2_max_, vo2_max_)};
        const ScalarT vu2 = Math::clamp(Math::leadlag(er, xu2, TUC2_, TUB2_), -vu2_max_, vu2_max_);
        const ScalarT vo2 = Math::clamp(Math::leadlag(er, xo2, TOC2_, TOB2_), -vo2_max_, vo2_max_);

        y[VAS]  = vas;
        y[VC]   = ec;
        y[X1]   = std::clamp(static_cast<RealT>(v2), VRmin_, VRmax_);
        y[X2]   = x2;
        y[XRS1] = xrs1;
        y[XRS2] = xrs2;
        y[XU1]  = std::clamp(static_cast<RealT>(vu2), VRmin_, VRmax_);
        y[XU2]  = xu2;
        y[XO1]  = std::clamp(static_cast<RealT>(vo2), VRmin_, VRmax_);
        y[XO2]  = xo2;
        y[XLIM] = xlim;
        y[VHV2] = vhv2;
        y[VLV2] = vlv2;
        y[VR]   = vlv3;
        y[VHV3] = vlv3;
        y[VB]   = vb;
        y[EFD]  = efd_;

        ports_.in.template get<St10cSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<St10cSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<St10cSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<St10cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<St10cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<St10cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<St10cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<St10cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<St10cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<St10cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int St10c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VAS  = static_cast<size_t>(St10cInternalVariables::VAS);
        const auto VC   = static_cast<size_t>(St10cInternalVariables::VC);
        const auto X1   = static_cast<size_t>(St10cInternalVariables::X1);
        const auto X2   = static_cast<size_t>(St10cInternalVariables::X2);
        const auto XRS1 = static_cast<size_t>(St10cInternalVariables::XRS1);
        const auto XRS2 = static_cast<size_t>(St10cInternalVariables::XRS2);
        const auto XU1  = static_cast<size_t>(St10cInternalVariables::XU1);
        const auto XU2  = static_cast<size_t>(St10cInternalVariables::XU2);
        const auto XO1  = static_cast<size_t>(St10cInternalVariables::XO1);
        const auto XO2  = static_cast<size_t>(St10cInternalVariables::XO2);
        const auto XLIM = static_cast<size_t>(St10cInternalVariables::XLIM);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VAS]  = true;
        tag_[VC]   = true;
        tag_[X1]   = true;
        tag_[X2]   = true;
        tag_[XRS1] = true;
        tag_[XRS2] = true;
        tag_[XU1]  = true;
        tag_[XU2]  = true;
        tag_[XO1]  = true;
        tag_[XO2]  = true;
        tag_[XLIM] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St10c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St10c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(St10cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St10cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St10cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St10cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St10cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St10cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St10cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St10cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St10cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St10cExternalVariables::VSCLOEL);

        ws_indices_[IR]      = ports_.in.template get<St10cSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]      = ports_.in.template get<St10cSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]     = ports_.in.template get<St10cSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<St10cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<St10cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<St10cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<St10cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<St10cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<St10cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<St10cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St10c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(St10cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St10cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St10cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St10cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St10cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St10cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St10cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St10cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St10cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St10cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IR]      = ports_.in.template get<St10cSignalInputs::ir>().readSignal();
        ws[II]      = ports_.in.template get<St10cSignalInputs::ii>().readSignal();
        ws[IFD]     = ports_.in.template get<St10cSignalInputs::ifd>().readSignal();
        ws[VREF]    = ports_.in.template get<St10cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<St10cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<St10cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<St10cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<St10cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<St10cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<St10cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* St10c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St10c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VAS  = static_cast<size_t>(St10cInternalVariables::VAS);
        const auto VC   = static_cast<size_t>(St10cInternalVariables::VC);
        const auto X1   = static_cast<size_t>(St10cInternalVariables::X1);
        const auto X2   = static_cast<size_t>(St10cInternalVariables::X2);
        const auto XRS1 = static_cast<size_t>(St10cInternalVariables::XRS1);
        const auto XRS2 = static_cast<size_t>(St10cInternalVariables::XRS2);
        const auto XU1  = static_cast<size_t>(St10cInternalVariables::XU1);
        const auto XU2  = static_cast<size_t>(St10cInternalVariables::XU2);
        const auto XO1  = static_cast<size_t>(St10cInternalVariables::XO1);
        const auto XO2  = static_cast<size_t>(St10cInternalVariables::XO2);
        const auto XLIM = static_cast<size_t>(St10cInternalVariables::XLIM);
        const auto VHV2 = static_cast<size_t>(St10cInternalVariables::VHV2);
        const auto VLV2 = static_cast<size_t>(St10cInternalVariables::VLV2);
        const auto VR   = static_cast<size_t>(St10cInternalVariables::VR);
        const auto VHV3 = static_cast<size_t>(St10cInternalVariables::VHV3);
        const auto VB   = static_cast<size_t>(St10cInternalVariables::VB);
        const auto EFD  = static_cast<size_t>(St10cInternalVariables::EFD);

        const auto IR      = static_cast<size_t>(St10cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St10cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St10cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St10cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St10cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St10cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St10cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St10cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St10cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St10cExternalVariables::VSCLOEL);

        const ScalarT vas  = y[VAS];
        const ScalarT vc   = y[VC];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT xrs1 = y[XRS1];
        const ScalarT xrs2 = y[XRS2];
        const ScalarT xu1  = y[XU1];
        const ScalarT xu2  = y[XU2];
        const ScalarT xo1  = y[XO1];
        const ScalarT xo2  = y[XO2];
        const ScalarT xlim = y[XLIM];
        const ScalarT vhv2 = y[VHV2];
        const ScalarT vlv2 = y[VLV2];
        const ScalarT vr   = y[VR];
        const ScalarT vhv3 = y[VHV3];
        const ScalarT vb   = y[VB];
        const ScalarT efd  = y[EFD];

        const ScalarT vas_dot  = yp[VAS];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT xrs1_dot = yp[XRS1];
        const ScalarT xrs2_dot = yp[XRS2];
        const ScalarT xu1_dot  = yp[XU1];
        const ScalarT xu2_dot  = yp[XU2];
        const ScalarT xo1_dot  = yp[XO1];
        const ScalarT xo2_dot  = yp[XO2];
        const ScalarT xlim_dot = yp[XLIM];

        const ScalarT ir      = this->toComponentBase(ws[IR]);
        const ScalarT ii      = this->toComponentBase(ws[II]);
        const ScalarT ifd     = ws[IFD];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT ev   = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT vh2  = ev + uel2_ * vuel_on_ * (Math::max(Kr_ * ev, Kr_ * vuel) / Kr_ - ev);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Kr_ * vhv2, Kr_ * voel) / Kr_ - vhv2);
        const ScalarT er   = Kr_ * (vlv2 + (vos1_ + vos2_ * (ONE<RealT> - xlim)) * vs);
        const ScalarT es   = Kr_ * (vos3_ + vos2_ * xlim) * vs;
        const ScalarT so   = oel2_ * voel_on_ * Math::sigmoid(Kr_ * (vhv2 - voel));
        const ScalarT su   = (ONE<RealT> - so) * uel2_ * vuel_on_ * Math::sigmoid(Kr_ * (vuel - ev));
        const ScalarT v2   = Math::clamp(Math::leadlag(er, x2, TC2_, TB2_), -v2_max_, v2_max_);
        const ScalarT v1   = Math::leadlag(v2, x1, TC1_, TB1_);
        const ScalarT vrs2 = Math::clamp(Math::leadlag(es, xrs2, TC2_, TB2_), -vrs2_max_, vrs2_max_);
        const ScalarT vrs1 = Math::leadlag(vrs2, xrs1, TC1_, TB1_);
        const ScalarT vu2  = Math::clamp(Math::leadlag(er, xu2, TUC2_, TUB2_), -vu2_max_, vu2_max_);
        const ScalarT vu1  = Math::leadlag(vu2, xu1, TUC1_, TUB1_);
        const ScalarT vo2  = Math::clamp(Math::leadlag(er, xo2, TOC2_, TOB2_), -vo2_max_, vo2_max_);
        const ScalarT vo1  = Math::leadlag(vo2, xo1, TOC1_, TOB1_);
        const ScalarT vrs  = Math::clamp(vrs1, VRSmin_, VRSmax_);
        const ScalarT vh3  = vr + uel3_ * vuel_on_ * (Math::max(vr, vuel) - vr);
        const ScalarT vl3  = vhv3 + oel3_ * voel_on_ * (Math::min(vhv3, voel) - vhv3);
        const ScalarT so3  = oel3_ * voel_on_ * Math::sigmoid(vhv3 - voel);
        const ScalarT su3  = uel3_ * vuel_on_ * Math::sigmoid(vuel - vr);
        const ScalarT ver  = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei  = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ve   = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);

        f[VAS]  = -vas_dot + Math::antiwindup(vas, (vl3 + scl3_ * vscloel_on_ * (Math::min(vl3, vscloel) - vl3) + vrs - vas) / T1_, VRmin_, VRmax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[X1]   = -x1_dot + Math::antiwindup(x1, (v2 - x1) / TB1_, VRmin_, VRmax_);
        f[X2]   = -x2_dot + Math::antiwindup(x2, (er - x2) / TB2_, -v2_max_, v2_max_);
        f[XRS1] = -xrs1_dot + Math::antiwindup(xrs1, (vrs2 - xrs1) / TB1_, VRSmin_, VRSmax_);
        f[XRS2] = -xrs2_dot + Math::antiwindup(xrs2, (es - xrs2) / TB2_, -vrs2_max_, vrs2_max_);
        f[XU1]  = -xu1_dot + Math::antiwindup(xu1, (vu2 - xu1) / TUB1_, VRmin_, VRmax_);
        f[XU2]  = -xu2_dot + Math::antiwindup(xu2, (er - xu2) / TUB2_, -vu2_max_, vu2_max_);
        f[XO1]  = -xo1_dot + Math::antiwindup(xo1, (vo2 - xo1) / TOB1_, VRmin_, VRmax_);
        f[XO2]  = -xo2_dot + Math::antiwindup(xo2, (er - xo2) / TOB2_, -vo2_max_, vo2_max_);
        f[XLIM] = -xlim_dot + (ONE<RealT> - (ONE<RealT> - so - su) * (ONE<RealT> - so3) * (ONE<RealT> - su3) - xlim) / TIME_CONSTANT_MINIMUM;
        f[VHV2] = -vhv2 + vh2 + scl2_ * vscluel_on_ * (Math::max(Kr_ * vh2, Kr_ * vscluel) / Kr_ - vh2);
        f[VLV2] = -vlv2 + vl2 + scl2_ * vscloel_on_ * (Math::min(Kr_ * vl2, Kr_ * vscloel) / Kr_ - vl2);
        f[VR]   = -vr + Math::clamp(v1 + so * (vo1 - v1) + su * (vu1 - v1), VRmin_, VRmax_);
        f[VHV3] = -vhv3 + vh3 + scl3_ * vscluel_on_ * (Math::max(vh3, vscluel) - vh3);
        f[VB]   = -vb + Math::min(ve * rectifier(KC_ * ifd / ve), VbMax_);
        f[EFD]  = -efd + vas * vb;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Rectifier loading factor
       *
       * Smooth form of the three-mode commutation characteristic. Its pieces meet at the mode boundaries.
       *
       * @param[in] in Normalized field current.
       * @return Rectifier loading factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type St10c<scalar_type, index_type>::rectifier(ScalarT in)
      {
        const RealT   sqrt3 = std::numbers::sqrt3_v<RealT>;
        const RealT   in1   = static_cast<RealT>(0.25) * sqrt3;
        const RealT   in2   = static_cast<RealT>(0.75);
        const ScalarT mode1 = Math::clamp(in, ZERO<RealT>, in1);
        const ScalarT mode2 = Math::clamp(in, in1, in2);
        const ScalarT mode3 = Math::clamp(in, in2, ONE<RealT>);
        return ONE<RealT> - mode1 / sqrt3 + std::sqrt(in2 - mode2 * mode2) - in2 - sqrt3 * (mode3 - in2);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void St10c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St10c");
        const Model::ParameterReader    reader(data, "St10c");

        efd_     = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kr_     = reader.readReal(Params::Kr).value_or(Kr_);
        TC1_    = reader.readNonNegative(Params::TC1).value_or(TC1_);
        TB1_    = reader.readNonNegative(Params::TB1).value_or(TB1_);
        TC2_    = reader.readNonNegative(Params::TC2).value_or(TC2_);
        TB2_    = reader.readNonNegative(Params::TB2).value_or(TB2_);
        TUC1_   = reader.readNonNegative(Params::TUC1).value_or(TUC1_);
        TUB1_   = reader.readNonNegative(Params::TUB1).value_or(TUB1_);
        TUC2_   = reader.readNonNegative(Params::TUC2).value_or(TUC2_);
        TUB2_   = reader.readNonNegative(Params::TUB2).value_or(TUB2_);
        TOC1_   = reader.readNonNegative(Params::TOC1).value_or(TOC1_);
        TOB1_   = reader.readNonNegative(Params::TOB1).value_or(TOB1_);
        TOC2_   = reader.readNonNegative(Params::TOC2).value_or(TOC2_);
        TOB2_   = reader.readNonNegative(Params::TOB2).value_or(TOB2_);
        VRSmax_ = reader.readReal(Params::VRSmax).value_or(VRSmax_);
        VRSmin_ = reader.readReal(Params::VRSmin).value_or(VRSmin_);
        VRmax_  = reader.readReal(Params::VRmax).value_or(VRmax_);
        VRmin_  = reader.readReal(Params::VRmin).value_or(VRmin_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        KI_     = reader.readNonNegative(Params::KI).value_or(KI_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        VbMax_  = reader.readReal(Params::VbMax).value_or(VbMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St10c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St10cInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(St10cInternalVariables::VR)]; });
        monitor_->set(Variable::vas, [this]
                      { return y_.getData()[static_cast<size_t>(St10cInternalVariables::VAS)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(St10cInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St10c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St10c: Tr, TB1, TB2, TUB1, TUB2, TOB1, TOB2, and T1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St10c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || TB1_ < TIME_CONSTANT_MINIMUM || TB2_ < TIME_CONSTANT_MINIMUM || TUB1_ < TIME_CONSTANT_MINIMUM || TUB2_ < TIME_CONSTANT_MINIMUM || TOB1_ < TIME_CONSTANT_MINIMUM || TOB2_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_   = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        TB1_  = std::max(TB1_, TIME_CONSTANT_MINIMUM);
        TB2_  = std::max(TB2_, TIME_CONSTANT_MINIMUM);
        TUB1_ = std::max(TUB1_, TIME_CONSTANT_MINIMUM);
        TUB2_ = std::max(TUB2_, TIME_CONSTANT_MINIMUM);
        TOB1_ = std::max(TOB1_, TIME_CONSTANT_MINIMUM);
        TOB2_ = std::max(TOB2_, TIME_CONSTANT_MINIMUM);
        T1_   = std::max(T1_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(3))
        {
          vos3_ = ONE<RealT>;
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
        v2_max_           = (VRmax_ - VRmin_) * TB1_ / TC1_;
        vrs2_max_         = (VRSmax_ - VRSmin_) * TB1_ / TC1_;
        vu2_max_          = (VRmax_ - VRmin_) * TUB1_ / TUC1_;
        vo2_max_          = (VRmax_ - VRmin_) * TOB1_ / TOC1_;
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = KI_ + kp_re_ * XL_;
        ki_im_            = kp_im_ * XL_;
        if (SW1_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St10c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St10c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
