/**
 * @file St9cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST9C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ST9C/St9c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST9C/St9cData.hpp>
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
       * @brief Construct a ST9C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St9c<scalar_type, index_type>::St9c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St9cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St9c<scalar_type, index_type>::~St9c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St9c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St9c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St9cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St9cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St9cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST9C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St9c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St9c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kas_ > ZERO<RealT>, "Kas must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Kp_ > ZERO<RealT> || (sw_on_ == ONE<RealT> && Ki_ > ZERO<RealT>), "Kp must be positive, or Ki when SW1 is 1");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(sw_on_ == ZERO<RealT> || (ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<St9cSignalInputs::ir>().connected() && ports_.in.template get<St9cSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<St9cSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<St9cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St9cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St9cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<St9cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<St9cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<St9cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St9cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St9cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St9cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St9cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St9cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St9cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St9c<scalar_type, index_type>::initialize()
      {
        const auto VAS  = static_cast<size_t>(St9cInternalVariables::VAS);
        const auto VC   = static_cast<size_t>(St9cInternalVariables::VC);
        const auto XI   = static_cast<size_t>(St9cInternalVariables::XI);
        const auto XD   = static_cast<size_t>(St9cInternalVariables::XD);
        const auto VSUM = static_cast<size_t>(St9cInternalVariables::VSUM);
        const auto VB   = static_cast<size_t>(St9cInternalVariables::VB);
        const auto EFD  = static_cast<size_t>(St9cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "St9c: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<St9cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St9cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St9cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St9cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT ve  = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);
        const ScalarT vb  = Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        const ScalarT vas = efd / vb;
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT ua  = Ka_ * ev;
        const ScalarT vh  = ua + uel2_ * vuel_on_ * (Math::max(ua, vuel) - ua);
        const ScalarT vlv = vas / Kas_;

        y[VAS]  = vas;
        y[VC]   = ec;
        y[XI]   = vlv;
        y[XD]   = ec;
        y[VSUM] = vlv + vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        y[VB]   = vb;
        y[EFD]  = efd_;

        ports_.in.template get<St9cSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<St9cSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<St9cSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<St9cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<St9cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<St9cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<St9cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<St9cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<St9cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<St9cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int St9c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VAS = static_cast<size_t>(St9cInternalVariables::VAS);
        const auto VC  = static_cast<size_t>(St9cInternalVariables::VC);
        const auto XI  = static_cast<size_t>(St9cInternalVariables::XI);
        const auto XD  = static_cast<size_t>(St9cInternalVariables::XD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VAS] = true;
        tag_[VC]  = true;
        tag_[XI]  = true;
        tag_[XD]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St9c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St9c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(St9cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St9cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St9cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St9cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St9cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St9cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St9cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St9cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St9cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St9cExternalVariables::VSCLOEL);

        ws_indices_[IR]      = ports_.in.template get<St9cSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]      = ports_.in.template get<St9cSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]     = ports_.in.template get<St9cSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<St9cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<St9cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<St9cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<St9cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<St9cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<St9cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<St9cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St9c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(St9cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St9cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St9cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St9cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St9cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St9cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St9cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St9cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St9cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St9cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IR]      = ports_.in.template get<St9cSignalInputs::ir>().readSignal();
        ws[II]      = ports_.in.template get<St9cSignalInputs::ii>().readSignal();
        ws[IFD]     = ports_.in.template get<St9cSignalInputs::ifd>().readSignal();
        ws[VREF]    = ports_.in.template get<St9cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<St9cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<St9cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<St9cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<St9cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<St9cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<St9cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* St9c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St9c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VAS  = static_cast<size_t>(St9cInternalVariables::VAS);
        const auto VC   = static_cast<size_t>(St9cInternalVariables::VC);
        const auto XI   = static_cast<size_t>(St9cInternalVariables::XI);
        const auto XD   = static_cast<size_t>(St9cInternalVariables::XD);
        const auto VSUM = static_cast<size_t>(St9cInternalVariables::VSUM);
        const auto VB   = static_cast<size_t>(St9cInternalVariables::VB);
        const auto EFD  = static_cast<size_t>(St9cInternalVariables::EFD);

        const auto IR      = static_cast<size_t>(St9cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St9cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St9cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St9cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St9cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St9cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St9cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St9cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St9cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St9cExternalVariables::VSCLOEL);

        const ScalarT vas  = y[VAS];
        const ScalarT vc   = y[VC];
        const ScalarT xi   = y[XI];
        const ScalarT xd   = y[XD];
        const ScalarT vsum = y[VSUM];
        const ScalarT vb   = y[VB];
        const ScalarT efd  = y[EFD];

        const ScalarT vas_dot = yp[VAS];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xd_dot  = yp[XD];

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

        const ScalarT vd  = Tcd_ / Tbd_ * (vc - xd);
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - (vd - Math::clamp(vd, -Za_, Za_));
        const ScalarT ua  = Ka_ * ev;
        const ScalarT vh  = ua + uel2_ * vuel_on_ * (Math::max(ua, vuel) - ua);
        const ScalarT kb  = Math::min(Ku_ * (vsum - xi - ua), ONE<RealT>);
        const ScalarT vr  = Math::clamp(vsum, Vrmin_, Vrmax_);
        const ScalarT vl  = vr + oel2_ * voel_on_ * (Math::min(vr, voel) - vr);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ve  = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);

        f[VAS]  = -vas_dot + (Kas_ * vlv - vas) / Tas_;
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XI]   = -xi_dot + (kb / Tauel_ + (ONE<RealT> - kb) / Ta_) * (vlv - xi);
        f[XD]   = -xd_dot + (vc - xd) / Tbd_;
        f[VSUM] = -vsum + xi + vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        f[VB]   = -vb + Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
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
      __attribute__((always_inline)) inline scalar_type St9c<scalar_type, index_type>::rectifier(ScalarT in)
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
      void St9c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St9c");
        const Model::ParameterReader    reader(data, "St9c");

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

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        OEL_       = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_       = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_       = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_       = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tcd_       = reader.readNonNegative(Params::Tcd).value_or(Tcd_);
        Tbd_       = reader.readNonNegative(Params::Tbd).value_or(Tbd_);
        Za_        = reader.readNonNegative(Params::Za).value_or(Za_);
        Ka_        = reader.readReal(Params::Ka).value_or(Ka_);
        Ku_        = reader.readNonNegative(Params::Ku).value_or(Ku_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tauel_     = reader.readNonNegative(Params::Tauel).value_or(Tauel_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kas_       = reader.readReal(Params::Kas).value_or(Kas_);
        Tas_       = reader.readNonNegative(Params::Tas).value_or(Tas_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St9c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St9cInternalVariables::EFD)]; });
        monitor_->set(Variable::vas, [this]
                      { return y_.getData()[static_cast<size_t>(St9cInternalVariables::VAS)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(St9cInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St9c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St9c: Tr, Tbd, Ta, Tauel, and Tas below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St9c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tbd_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tauel_ < TIME_CONSTANT_MINIMUM || Tas_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_    = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tbd_   = std::max(Tbd_, TIME_CONSTANT_MINIMUM);
        Ta_    = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tauel_ = std::max(Tauel_, TIME_CONSTANT_MINIMUM);
        Tas_   = std::max(Tas_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (SCL_ < static_cast<IdxT>(2))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = Ki_ + kp_re_ * Xl_;
        ki_im_            = kp_im_ * Xl_;
        if (SW1_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St9c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St9c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
