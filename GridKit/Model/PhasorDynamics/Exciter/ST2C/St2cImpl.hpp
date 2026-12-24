/**
 * @file St2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST2C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ST2C/St2c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST2C/St2cData.hpp>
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
       * @brief Construct a ST2C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St2c<scalar_type, index_type>::St2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St2cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St2c<scalar_type, index_type>::~St2c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St2cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St2cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St2cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST2C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St2c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kpr_ > ZERO<RealT>, "Kpr must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vpidmin_ < Vpidmax_, "Vpidmin must be less than Vpidmax");
        checks.check(Efdmax_ > ZERO<RealT>, "Efdmax must be positive");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check((ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<St2cSignalInputs::ir>().connected() && ports_.in.template get<St2cSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<St2cSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<St2cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St2cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St2cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<St2cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<St2cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<St2cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St2cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St2cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St2cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St2cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St2cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St2cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(St2cInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(St2cInternalVariables::VC);
        const auto VR  = static_cast<size_t>(St2cInternalVariables::VR);
        const auto XF  = static_cast<size_t>(St2cInternalVariables::XF);
        const auto XI  = static_cast<size_t>(St2cInternalVariables::XI);
        const auto VPI = static_cast<size_t>(St2cInternalVariables::VPI);
        const auto VX  = static_cast<size_t>(St2cInternalVariables::VX);
        const auto VB  = static_cast<size_t>(St2cInternalVariables::VB);

        if (!this->verifyAndLog())
        {
          Log::error() << "St2c: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<St2cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St2cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St2cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St2cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);
        const ScalarT vb  = Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh  = ev + uel2_ * vuel_on_ * (Math::max(gate_gain_ * ev, gate_gain_ * vuel) / gate_gain_ - ev);
        const ScalarT vx  = ec + vh + scl2_ * vscluel_on_ * (Math::max(gate_gain_ * vh, gate_gain_ * vscluel) / gate_gain_ - vh);
        const ScalarT vr  = Ke_ * efd / vb;
        const ScalarT vpi = vr / Ka_;
        const ScalarT vhv = vx - ec;
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(gate_gain_ * vhv, gate_gain_ * voel) / gate_gain_ - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(gate_gain_ * vl, gate_gain_ * vscloel) / gate_gain_ - vl);

        y[EFD] = efd_;
        y[VC]  = ec;
        y[VR]  = vr;
        y[XF]  = efd;
        y[XI]  = vpi - Kpr_ * vlv;
        y[VPI] = vpi;
        y[VX]  = vx;
        y[VB]  = vb;

        ports_.in.template get<St2cSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<St2cSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<St2cSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<St2cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<St2cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<St2cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<St2cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<St2cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<St2cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<St2cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int St2c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(St2cInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(St2cInternalVariables::VC);
        const auto VR  = static_cast<size_t>(St2cInternalVariables::VR);
        const auto XF  = static_cast<size_t>(St2cInternalVariables::XF);
        const auto XI  = static_cast<size_t>(St2cInternalVariables::XI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XF]  = true;
        tag_[XI]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(St2cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St2cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St2cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St2cExternalVariables::VSCLOEL);

        ws_indices_[IR]      = ports_.in.template get<St2cSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]      = ports_.in.template get<St2cSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]     = ports_.in.template get<St2cSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<St2cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<St2cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<St2cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<St2cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<St2cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<St2cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<St2cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St2c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(St2cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St2cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St2cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St2cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IR]      = ports_.in.template get<St2cSignalInputs::ir>().readSignal();
        ws[II]      = ports_.in.template get<St2cSignalInputs::ii>().readSignal();
        ws[IFD]     = ports_.in.template get<St2cSignalInputs::ifd>().readSignal();
        ws[VREF]    = ports_.in.template get<St2cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<St2cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<St2cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<St2cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<St2cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<St2cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<St2cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* St2c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(St2cInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(St2cInternalVariables::VC);
        const auto VR  = static_cast<size_t>(St2cInternalVariables::VR);
        const auto XF  = static_cast<size_t>(St2cInternalVariables::XF);
        const auto XI  = static_cast<size_t>(St2cInternalVariables::XI);
        const auto VPI = static_cast<size_t>(St2cInternalVariables::VPI);
        const auto VX  = static_cast<size_t>(St2cInternalVariables::VX);
        const auto VB  = static_cast<size_t>(St2cInternalVariables::VB);

        const auto IR      = static_cast<size_t>(St2cExternalVariables::IR);
        const auto II      = static_cast<size_t>(St2cExternalVariables::II);
        const auto IFD     = static_cast<size_t>(St2cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St2cExternalVariables::VSCLOEL);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xf  = y[XF];
        const ScalarT xi  = y[XI];
        const ScalarT vpi = y[VPI];
        const ScalarT vx  = y[VX];
        const ScalarT vb  = y[VB];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT xi_dot  = yp[XI];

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

        const ScalarT vf  = Kf_ / Tf_ * (efd - xf);
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        const ScalarT vh  = ev + uel2_ * vuel_on_ * (Math::max(gate_gain_ * ev, gate_gain_ * vuel) / gate_gain_ - ev);
        const ScalarT vhv = vx - vc;
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(gate_gain_ * vhv, gate_gain_ * voel) / gate_gain_ - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(gate_gain_ * vl, gate_gain_ * vscloel) / gate_gain_ - vl);
        const ScalarT upi = Kpr_ * vlv + xi;
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);

        f[EFD] = -efd_dot + Math::antiwindup(efd, (vr * vb - Ke_ * efd) / Te_, ZERO<RealT>, Efdmax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * vpi - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]  = -xf_dot + (efd - xf) / Tf_;
        f[XI]  = -xi_dot + Math::antiwindup(upi, Kir_ * vlv, Vpidmin_, Vpidmax_);
        f[VPI] = -vpi + Math::clamp(upi, Vpidmin_, Vpidmax_);
        f[VX]  = -vx + vc + vh + scl2_ * vscluel_on_ * (Math::max(gate_gain_ * vh, gate_gain_ * vscluel) / gate_gain_ - vh);
        f[VB]  = -vb + Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);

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
      __attribute__((always_inline)) inline scalar_type St2c<scalar_type, index_type>::rectifier(ScalarT in)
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
      void St2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St2c");
        const Model::ParameterReader    reader(data, "St2c");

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
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_        = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_        = reader.readReal(Params::Ke).value_or(Ke_);
        Te_        = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_        = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_        = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Efdmax_    = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);
        Kpr_       = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_       = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Vpidmax_   = reader.readReal(Params::Vpidmax).value_or(Vpidmax_);
        Vpidmin_   = reader.readReal(Params::Vpidmin).value_or(Vpidmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St2cInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(St2cInternalVariables::VR)]; });
        monitor_->set(Variable::vpi, [this]
                      { return y_.getData()[static_cast<size_t>(St2cInternalVariables::VPI)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(St2cInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St2c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St2c: Tr, Ta, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St2c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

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
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        gate_gain_        = Ka_ * Kpr_;
        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = Ki_ + kp_re_ * Xl_;
        ki_im_            = kp_im_ * Xl_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St2c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St2c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
