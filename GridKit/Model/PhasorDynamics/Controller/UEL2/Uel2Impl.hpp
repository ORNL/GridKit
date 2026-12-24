/**
 * @file Uel2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the UEL2 limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2/Uel2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2/Uel2Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a UEL2 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Uel2<scalar_type, index_type>::Uel2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Uel2InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Uel2<scalar_type, index_type>::~Uel2()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Uel2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Uel2<scalar_type, index_type>::allocate()
      {
        const auto VUEL = static_cast<size_t>(Uel2InternalVariables::VUEL);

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

        const auto signal_size = Utilities::enum_size<Uel2ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Uel2SignalOutputs::vuel>())
        {
          port.link(&y[VUEL], &(this->getVariableIndex(static_cast<IdxT>(VUEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the UEL2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Uel2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Uel2");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(K1_ >= static_cast<IdxT>(0) && K1_ <= static_cast<IdxT>(2), "K1 must be 0, 1, or 2");
        checks.check(K2_ >= static_cast<IdxT>(0) && K2_ <= static_cast<IdxT>(2), "K2 must be 0, 1, or 2");
        checks.check(Qquad_ == static_cast<IdxT>(0), "Qquad must be 0");
        checks.check(Kul_ > ZERO<RealT> || Kui_ > ZERO<RealT>, "Kul and Kui must not both be zero");
        checks.check(Vuimin_ < Vuimax_, "Vuimin must be less than Vuimax");
        checks.check(VULmin_ < VULmax_, "VULmin must be less than VULmax");
        checks.check(P0_ >= ZERO<RealT>, "P0 must be nonnegative");
        checks.check(P0_ < P1_ && P1_ < P2_ && P2_ < P3_ && P3_ < P4_ && P4_ < P5_ && P5_ < P6_ && P6_ < P7_ && P7_ < P8_ && P8_ < P9_ && P9_ < P10_, "P0 to P10 must be strictly increasing up to the last used point");
        checks.check(Kuf_ == ZERO<RealT> || ports_.in.template get<Uel2SignalInputs::vf>().connected(), "vf signal is required when Kuf is nonzero");
        checks.check(Kfb_ == ZERO<RealT> || ports_.in.template get<Uel2SignalInputs::vfb>().connected(), "vfb signal is required when Kfb is nonzero");
        checks.check(ports_.out.template get<Uel2SignalOutputs::vuel>().connected(), "vuel output signal must be assigned");
        checks.check(ports_.in.template get<Uel2SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Uel2SignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Uel2SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Uel2SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Uel2SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Uel2SignalInputs::vf>("vf");
        check_attached_signal.template operator()<Uel2SignalInputs::vfb>("vfb");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Uel2<scalar_type, index_type>::initialize()
      {
        const auto XUI  = static_cast<size_t>(Uel2InternalVariables::XUI);
        const auto X1   = static_cast<size_t>(Uel2InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Uel2InternalVariables::X2);
        const auto QTF  = static_cast<size_t>(Uel2InternalVariables::QTF);
        const auto VTF  = static_cast<size_t>(Uel2InternalVariables::VTF);
        const auto PN   = static_cast<size_t>(Uel2InternalVariables::PN);
        const auto XFB  = static_cast<size_t>(Uel2InternalVariables::XFB);
        const auto PABS = static_cast<size_t>(Uel2InternalVariables::PABS);
        const auto QN   = static_cast<size_t>(Uel2InternalVariables::QN);
        const auto EU   = static_cast<size_t>(Uel2InternalVariables::EU);
        const auto VUI  = static_cast<size_t>(Uel2InternalVariables::VUI);
        const auto VUEL = static_cast<size_t>(Uel2InternalVariables::VUEL);

        if (!this->verifyAndLog())
        {
          Log::error() << "Uel2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vf{vf_};
        const ScalarT vfb{vfb_};

        const ScalarT qt   = vti * ir - vtr * ii;
        const ScalarT u    = Math::max(ec, umin_);
        const ScalarT du1  = u - ONE<RealT>;
        const ScalarT du2  = u * u - ONE<RealT>;
        const ScalarT d1   = ONE<RealT> + k11_ * du1 + k12_ * du2;
        const ScalarT pt   = vtr * ir + vti * ii;
        const ScalarT pn   = pt / d1;
        const ScalarT pabs = Math::ramp(pn) + Math::ramp(-pn);
        const ScalarT qn   = limitCurve(pabs);
        const ScalarT f2   = ONE<RealT> + k21_ * du1 + k22_ * du2;
        const ScalarT eu   = f2 * qn - qt - Kuf_ * vf;

        // Distance below a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};
        ScalarT       integral{ZERO<RealT>};
        if (Kui_ > ZERO<RealT>)
        {
          integral = std::min(Vuimin_, static_cast<RealT>(Vuimin_ - closed - Kul_ * eu));
        }

        const ScalarT upi = Kul_ * eu + integral;
        const ScalarT vui = Math::clamp(upi, Vuimin_, Vuimax_);
        const ScalarT vs  = vui + Kfb_ * vfb;

        y[XUI]  = integral;
        y[X1]   = vs;
        y[X2]   = vs;
        y[QTF]  = qt;
        y[VTF]  = ec;
        y[PN]   = pn;
        y[XFB]  = vfb;
        y[PABS] = pabs;
        y[QN]   = qn;
        y[EU]   = eu;
        y[VUI]  = vui;
        y[VUEL] = vuel_;

        ports_.in.template get<Uel2SignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Uel2SignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Uel2SignalInputs::vf>().writeValue(ScalarT{vf_});
        ports_.in.template get<Uel2SignalInputs::vfb>().writeValue(ScalarT{vfb_});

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
      int Uel2<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XUI = static_cast<size_t>(Uel2InternalVariables::XUI);
        const auto X1  = static_cast<size_t>(Uel2InternalVariables::X1);
        const auto X2  = static_cast<size_t>(Uel2InternalVariables::X2);
        const auto QTF = static_cast<size_t>(Uel2InternalVariables::QTF);
        const auto VTF = static_cast<size_t>(Uel2InternalVariables::VTF);
        const auto PN  = static_cast<size_t>(Uel2InternalVariables::PN);
        const auto XFB = static_cast<size_t>(Uel2InternalVariables::XFB);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XUI] = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[QTF] = true;
        tag_[VTF] = true;
        tag_[PN]  = true;
        tag_[XFB] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Uel2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Uel2<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR  = static_cast<size_t>(Uel2ExternalVariables::IR);
        const auto II  = static_cast<size_t>(Uel2ExternalVariables::II);
        const auto VF  = static_cast<size_t>(Uel2ExternalVariables::VF);
        const auto VFB = static_cast<size_t>(Uel2ExternalVariables::VFB);

        ws_indices_[IR]  = ports_.in.template get<Uel2SignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]  = ports_.in.template get<Uel2SignalInputs::ii>().signalVariableIndex();
        ws_indices_[VF]  = ports_.in.template get<Uel2SignalInputs::vf>().signalVariableIndex();
        ws_indices_[VFB] = ports_.in.template get<Uel2SignalInputs::vfb>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Uel2<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR  = static_cast<size_t>(Uel2ExternalVariables::IR);
        const auto II  = static_cast<size_t>(Uel2ExternalVariables::II);
        const auto VF  = static_cast<size_t>(Uel2ExternalVariables::VF);
        const auto VFB = static_cast<size_t>(Uel2ExternalVariables::VFB);

        auto* ws = ws_.getData();

        ws[IR]  = ports_.in.template get<Uel2SignalInputs::ir>().readSignal();
        ws[II]  = ports_.in.template get<Uel2SignalInputs::ii>().readSignal();
        ws[VF]  = ports_.in.template get<Uel2SignalInputs::vf>().readSignal();
        ws[VFB] = ports_.in.template get<Uel2SignalInputs::vfb>().readSignal();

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
      const Model::VariableMonitorBase* Uel2<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Uel2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XUI  = static_cast<size_t>(Uel2InternalVariables::XUI);
        const auto X1   = static_cast<size_t>(Uel2InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Uel2InternalVariables::X2);
        const auto QTF  = static_cast<size_t>(Uel2InternalVariables::QTF);
        const auto VTF  = static_cast<size_t>(Uel2InternalVariables::VTF);
        const auto PN   = static_cast<size_t>(Uel2InternalVariables::PN);
        const auto XFB  = static_cast<size_t>(Uel2InternalVariables::XFB);
        const auto PABS = static_cast<size_t>(Uel2InternalVariables::PABS);
        const auto QN   = static_cast<size_t>(Uel2InternalVariables::QN);
        const auto EU   = static_cast<size_t>(Uel2InternalVariables::EU);
        const auto VUI  = static_cast<size_t>(Uel2InternalVariables::VUI);
        const auto VUEL = static_cast<size_t>(Uel2InternalVariables::VUEL);

        const auto IR  = static_cast<size_t>(Uel2ExternalVariables::IR);
        const auto II  = static_cast<size_t>(Uel2ExternalVariables::II);
        const auto VF  = static_cast<size_t>(Uel2ExternalVariables::VF);
        const auto VFB = static_cast<size_t>(Uel2ExternalVariables::VFB);

        const ScalarT xui  = y[XUI];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT qtf  = y[QTF];
        const ScalarT vtf  = y[VTF];
        const ScalarT pn   = y[PN];
        const ScalarT xfb  = y[XFB];
        const ScalarT pabs = y[PABS];
        const ScalarT qn   = y[QN];
        const ScalarT eu   = y[EU];
        const ScalarT vui  = y[VUI];
        const ScalarT vuel = y[VUEL];

        const ScalarT xui_dot = yp[XUI];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT qtf_dot = yp[QTF];
        const ScalarT vtf_dot = yp[VTF];
        const ScalarT pn_dot  = yp[PN];
        const ScalarT xfb_dot = yp[XFB];

        const ScalarT ir  = this->toComponentBase(ws[IR]);
        const ScalarT ii  = this->toComponentBase(ws[II]);
        const ScalarT vf  = ws[VF];
        const ScalarT vfb = ws[VFB];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT pt  = vtr * ir + vti * ii;
        const ScalarT qt  = vti * ir - vtr * ii;
        const ScalarT u   = Math::max(vtf, umin_);
        const ScalarT du1 = u - ONE<RealT>;
        const ScalarT du2 = u * u - ONE<RealT>;
        const ScalarT d1  = ONE<RealT> + k11_ * du1 + k12_ * du2;
        const ScalarT f2  = ONE<RealT> + k21_ * du1 + k22_ * du2;
        const ScalarT upi = Kul_ * eu + xui;
        const ScalarT vs  = vui + Kfb_ * xfb;
        const ScalarT vl1 = Math::leadlag(vs, x1, Tu1_, Tu2_);

        f[XUI]  = -xui_dot + Kui_ * Math::antiwindup(upi, eu, Vuimin_, Vuimax_);
        f[X1]   = -x1_dot + (vs - x1) / Tu2_;
        f[X2]   = -x2_dot + (vl1 - x2) / Tu4_;
        f[QTF]  = -qtf_dot + (qt - qtf) / Tuq_;
        f[VTF]  = -vtf_dot + (ec - vtf) / Tuv_;
        f[PN]   = -pn_dot + (pt / d1 - pn) / Tup_;
        f[XFB]  = -xfb_dot + (vfb - xfb) / TuL_;
        f[PABS] = -pabs + Math::ramp(pn) + Math::ramp(-pn);
        f[QN]   = -qn + limitCurve(pabs);
        f[EU]   = -eu + f2 * qn - qtf - Kuf_ * vf;
        f[VUI]  = -vui + Math::clamp(upi, Vuimin_, Vuimax_);
        f[VUEL] = -vuel + Math::clamp(Math::leadlag(vl1, x2, Tu3_, Tu4_), VULmin_, VULmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Reactive-power limit of the characteristic
       *
       * @param[in] power Magnitude of the normalized active power.
       * @return Normalized reactive-power limit.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Uel2<scalar_type, index_type>::limitCurve(ScalarT power) const
      {
        return Q0_
               + Math::linseg(power, P0_, P1_, Q1_ - Q0_)
               + Math::linseg(power, P1_, P2_, Q2_ - Q1_)
               + Math::linseg(power, P2_, P3_, Q3_ - Q2_)
               + Math::linseg(power, P3_, P4_, Q4_ - Q3_)
               + Math::linseg(power, P4_, P5_, Q5_ - Q4_)
               + Math::linseg(power, P5_, P6_, Q6_ - Q5_)
               + Math::linseg(power, P6_, P7_, Q7_ - Q6_)
               + Math::linseg(power, P7_, P8_, Q8_ - Q7_)
               + Math::linseg(power, P8_, P9_, Q9_ - Q8_)
               + Math::linseg(power, P9_, P10_, Q10_ - Q9_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Uel2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Uel2");
        const Model::ParameterReader    reader(data, "Uel2");

        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vf_   = initial_values.readReal(InitialValue::vf).value_or(vf_);
        vfb_  = initial_values.readReal(InitialValue::vfb).value_or(vfb_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        K1_     = reader.readInteger(Params::K1).value_or(K1_);
        K2_     = reader.readInteger(Params::K2).value_or(K2_);
        Qquad_  = reader.readInteger(Params::Qquad).value_or(Qquad_);
        Tuv_    = reader.readNonNegative(Params::Tuv).value_or(Tuv_);
        Tup_    = reader.readNonNegative(Params::Tup).value_or(Tup_);
        Tuq_    = reader.readNonNegative(Params::Tuq).value_or(Tuq_);
        Kui_    = reader.readNonNegative(Params::Kui).value_or(Kui_);
        Kul_    = reader.readNonNegative(Params::Kul).value_or(Kul_);
        Vuimax_ = reader.readReal(Params::Vuimax).value_or(Vuimax_);
        Vuimin_ = reader.readReal(Params::Vuimin).value_or(Vuimin_);
        Kuf_    = reader.readReal(Params::Kuf).value_or(Kuf_);
        Kfb_    = reader.readReal(Params::Kfb).value_or(Kfb_);
        TuL_    = reader.readNonNegative(Params::TuL).value_or(TuL_);
        Tu1_    = reader.readNonNegative(Params::Tu1).value_or(Tu1_);
        Tu2_    = reader.readNonNegative(Params::Tu2).value_or(Tu2_);
        Tu3_    = reader.readNonNegative(Params::Tu3).value_or(Tu3_);
        Tu4_    = reader.readNonNegative(Params::Tu4).value_or(Tu4_);
        P0_     = reader.readReal(Params::P0).value_or(P0_);
        Q0_     = reader.readReal(Params::Q0).value_or(Q0_);
        P1_     = reader.readReal(Params::P1).value_or(P1_);
        Q1_     = reader.readReal(Params::Q1).value_or(Q1_);
        P2_     = reader.readReal(Params::P2).value_or(P2_);
        Q2_     = reader.readReal(Params::Q2).value_or(Q2_);
        P3_     = reader.readReal(Params::P3).value_or(P3_);
        Q3_     = reader.readReal(Params::Q3).value_or(Q3_);
        P4_     = reader.readReal(Params::P4).value_or(P4_);
        Q4_     = reader.readReal(Params::Q4).value_or(Q4_);
        P5_     = reader.readReal(Params::P5).value_or(P5_);
        Q5_     = reader.readReal(Params::Q5).value_or(Q5_);
        P6_     = reader.readReal(Params::P6).value_or(P6_);
        Q6_     = reader.readReal(Params::Q6).value_or(Q6_);
        P7_     = reader.readReal(Params::P7).value_or(P7_);
        Q7_     = reader.readReal(Params::Q7).value_or(Q7_);
        P8_     = reader.readReal(Params::P8).value_or(P8_);
        Q8_     = reader.readReal(Params::Q8).value_or(Q8_);
        P9_     = reader.readReal(Params::P9).value_or(P9_);
        Q9_     = reader.readReal(Params::Q9).value_or(Q9_);
        P10_    = reader.readReal(Params::P10).value_or(P10_);
        Q10_    = reader.readReal(Params::Q10).value_or(Q10_);
        VULmax_ = reader.readReal(Params::VULmax).value_or(VULmax_);
        VULmin_ = reader.readReal(Params::VULmin).value_or(VULmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Uel2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vuel, [this]
                      { return y_.getData()[static_cast<size_t>(Uel2InternalVariables::VUEL)]; });
        monitor_->set(Variable::eu, [this]
                      { return y_.getData()[static_cast<size_t>(Uel2InternalVariables::EU)]; });
        monitor_->set(Variable::vui, [this]
                      { return y_.getData()[static_cast<size_t>(Uel2InternalVariables::VUI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Uel2<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Uel2: Tuv, Tup, Tuq, TuL, Tu2, and Tu4 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Uel2<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tuv_ < TIME_CONSTANT_MINIMUM || Tup_ < TIME_CONSTANT_MINIMUM || Tuq_ < TIME_CONSTANT_MINIMUM || TuL_ < TIME_CONSTANT_MINIMUM || Tu2_ < TIME_CONSTANT_MINIMUM || Tu4_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tuv_ = std::max(Tuv_, TIME_CONSTANT_MINIMUM);
        Tup_ = std::max(Tup_, TIME_CONSTANT_MINIMUM);
        Tuq_ = std::max(Tuq_, TIME_CONSTANT_MINIMUM);
        TuL_ = std::max(TuL_, TIME_CONSTANT_MINIMUM);
        Tu2_ = std::max(Tu2_, TIME_CONSTANT_MINIMUM);
        Tu4_ = std::max(Tu4_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        umin_ = static_cast<RealT>(0.01);

        // Trailing all-zero points extend the characteristic at its last value
        RealT* const p[]  = {&P0_, &P1_, &P2_, &P3_, &P4_, &P5_, &P6_, &P7_, &P8_, &P9_, &P10_};
        RealT* const q[]  = {&Q0_, &Q1_, &Q2_, &Q3_, &Q4_, &Q5_, &Q6_, &Q7_, &Q8_, &Q9_, &Q10_};
        size_t       last = 10;
        while (last > 0 && *p[last] == ZERO<RealT> && *q[last] == ZERO<RealT>)
        {
          --last;
        }
        for (size_t k = last + 1; k <= 10; ++k)
        {
          *p[k] = *p[k - 1] + ONE<RealT>;
          *q[k] = *q[k - 1];
        }
        if (K1_ == static_cast<IdxT>(1))
        {
          k11_ = ONE<RealT>;
        }
        if (K1_ == static_cast<IdxT>(2))
        {
          k12_ = ONE<RealT>;
        }
        if (K2_ == static_cast<IdxT>(1))
        {
          k21_ = ONE<RealT>;
        }
        if (K2_ == static_cast<IdxT>(2))
        {
          k22_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Uel2<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Uel2<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
