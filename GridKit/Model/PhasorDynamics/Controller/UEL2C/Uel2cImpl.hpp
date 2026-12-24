/**
 * @file Uel2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the UEL2C limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2C/Uel2c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL2C/Uel2cData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a UEL2C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Uel2c<scalar_type, index_type>::Uel2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Uel2cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Uel2cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Uel2cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Uel2c<scalar_type, index_type>::~Uel2c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Uel2cSignalOutputs::vuel>())
        {
          port.link(&y[VUEL], &indices[VUEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the UEL2C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Uel2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Uel2c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(K1_ >= static_cast<IdxT>(0) && K1_ <= static_cast<IdxT>(2), "K1 must be 0, 1, or 2");
        checks.check(K2_ >= static_cast<IdxT>(0) && K2_ <= static_cast<IdxT>(2), "K2 must be 0, 1, or 2");
        checks.check(SW1_ == static_cast<IdxT>(1) || SW1_ == static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Vbias_ > ZERO<RealT> && Vbias_ <= ONE<RealT>, "Vbias must be positive and at most 1");
        checks.check(Kfix_ > ZERO<RealT> && Xq_ > ZERO<RealT>, "Kfix and Xq must be positive");
        checks.check(Kul_ > ZERO<RealT> || Kui_ > ZERO<RealT>, "Kul and Kui must not both be zero");
        checks.check(Vuimin_ < Vuimax_, "Vuimin must be less than Vuimax");
        checks.check(VUELmin1_ < VUELmax1_, "VUELmin1 must be less than VUELmax1");
        checks.check(VUELmin2_ < VUELmax2_, "VUELmin2 must be less than VUELmax2");
        checks.check(P0_ >= ZERO<RealT>, "P0 must be nonnegative");
        checks.check(P0_ < P1_ && P1_ < P2_ && P2_ < P3_ && P3_ < P4_ && P4_ < P5_ && P5_ < P6_ && P6_ < P7_ && P7_ < P8_ && P8_ < P9_, "P0 to P9 must be strictly increasing up to the last used point");
        checks.check(Kuf_ == ZERO<RealT> || ports_.in.template get<Uel2cSignalInputs::vf>().connected(), "vf signal is required when Kuf is nonzero");
        checks.check(Kfb_ == ZERO<RealT> || ports_.in.template get<Uel2cSignalInputs::vfb>().connected(), "vfb signal is required when Kfb is nonzero");
        checks.check(ports_.out.template get<Uel2cSignalOutputs::vuel>().connected(), "vuel output signal must be assigned");
        checks.check(ports_.in.template get<Uel2cSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Uel2cSignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Uel2c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vf{vf_};
        const ScalarT vfb{vfb_};

        const ScalarT qt   = vti * ir - vtr * ii;
        const ScalarT ub   = Math::max(ec, ONE<RealT>) + Math::min(ec / Vbias_, ONE<RealT>) - ONE<RealT>;
        const ScalarT u    = Math::max(ub, umin_);
        const ScalarT du1  = u - ONE<RealT>;
        const ScalarT du2  = u * u - ONE<RealT>;
        const ScalarT d1   = ONE<RealT> + k11_ * du1 + k12_ * du2;
        const ScalarT pt   = vtr * ir + vti * ii;
        const ScalarT pn   = pt / d1;
        const ScalarT pabs = Math::ramp(pn) + Math::ramp(-pn);
        const ScalarT qn   = limitCurve(pabs);
        const ScalarT f2   = ONE<RealT> + k21_ * du1 + k22_ * du2;
        const ScalarT qref = f2 * qn;
        const ScalarT qx   = ec * ec / Xq_ + qt;
        const ScalarT kadj = qx / std::sqrt(qx * qx + pt * pt + umin_ * umin_);
        const ScalarT xadj{std::clamp(static_cast<RealT>(kadj), static_cast<RealT>(static_cast<RealT>(0.1)), ONE<RealT>)};
        const ScalarT kgain{Kfix_ + adj_on_ * (sharpClamp(xadj, static_cast<RealT>(0.1), ONE<RealT>) - Kfix_)};
        const ScalarT eu = kgain * (qref - qt - Kuf_ * vf);

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(0.01)};
        ScalarT       integral{ZERO<RealT>};
        if (Kui_ > ZERO<RealT>)
        {
          integral = Vuimin_ - closed - Kul_ * eu;
        }

        const ScalarT upi = Kul_ * eu + integral;
        const ScalarT vui = sharpClamp(upi, Vuimin_, Vuimax_);
        const ScalarT x1{restingState(static_cast<RealT>(vui + Kfb_ * vfb), Tu2_, VUELmin2_, VUELmax2_)};
        const ScalarT vsum = vui + Kfb_ * vfb;
        const ScalarT ul1  = Math::leadlag(vsum, x1, Tu1_, Tu2_);
        const ScalarT vl1  = sharpClamp(ul1, VUELmin2_, VUELmax2_);

        y[VTF]  = ec;
        y[PN]   = pn;
        y[QTF]  = qt;
        y[QREF] = qref;
        y[XADJ] = xadj;
        y[XFB]  = vfb;
        y[XUI]  = integral;
        y[X1]   = x1;
        y[X2]   = restingState(static_cast<RealT>(vl1), Tu4_, VUELmin1_, VUELmax1_);
        y[PABS] = pabs;
        y[QN]   = qn;
        y[EU]   = eu;
        y[VUI]  = vui;
        y[VL1]  = vl1;
        y[VUEL] = vuel_;

        w[IR]  = ScalarT{ir_};
        w[II]  = ScalarT{ii_};
        w[VF]  = ScalarT{vf_};
        w[VFB] = ScalarT{vfb_};

        w_.setDataUpdated();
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
      int Uel2c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VTF]  = true;
        tag_[PN]   = true;
        tag_[QTF]  = true;
        tag_[QREF] = true;
        tag_[XADJ] = true;
        tag_[XFB]  = true;
        tag_[XUI]  = true;
        tag_[X1]   = true;
        tag_[X2]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Uel2c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Uel2c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Uel2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vtf  = y[VTF];
        const ScalarT pn   = y[PN];
        const ScalarT qtf  = y[QTF];
        const ScalarT qref = y[QREF];
        const ScalarT xadj = y[XADJ];
        const ScalarT xfb  = y[XFB];
        const ScalarT xui  = y[XUI];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT pabs = y[PABS];
        const ScalarT qn   = y[QN];
        const ScalarT eu   = y[EU];
        const ScalarT vui  = y[VUI];
        const ScalarT vl1  = y[VL1];
        const ScalarT vuel = y[VUEL];

        const ScalarT vtf_dot  = yp[VTF];
        const ScalarT pn_dot   = yp[PN];
        const ScalarT qtf_dot  = yp[QTF];
        const ScalarT qref_dot = yp[QREF];
        const ScalarT xadj_dot = yp[XADJ];
        const ScalarT xfb_dot  = yp[XFB];
        const ScalarT xui_dot  = yp[XUI];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];

        const ScalarT ir  = this->toComponentBase(w[IR]);
        const ScalarT ii  = this->toComponentBase(w[II]);
        const ScalarT vf  = w[VF];
        const ScalarT vfb = w[VFB];

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT pt    = vtr * ir + vti * ii;
        const ScalarT qt    = vti * ir - vtr * ii;
        const ScalarT ub    = Math::max(vtf, ONE<RealT>) + Math::min(vtf / Vbias_, ONE<RealT>) - ONE<RealT>;
        const ScalarT u     = Math::max(ub, umin_);
        const ScalarT du1   = u - ONE<RealT>;
        const ScalarT du2   = u * u - ONE<RealT>;
        const ScalarT d1    = ONE<RealT> + k11_ * du1 + k12_ * du2;
        const ScalarT f2    = ONE<RealT> + k21_ * du1 + k22_ * du2;
        const ScalarT qx    = ec * ec / Xq_ + qt;
        const ScalarT kadj  = qx / std::sqrt(qx * qx + pt * pt + umin_ * umin_);
        const ScalarT kgain = Kfix_ + adj_on_ * (sharpClamp(xadj, static_cast<RealT>(0.1), ONE<RealT>) - Kfix_);
        const ScalarT upi   = Kul_ * eu + xui;
        const ScalarT vsum  = vui + Kfb_ * xfb;
        const ScalarT ul1   = Math::leadlag(vsum, x1, Tu1_, Tu2_);
        const ScalarT ul2   = Math::leadlag(vl1, x2, Tu3_, Tu4_);

        f[VTF]  = -vtf_dot + (ec - vtf) / Tuv_;
        f[PN]   = -pn_dot + (pt / d1 - pn) / Tup_;
        f[QTF]  = -qtf_dot + (qt - qtf) / Tuq_;
        f[QREF] = -qref_dot + (f2 * qn - qref) / TQref_;
        f[XADJ] = -xadj_dot + sharpAntiwindup<ScalarT>(xadj, (kadj - xadj) / Tadj_, static_cast<RealT>(0.1), ONE<RealT>);
        f[XFB]  = -xfb_dot + (vfb - xfb) / TuL_;
        f[XUI]  = -xui_dot + Kui_ * sharpAntiwindup<ScalarT>(upi, eu, Vuimin_, Vuimax_);
        f[X1]   = -x1_dot + sharpAntiwindup<ScalarT>(ul1, (vsum - x1) / Tu2_, VUELmin2_, VUELmax2_);
        f[X2]   = -x2_dot + sharpAntiwindup<ScalarT>(ul2, (vl1 - x2) / Tu4_, VUELmin1_, VUELmax1_);
        f[PABS] = -pabs + Math::ramp(pn) + Math::ramp(-pn);
        f[QN]   = -qn + limitCurve(pabs);
        f[EU]   = -eu + kgain * (qref - qtf - Kuf_ * vf);
        f[VUI]  = -vui + sharpClamp(upi, Vuimin_, Vuimax_);
        f[VL1]  = -vl1 + sharpClamp(ul1, VUELmin2_, VUELmax2_);
        f[VUEL] = -vuel + sharpClamp(ul2, VUELmin1_, VUELmax1_);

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
      __attribute__((always_inline)) inline scalar_type Uel2c<scalar_type, index_type>::limitCurve(ScalarT power) const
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
               + Math::linseg(power, P8_, P9_, Q9_ - Q8_);
      }

      /**
       * @brief Resting state of a limited lag
       *
       * Used only by initialize(). A state whose input exceeds a limit rests just beyond that limit.
       *
       * @param[in] input Input of the lag.
       * @param[in] lag Time constant of the lag.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return State with a zero derivative.
       */
      template <typename scalar_type, typename index_type>
      typename Uel2c<scalar_type, index_type>::RealT Uel2c<scalar_type, index_type>::restingState(RealT input, RealT lag, RealT lower, RealT upper)
      {
        const RealT closed = static_cast<RealT>(0.01);
        const RealT band   = closed * (ONE<RealT> + lag);
        if (input < lower - band)
        {
          return lower - closed;
        }
        if (input > upper + band)
        {
          return upper + closed;
        }
        return input;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Uel2c");
        const Model::ParameterReader    reader(data, "Uel2c");

        vuel_ = initial_values.requireReal(InitialValue::vuel);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vf_   = initial_values.readReal(InitialValue::vf).value_or(vf_);
        vfb_  = initial_values.readReal(InitialValue::vfb).value_or(vfb_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tup_      = reader.readNonNegative(Params::Tup).value_or(Tup_);
        Tuq_      = reader.readNonNegative(Params::Tuq).value_or(Tuq_);
        Tuv_      = reader.readNonNegative(Params::Tuv).value_or(Tuv_);
        Vbias_    = reader.readReal(Params::Vbias).value_or(Vbias_);
        K1_       = reader.readInteger(Params::K1).value_or(K1_);
        K2_       = reader.readInteger(Params::K2).value_or(K2_);
        Kuf_      = reader.readReal(Params::Kuf).value_or(Kuf_);
        TQref_    = reader.readNonNegative(Params::TQref).value_or(TQref_);
        Kfix_     = reader.readReal(Params::Kfix).value_or(Kfix_);
        Tadj_     = reader.readNonNegative(Params::Tadj).value_or(Tadj_);
        SW1_      = reader.readInteger(Params::SW1).value_or(SW1_);
        Kui_      = reader.readNonNegative(Params::Kui).value_or(Kui_);
        Kul_      = reader.readNonNegative(Params::Kul).value_or(Kul_);
        Vuimax_   = reader.readReal(Params::Vuimax).value_or(Vuimax_);
        Vuimin_   = reader.readReal(Params::Vuimin).value_or(Vuimin_);
        Tu1_      = reader.readNonNegative(Params::Tu1).value_or(Tu1_);
        Tu2_      = reader.readNonNegative(Params::Tu2).value_or(Tu2_);
        Tu3_      = reader.readNonNegative(Params::Tu3).value_or(Tu3_);
        Tu4_      = reader.readNonNegative(Params::Tu4).value_or(Tu4_);
        VUELmax1_ = reader.readReal(Params::VUELmax1).value_or(VUELmax1_);
        VUELmin1_ = reader.readReal(Params::VUELmin1).value_or(VUELmin1_);
        VUELmax2_ = reader.readReal(Params::VUELmax2).value_or(VUELmax2_);
        VUELmin2_ = reader.readReal(Params::VUELmin2).value_or(VUELmin2_);
        Kfb_      = reader.readReal(Params::Kfb).value_or(Kfb_);
        TuL_      = reader.readNonNegative(Params::TuL).value_or(TuL_);
        Xq_       = reader.readReal(Params::Xq).value_or(Xq_);
        P0_       = reader.readReal(Params::P0).value_or(P0_);
        Q0_       = reader.readReal(Params::Q0).value_or(Q0_);
        P1_       = reader.readReal(Params::P1).value_or(P1_);
        Q1_       = reader.readReal(Params::Q1).value_or(Q1_);
        P2_       = reader.readReal(Params::P2).value_or(P2_);
        Q2_       = reader.readReal(Params::Q2).value_or(Q2_);
        P3_       = reader.readReal(Params::P3).value_or(P3_);
        Q3_       = reader.readReal(Params::Q3).value_or(Q3_);
        P4_       = reader.readReal(Params::P4).value_or(P4_);
        Q4_       = reader.readReal(Params::Q4).value_or(Q4_);
        P5_       = reader.readReal(Params::P5).value_or(P5_);
        Q5_       = reader.readReal(Params::Q5).value_or(Q5_);
        P6_       = reader.readReal(Params::P6).value_or(P6_);
        Q6_       = reader.readReal(Params::Q6).value_or(Q6_);
        P7_       = reader.readReal(Params::P7).value_or(P7_);
        Q7_       = reader.readReal(Params::Q7).value_or(Q7_);
        P8_       = reader.readReal(Params::P8).value_or(P8_);
        Q8_       = reader.readReal(Params::Q8).value_or(Q8_);
        P9_       = reader.readReal(Params::P9).value_or(P9_);
        Q9_       = reader.readReal(Params::Q9).value_or(Q9_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vuel, [this]
                      { return y_.getData()[VUEL]; });
        monitor_->set(Variable::eu, [this]
                      { return y_.getData()[EU]; });
        monitor_->set(Variable::vui, [this]
                      { return y_.getData()[VUI]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Uel2c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<UEL2C_MANIFEST>({&Tup_, &Tuq_, &Tuv_, &TQref_, &Tadj_, &Tu2_, &Tu4_, &TuL_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        umin_ = static_cast<RealT>(0.01);

        // Trailing all-zero points extend the characteristic at its last value
        RealT* const p[]  = {&P0_, &P1_, &P2_, &P3_, &P4_, &P5_, &P6_, &P7_, &P8_, &P9_};
        RealT* const q[]  = {&Q0_, &Q1_, &Q2_, &Q3_, &Q4_, &Q5_, &Q6_, &Q7_, &Q8_, &Q9_};
        size_t       last = 9;
        while (last > 0 && *p[last] == ZERO<RealT> && *q[last] == ZERO<RealT>)
        {
          --last;
        }
        for (size_t k = last + 1; k <= 9; ++k)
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
        if (SW1_ == static_cast<IdxT>(2))
        {
          adj_on_ = ONE<RealT>;
        }
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
