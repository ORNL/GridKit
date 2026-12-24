/**
 * @file Scl2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SCL2C limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL2C/Scl2c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL2C/Scl2cData.hpp>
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
       * @brief Construct a SCL2C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Scl2c<scalar_type, index_type>::Scl2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Scl2cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Scl2cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Scl2cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Scl2c<scalar_type, index_type>::~Scl2c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Scl2c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Scl2cSignalOutputs::vscl>())
        {
          port.link(&y[VSCL], &indices[VSCL]);
        }
        if (auto port = ports_.out.template get<Scl2cSignalOutputs::vscluel>())
        {
          port.link(&y[VSCLUEL], &indices[VSCLUEL]);
        }
        if (auto port = ports_.out.template get<Scl2cSignalOutputs::vscloel>())
        {
          port.link(&y[VSCLOEL], &indices[VSCLOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the SCL2C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Scl2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Scl2c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(TenOEL_ == ZERO<RealT> && TenUEL_ == ZERO<RealT>, "TenOEL and TenUEL must be 0");
        checks.check(KIQoel_ + KIPoel_ > ZERO<RealT> && KIQuel_ + KIPuel_ > ZERO<RealT>, "Each branch must have a positive current scaling factor");
        checks.check(IinstUEL_ > ZERO<RealT>, "IinstUEL must be positive");
        checks.check(ITFpu_ > ZERO<RealT> && TSCL_ > ZERO<RealT>, "ITFpu and TSCL must be positive");
        checks.check(Ilim_ < Iinst_, "Ilim must be less than Iinst");
        checks.check(VINVmin_ < VINVmax_, "VINVmin must be less than VINVmax");
        checks.check(Tmin_ < Tmax_, "Tmin must be less than Tmax");
        checks.check(SW1_ != static_cast<IdxT>(0) || (Kru_ > ZERO<RealT> && Krd_ < ZERO<RealT>), "Kru must be positive and Krd negative when SW1 is 0");
        checks.check(SW1_ == static_cast<IdxT>(0) || (K1_ < ZERO<RealT> && c1_ > ZERO<RealT>), "K1 must be negative and c1 positive when SW1 is nonzero");
        checks.check(KPoel_ > ZERO<RealT> || KIoel_ > ZERO<RealT>, "KPoel and KIoel must not both be zero");
        checks.check(VOELmin3_ < VOELmax3_, "VOELmin3 must be less than VOELmax3");
        checks.check(VOELmin2_ < VOELmax2_, "VOELmin2 must be less than VOELmax2");
        checks.check(VOELmin1_ < VOELmax1_, "VOELmin1 must be less than VOELmax1");
        checks.check(KPuel_ > ZERO<RealT> || KIuel_ > ZERO<RealT>, "KPuel and KIuel must not both be zero");
        checks.check(VUELmin3_ < VUELmax3_, "VUELmin3 must be less than VUELmax3");
        checks.check(VUELmin2_ < VUELmax2_, "VUELmin2 must be less than VUELmax2");
        checks.check(VUELmin1_ < VUELmax1_, "VUELmin1 must be less than VUELmax1");
        checks.check(ports_.in.template get<Scl2cSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Scl2cSignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Scl2c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Scl2c: cannot initialize with invalid configuration\n";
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

        const ScalarT ipo = (vtr * ir + vti * ii) / ec;
        const ScalarT iqo = (vti * ir - vtr * ii) / ec;
        const ScalarT ipx = (vtr * ir + vti * ii) / ec;
        const ScalarT iqu = (vti * ir - vtr * ii) / ec;
        const ScalarT ipu = std::sqrt(ir * ir + ii * ii + Imin_ * Imin_);

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(0.01)};

        const ScalarT rpu  = ipu / ITFpu_;
        const ScalarT inv2 = Math::clamp(K2_ * overload(rpu, c2_), VINVmin_, VINVmax_);
        const ScalarT over = Math::above(ipu, ITFpu_);
        const ScalarT wt   = Fixedru_ + over * (Fixedrd_ - Fixedru_) + inv2;

        // The timer rests at its lower limit, or where its feedback balances its input
        ScalarT tlim = Tmin_ - closed;
        if (KFB_ > ZERO<RealT>)
        {
          tlim = std::max(static_cast<RealT>(tlim), static_cast<RealT>(wt / KFB_));
        }

        const ScalarT iramp = Iinst_ + closed;
        const ScalarT ipr   = KPref_ * ipo;
        const ScalarT irefo = reactiveReference(iramp, ipr);
        const ScalarT acto  = std::sqrt(KIPoel_ * KIPoel_ * ipo * ipo + KIQoel_ * KIQoel_ * iqo * iqo + Imin_ * Imin_);
        const ScalarT eo    = Math::max(Math::max(IQminOEL_ - KIQoel_ * iqo, VTmin_ - ec), irefo - acto);
        const ScalarT actu  = std::sqrt(KIPuel_ * KIPuel_ * ipx * ipx + KIQuel_ * KIQuel_ * iqu * iqu + Imin_ * Imin_);
        const ScalarT eu    = Math::min(IQmaxUEL_ - KIQuel_ * iqu, actu - Math::min(IinstUEL_, irefo));

        ScalarT integralo{ZERO<RealT>};
        if (KIoel_ > ZERO<RealT>)
        {
          integralo = VOELmax3_ + closed - KPoel_ * eo;
        }

        const ScalarT upido = KPoel_ * eo + integralo;
        const ScalarT vpo   = sharpClamp(upido, VOELmin3_, VOELmax3_);
        const ScalarT x2o{restingState(static_cast<RealT>(vpo), TB2oel_, VOELmin2_, VOELmax2_)};
        const ScalarT ul2o = Math::leadlag(vpo, x2o, TC2oel_, TB2oel_);
        const ScalarT vlo  = sharpClamp(ul2o, VOELmin2_, VOELmax2_);

        ScalarT integralu{ZERO<RealT>};
        if (KIuel_ > ZERO<RealT>)
        {
          integralu = VUELmin3_ - closed - KPuel_ * eu;
        }

        const ScalarT upidu = KPuel_ * eu + integralu;
        const ScalarT vpu   = sharpClamp(upidu, VUELmin3_, VUELmax3_);
        const ScalarT x2u{restingState(static_cast<RealT>(vpu), TB2uel_, VUELmin2_, VUELmax2_)};
        const ScalarT ul2u = Math::leadlag(vpu, x2u, TC2uel_, TB2uel_);
        const ScalarT vlu  = sharpClamp(ul2u, VUELmin2_, VUELmax2_);

        y[IPX]     = ipx;
        y[IQU]     = iqu;
        y[IPO]     = ipo;
        y[IQO]     = iqo;
        y[VTF]     = ec;
        y[IREFO]   = irefo;
        y[IPU]     = ipu;
        y[TLIM]    = tlim;
        y[IRAMP]   = iramp;
        y[XIO]     = integralo;
        y[XDO]     = eo;
        y[X2O]     = x2o;
        y[X1O]     = restingState(static_cast<RealT>(vlo), TB1oel_, VOELmin1_, VOELmax1_);
        y[XIU]     = integralu;
        y[XDU]     = eu;
        y[X2U]     = x2u;
        y[X1U]     = restingState(static_cast<RealT>(vlu), TB1uel_, VUELmin1_, VUELmax1_);
        y[EO]      = eo;
        y[EU]      = eu;
        y[VPO]     = vpo;
        y[VLO]     = vlo;
        y[VPU]     = vpu;
        y[VLU]     = vlu;
        y[VSCL]    = vscl_;
        y[VSCLUEL] = vscluel_;
        y[VSCLOEL] = vscloel_;

        w[IR] = ScalarT{ir_};
        w[II] = ScalarT{ii_};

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
      int Scl2c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IPX]   = true;
        tag_[IQU]   = true;
        tag_[IPO]   = true;
        tag_[IQO]   = true;
        tag_[VTF]   = true;
        tag_[IREFO] = true;
        tag_[IPU]   = true;
        tag_[TLIM]  = true;
        tag_[IRAMP] = true;
        tag_[XIO]   = true;
        tag_[XDO]   = true;
        tag_[X2O]   = true;
        tag_[X1O]   = true;
        tag_[XIU]   = true;
        tag_[XDU]   = true;
        tag_[X2U]   = true;
        tag_[X1U]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Scl2c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Scl2c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Scl2c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Scl2c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Scl2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ipx     = y[IPX];
        const ScalarT iqu     = y[IQU];
        const ScalarT ipo     = y[IPO];
        const ScalarT iqo     = y[IQO];
        const ScalarT vtf     = y[VTF];
        const ScalarT irefo   = y[IREFO];
        const ScalarT ipu     = y[IPU];
        const ScalarT tlim    = y[TLIM];
        const ScalarT iramp   = y[IRAMP];
        const ScalarT xio     = y[XIO];
        const ScalarT xdo     = y[XDO];
        const ScalarT x2o     = y[X2O];
        const ScalarT x1o     = y[X1O];
        const ScalarT xiu     = y[XIU];
        const ScalarT xdu     = y[XDU];
        const ScalarT x2u     = y[X2U];
        const ScalarT x1u     = y[X1U];
        const ScalarT eo      = y[EO];
        const ScalarT eu      = y[EU];
        const ScalarT vpo     = y[VPO];
        const ScalarT vlo     = y[VLO];
        const ScalarT vpu     = y[VPU];
        const ScalarT vlu     = y[VLU];
        const ScalarT vscl    = y[VSCL];
        const ScalarT vscluel = y[VSCLUEL];
        const ScalarT vscloel = y[VSCLOEL];

        const ScalarT ipx_dot   = yp[IPX];
        const ScalarT iqu_dot   = yp[IQU];
        const ScalarT ipo_dot   = yp[IPO];
        const ScalarT iqo_dot   = yp[IQO];
        const ScalarT vtf_dot   = yp[VTF];
        const ScalarT irefo_dot = yp[IREFO];
        const ScalarT ipu_dot   = yp[IPU];
        const ScalarT tlim_dot  = yp[TLIM];
        const ScalarT iramp_dot = yp[IRAMP];
        const ScalarT xio_dot   = yp[XIO];
        const ScalarT xdo_dot   = yp[XDO];
        const ScalarT x2o_dot   = yp[X2O];
        const ScalarT x1o_dot   = yp[X1O];
        const ScalarT xiu_dot   = yp[XIU];
        const ScalarT xdu_dot   = yp[XDU];
        const ScalarT x2u_dot   = yp[X2U];
        const ScalarT x1u_dot   = yp[X1U];

        const ScalarT ir = this->toComponentBase(w[IR]);
        const ScalarT ii = this->toComponentBase(w[II]);

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT acto     = std::sqrt(KIPoel_ * KIPoel_ * ipo * ipo + KIQoel_ * KIQoel_ * iqo * iqo + Imin_ * Imin_);
        const ScalarT actu     = std::sqrt(KIPuel_ * KIPuel_ * ipx * ipx + KIQuel_ * KIQuel_ * iqu * iqu + Imin_ * Imin_);
        const ScalarT rpu      = ipu / ITFpu_;
        const ScalarT over     = Math::above(ipu, ITFpu_);
        const ScalarT inv1     = K1_ * overload(rpu, c1_);
        const ScalarT inv2     = Math::clamp(K2_ * overload(rpu, c2_), VINVmin_, VINVmax_);
        const ScalarT wt       = Fixedru_ + over * (Fixedrd_ - Fixedru_) + inv2;
        const ScalarT terr     = TSCL_ - tlim;
        const ScalarT released = Math::sigmoid(kT_ * (terr - KZRU_ * TSCL_));
        const ScalarT expired  = Math::sigmoid(-kT_ * terr);
        const ScalarT lower    = expired + (ONE<RealT> - expired) * Math::below(vtf, VTreset_);
        const ScalarT rup      = Kru_ + inv_on_ * (inv1 - Kru_);
        const ScalarT rdn      = Krd_ + inv_on_ * (inv1 - Krd_);
        const ScalarT zr       = released * rup + (ONE<RealT> - released) * lower * rdn;
        const ScalarT ipr      = KPref_ * ipo;
        const ScalarT upido    = KPoel_ * eo + xio + KDoel_ * (eo - xdo) / TDoel_;
        const ScalarT ul2o     = Math::leadlag(vpo, x2o, TC2oel_, TB2oel_);
        const ScalarT ul1o     = Math::leadlag(vlo, x1o, TC1oel_, TB1oel_);
        const ScalarT upidu    = KPuel_ * eu + xiu + KDuel_ * (eu - xdu) / TDuel_;
        const ScalarT ul2u     = Math::leadlag(vpu, x2u, TC2uel_, TB2uel_);
        const ScalarT ul1u     = Math::leadlag(vlu, x1u, TC1uel_, TB1uel_);

        f[IPX]     = -ipx_dot + ((vtr * ir + vti * ii) / ec - ipx) / TIPuel_;
        f[IQU]     = -iqu_dot + ((vti * ir - vtr * ii) / ec - iqu) / TIQuel_;
        f[IPO]     = -ipo_dot + ((vtr * ir + vti * ii) / ec - ipo) / TIPoel_;
        f[IQO]     = -iqo_dot + ((vti * ir - vtr * ii) / ec - iqo) / TIQoel_;
        f[VTF]     = -vtf_dot + (ec - vtf) / TVTscl_;
        f[IREFO]   = -irefo_dot + (reactiveReference(iramp, ipr) - irefo) / TAoel_;
        f[IPU]     = -ipu_dot + (std::sqrt(ir * ir + ii * ii + Imin_ * Imin_) - ipu) / TITscl_;
        f[TLIM]    = -tlim_dot + sharpAntiwindup<ScalarT>(tlim, wt - KFB_ * tlim, Tmin_, Tmax_);
        f[IRAMP]   = -iramp_dot + sharpAntiwindup<ScalarT>(iramp, zr, Ilim_, Iinst_);
        f[XIO]     = -xio_dot + KIoel_ * sharpAntiwindup<ScalarT>(upido, eo, VOELmin3_, VOELmax3_);
        f[XDO]     = -xdo_dot + (eo - xdo) / TDoel_;
        f[X2O]     = -x2o_dot + sharpAntiwindup<ScalarT>(ul2o, (vpo - x2o) / TB2oel_, VOELmin2_, VOELmax2_);
        f[X1O]     = -x1o_dot + sharpAntiwindup<ScalarT>(ul1o, (vlo - x1o) / TB1oel_, VOELmin1_, VOELmax1_);
        f[XIU]     = -xiu_dot + KIuel_ * sharpAntiwindup<ScalarT>(upidu, eu, VUELmin3_, VUELmax3_);
        f[XDU]     = -xdu_dot + (eu - xdu) / TDuel_;
        f[X2U]     = -x2u_dot + sharpAntiwindup<ScalarT>(ul2u, (vpu - x2u) / TB2uel_, VUELmin2_, VUELmax2_);
        f[X1U]     = -x1u_dot + sharpAntiwindup<ScalarT>(ul1u, (vlu - x1u) / TB1uel_, VUELmin1_, VUELmax1_);
        f[EO]      = -eo + Math::max(Math::max(IQminOEL_ - KIQoel_ * iqo, VTmin_ - vtf), irefo - acto);
        f[EU]      = -eu + Math::min(IQmaxUEL_ - KIQuel_ * iqu, actu - Math::min(IinstUEL_, irefo));
        f[VPO]     = -vpo + sharpClamp(upido, VOELmin3_, VOELmax3_);
        f[VLO]     = -vlo + sharpClamp(ul2o, VOELmin2_, VOELmax2_);
        f[VPU]     = -vpu + sharpClamp(upidu, VUELmin3_, VUELmax3_);
        f[VLU]     = -vlu + sharpClamp(ul2u, VUELmin2_, VUELmax2_);
        f[VSCL]    = -vscl + sharpClamp(ul1o, VOELmin1_, VOELmax1_) + sharpClamp(ul1u, VUELmin1_, VUELmax1_);
        f[VSCLUEL] = -vscluel + sharpClamp(ul1u, VUELmin1_, VUELmax1_);
        f[VSCLOEL] = -vscloel + sharpClamp(ul1o, VOELmin1_, VOELmax1_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Inverse-time measure of a current
       *
       * The ratio is bounded from below by 0.01.
       *
       * @param[in] ratio Current in per unit of the pickup level.
       * @param[in] exponent Exponent of the characteristic.
       * @return Ratio to the power of the exponent, minus 1.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Scl2c<scalar_type, index_type>::overload(ScalarT ratio, RealT exponent)
      {
        return std::exp(exponent * std::log(Math::max(ratio, static_cast<RealT>(0.01)))) - ONE<RealT>;
      }

      /**
       * @brief Reactive part of the current reference
       *
       * @param[in] total Reference of the total current.
       * @param[in] active Scaled active current.
       * @return Reference of the reactive current, or the total reference where the active current exceeds it.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Scl2c<scalar_type, index_type>::reactiveReference(ScalarT total, ScalarT active) const
      {
        const ScalarT square = total * total - active * active;
        const ScalarT mask   = pref_on_ * Math::above(square, ZERO<RealT>);
        return total + mask * (std::sqrt(Math::ramp(square) + Imin_) - total);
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
      typename Scl2c<scalar_type, index_type>::RealT Scl2c<scalar_type, index_type>::restingState(RealT input, RealT lag, RealT lower, RealT upper)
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
      void Scl2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Scl2c");
        const Model::ParameterReader    reader(data, "Scl2c");

        vscl_    = initial_values.requireReal(InitialValue::vscl);
        vscluel_ = initial_values.requireReal(InitialValue::vscluel);
        vscloel_ = initial_values.requireReal(InitialValue::vscloel);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        TB1oel_   = reader.readNonNegative(Params::TB1oel).value_or(TB1oel_);
        TC1oel_   = reader.readNonNegative(Params::TC1oel).value_or(TC1oel_);
        TB2oel_   = reader.readNonNegative(Params::TB2oel).value_or(TB2oel_);
        TC2oel_   = reader.readNonNegative(Params::TC2oel).value_or(TC2oel_);
        KPoel_    = reader.readNonNegative(Params::KPoel).value_or(KPoel_);
        KIoel_    = reader.readNonNegative(Params::KIoel).value_or(KIoel_);
        KDoel_    = reader.readNonNegative(Params::KDoel).value_or(KDoel_);
        TDoel_    = reader.readNonNegative(Params::TDoel).value_or(TDoel_);
        VOELmax3_ = reader.readReal(Params::VOELmax3).value_or(VOELmax3_);
        VOELmin3_ = reader.readReal(Params::VOELmin3).value_or(VOELmin3_);
        VOELmax2_ = reader.readReal(Params::VOELmax2).value_or(VOELmax2_);
        VOELmin2_ = reader.readReal(Params::VOELmin2).value_or(VOELmin2_);
        VOELmax1_ = reader.readReal(Params::VOELmax1).value_or(VOELmax1_);
        VOELmin1_ = reader.readReal(Params::VOELmin1).value_or(VOELmin1_);
        TB1uel_   = reader.readNonNegative(Params::TB1uel).value_or(TB1uel_);
        TC1uel_   = reader.readNonNegative(Params::TC1uel).value_or(TC1uel_);
        TB2uel_   = reader.readNonNegative(Params::TB2uel).value_or(TB2uel_);
        TC2uel_   = reader.readNonNegative(Params::TC2uel).value_or(TC2uel_);
        KPuel_    = reader.readNonNegative(Params::KPuel).value_or(KPuel_);
        KIuel_    = reader.readNonNegative(Params::KIuel).value_or(KIuel_);
        KDuel_    = reader.readNonNegative(Params::KDuel).value_or(KDuel_);
        TDuel_    = reader.readNonNegative(Params::TDuel).value_or(TDuel_);
        VUELmax3_ = reader.readReal(Params::VUELmax3).value_or(VUELmax3_);
        VUELmin3_ = reader.readReal(Params::VUELmin3).value_or(VUELmin3_);
        VUELmax2_ = reader.readReal(Params::VUELmax2).value_or(VUELmax2_);
        VUELmin2_ = reader.readReal(Params::VUELmin2).value_or(VUELmin2_);
        VUELmax1_ = reader.readReal(Params::VUELmax1).value_or(VUELmax1_);
        VUELmin1_ = reader.readReal(Params::VUELmin1).value_or(VUELmin1_);
        Ireset_   = reader.readReal(Params::Ireset).value_or(Ireset_);
        TenOEL_   = reader.readNonNegative(Params::TenOEL).value_or(TenOEL_);
        TenUEL_   = reader.readNonNegative(Params::TenUEL).value_or(TenUEL_);
        Toff_     = reader.readNonNegative(Params::Toff).value_or(Toff_);
        ITHoff_   = reader.readReal(Params::ITHoff).value_or(ITHoff_);
        TIQoel_   = reader.readNonNegative(Params::TIQoel).value_or(TIQoel_);
        KIQoel_   = reader.readNonNegative(Params::KIQoel).value_or(KIQoel_);
        TIPoel_   = reader.readNonNegative(Params::TIPoel).value_or(TIPoel_);
        KIPoel_   = reader.readNonNegative(Params::KIPoel).value_or(KIPoel_);
        TIQuel_   = reader.readNonNegative(Params::TIQuel).value_or(TIQuel_);
        KIQuel_   = reader.readNonNegative(Params::KIQuel).value_or(KIQuel_);
        TIPuel_   = reader.readNonNegative(Params::TIPuel).value_or(TIPuel_);
        KIPuel_   = reader.readNonNegative(Params::KIPuel).value_or(KIPuel_);
        TITscl_   = reader.readNonNegative(Params::TITscl).value_or(TITscl_);
        ITFpu_    = reader.readReal(Params::ITFpu).value_or(ITFpu_);
        Iinst_    = reader.readReal(Params::Iinst).value_or(Iinst_);
        IinstUEL_ = reader.readReal(Params::IinstUEL).value_or(IinstUEL_);
        Ilim_     = reader.readReal(Params::Ilim).value_or(Ilim_);
        TAoel_    = reader.readNonNegative(Params::TAoel).value_or(TAoel_);
        c1_       = reader.readNonNegative(Params::c1).value_or(c1_);
        K1_       = reader.readReal(Params::K1).value_or(K1_);
        c2_       = reader.readNonNegative(Params::c2).value_or(c2_);
        K2_       = reader.readNonNegative(Params::K2).value_or(K2_);
        VINVmax_  = reader.readReal(Params::VINVmax).value_or(VINVmax_);
        VINVmin_  = reader.readReal(Params::VINVmin).value_or(VINVmin_);
        Fixedru_  = reader.readReal(Params::Fixedru).value_or(Fixedru_);
        Fixedrd_  = reader.readReal(Params::Fixedrd).value_or(Fixedrd_);
        TSCL_     = reader.readReal(Params::TSCL).value_or(TSCL_);
        Tmax_     = reader.readReal(Params::Tmax).value_or(Tmax_);
        Tmin_     = reader.readReal(Params::Tmin).value_or(Tmin_);
        KFB_      = reader.readNonNegative(Params::KFB).value_or(KFB_);
        SW1_      = reader.readInteger(Params::SW1).value_or(SW1_);
        Krd_      = reader.readReal(Params::Krd).value_or(Krd_);
        Kru_      = reader.readReal(Params::Kru).value_or(Kru_);
        KZRU_     = reader.readReal(Params::KZRU).value_or(KZRU_);
        TVTscl_   = reader.readNonNegative(Params::TVTscl).value_or(TVTscl_);
        VTmin_    = reader.readReal(Params::VTmin).value_or(VTmin_);
        VTreset_  = reader.readReal(Params::VTreset).value_or(VTreset_);
        IQminOEL_ = reader.readReal(Params::IQminOEL).value_or(IQminOEL_);
        IQmaxUEL_ = reader.readReal(Params::IQmaxUEL).value_or(IQmaxUEL_);
        KPref_    = reader.readReal(Params::KPref).value_or(KPref_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Scl2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vscl, [this]
                      { return y_.getData()[VSCL]; });
        monitor_->set(Variable::eo, [this]
                      { return y_.getData()[EO]; });
        monitor_->set(Variable::eu, [this]
                      { return y_.getData()[EU]; });
        monitor_->set(Variable::ipu, [this]
                      { return y_.getData()[IPU]; });
        monitor_->set(Variable::iref, [this]
                      { return y_.getData()[IREFO]; });
        monitor_->set(Variable::tlim, [this]
                      { return y_.getData()[TLIM]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Scl2c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SCL2C_MANIFEST>({&TB1oel_, &TB2oel_, &TDoel_, &TB1uel_, &TB2uel_, &TDuel_, &TIQoel_, &TIPoel_, &TIQuel_, &TIPuel_, &TITscl_, &TAoel_, &TVTscl_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (SW1_ != static_cast<IdxT>(0))
        {
          inv_on_ = ONE<RealT>;
        }
        kT_ = static_cast<RealT>(15.0) / TSCL_;
        if (KPref_ > ZERO<RealT>)
        {
          pref_on_ = ONE<RealT>;
        }
        Imin_ = static_cast<RealT>(1.0e-4);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
