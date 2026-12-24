/**
 * @file Oel2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL2C limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL2C/Oel2c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL2C/Oel2cData.hpp>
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
       * @brief Construct a OEL2C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel2c<scalar_type, index_type>::Oel2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Oel2cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Oel2cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Oel2cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Oel2c<scalar_type, index_type>::~Oel2c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel2c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Oel2cSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the OEL2C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel2c");

        checks.check(OELInput_ >= static_cast<IdxT>(0) && OELInput_ <= static_cast<IdxT>(2), "OELInput must be 0, 1, or 2");
        checks.check(Ten_ == ZERO<RealT>, "Ten must be 0");
        checks.check(Kscale_ > ZERO<RealT> && Kact_ > ZERO<RealT>, "Kscale and Kact must be positive");
        checks.check(ITFpu_ > ZERO<RealT> && TFCL_ > ZERO<RealT>, "ITFpu and TFCL must be positive");
        checks.check(Ilim_ < Iinst_, "Ilim must be less than Iinst");
        checks.check(VINVmin_ < VINVmax_, "VINVmin must be less than VINVmax");
        checks.check(Tmin_ < Tmax_, "Tmin must be less than Tmax");
        checks.check(SW1_ != static_cast<IdxT>(0) || (Kru_ > ZERO<RealT> && Krd_ < ZERO<RealT>), "Kru must be positive and Krd negative when SW1 is 0");
        checks.check(SW1_ == static_cast<IdxT>(0) || (K1_ < ZERO<RealT> && c1_ > ZERO<RealT>), "K1 must be negative and c1 positive when SW1 is nonzero");
        checks.check(KPoel_ > ZERO<RealT> || KIoel_ > ZERO<RealT>, "KPoel and KIoel must not both be zero");
        checks.check(VOELmin3_ < VOELmax3_, "VOELmin3 must be less than VOELmax3");
        checks.check(VOELmin2_ < VOELmax2_, "VOELmin2 must be less than VOELmax2");
        checks.check(VOELmin1_ < VOELmax1_, "VOELmin1 must be less than VOELmax1");
        checks.check(OELInput_ != static_cast<IdxT>(0) || ports_.in.template get<Oel2cSignalInputs::ifd>().connected(), "ifd signal is required when OELInput is 0");
        checks.check(OELInput_ != static_cast<IdxT>(1) || ports_.in.template get<Oel2cSignalInputs::efd>().connected(), "efd signal is required when OELInput is 1");
        checks.check(OELInput_ != static_cast<IdxT>(2) || ports_.in.template get<Oel2cSignalInputs::vfe>().connected(), "vfe signal is required when OELInput is 2");
        checks.check(ports_.out.template get<Oel2cSignalOutputs::voel>().connected(), "voel output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Oel2c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Oel2c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT ifd{ifd_};
        const ScalarT efd{efd_};
        const ScalarT vfe{vfe_};

        const ScalarT uf  = ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe;
        const ScalarT ipu = Kscale_ * uf;

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(0.01)};

        const ScalarT iramp = Iinst_ + closed;
        const ScalarT ierr  = iramp - Kact_ * ipu;

        const ScalarT rpu  = ipu / ITFpu_;
        const ScalarT inv2 = Math::clamp(K2_ * overload(rpu, c2_), VINVmin_, VINVmax_);
        const ScalarT wt   = Fixedru_ + Math::above(ipu, ITFpu_) * (Fixedrd_ - Fixedru_) + inv2;

        // The timer rests at its lower limit, or where its feedback balances its input
        ScalarT timer = Tmin_ - closed;
        if (KFB_ > ZERO<RealT>)
        {
          timer = Math::max(timer, wt / KFB_);
        }

        ScalarT integral{ZERO<RealT>};
        if (KIoel_ > ZERO<RealT>)
        {
          integral = VOELmax3_ + closed - KPoel_ * ierr;
        }

        const ScalarT upid = KPoel_ * ierr + integral;
        const ScalarT vp   = sharpClamp(upid, VOELmin3_, VOELmax3_);
        const ScalarT x2{restingState(static_cast<RealT>(vp), Tb2oel_, VOELmin2_, VOELmax2_)};
        const ScalarT ul2 = Math::leadlag(vp, x2, TC2oel_, Tb2oel_);
        const ScalarT vl  = sharpClamp(ul2, VOELmin2_, VOELmax2_);

        y[IPU]   = ipu;
        y[TLIM]  = timer;
        y[IRAMP] = iramp;
        y[IREF]  = iramp;
        y[XI]    = integral;
        y[XD]    = ierr;
        y[X2]    = x2;
        y[X1]    = restingState(static_cast<RealT>(vl), TB1oel_, VOELmin1_, VOELmax1_);
        y[VP]    = vp;
        y[VL]    = vl;
        y[VOEL]  = voel_;

        w[IFD] = ScalarT{ifd_};
        w[EFD] = ScalarT{efd_};
        w[VFE] = ScalarT{vfe_};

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
      int Oel2c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IPU]   = true;
        tag_[TLIM]  = true;
        tag_[IRAMP] = true;
        tag_[IREF]  = true;
        tag_[XI]    = true;
        tag_[XD]    = true;
        tag_[X2]    = true;
        tag_[X1]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Oel2c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Oel2c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Oel2c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel2c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Oel2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ipu   = y[IPU];
        const ScalarT tlim  = y[TLIM];
        const ScalarT iramp = y[IRAMP];
        const ScalarT iref  = y[IREF];
        const ScalarT xi    = y[XI];
        const ScalarT xd    = y[XD];
        const ScalarT x2    = y[X2];
        const ScalarT x1    = y[X1];
        const ScalarT vp    = y[VP];
        const ScalarT vl    = y[VL];
        const ScalarT voel  = y[VOEL];

        const ScalarT ipu_dot   = yp[IPU];
        const ScalarT tlim_dot  = yp[TLIM];
        const ScalarT iramp_dot = yp[IRAMP];
        const ScalarT iref_dot  = yp[IREF];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT x2_dot    = yp[X2];
        const ScalarT x1_dot    = yp[X1];

        const ScalarT ifd = w[IFD];
        const ScalarT efd = w[EFD];
        const ScalarT vfe = w[VFE];

        const ScalarT uf       = ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe;
        const ScalarT rpu      = ipu / ITFpu_;
        const ScalarT over     = Math::above(ipu, ITFpu_);
        const ScalarT inv1     = K1_ * overload(rpu, c1_);
        const ScalarT inv2     = Math::clamp(K2_ * overload(rpu, c2_), VINVmin_, VINVmax_);
        const ScalarT wt       = Fixedru_ + over * (Fixedrd_ - Fixedru_) + inv2;
        const ScalarT terr     = TFCL_ - tlim;
        const ScalarT released = Math::sigmoid(kT_ * (terr - KZRU_ * TFCL_));
        const ScalarT expired  = Math::sigmoid(-kT_ * terr);
        const ScalarT rup      = Kru_ + inv_on_ * (inv1 - Kru_);
        const ScalarT rdn      = Krd_ + inv_on_ * (inv1 - Krd_);
        const ScalarT zr       = released * rup + (ONE<RealT> - released) * expired * rdn;
        const ScalarT ierr     = iref - Kact_ * ipu;
        const ScalarT upid     = KPoel_ * ierr + xi + KDoel_ * (ierr - xd) / TDoel_;
        const ScalarT ul2      = Math::leadlag(vp, x2, TC2oel_, Tb2oel_);
        const ScalarT ul1      = Math::leadlag(vl, x1, TC1oel_, TB1oel_);

        f[IPU]   = -ipu_dot + (Kscale_ * uf - ipu) / TRoel_;
        f[TLIM]  = -tlim_dot + sharpAntiwindup<ScalarT>(tlim, wt - KFB_ * tlim, Tmin_, Tmax_);
        f[IRAMP] = -iramp_dot + sharpAntiwindup<ScalarT>(iramp, zr, Ilim_, Iinst_);
        f[IREF]  = -iref_dot + (iramp - iref) / TAoel_;
        f[XI]    = -xi_dot + KIoel_ * sharpAntiwindup<ScalarT>(upid, ierr, VOELmin3_, VOELmax3_);
        f[XD]    = -xd_dot + (ierr - xd) / TDoel_;
        f[X2]    = -x2_dot + sharpAntiwindup<ScalarT>(ul2, (vp - x2) / Tb2oel_, VOELmin2_, VOELmax2_);
        f[X1]    = -x1_dot + sharpAntiwindup<ScalarT>(ul1, (vl - x1) / TB1oel_, VOELmin1_, VOELmax1_);
        f[VP]    = -vp + sharpClamp(upid, VOELmin3_, VOELmax3_);
        f[VL]    = -vl + sharpClamp(ul2, VOELmin2_, VOELmax2_);
        f[VOEL]  = -voel + sharpClamp(ul1, VOELmin1_, VOELmax1_);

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
      __attribute__((always_inline)) inline scalar_type Oel2c<scalar_type, index_type>::overload(ScalarT ratio, RealT exponent)
      {
        return std::exp(exponent * std::log(Math::max(ratio, static_cast<RealT>(0.01)))) - ONE<RealT>;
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
      typename Oel2c<scalar_type, index_type>::RealT Oel2c<scalar_type, index_type>::restingState(RealT input, RealT lag, RealT lower, RealT upper)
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
      void Oel2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Oel2c");
        const Model::ParameterReader    reader(data, "Oel2c");

        voel_ = initial_values.requireReal(InitialValue::voel);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        vfe_  = initial_values.readReal(InitialValue::vfe).value_or(vfe_);

        OELInput_ = reader.readInteger(Params::OELInput).value_or(OELInput_);
        TC1oel_   = reader.readNonNegative(Params::TC1oel).value_or(TC1oel_);
        TB1oel_   = reader.readNonNegative(Params::TB1oel).value_or(TB1oel_);
        TC2oel_   = reader.readNonNegative(Params::TC2oel).value_or(TC2oel_);
        Tb2oel_   = reader.readNonNegative(Params::Tb2oel).value_or(Tb2oel_);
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
        Ireset_   = reader.readReal(Params::Ireset).value_or(Ireset_);
        Ten_      = reader.readNonNegative(Params::Ten).value_or(Ten_);
        Toff_     = reader.readNonNegative(Params::Toff).value_or(Toff_);
        ITHoff_   = reader.readReal(Params::ITHoff).value_or(ITHoff_);
        Kscale_   = reader.readReal(Params::Kscale).value_or(Kscale_);
        TRoel_    = reader.readNonNegative(Params::TRoel).value_or(TRoel_);
        Kact_     = reader.readReal(Params::Kact).value_or(Kact_);
        ITFpu_    = reader.readReal(Params::ITFpu).value_or(ITFpu_);
        Iinst_    = reader.readReal(Params::Iinst).value_or(Iinst_);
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
        TFCL_     = reader.readReal(Params::TFCL).value_or(TFCL_);
        Tmax_     = reader.readReal(Params::Tmax).value_or(Tmax_);
        Tmin_     = reader.readReal(Params::Tmin).value_or(Tmin_);
        KFB_      = reader.readNonNegative(Params::KFB).value_or(KFB_);
        Krd_      = reader.readReal(Params::Krd).value_or(Krd_);
        Kru_      = reader.readReal(Params::Kru).value_or(Kru_);
        KZRU_     = reader.readReal(Params::KZRU).value_or(KZRU_);
        IFDrated_ = reader.readReal(Params::IFDrated).value_or(IFDrated_);
        SW1_      = reader.readInteger(Params::SW1).value_or(SW1_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::ipu, [this]
                      { return y_.getData()[IPU]; });
        monitor_->set(Variable::iref, [this]
                      { return y_.getData()[IREF]; });
        monitor_->set(Variable::tlim, [this]
                      { return y_.getData()[TLIM]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel2c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<OEL2C_MANIFEST>({&TB1oel_, &Tb2oel_, &TDoel_, &TRoel_, &TAoel_});

        if (OELInput_ == static_cast<IdxT>(0))
        {
          ifd_on_ = ONE<RealT>;
        }
        if (OELInput_ == static_cast<IdxT>(1))
        {
          efd_on_ = ONE<RealT>;
        }
        if (OELInput_ == static_cast<IdxT>(2))
        {
          vfe_on_ = ONE<RealT>;
        }
        if (SW1_ != static_cast<IdxT>(0))
        {
          inv_on_ = ONE<RealT>;
        }
        kT_ = static_cast<RealT>(15.0) / TFCL_;
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
