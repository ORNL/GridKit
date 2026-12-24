/**
 * @file Oel5cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL5C limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL5C/Oel5c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL5C/Oel5cData.hpp>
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
       * @brief Construct a OEL5C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel5c<scalar_type, index_type>::Oel5c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Oel5cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Oel5c<scalar_type, index_type>::~Oel5c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::allocate()
      {
        const auto VOEL = static_cast<size_t>(Oel5cInternalVariables::VOEL);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Oel5cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Oel5cSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the OEL5C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel5c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel5c");

        checks.check(OELInput_ >= static_cast<IdxT>(0) && OELInput_ <= static_cast<IdxT>(2), "OELInput must be 0, 1, or 2");
        checks.check(K1_ == static_cast<IdxT>(1) || K1_ == static_cast<IdxT>(2), "K1 must be 1 or 2");
        checks.check(SW1_ == static_cast<IdxT>(1) || SW1_ == static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(TIFDlev_ == ZERO<RealT>, "TIFDlev must be 0");
        checks.check(IFDpu_ > ZERO<RealT> && IFDlim_ > ZERO<RealT>, "IFDpu and IFDlim must be positive");
        checks.check(VOELmax1_ > IFDlim_, "VOELmax1 must be greater than IFDlim");
        checks.check(K_ > ZERO<RealT> && Kscale1_ > ZERO<RealT> && Kscale2_ > ZERO<RealT>, "K, Kscale1, and Kscale2 must be positive");
        checks.check(TFDref2_ <= TFDref1_, "TFDref2 must be at most TFDref1");
        checks.check(KPoel_ > ZERO<RealT> || KIoel_ > ZERO<RealT>, "KPoel and KIoel must not both be zero");
        checks.check(KPvfe_ > ZERO<RealT> || KIvfe_ > ZERO<RealT>, "KPvfe and KIvfe must not both be zero");
        checks.check(VOELmin_ < VOELmax_, "VOELmin must be less than VOELmax");
        checks.check(VVFEmin_ < VVFEmax_, "VVFEmin must be less than VVFEmax");
        checks.check(OELInput_ != static_cast<IdxT>(0) || ports_.in.template get<Oel5cSignalInputs::ifd>().connected(), "ifd signal is required when OELInput is 0");
        checks.check(OELInput_ != static_cast<IdxT>(1) || ports_.in.template get<Oel5cSignalInputs::efd>().connected(), "efd signal is required when OELInput is 1");
        checks.check((OELInput_ != static_cast<IdxT>(2) && SW1_ != static_cast<IdxT>(2)) || ports_.in.template get<Oel5cSignalInputs::vfe>().connected(), "vfe signal is required when OELInput is 2 or SW1 is 2");
        checks.check(ports_.out.template get<Oel5cSignalOutputs::voel>().connected(), "voel output signal must be assigned");

        auto check_attached_signal = [&]<Oel5cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Oel5cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Oel5cSignalInputs::efd>("efd");
        check_attached_signal.template operator()<Oel5cSignalInputs::vfe>("vfe");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::initialize()
      {
        const auto IPU  = static_cast<size_t>(Oel5cInternalVariables::IPU);
        const auto VFEF = static_cast<size_t>(Oel5cInternalVariables::VFEF);
        const auto XLL  = static_cast<size_t>(Oel5cInternalVariables::XLL);
        const auto XPI  = static_cast<size_t>(Oel5cInternalVariables::XPI);
        const auto XV   = static_cast<size_t>(Oel5cInternalVariables::XV);
        const auto XT   = static_cast<size_t>(Oel5cInternalVariables::XT);
        const auto EI   = static_cast<size_t>(Oel5cInternalVariables::EI);
        const auto VPI  = static_cast<size_t>(Oel5cInternalVariables::VPI);
        const auto VVFE = static_cast<size_t>(Oel5cInternalVariables::VVFE);
        const auto VOEL = static_cast<size_t>(Oel5cInternalVariables::VOEL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Oel5c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Oel5cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Oel5cSignalInputs::efd>())
        {
          efd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Oel5cSignalInputs::vfe>())
        {
          vfe_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ifd = static_cast<RealT>(ifd_set_);
        const RealT efd = static_cast<RealT>(efd_set_);
        const RealT vfe = static_cast<RealT>(vfe_set_);

        ret = std::isfinite(ifd) && std::isfinite(efd) && std::isfinite(vfe);
        if (!ret)
        {
          Log::error() << "Oel5c: initial values must be finite\n";
          return 1;
        }

        const RealT ipu = Kscale1_ * (ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe);

        ret = (ONE<RealT> + sq_on_ * (ipu - ONE<RealT>) ) * ipu < IFDpu_;
        if (!ret)
        {
          Log::error() << "Oel5c: initial field signal is at or above the pickup level\n";
          return 1;
        }

        const RealT vfef   = Kscale2_ * vfe;
        const RealT xll    = ipu;
        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const RealT closed = static_cast<RealT>(0.01);
        const RealT xt     = -closed;
        const RealT sref   = Math::sigmoid(kT_ * (xt - IFDlim_));
        const RealT ei     = TFDref1_ + sref * (TFDref2_ - TFDref1_) - K_ * ipu;

        ret = KIoel_ == ZERO<RealT> || ei > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Oel5c: initial field signal is at or above the instantaneous reference\n";
          return 1;
        }

        RealT integral = ZERO<RealT>;
        if (KIoel_ > ZERO<RealT>)
        {
          integral = VOELmax_ + closed - KPoel_ * ei;
        }
        const RealT ev  = VFEref_ - vfef;
        const RealT xpi = integral;
        const RealT vpi = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(xpi + KPoel_ * ei), VOELmin_, VOELmax_));

        ret = reg_on_ == ZERO<RealT> || KIvfe_ == ZERO<RealT> || ev > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Oel5c: initial exciter field current is at or above VFEref\n";
          return 1;
        }

        RealT regulator = ZERO<RealT>;
        if (KIvfe_ > ZERO<RealT> && ev > ZERO<RealT>)
        {
          regulator = VVFEmax_ + closed - KPvfe_ * ev;
        }
        if (KIvfe_ > ZERO<RealT> && ev < ZERO<RealT>)
        {
          regulator = VVFEmin_ - closed - KPvfe_ * ev;
        }
        const RealT xv    = regulator;
        const RealT vvfe  = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(xv + KPvfe_ * ev), VVFEmin_, VVFEmax_));
        const RealT slev  = Math::sigmoid(static_cast<RealT>(15.0) * (ipu - IFDpulev_));
        const RealT sact  = slev + (ONE<RealT> - slev) * sref;
        const RealT vfree = Ibias_ + reg_on_ * (vvfe - Ibias_);
        const RealT voel  = vfree + sact * (vpi - vfree);

        y[IPU]  = ipu;
        y[VFEF] = vfef;
        y[XLL]  = xll;
        y[XPI]  = xpi;
        y[XV]   = xv;
        y[XT]   = xt;
        y[EI]   = ei;
        y[VPI]  = vpi;
        y[VVFE] = vvfe;
        y[VOEL] = voel;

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
      int Oel5c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto IPU  = static_cast<size_t>(Oel5cInternalVariables::IPU);
        const auto VFEF = static_cast<size_t>(Oel5cInternalVariables::VFEF);
        const auto XLL  = static_cast<size_t>(Oel5cInternalVariables::XLL);
        const auto XPI  = static_cast<size_t>(Oel5cInternalVariables::XPI);
        const auto XV   = static_cast<size_t>(Oel5cInternalVariables::XV);
        const auto XT   = static_cast<size_t>(Oel5cInternalVariables::XT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IPU]  = true;
        tag_[VFEF] = true;
        tag_[XLL]  = true;
        tag_[XPI]  = true;
        tag_[XV]   = true;
        tag_[XT]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD = static_cast<size_t>(Oel5cExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel5cExternalVariables::EFD);
        const auto VFE = static_cast<size_t>(Oel5cExternalVariables::VFE);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Oel5cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Oel5cSignalInputs::efd>())
        {
          ws_indices_[EFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Oel5cSignalInputs::vfe>())
        {
          ws_indices_[VFE] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Oel5c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD = static_cast<size_t>(Oel5cExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel5cExternalVariables::EFD);
        const auto VFE = static_cast<size_t>(Oel5cExternalVariables::VFE);

        auto* ws = ws_.getData();

        ws[IFD] = ifd_set_;
        ws[EFD] = efd_set_;
        ws[VFE] = vfe_set_;

        if (auto port = ports_.in.template get<Oel5cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Oel5cSignalInputs::efd>())
        {
          ws[EFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Oel5cSignalInputs::vfe>())
        {
          ws[VFE] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel5c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Oel5c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto IPU  = static_cast<size_t>(Oel5cInternalVariables::IPU);
        const auto VFEF = static_cast<size_t>(Oel5cInternalVariables::VFEF);
        const auto XLL  = static_cast<size_t>(Oel5cInternalVariables::XLL);
        const auto XPI  = static_cast<size_t>(Oel5cInternalVariables::XPI);
        const auto XV   = static_cast<size_t>(Oel5cInternalVariables::XV);
        const auto XT   = static_cast<size_t>(Oel5cInternalVariables::XT);
        const auto EI   = static_cast<size_t>(Oel5cInternalVariables::EI);
        const auto VPI  = static_cast<size_t>(Oel5cInternalVariables::VPI);
        const auto VVFE = static_cast<size_t>(Oel5cInternalVariables::VVFE);
        const auto VOEL = static_cast<size_t>(Oel5cInternalVariables::VOEL);

        const auto IFD = static_cast<size_t>(Oel5cExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel5cExternalVariables::EFD);
        const auto VFE = static_cast<size_t>(Oel5cExternalVariables::VFE);

        const ScalarT ipu  = y[IPU];
        const ScalarT vfef = y[VFEF];
        const ScalarT xll  = y[XLL];
        const ScalarT xpi  = y[XPI];
        const ScalarT xv   = y[XV];
        const ScalarT xt   = y[XT];
        const ScalarT ei   = y[EI];
        const ScalarT vpi  = y[VPI];
        const ScalarT vvfe = y[VVFE];
        const ScalarT voel = y[VOEL];

        const ScalarT ipu_dot  = yp[IPU];
        const ScalarT vfef_dot = yp[VFEF];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xpi_dot  = yp[XPI];
        const ScalarT xv_dot   = yp[XV];
        const ScalarT xt_dot   = yp[XT];

        const ScalarT ifd = ws[IFD];
        const ScalarT efd = ws[EFD];
        const ScalarT vfe = ws[VFE];

        const ScalarT uf    = ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe;
        const ScalarT sref  = Math::sigmoid(kT_ * (xt - IFDlim_));
        const ScalarT slev  = Math::sigmoid(static_cast<RealT>(15.0) * (ipu - IFDpulev_));
        const ScalarT sact  = slev + (ONE<RealT> - slev) * sref;
        const ScalarT rt    = ((ONE<RealT> + sq_on_ * (ipu - ONE<RealT>) ) * ipu - IFDpu_ - KIFDT_ * xt) / Toel_;
        const ScalarT upi   = xpi + KPoel_ * ei;
        const ScalarT ev    = VFEref_ - vfef;
        const ScalarT uv    = xv + KPvfe_ * ev;
        const ScalarT vfree = Ibias_ + reg_on_ * (vvfe - Ibias_);

        f[IPU]  = -ipu_dot + (Kscale1_ * uf - ipu) / TF1_;
        f[VFEF] = -vfef_dot + (Kscale2_ * vfe - vfef) / TF2_;
        f[XLL]  = -xll_dot + (ipu - xll) / TBoel_;
        f[XPI]  = -xpi_dot + KIoel_ * sharpAntiwindup(upi, ei, VOELmin_, VOELmax_);
        f[XV]   = -xv_dot + KIvfe_ * sharpAntiwindup(uv, ev, VVFEmin_, VVFEmax_);
        f[XT]   = -xt_dot + sharpAntiwindup(xt, rt, ZERO<RealT>, VOELmax1_);
        f[EI]   = -ei + TFDref1_ + sref * (TFDref2_ - TFDref1_) - K_ * Math::leadlag(ipu, xll, TCoel_, TBoel_);
        f[VPI]  = -vpi + sharpClamp(upi, VOELmin_, VOELmax_);
        f[VVFE] = -vvfe + sharpClamp(uv, VVFEmin_, VVFEmax_);
        f[VOEL] = -voel + vfree + sact * (vpi - vfree);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative with a narrow transition
       *
       * Same rule as Math::antiwindup() on arguments scaled by 15.
       *
       * @param[in] x Limited state or output.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Oel5c<scalar_type, index_type>::sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        const ScalarT fs    = sharp * f;
        return Math::antiwindup(xs, fs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Smooth clamp with a narrow transition
       *
       * Same rule as Math::clamp() on arguments scaled by 15.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Oel5c<scalar_type, index_type>::sharpClamp(ScalarT x, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        return Math::clamp(xs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Oel5c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Oel5c");

        OELInput_ = reader.readInteger(Params::OELInput).value_or(OELInput_);
        IFDpu_    = reader.readReal(Params::IFDpu).value_or(IFDpu_);
        IFDlim_   = reader.readReal(Params::IFDlim).value_or(IFDlim_);
        VOELmax1_ = reader.readReal(Params::VOELmax1).value_or(VOELmax1_);
        Toel_     = reader.readNonNegative(Params::Toel).value_or(Toel_);
        KIFDT_    = reader.readNonNegative(Params::KIFDT).value_or(KIFDT_);
        K_        = reader.readReal(Params::K).value_or(K_);
        TCoel_    = reader.readNonNegative(Params::TCoel).value_or(TCoel_);
        TBoel_    = reader.readNonNegative(Params::TBoel).value_or(TBoel_);
        IFDpulev_ = reader.readReal(Params::IFDpulev).value_or(IFDpulev_);
        TIFDlev_  = reader.readNonNegative(Params::TIFDlev).value_or(TIFDlev_);
        TFDref1_  = reader.readReal(Params::TFDref1).value_or(TFDref1_);
        TFDref2_  = reader.readReal(Params::TFDref2).value_or(TFDref2_);
        KPoel_    = reader.readNonNegative(Params::KPoel).value_or(KPoel_);
        KIoel_    = reader.readNonNegative(Params::KIoel).value_or(KIoel_);
        VOELmax_  = reader.readReal(Params::VOELmax).value_or(VOELmax_);
        VOELmin_  = reader.readReal(Params::VOELmin).value_or(VOELmin_);
        KPvfe_    = reader.readNonNegative(Params::KPvfe).value_or(KPvfe_);
        KIvfe_    = reader.readNonNegative(Params::KIvfe).value_or(KIvfe_);
        VVFEmax_  = reader.readReal(Params::VVFEmax).value_or(VVFEmax_);
        VVFEmin_  = reader.readReal(Params::VVFEmin).value_or(VVFEmin_);
        Kscale1_  = reader.readReal(Params::Kscale1).value_or(Kscale1_);
        TF1_      = reader.readNonNegative(Params::TF1).value_or(TF1_);
        Kscale2_  = reader.readReal(Params::Kscale2).value_or(Kscale2_);
        TF2_      = reader.readNonNegative(Params::TF2).value_or(TF2_);
        VFEref_   = reader.readReal(Params::VFEref).value_or(VFEref_);
        SW1_      = reader.readInteger(Params::SW1).value_or(SW1_);
        Ibias_    = reader.readReal(Params::Ibias).value_or(Ibias_);
        K1_       = reader.readInteger(Params::K1).value_or(K1_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel5c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[static_cast<size_t>(Oel5cInternalVariables::VOEL)]; });
        monitor_->set(Variable::ipu, [this]
                      { return y_.getData()[static_cast<size_t>(Oel5cInternalVariables::IPU)]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[static_cast<size_t>(Oel5cInternalVariables::XT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Oel5c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Oel5c: Toel, TBoel, TF1, and TF2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel5c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Toel_ < TIME_CONSTANT_MINIMUM || TBoel_ < TIME_CONSTANT_MINIMUM || TF1_ < TIME_CONSTANT_MINIMUM || TF2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Toel_  = std::max(Toel_, TIME_CONSTANT_MINIMUM);
        TBoel_ = std::max(TBoel_, TIME_CONSTANT_MINIMUM);
        TF1_   = std::max(TF1_, TIME_CONSTANT_MINIMUM);
        TF2_   = std::max(TF2_, TIME_CONSTANT_MINIMUM);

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
        if (K1_ == static_cast<IdxT>(2))
        {
          sq_on_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(2))
        {
          reg_on_ = ONE<RealT>;
        }
        kT_ = ONE<RealT> / IFDlim_;
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
