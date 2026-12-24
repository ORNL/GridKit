/**
 * @file Basoel2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BASOEL2 limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/BASOEL2/Basoel2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/BASOEL2/Basoel2Data.hpp>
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
       * @brief Construct a BASOEL2 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Basoel2<scalar_type, index_type>::Basoel2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Basoel2InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Basoel2<scalar_type, index_type>::~Basoel2()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::allocate()
      {
        const auto VOEL = static_cast<size_t>(Basoel2InternalVariables::VOEL);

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

        const auto signal_size = Utilities::enum_size<Basoel2ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Basoel2SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BASOEL2 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Basoel2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Basoel2");

        bus_ports_.verify(checks);

        checks.check(OELIn_ >= static_cast<IdxT>(0) && OELIn_ <= static_cast<IdxT>(2), "OELIn must be 0, 1, or 2");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(OEL3_ > ZERO<RealT> && OEL2_ >= OEL3_ && OEL1_ >= OEL2_, "OEL1, OEL2, and OEL3 must be positive and in decreasing order");
        checks.check(oel_on_ == ZERO<RealT> || OELIn_ != static_cast<IdxT>(0) || ports_.in.template get<Basoel2SignalInputs::efd>().connected(), "efd signal is required when OELIn is 0");
        checks.check(oel_on_ == ZERO<RealT> || OELIn_ != static_cast<IdxT>(1) || ports_.in.template get<Basoel2SignalInputs::ifd>().connected(), "ifd signal is required when OELIn is 1");
        checks.check(oel_on_ == ZERO<RealT> || OELIn_ != static_cast<IdxT>(2) || ports_.in.template get<Basoel2SignalInputs::vfe>().connected(), "vfe signal is required when OELIn is 2");
        checks.check(ports_.out.template get<Basoel2SignalOutputs::voel>().connected(), "voel output signal must be assigned");

        auto check_attached_signal = [&]<Basoel2SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Basoel2SignalInputs::efd>("efd");
        check_attached_signal.template operator()<Basoel2SignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Basoel2SignalInputs::vfe>("vfe");
        check_attached_signal.template operator()<Basoel2SignalInputs::freq>("freq");
        check_attached_signal.template operator()<Basoel2SignalInputs::vref>("vref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::initialize()
      {
        const auto OELS = static_cast<size_t>(Basoel2InternalVariables::OELS);
        const auto XI   = static_cast<size_t>(Basoel2InternalVariables::XI);
        const auto FS   = static_cast<size_t>(Basoel2InternalVariables::FS);
        const auto X1   = static_cast<size_t>(Basoel2InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Basoel2InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Basoel2InternalVariables::X3);
        const auto VTF  = static_cast<size_t>(Basoel2InternalVariables::VTF);
        const auto EF   = static_cast<size_t>(Basoel2InternalVariables::EF);
        const auto VTOP = static_cast<size_t>(Basoel2InternalVariables::VTOP);
        const auto VOEL = static_cast<size_t>(Basoel2InternalVariables::VOEL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Basoel2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT ec = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Basoel2SignalInputs::efd>())
        {
          efd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Basoel2SignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Basoel2SignalInputs::vfe>())
        {
          vfe_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Basoel2SignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Basoel2SignalInputs::vref>())
        {
          vref_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT efd  = static_cast<RealT>(efd_set_);
        const RealT ifd  = static_cast<RealT>(ifd_set_);
        const RealT vfe  = static_cast<RealT>(vfe_set_);
        const RealT freq = static_cast<RealT>(freq_set_);
        const RealT vref = static_cast<RealT>(vref_set_);

        ret = std::isfinite(ec) && std::isfinite(efd) && std::isfinite(ifd) && std::isfinite(vfe) && std::isfinite(freq) && std::isfinite(vref);
        if (!ret)
        {
          Log::error() << "Basoel2: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Basoel2: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT oels = efd_on_ * efd + ifd_on_ * ifd + vfe_on_ * vfe;

        ret = oel_on_ == ZERO<RealT> || oels < static_cast<RealT>(0.998) * OEL3_;
        if (!ret)
        {
          Log::error() << "Basoel2: initial field signal is at or above the continuous level\n";
          return 1;
        }

        const RealT fs     = freq;
        const RealT vtf    = ec;
        const RealT vtop   = vref;
        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const RealT closed = static_cast<RealT>(0.01);
        const RealT lim1   = Math::sigmoid(sharp_ * (oels - DROP_ * OEL1_));
        const RealT lim2   = Math::sigmoid(sharp_ * (oels - DROP_ * OEL2_));
        const RealT lim3   = Math::sigmoid(sharp_ * (oels - DROP_ * OEL3_));

        // Only a disabled limiter can start above a level
        RealT timer1 = -closed;
        RealT timer2 = -closed;
        RealT timer3 = -closed;
        if (lim1 > HALF<RealT>)
        {
          timer1 = TWO<RealT> + closed;
        }
        if (lim2 > HALF<RealT>)
        {
          timer2 = TWO<RealT> + closed;
        }
        if (lim3 > HALF<RealT>)
        {
          timer3 = TWO<RealT> + closed;
        }
        const RealT x1       = timer1;
        const RealT x2       = timer2;
        const RealT x3       = timer3;
        const RealT ref2     = OEL1_ + Math::sigmoid(sharp_ * (x2 - static_cast<RealT>(0.99))) * (OEL2_ - OEL1_);
        const RealT iref     = ref2 + Math::sigmoid(sharp_ * (x3 - static_cast<RealT>(0.99))) * (OEL3_ - ref2);
        const RealT ef       = Kp_ * (oels - iref);
        RealT       integral = ZERO<RealT>;
        if (Ki_ > ZERO<RealT> && ef < ZERO<RealT>)
        {
          integral = -closed;
        }
        if (Ki_ > ZERO<RealT> && ef > ZERO<RealT>)
        {
          integral = vtop + closed;
        }
        const RealT xi   = integral;
        const RealT act1 = Math::sigmoid(sharp_ * (x1 - static_cast<RealT>(0.99)));
        const RealT act2 = Math::sigmoid(sharp_ * (x2 - static_cast<RealT>(0.99)));
        const RealT act3 = Math::sigmoid(sharp_ * (x3 - static_cast<RealT>(0.99)));
        const RealT gate = oel_on_ * (ONE<RealT> - (ONE<RealT> - act1) * (ONE<RealT> - act2) * (ONE<RealT> - act3));
        const RealT vlim = Math::min(Math::ramp(ef + xi), vtop);
        const RealT vhz  = vhz_on_ * Math::min(Math::max(KVHz_ * fs, VHzmin_) - vtf, ZERO<RealT>);
        const RealT voel = vhz - gate * vlim;

        y[OELS] = oels;
        y[XI]   = xi;
        y[FS]   = fs;
        y[X1]   = x1;
        y[X2]   = x2;
        y[X3]   = x3;
        y[VTF]  = vtf;
        y[EF]   = ef;
        y[VTOP] = vtop;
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
      int Basoel2<scalar_type, index_type>::tagDifferentiable()
      {
        const auto OELS = static_cast<size_t>(Basoel2InternalVariables::OELS);
        const auto XI   = static_cast<size_t>(Basoel2InternalVariables::XI);
        const auto FS   = static_cast<size_t>(Basoel2InternalVariables::FS);
        const auto X1   = static_cast<size_t>(Basoel2InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Basoel2InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Basoel2InternalVariables::X3);
        const auto VTF  = static_cast<size_t>(Basoel2InternalVariables::VTF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OELS] = true;
        tag_[XI]   = true;
        tag_[FS]   = true;
        tag_[X1]   = true;
        tag_[X2]   = true;
        tag_[X3]   = true;
        tag_[VTF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::setSignalIndices()
      {
        const auto EFD  = static_cast<size_t>(Basoel2ExternalVariables::EFD);
        const auto IFD  = static_cast<size_t>(Basoel2ExternalVariables::IFD);
        const auto VFE  = static_cast<size_t>(Basoel2ExternalVariables::VFE);
        const auto FREQ = static_cast<size_t>(Basoel2ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Basoel2ExternalVariables::VREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Basoel2SignalInputs::efd>())
        {
          ws_indices_[EFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::vfe>())
        {
          ws_indices_[VFE] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::evaluateResidual()
      {
        const auto EFD  = static_cast<size_t>(Basoel2ExternalVariables::EFD);
        const auto IFD  = static_cast<size_t>(Basoel2ExternalVariables::IFD);
        const auto VFE  = static_cast<size_t>(Basoel2ExternalVariables::VFE);
        const auto FREQ = static_cast<size_t>(Basoel2ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Basoel2ExternalVariables::VREF);

        auto* ws = ws_.getData();

        ws[EFD]  = efd_set_;
        ws[IFD]  = ifd_set_;
        ws[VFE]  = vfe_set_;
        ws[FREQ] = freq_set_;
        ws[VREF] = vref_set_;

        if (auto port = ports_.in.template get<Basoel2SignalInputs::efd>())
        {
          ws[EFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::vfe>())
        {
          ws[VFE] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Basoel2SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Basoel2<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Basoel2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto OELS = static_cast<size_t>(Basoel2InternalVariables::OELS);
        const auto XI   = static_cast<size_t>(Basoel2InternalVariables::XI);
        const auto FS   = static_cast<size_t>(Basoel2InternalVariables::FS);
        const auto X1   = static_cast<size_t>(Basoel2InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Basoel2InternalVariables::X2);
        const auto X3   = static_cast<size_t>(Basoel2InternalVariables::X3);
        const auto VTF  = static_cast<size_t>(Basoel2InternalVariables::VTF);
        const auto EF   = static_cast<size_t>(Basoel2InternalVariables::EF);
        const auto VTOP = static_cast<size_t>(Basoel2InternalVariables::VTOP);
        const auto VOEL = static_cast<size_t>(Basoel2InternalVariables::VOEL);

        const auto EFD  = static_cast<size_t>(Basoel2ExternalVariables::EFD);
        const auto IFD  = static_cast<size_t>(Basoel2ExternalVariables::IFD);
        const auto VFE  = static_cast<size_t>(Basoel2ExternalVariables::VFE);
        const auto FREQ = static_cast<size_t>(Basoel2ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Basoel2ExternalVariables::VREF);

        const ScalarT oels = y[OELS];
        const ScalarT xi   = y[XI];
        const ScalarT fs   = y[FS];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT vtf  = y[VTF];
        const ScalarT ef   = y[EF];
        const ScalarT vtop = y[VTOP];
        const ScalarT voel = y[VOEL];

        const ScalarT oels_dot = yp[OELS];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT fs_dot   = yp[FS];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT x3_dot   = yp[X3];
        const ScalarT vtf_dot  = yp[VTF];

        const ScalarT efd  = ws[EFD];
        const ScalarT ifd  = ws[IFD];
        const ScalarT vfe  = ws[VFE];
        const ScalarT freq = ws[FREQ];
        const ScalarT vref = ws[VREF];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT uf   = efd_on_ * efd + ifd_on_ * ifd + vfe_on_ * vfe;
        const ScalarT lim1 = Math::sigmoid(sharp_ * (oels - DROP_ * OEL1_));
        const ScalarT lim2 = Math::sigmoid(sharp_ * (oels - DROP_ * OEL2_));
        const ScalarT lim3 = Math::sigmoid(sharp_ * (oels - DROP_ * OEL3_));
        const ScalarT act1 = Math::sigmoid(sharp_ * (x1 - static_cast<RealT>(0.99)));
        const ScalarT act2 = Math::sigmoid(sharp_ * (x2 - static_cast<RealT>(0.99)));
        const ScalarT act3 = Math::sigmoid(sharp_ * (x3 - static_cast<RealT>(0.99)));
        const ScalarT ref2 = OEL1_ + act2 * (OEL2_ - OEL1_);
        const ScalarT iref = ref2 + act3 * (OEL3_ - ref2);
        const ScalarT gate = oel_on_ * (ONE<RealT> - (ONE<RealT> - act1) * (ONE<RealT> - act2) * (ONE<RealT> - act3));
        const ScalarT vlim = Math::min(Math::ramp(ef + xi), vtop);
        const ScalarT vhz  = vhz_on_ * Math::min(Math::max(KVHz_ * fs, VHzmin_) - vtf, ZERO<RealT>);

        f[OELS] = -oels_dot + (uf - oels) / TRoel_;
        f[XI]   = -xi_dot + Ki_ * integratorRate(xi, ef, vtop);
        f[FS]   = -fs_dot + (freq - fs) / TRVHz_;
        f[X1]   = -x1_dot + sharpAntiwindup(x1, (TWO<RealT> * lim1 - ONE<RealT>) / Tsum1_, ZERO<RealT>, TWO<RealT>);
        f[X2]   = -x2_dot + sharpAntiwindup(x2, (TWO<RealT> * lim2 - ONE<RealT>) / Tsum2_, ZERO<RealT>, TWO<RealT>);
        f[X3]   = -x3_dot + sharpAntiwindup(x3, (TWO<RealT> * lim3 - ONE<RealT>) / Tsum3_, ZERO<RealT>, TWO<RealT>);
        f[VTF]  = -vtf_dot + (ec - vtf) / Tm_;
        f[EF]   = -ef + Kp_ * (oels - iref);
        f[VTOP] = -vtop + vref;
        f[VOEL] = -voel + vhz - gate * vlim;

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
      __attribute__((always_inline)) inline scalar_type Basoel2<scalar_type, index_type>::sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        const ScalarT fs    = sharp * f;
        return Math::antiwindup(xs, fs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Smooth anti-windup derivative between 0 and a signal
       *
       * Same rule as sharpAntiwindup() with a variable upper limit.
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Basoel2<scalar_type, index_type>::integratorRate(ScalarT x, ScalarT f, ScalarT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT above = Math::sigmoid(sharp * x);
        const ScalarT below = Math::sigmoid(sharp * (upper - x));
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-sharp * f) + (ONE<RealT> - above) * Math::sigmoid(sharp * f)) * f;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Basoel2");

        OELFlag_ = reader.readInteger(Params::OELFlag).value_or(OELFlag_);
        VHzFlag_ = reader.readInteger(Params::VHzFlag).value_or(VHzFlag_);
        OELIn_   = reader.readInteger(Params::OELIn).value_or(OELIn_);
        TRoel_   = reader.readNonNegative(Params::TRoel).value_or(TRoel_);
        Kp_      = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_      = reader.readNonNegative(Params::Ki).value_or(Ki_);
        OEL1_    = reader.readReal(Params::OEL1).value_or(OEL1_);
        OET1_    = reader.readNonNegative(Params::OET1).value_or(OET1_);
        OEL2_    = reader.readReal(Params::OEL2).value_or(OEL2_);
        OET2_    = reader.readNonNegative(Params::OET2).value_or(OET2_);
        OEL3_    = reader.readReal(Params::OEL3).value_or(OEL3_);
        OET3_    = reader.readNonNegative(Params::OET3).value_or(OET3_);
        TRVHz_   = reader.readNonNegative(Params::TRVHz).value_or(TRVHz_);
        KVHz_    = reader.readReal(Params::KVHz).value_or(KVHz_);
        VHzmin_  = reader.readReal(Params::VHzmin).value_or(VHzmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[static_cast<size_t>(Basoel2InternalVariables::VOEL)]; });
        monitor_->set(Variable::oelsens, [this]
                      { return y_.getData()[static_cast<size_t>(Basoel2InternalVariables::OELS)]; });
        monitor_->set(Variable::oel1timer, [this]
                      { return y_.getData()[static_cast<size_t>(Basoel2InternalVariables::X1)]; });
        monitor_->set(Variable::oel2timer, [this]
                      { return y_.getData()[static_cast<size_t>(Basoel2InternalVariables::X2)]; });
        monitor_->set(Variable::oel3timer, [this]
                      { return y_.getData()[static_cast<size_t>(Basoel2InternalVariables::X3)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Basoel2: TRoel, OET1, and TRVHz below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Basoel2<scalar_type, index_type>::setDerivedParameters()
      {
        if (TRoel_ < TIME_CONSTANT_MINIMUM || OET1_ < TIME_CONSTANT_MINIMUM || TRVHz_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TRoel_ = std::max(TRoel_, TIME_CONSTANT_MINIMUM);
        OET1_  = std::max(OET1_, TIME_CONSTANT_MINIMUM);
        TRVHz_ = std::max(TRVHz_, TIME_CONSTANT_MINIMUM);

        if (OELIn_ == static_cast<IdxT>(0))
        {
          efd_on_ = ONE<RealT>;
        }
        if (OELIn_ == static_cast<IdxT>(1))
        {
          ifd_on_ = ONE<RealT>;
        }
        if (OELIn_ == static_cast<IdxT>(2))
        {
          vfe_on_ = ONE<RealT>;
        }
        if (OELFlag_ != static_cast<IdxT>(0))
        {
          oel_on_ = ONE<RealT>;
        }
        if (VHzFlag_ != static_cast<IdxT>(0))
        {
          vhz_on_ = ONE<RealT>;
        }
        Tsum1_ = OET1_;
        Tsum2_ = OET1_ + OET2_;
        Tsum3_ = OET1_ + OET2_ + OET3_;
        DROP_  = static_cast<RealT>(0.999);
        sharp_ = static_cast<RealT>(15.0);
        Tm_    = static_cast<RealT>(1.0e-3);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Basoel2<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Basoel2<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
