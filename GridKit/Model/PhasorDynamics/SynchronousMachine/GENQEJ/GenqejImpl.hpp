/**
 * @file GenqejImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENQEJ machine model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENQEJ/Genqej.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENQEJ/GenqejData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a GENQEJ machine from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Genqej<scalar_type, index_type>::Genqej(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<GenqejInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Genqej<scalar_type, index_type>::~Genqej()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors and link the output signals
     */
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::allocate()
    {
      const auto OMEGA = static_cast<size_t>(GenqejInternalVariables::OMEGA);
      const auto IR    = static_cast<size_t>(GenqejInternalVariables::IR);
      const auto II    = static_cast<size_t>(GenqejInternalVariables::II);
      const auto IFD   = static_cast<size_t>(GenqejInternalVariables::IFD);
      const auto PE    = static_cast<size_t>(GenqejInternalVariables::PE);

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
      h_.resize(2);
      h_.setToZero();

      const auto signal_size = Utilities::enum_size<GenqejExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      auto* y = y_.getData();

      if (auto port = ports_.out.template get<GenqejSignalOutputs::speed>())
      {
        port.link(&y[OMEGA], &(this->getVariableIndex(static_cast<IdxT>(OMEGA))));
      }
      if (auto port = ports_.out.template get<GenqejSignalOutputs::ifd>())
      {
        port.link(&y[IFD], &(this->getVariableIndex(static_cast<IdxT>(IFD))));
      }
      if (auto port = ports_.out.template get<GenqejSignalOutputs::pelec>())
      {
        port.link(&y[PE], &(this->getVariableIndex(static_cast<IdxT>(PE))));
      }
      if (auto port = ports_.out.template get<GenqejSignalOutputs::ir>())
      {
        port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
      }
      if (auto port = ports_.out.template get<GenqejSignalOutputs::ii>())
      {
        port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the GENQEJ configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Genqej<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Genqej");

      bus_ports_.verify(checks);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(ZERO<RealT> <= Xl_ && Xl_ < Xdp_ && Xdp_ <= Xd_, "Xl, Xdp, and Xd must satisfy 0 <= Xl < Xdp <= Xd");
      checks.check(Xl_ < Xqpm_ && Xqpm_ <= Xq_, "Xl, Xqp, and Xq must satisfy Xl < Xqp <= Xq");
      checks.check(ZERO<RealT> < Xdppm_ && Xl_ <= Xdppm_ && Xdppm_ <= Xdp_, "Xdpp must be positive, at least Xl, and at most Xdp");
      checks.check(ZERO<RealT> < Xqppm_ && Xl_ <= Xqppm_ && Xqppm_ <= Xqpm_, "Xqpp must be positive, at least Xl, and at most Xqp");
      checks.check((S10_ == ZERO<RealT> && S12_ == ZERO<RealT>) || S10_ < S12_, "S10 must be less than S12 when saturation is enabled");
      checks.check(S12_ == ZERO<RealT> || S10_ > ZERO<RealT> || SatFunc_ == 1 || SatFunc_ == 2, "S10 must be positive when exponential saturation is enabled");

      auto check_attached_signal = [&]<GenqejSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<GenqejSignalInputs::pmech>("pmech");
      check_attached_signal.template operator()<GenqejSignalInputs::efd>("efd");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::initialize()
    {
      const auto DELTA  = static_cast<size_t>(GenqejInternalVariables::DELTA);
      const auto OMEGA  = static_cast<size_t>(GenqejInternalVariables::OMEGA);
      const auto EQP    = static_cast<size_t>(GenqejInternalVariables::EQP);
      const auto PSIDP  = static_cast<size_t>(GenqejInternalVariables::PSIDP);
      const auto EDP    = static_cast<size_t>(GenqejInternalVariables::EDP);
      const auto PSIQP  = static_cast<size_t>(GenqejInternalVariables::PSIQP);
      const auto PSIDPP = static_cast<size_t>(GenqejInternalVariables::PSIDPP);
      const auto PSIQPP = static_cast<size_t>(GenqejInternalVariables::PSIQPP);
      const auto KSAT   = static_cast<size_t>(GenqejInternalVariables::KSAT);
      const auto TE     = static_cast<size_t>(GenqejInternalVariables::TE);
      const auto ID     = static_cast<size_t>(GenqejInternalVariables::ID);
      const auto IQ     = static_cast<size_t>(GenqejInternalVariables::IQ);
      const auto IR     = static_cast<size_t>(GenqejInternalVariables::IR);
      const auto II     = static_cast<size_t>(GenqejInternalVariables::II);
      const auto IFD    = static_cast<size_t>(GenqejInternalVariables::IFD);
      const auto PE     = static_cast<size_t>(GenqejInternalVariables::PE);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Genqej: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ir = ir_;
      const RealT ii = ii_;

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
      if (!ret)
      {
        Log::error() << "Genqej: initial values must be finite\n";
        return 1;
      }

      ret = vr * vr + vi * vi > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Genqej: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT irm   = this->toComponentBase(ir);
      const RealT iim   = this->toComponentBase(ii);
      const RealT vagr  = vr + Ra_ * irm - Xl_ * iim;
      const RealT vagi  = vi + Ra_ * iim + Xl_ * irm;
      const RealT psiag = std::sqrt(vagr * vagr + vagi * vagi);

      ret = psiag > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Genqej: initial air-gap flux must be nonzero\n";
        return 1;
      }

      const RealT psisat = psiag + Kis_ * std::sqrt(irm * irm + iim * iim + std::numeric_limits<RealT>::epsilon());
      const RealT ksat   = SE_ * std::exp(nsat_ * std::log(psisat)) + (SB_ + SC_ / psisat) * Math::qramp(psisat - SA_);
      const RealT satd   = ONE<RealT> + ksat;
      const RealT xds    = Xl_ + (Xdppm_ - Xl_) / satd;
      const RealT xqs    = Xl_ + (Xqppm_ - Xl_) / satd;
      const RealT xqss   = Xl_ + (Xq_ - Xl_) / satd;
      const RealT delta  = std::atan2(vi + Ra_ * iim + xqss * irm, vr + Ra_ * irm - xqss * iim);
      const RealT omega  = ZERO<RealT>;
      const RealT id     = irm * std::sin(delta) - iim * std::cos(delta);
      const RealT iq     = irm * std::cos(delta) + iim * std::sin(delta);
      const RealT vqt    = vr * std::cos(delta) + vi * std::sin(delta);
      const RealT psidpp = vqt + Ra_ * iq + xds * id;
      const RealT psiqpp = -(Xq_ - Xqppm_) * iq / satd;
      const RealT psidp  = psidpp - (Xdppm_ - Xl_) * id / satd;
      const RealT eqp    = psidp + Xd2_ * id / satd;
      const RealT edp    = Xq1_ * iq / satd;
      const RealT psiqp  = edp + Xq2_ * iq / satd;
      const RealT te     = (psidpp - xds * id) * iq - (psiqpp - xqs * iq) * id;
      const RealT ifd    = satd * eqp + Xd1_ * id;
      const RealT pe     = vr * ir + vi * ii;

      y[DELTA]  = delta;
      y[OMEGA]  = omega;
      y[EQP]    = eqp;
      y[PSIDP]  = psidp;
      y[EDP]    = edp;
      y[PSIQP]  = psiqp;
      y[PSIDPP] = psidpp;
      y[PSIQPP] = psiqpp;
      y[KSAT]   = ksat;
      y[TE]     = te;
      y[ID]     = id;
      y[IQ]     = iq;
      y[IR]     = ir;
      y[II]     = ii;
      y[IFD]    = ifd;
      y[PE]     = pe;

      pmech_set_ = this->toSystemBase(te);
      if (auto port = ports_.in.template get<GenqejSignalInputs::pmech>())
      {
        port.writeValue(pmech_set_);
      }
      efd_set_ = ifd;
      if (auto port = ports_.in.template get<GenqejSignalInputs::efd>())
      {
        port.writeValue(efd_set_);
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
    int Genqej<scalar_type, index_type>::tagDifferentiable()
    {
      const auto DELTA = static_cast<size_t>(GenqejInternalVariables::DELTA);
      const auto OMEGA = static_cast<size_t>(GenqejInternalVariables::OMEGA);
      const auto EQP   = static_cast<size_t>(GenqejInternalVariables::EQP);
      const auto PSIDP = static_cast<size_t>(GenqejInternalVariables::PSIDP);
      const auto EDP   = static_cast<size_t>(GenqejInternalVariables::EDP);
      const auto PSIQP = static_cast<size_t>(GenqejInternalVariables::PSIQP);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[DELTA] = true;
      tag_[OMEGA] = true;
      tag_[EQP]   = true;
      tag_[PSIDP] = true;
      tag_[EDP]   = true;
      tag_[PSIQP] = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::setSignalIndices()
    {
      const auto PMECH = static_cast<size_t>(GenqejExternalVariables::PMECH);
      const auto EFD   = static_cast<size_t>(GenqejExternalVariables::EFD);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<GenqejSignalInputs::pmech>())
      {
        ws_indices_[PMECH] = port.signalVariableIndex();
      }
      if (auto port = ports_.in.template get<GenqejSignalInputs::efd>())
      {
        ws_indices_[EFD] = port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::evaluateResidual()
    {
      const auto PMECH = static_cast<size_t>(GenqejExternalVariables::PMECH);
      const auto EFD   = static_cast<size_t>(GenqejExternalVariables::EFD);

      auto* ws = ws_.getData();

      ws[PMECH] = pmech_set_;
      ws[EFD]   = efd_set_;

      if (auto port = ports_.in.template get<GenqejSignalInputs::pmech>())
      {
        ws[PMECH] = port.readSignal();
      }
      if (auto port = ports_.in.template get<GenqejSignalInputs::efd>())
      {
        ws[EFD] = port.readSignal();
      }

      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, ws, f);
      f_.setDataUpdated();

      auto* h = h_.getData();
      evaluateBusResidual(y, yp, wb, h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Genqej<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Genqej<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto DELTA  = static_cast<size_t>(GenqejInternalVariables::DELTA);
      const auto OMEGA  = static_cast<size_t>(GenqejInternalVariables::OMEGA);
      const auto EQP    = static_cast<size_t>(GenqejInternalVariables::EQP);
      const auto PSIDP  = static_cast<size_t>(GenqejInternalVariables::PSIDP);
      const auto EDP    = static_cast<size_t>(GenqejInternalVariables::EDP);
      const auto PSIQP  = static_cast<size_t>(GenqejInternalVariables::PSIQP);
      const auto PSIDPP = static_cast<size_t>(GenqejInternalVariables::PSIDPP);
      const auto PSIQPP = static_cast<size_t>(GenqejInternalVariables::PSIQPP);
      const auto KSAT   = static_cast<size_t>(GenqejInternalVariables::KSAT);
      const auto TE     = static_cast<size_t>(GenqejInternalVariables::TE);
      const auto ID     = static_cast<size_t>(GenqejInternalVariables::ID);
      const auto IQ     = static_cast<size_t>(GenqejInternalVariables::IQ);
      const auto IR     = static_cast<size_t>(GenqejInternalVariables::IR);
      const auto II     = static_cast<size_t>(GenqejInternalVariables::II);
      const auto IFD    = static_cast<size_t>(GenqejInternalVariables::IFD);
      const auto PE     = static_cast<size_t>(GenqejInternalVariables::PE);

      const auto PMECH = static_cast<size_t>(GenqejExternalVariables::PMECH);
      const auto EFD   = static_cast<size_t>(GenqejExternalVariables::EFD);

      const ScalarT delta  = y[DELTA];
      const ScalarT omega  = y[OMEGA];
      const ScalarT eqp    = y[EQP];
      const ScalarT psidp  = y[PSIDP];
      const ScalarT edp    = y[EDP];
      const ScalarT psiqp  = y[PSIQP];
      const ScalarT psidpp = y[PSIDPP];
      const ScalarT psiqpp = y[PSIQPP];
      const ScalarT ksat   = y[KSAT];
      const ScalarT te     = y[TE];
      const ScalarT id     = y[ID];
      const ScalarT iq     = y[IQ];
      const ScalarT ir     = y[IR];
      const ScalarT ii     = y[II];
      const ScalarT ifd    = y[IFD];
      const ScalarT pe     = y[PE];

      const ScalarT delta_dot = yp[DELTA];
      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT eqp_dot   = yp[EQP];
      const ScalarT psidp_dot = yp[PSIDP];
      const ScalarT edp_dot   = yp[EDP];
      const ScalarT psiqp_dot = yp[PSIQP];

      const ScalarT pmech = this->toComponentBase(ws[PMECH]);
      const ScalarT efd   = ws[EFD];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT sind   = std::sin(delta);
      const ScalarT cosd   = std::cos(delta);
      const ScalarT vdt    = vr * sind - vi * cosd;
      const ScalarT vqt    = vr * cosd + vi * sind;
      const ScalarT vqag   = vqt + Ra_ * iq + Xl_ * id;
      const ScalarT vdag   = vdt + Ra_ * id - Xl_ * iq;
      const ScalarT psiag  = std::sqrt(vqag * vqag + vdag * vdag) / (ONE<RealT> + omega);
      const ScalarT psisat = psiag + Kis_ * std::sqrt(id * id + iq * iq + std::numeric_limits<RealT>::epsilon());
      const ScalarT satd   = ONE<RealT> + ksat;
      const ScalarT xds    = Xl_ + (Xdppm_ - Xl_) / satd;
      const ScalarT xqs    = Xl_ + (Xqppm_ - Xl_) / satd;
      const ScalarT fluxd  = satd * (eqp - psidp) - Xd2_ * id;
      const ScalarT fluxq  = satd * (edp - psiqp) + Xq2_ * iq;

      f[DELTA]  = -delta_dot + TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * omega;
      f[OMEGA]  = -omega_dot + ((pmech - D_ * omega) / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
      f[EQP]    = -eqp_dot + (efd - ifd) / Tdop_;
      f[PSIDP]  = -psidp_dot + fluxd / Tdoppm_;
      f[EDP]    = -edp_dot + (-satd * edp + Xq1_ * (iq - Xq3_ * fluxq)) / Tqopm_;
      f[PSIQP]  = -psiqp_dot + fluxq / Tqoppm_;
      f[PSIDPP] = -psidpp + Xd5_ * eqp + Xd4_ * psidp;
      f[PSIQPP] = -psiqpp - Xq5_ * edp - Xq4_ * psiqp;
      f[KSAT]   = -ksat + SE_ * std::exp(nsat_ * std::log(psisat)) + (SB_ + SC_ / psisat) * Math::qramp(psisat - SA_);
      f[TE]     = -te + (psidpp - xds * id) * iq - (psiqpp - xqs * iq) * id;
      f[ID]     = -id + this->toComponentBase(ir * sind - ii * cosd);
      f[IQ]     = -iq + this->toComponentBase(ir * cosd + ii * sind);
      f[IR]     = -vdt + (ONE<RealT> + omega) * -psiqpp - Ra_ * id + xqs * iq;
      f[II]     = -vqt + (ONE<RealT> + omega) * psidpp - Ra_ * iq - xds * id;
      f[IFD]    = -ifd + satd * eqp + Xd1_ * (id + Xd3_ * fluxd);
      f[PE]     = -pe + vr * ir + vi * ii;

      return 0;
    }

    /**
     * @brief Evaluate the terminal-current contribution to the bus
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] h Bus-current contributions on system base.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Genqej<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(GenqejInternalVariables::IR);
      const auto II = static_cast<size_t>(GenqejInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Genqej<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Genqej");
      const Model::ParameterReader    reader(data, "Genqej");

      ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
      H_       = reader.readReal(Params::H).value_or(H_);
      D_       = reader.readReal(Params::D).value_or(D_);
      Ra_      = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Tdop_    = reader.readNonNegative(Params::Tdop).value_or(Tdop_);
      Tdopp_   = reader.readNonNegative(Params::Tdopp).value_or(Tdopp_);
      Tqop_    = reader.readNonNegative(Params::Tqop).value_or(Tqop_);
      Tqopp_   = reader.readNonNegative(Params::Tqopp).value_or(Tqopp_);
      Xd_      = reader.readReal(Params::Xd).value_or(Xd_);
      Xdp_     = reader.readReal(Params::Xdp).value_or(Xdp_);
      Xdpp_    = reader.readReal(Params::Xdpp).value_or(Xdpp_);
      Xq_      = reader.readReal(Params::Xq).value_or(Xq_);
      Xqp_     = reader.readNonNegative(Params::Xqp).value_or(Xqp_);
      Xqpp_    = reader.readReal(Params::Xqpp).value_or(Xqpp_);
      Xl_      = reader.readReal(Params::Xl).value_or(Xl_);
      S10_     = reader.readNonNegative(Params::S10).value_or(S10_);
      S12_     = reader.readNonNegative(Params::S12).value_or(S12_);
      Kis_     = reader.readNonNegative(Params::Kis).value_or(Kis_);
      SatFunc_ = reader.readInteger(Params::SatFunc).value_or(SatFunc_);
      mva_     = reader.readReal(Params::mva).value_or(mva_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Genqej<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(GenqejInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(GenqejInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return y_.getData()[static_cast<size_t>(GenqejInternalVariables::PE)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(GenqejInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(GenqejInternalVariables::II)]; });
      monitor_->set(Variable::delta, [this]
                    { return y_.getData()[static_cast<size_t>(GenqejInternalVariables::DELTA)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(GenqejInternalVariables::OMEGA)]; });
      monitor_->set(Variable::ifd, [this]
                    { return y_.getData()[static_cast<size_t>(GenqejInternalVariables::IFD)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Genqej<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Genqej: Tdop below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Genqej<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tdop_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tdop_ = std::max(Tdop_, TIME_CONSTANT_MINIMUM);

      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

      RealT damper{ZERO<RealT>};
      RealT rotorq{ZERO<RealT>};
      if (Tdopp_ > ZERO<RealT> && Tqopp_ > ZERO<RealT>)
      {
        damper = ONE<RealT>;
      }
      if (Tqop_ > ZERO<RealT> && Xqp_ > ZERO<RealT>)
      {
        rotorq = damper;
      }
      Xdppm_            = Xdp_ + damper * (Xdpp_ - Xdp_);
      Xqpm_             = Xq_ + rotorq * (Xqp_ - Xq_);
      Xqppm_            = Xq_ + damper * (Xqpp_ - Xq_);
      Tdoppm_           = std::max(Tdopp_, TIME_CONSTANT_MINIMUM);
      Tqopm_            = std::max(Tqop_, TIME_CONSTANT_MINIMUM);
      Tqoppm_           = std::max(Tqopp_, TIME_CONSTANT_MINIMUM);
      Xd1_              = Xd_ - Xdp_;
      Xd2_              = Xdp_ - Xl_;
      Xd3_              = (Xdp_ - Xdppm_) / (Xd2_ * Xd2_);
      Xd4_              = (Xdp_ - Xdppm_) / Xd2_;
      Xd5_              = (Xdppm_ - Xl_) / Xd2_;
      Xq1_              = Xq_ - Xqpm_;
      Xq2_              = Xqpm_ - Xl_;
      Xq3_              = (Xqpm_ - Xqppm_) / (Xq2_ * Xq2_);
      Xq4_              = (Xqpm_ - Xqppm_) / Xq2_;
      Xq5_              = (Xqppm_ - Xl_) / Xq2_;
      const RealT upper = static_cast<RealT>(1.2);
      if (SatFunc_ == 1 && S12_ > S10_)
      {
        const RealT ratio = std::sqrt(S10_ / (upper * S12_));
        SA_               = (upper * ratio - ONE<RealT>) / (ratio - ONE<RealT>);
        SC_               = upper * S12_ / ((upper - SA_) * (upper - SA_));
      }
      else if (SatFunc_ == 2 && S12_ > S10_)
      {
        const RealT ratio = std::sqrt(S10_ / S12_);
        SA_               = (upper * ratio - ONE<RealT>) / (ratio - ONE<RealT>);
        SB_               = S12_ / ((upper - SA_) * (upper - SA_));
      }
      else if (SatFunc_ != 1 && SatFunc_ != 2 && S10_ > ZERO<RealT> && S12_ > ZERO<RealT>)
      {
        SE_   = S10_;
        nsat_ = std::log(S12_ / S10_) / std::log(upper);
      }
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Genqej<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Genqej<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Genqej<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Genqej<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
