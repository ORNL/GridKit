/**
 * @file GenwriImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENWRI induction generator model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENWRI/Genwri.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENWRI/GenwriData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a GENWRI induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Genwri<scalar_type, index_type>::Genwri(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<GenwriInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Genwri<scalar_type, index_type>::~Genwri()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::allocate()
      {
        const auto OMEGA = static_cast<size_t>(GenwriInternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(GenwriInternalVariables::IR);
        const auto II    = static_cast<size_t>(GenwriInternalVariables::II);
        const auto PBR   = static_cast<size_t>(GenwriInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(GenwriInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<GenwriExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<GenwriSignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &(this->getVariableIndex(static_cast<IdxT>(OMEGA))));
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the GENWRI configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Genwri<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Genwri");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ll_ < Lp_ && Lp_ < Ls_, "Ll must be less than Lp and Lp less than Ls");
        checks.check(Tpo_ > ZERO<RealT>, "Tpo must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check((S1_ == ZERO<RealT> && S12_ == ZERO<RealT>) || S1_ < S12_, "S1 must be less than S12 when saturation is enabled");
        checks.check(spdrot_ > ONE<RealT>, "spdrot must exceed 1");

        auto check_attached_signal = [&]<GenwriSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<GenwriSignalInputs::pmech>("pmech");
        check_attached_signal.template operator()<GenwriSignalInputs::rext>("rext");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::initialize()
      {
        const auto EPR   = static_cast<size_t>(GenwriInternalVariables::EPR);
        const auto EPI   = static_cast<size_t>(GenwriInternalVariables::EPI);
        const auto OMEGA = static_cast<size_t>(GenwriInternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(GenwriInternalVariables::IR);
        const auto II    = static_cast<size_t>(GenwriInternalVariables::II);
        const auto PBR   = static_cast<size_t>(GenwriInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(GenwriInternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Genwri: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vr = Vr();
        const ScalarT vi = Vi();
        const ScalarT ir{ir_};
        const ScalarT ii{ii_};

        const ScalarT igi = this->toComponentBase(ii) + bsh_ * vr;
        const ScalarT igr = this->toComponentBase(ir) - bsh_ * vi;

        y[EPR]   = vr + Ra_ * igr - Lp_ * igi;
        y[EPI]   = vi + Ra_ * igi + Lp_ * igr;
        y[OMEGA] = speed_;
        y[IR]    = ir_;
        y[II]    = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        ports_.in.template get<GenwriSignalInputs::pmech>().writeValue(ScalarT{pmech_});
        ports_.in.template get<GenwriSignalInputs::rext>().writeValue(ScalarT{rext_});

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
      int Genwri<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EPR   = static_cast<size_t>(GenwriInternalVariables::EPR);
        const auto EPI   = static_cast<size_t>(GenwriInternalVariables::EPI);
        const auto OMEGA = static_cast<size_t>(GenwriInternalVariables::OMEGA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EPR]   = true;
        tag_[EPI]   = true;
        tag_[OMEGA] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::setSignalIndices()
      {
        const auto PMECH = static_cast<size_t>(GenwriExternalVariables::PMECH);
        const auto REXT  = static_cast<size_t>(GenwriExternalVariables::REXT);

        ws_indices_[PMECH] = ports_.in.template get<GenwriSignalInputs::pmech>().signalVariableIndex();
        ws_indices_[REXT]  = ports_.in.template get<GenwriSignalInputs::rext>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::evaluateResidual()
      {
        const auto PMECH = static_cast<size_t>(GenwriExternalVariables::PMECH);
        const auto REXT  = static_cast<size_t>(GenwriExternalVariables::REXT);

        auto* ws = ws_.getData();

        ws[PMECH] = ports_.in.template get<GenwriSignalInputs::pmech>().readSignal();
        ws[REXT]  = ports_.in.template get<GenwriSignalInputs::rext>().readSignal();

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
      const Model::VariableMonitorBase* Genwri<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Genwri<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EPR   = static_cast<size_t>(GenwriInternalVariables::EPR);
        const auto EPI   = static_cast<size_t>(GenwriInternalVariables::EPI);
        const auto OMEGA = static_cast<size_t>(GenwriInternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(GenwriInternalVariables::IR);
        const auto II    = static_cast<size_t>(GenwriInternalVariables::II);
        const auto PBR   = static_cast<size_t>(GenwriInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(GenwriInternalVariables::QBR);

        const auto PMECH = static_cast<size_t>(GenwriExternalVariables::PMECH);
        const auto REXT  = static_cast<size_t>(GenwriExternalVariables::REXT);

        const ScalarT epr   = y[EPR];
        const ScalarT epi   = y[EPI];
        const ScalarT omega = y[OMEGA];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT epr_dot   = yp[EPR];
        const ScalarT epi_dot   = yp[EPI];
        const ScalarT omega_dot = yp[OMEGA];

        const ScalarT pmech = this->toComponentBase(ws[PMECH]);
        const ScalarT rext  = ws[REXT];

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT igr  = G_ * (epr - vr) - B_ * (epi - vi);
        const ScalarT igi  = B_ * (epr - vr) + G_ * (epi - vi);
        const ScalarT ep   = std::sqrt(epr * epr + epi * epi + std::numeric_limits<RealT>::epsilon());
        const ScalarT ksat = ONE<RealT> + SB_ * Math::qramp(ep - SA_) / ep;
        const ScalarT rho  = ONE<RealT> / Tpo_ + w0 * rext / Xr_;

        f[EPR]   = -epr_dot - rho * (ksat * epr - dX_ * igi) - w0 * omega * epi;
        f[EPI]   = -epi_dot - rho * (ksat * epi + dX_ * igr) + w0 * omega * epr;
        f[OMEGA] = -omega_dot + (pmech - this->toComponentBase(pbr)) / (TWO<RealT> * H_ * (ONE<RealT> + omega));
        f[IR]    = -this->toComponentBase(ir) + igr + bsh_ * vi;
        f[II]    = -this->toComponentBase(ii) + igi - bsh_ * vr;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Genwri<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(GenwriInternalVariables::IR);
        const auto II = static_cast<size_t>(GenwriInternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Genwri<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Genwri");
        const Model::ParameterReader    reader(data, "Genwri");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pbranch_ = initial_values.readReal(InitialValue::pbranch).value_or(pbranch_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        bsh_     = initial_values.readReal(InitialValue::bsh).value_or(bsh_);
        pmech_   = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        rext_    = initial_values.readReal(InitialValue::rext).value_or(rext_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Ls_     = reader.readReal(Params::Ls).value_or(Ls_);
        Lp_     = reader.readReal(Params::Lp).value_or(Lp_);
        Ll_     = reader.readNonNegative(Params::Ll).value_or(Ll_);
        Ra_     = reader.readNonNegative(Params::Ra).value_or(Ra_);
        Tpo_    = reader.readReal(Params::Tpo).value_or(Tpo_);
        H_      = reader.readReal(Params::H).value_or(H_);
        S1_     = reader.readNonNegative(Params::S1).value_or(S1_);
        S12_    = reader.readNonNegative(Params::S12).value_or(S12_);
        spdrot_ = reader.readReal(Params::spdrot).value_or(spdrot_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Genwri<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(GenwriInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(GenwriInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(GenwriInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(GenwriInternalVariables::QBR)]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[static_cast<size_t>(GenwriInternalVariables::OMEGA)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Genwri<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        // E S(E) = S_B qramp(E - S_A) through both points; zero when disabled or rejected by verify()
        const RealT E2 = static_cast<RealT>(1.2);
        if (S1_ == ZERO<RealT>)
        {
          SA_ = ONE<RealT>;
          SB_ = S12_ * E2 / ((E2 - ONE<RealT>) *(E2 - ONE<RealT>) );
        }
        else if (S12_ > S1_)
        {
          const RealT ratio = std::sqrt(S12_ * E2 / S1_);
          SA_               = (ratio - E2) / (ratio - ONE<RealT>);
          SB_               = S1_ / ((ONE<RealT> - SA_) * (ONE<RealT> - SA_));
        }
        dX_ = Ls_ - Lp_;
        Xr_ = (Ls_ - Ll_) * (Ls_ - Ll_) / dX_;
        G_  = Ra_ / (Ra_ * Ra_ + Lp_ * Lp_);
        B_  = -Lp_ / (Ra_ * Ra_ + Lp_ * Lp_);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genwri<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genwri<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genwri<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genwri<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
