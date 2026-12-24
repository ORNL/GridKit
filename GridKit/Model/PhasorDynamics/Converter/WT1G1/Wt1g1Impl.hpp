/**
 * @file Wt1g1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT1G1 induction generator model.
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
#include <GridKit/Model/PhasorDynamics/Converter/WT1G1/Wt1g1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT1G1/Wt1g1Data.hpp>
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
       * @brief Construct a WT1G1 induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt1g1<scalar_type, index_type>::Wt1g1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt1g1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt1g1<scalar_type, index_type>::~Wt1g1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt1g1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt1g1<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Wt1g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt1g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt1g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt1g1InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Wt1g1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt1g1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Wt1g1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Wt1g1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Wt1g1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT1G1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt1g1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt1g1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Tpo_ > ZERO<RealT>, "Tpo must be positive");
        checks.check(Ll_ < Lp_ && Lp_ < Ls_, "Ll must be less than Lp and Lp less than Ls");
        checks.check(Tppo_ == ZERO<RealT> || Lpp_ == ZERO<RealT> || (Ll_ < Lpp_ && Lpp_ <= Lp_), "Lpp must exceed Ll and must not exceed Lp with a double cage");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");

        auto check_attached_signal = [&]<Wt1g1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt1g1SignalInputs::speed>("speed");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt1g1<scalar_type, index_type>::initialize()
      {
        const auto EPR = static_cast<size_t>(Wt1g1InternalVariables::EPR);
        const auto EPI = static_cast<size_t>(Wt1g1InternalVariables::EPI);
        const auto EKR = static_cast<size_t>(Wt1g1InternalVariables::EKR);
        const auto EKI = static_cast<size_t>(Wt1g1InternalVariables::EKI);
        const auto IR  = static_cast<size_t>(Wt1g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt1g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt1g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt1g1InternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wt1g1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vr = Vr();
        const ScalarT vi = Vi();
        const ScalarT ir{ir_};
        const ScalarT ii{ii_};
        const ScalarT omega{speed_};

        const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};
        const ScalarT a    = w0 * Tk_ * omega;
        const ScalarT igr  = this->toComponentBase(ir) - bsh_ * vi;
        const ScalarT eppi = vi + Xs_ * igr;
        const ScalarT ni   = eppi - c1_ * dXp_ * igr;
        const ScalarT igi  = this->toComponentBase(ii) + bsh_ * vr;
        const ScalarT eppr = vr - Xs_ * igi;
        const ScalarT nr   = eppr + c1_ * dXp_ * igi;
        const ScalarT eki  = (ni + c1_ * a * nr) / (ONE<RealT> + c1_ * c1_ * a * a);
        const ScalarT ekr  = (nr - c1_ * a * ni) / (ONE<RealT> + c1_ * c1_ * a * a);

        y[EPR] = ekr + a * eki - dXp_ * igi;
        y[EPI] = eki - a * ekr + dXp_ * igr;
        y[EKR] = ekr;
        y[EKI] = eki;
        y[IR]  = ir_;
        y[II]  = ii_;
        y[PBR] = pbranch_;
        y[QBR] = qbranch_;

        ports_.in.template get<Wt1g1SignalInputs::speed>().writeValue(ScalarT{speed_});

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
      int Wt1g1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EPR = static_cast<size_t>(Wt1g1InternalVariables::EPR);
        const auto EPI = static_cast<size_t>(Wt1g1InternalVariables::EPI);
        const auto EKR = static_cast<size_t>(Wt1g1InternalVariables::EKR);
        const auto EKI = static_cast<size_t>(Wt1g1InternalVariables::EKI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EPR] = true;
        tag_[EPI] = true;
        tag_[EKR] = true;
        tag_[EKI] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt1g1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt1g1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Wt1g1ExternalVariables::OMEGA);

        ws_indices_[OMEGA] = ports_.in.template get<Wt1g1SignalInputs::speed>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt1g1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Wt1g1ExternalVariables::OMEGA);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Wt1g1SignalInputs::speed>().readSignal();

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
      const Model::VariableMonitorBase* Wt1g1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt1g1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EPR = static_cast<size_t>(Wt1g1InternalVariables::EPR);
        const auto EPI = static_cast<size_t>(Wt1g1InternalVariables::EPI);
        const auto EKR = static_cast<size_t>(Wt1g1InternalVariables::EKR);
        const auto EKI = static_cast<size_t>(Wt1g1InternalVariables::EKI);
        const auto IR  = static_cast<size_t>(Wt1g1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Wt1g1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Wt1g1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Wt1g1InternalVariables::QBR);

        const auto OMEGA = static_cast<size_t>(Wt1g1ExternalVariables::OMEGA);

        const ScalarT epr = y[EPR];
        const ScalarT epi = y[EPI];
        const ScalarT ekr = y[EKR];
        const ScalarT eki = y[EKI];
        const ScalarT ir  = y[IR];
        const ScalarT ii  = y[II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT epr_dot = yp[EPR];
        const ScalarT epi_dot = yp[EPI];
        const ScalarT ekr_dot = yp[EKR];
        const ScalarT eki_dot = yp[EKI];

        const ScalarT omega = ws[OMEGA];

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT eppr = c1_ * epr + c2_ * ekr;
        const ScalarT eppi = c1_ * epi + c2_ * eki;
        const ScalarT igr  = (eppi - vi) / Xs_;
        const ScalarT igi  = (vr - eppr) / Xs_;
        const ScalarT epp  = std::sqrt(eppr * eppr + eppi * eppi + std::numeric_limits<RealT>::epsilon());
        const ScalarT sat  = SB_ * Math::qramp(epp - SA_) / epp;
        const ScalarT exr  = epr - ekr + dXp_ * igi;
        const ScalarT exi  = epi - eki - dXp_ * igr;

        f[EPR] = -epr_dot - (epr - dXs_ * (igi - g_ * exr) + sat * eppr) / Tpo_ - w0 * omega * epi;
        f[EPI] = -epi_dot - (epi + dXs_ * (igr + g_ * exi) + sat * eppi) / Tpo_ + w0 * omega * epr;
        f[EKR] = -ekr_dot + exr / Tk_ - w0 * omega * eki;
        f[EKI] = -eki_dot + exi / Tk_ + w0 * omega * ekr;
        f[IR]  = -this->toComponentBase(ir) + igr + bsh_ * vi;
        f[II]  = -this->toComponentBase(ii) + igi - bsh_ * vr;
        f[PBR] = -pbr + vr * ir + vi * ii;
        f[QBR] = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Wt1g1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Wt1g1InternalVariables::IR);
        const auto II = static_cast<size_t>(Wt1g1InternalVariables::II);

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
      void Wt1g1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt1g1");
        const Model::ParameterReader    reader(data, "Wt1g1");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        pbranch_ = initial_values.readReal(InitialValue::pbranch).value_or(pbranch_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        bsh_     = initial_values.readReal(InitialValue::bsh).value_or(bsh_);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        Tpo_  = reader.readReal(Params::Tpo).value_or(Tpo_);
        Tppo_ = reader.readNonNegative(Params::Tppo).value_or(Tppo_);
        Ls_   = reader.readReal(Params::Ls).value_or(Ls_);
        Lp_   = reader.readReal(Params::Lp).value_or(Lp_);
        Lpp_  = reader.readNonNegative(Params::Lpp).value_or(Lpp_);
        Ll_   = reader.readNonNegative(Params::Ll).value_or(Ll_);
        E1_   = reader.readReal(Params::E1).value_or(E1_);
        SE1_  = reader.readNonNegative(Params::SE1).value_or(SE1_);
        E2_   = reader.readReal(Params::E2).value_or(E2_);
        SE2_  = reader.readNonNegative(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt1g1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Wt1g1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Wt1g1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Wt1g1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Wt1g1InternalVariables::QBR)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt1g1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * E2_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E2_;
          SB_ = SE1_ * E1_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * E2_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * E2_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }

        dXp_ = Lp_ - Ll_;
        dXs_ = Ls_ - Lp_;
        Xs_  = Lp_;
        Tk_  = static_cast<RealT>(1.0e-3);
        if (Tppo_ > ZERO<RealT> && Lpp_ > ZERO<RealT>)
        {
          Xs_ = Lpp_;
          Tk_ = Tppo_;
        }
        c1_ = (Xs_ - Ll_) / dXp_;
        c2_ = ONE<RealT> - c1_;
        g_  = c2_ / dXp_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt1g1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt1g1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt1g1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wt1g1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
