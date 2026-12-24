/**
 * @file GenindImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENIND induction generator model.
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
#include <GridKit/Model/PhasorDynamics/Converter/GENIND/Genind.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENIND/GenindData.hpp>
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
       * @brief Construct a GENIND induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Genind<scalar_type, index_type>::Genind(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<GenindInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Genind<scalar_type, index_type>::~Genind()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::allocate()
      {
        const auto OMEGA = static_cast<size_t>(GenindInternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(GenindInternalVariables::IR);
        const auto II    = static_cast<size_t>(GenindInternalVariables::II);
        const auto PBR   = static_cast<size_t>(GenindInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(GenindInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<GenindExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<GenindSignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &(this->getVariableIndex(static_cast<IdxT>(OMEGA))));
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the GENIND configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Genind<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Genind");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ll_ > ZERO<RealT> && Ll_ < Lp_ && Lp_ < Ls_, "Ll, Lp, and Ls must be positive and in increasing order");
        checks.check(Tppo_ == ZERO<RealT> || (Ll_ < Lpp_ && Lpp_ <= Lp_), "Lpp must exceed Ll and must not exceed Lp with a double cage");
        checks.check(Tpo_ > ZERO<RealT>, "Tpo must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check((SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>) || SE1_ < SE2_, "SE1 must be less than SE2 when saturation is enabled");

        auto check_attached_signal = [&]<GenindSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<GenindSignalInputs::pmech>("pmech");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::initialize()
      {
        const auto E1R   = static_cast<size_t>(GenindInternalVariables::E1R);
        const auto E1I   = static_cast<size_t>(GenindInternalVariables::E1I);
        const auto E2R   = static_cast<size_t>(GenindInternalVariables::E2R);
        const auto E2I   = static_cast<size_t>(GenindInternalVariables::E2I);
        const auto OMEGA = static_cast<size_t>(GenindInternalVariables::OMEGA);
        const auto EMR   = static_cast<size_t>(GenindInternalVariables::EMR);
        const auto EMI   = static_cast<size_t>(GenindInternalVariables::EMI);
        const auto IR    = static_cast<size_t>(GenindInternalVariables::IR);
        const auto II    = static_cast<size_t>(GenindInternalVariables::II);
        const auto PBR   = static_cast<size_t>(GenindInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(GenindInternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Genind: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vr = Vr();
        const ScalarT vi = Vi();
        const ScalarT ir{ir_};
        const ScalarT ii{ii_};
        const ScalarT omega{speed_};

        const ScalarT igi = this->toComponentBase(ii) + bsh_ * vr;
        const ScalarT igr = this->toComponentBase(ir) - bsh_ * vi;
        const ScalarT emi = vi + Ra_ * igi + Ll_ * igr;
        const ScalarT emr = vr + Ra_ * igr - Ll_ * igi;
        const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};
        const ScalarT w = w0 * omega;

        y[E1R]   = a1_ * (a1_ * emr - w * emi) / (a1_ * a1_ + w * w);
        y[E1I]   = a1_ * (a1_ * emi + w * emr) / (a1_ * a1_ + w * w);
        y[E2R]   = a2_ * (a2_ * emr - w * emi) / (a2_ * a2_ + w * w);
        y[E2I]   = a2_ * (a2_ * emi + w * emr) / (a2_ * a2_ + w * w);
        y[OMEGA] = speed_;
        y[EMR]   = emr;
        y[EMI]   = emi;
        y[IR]    = ir_;
        y[II]    = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        ports_.in.template get<GenindSignalInputs::pmech>().writeValue(ScalarT{pmech_});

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
      int Genind<scalar_type, index_type>::tagDifferentiable()
      {
        const auto E1R   = static_cast<size_t>(GenindInternalVariables::E1R);
        const auto E1I   = static_cast<size_t>(GenindInternalVariables::E1I);
        const auto E2R   = static_cast<size_t>(GenindInternalVariables::E2R);
        const auto E2I   = static_cast<size_t>(GenindInternalVariables::E2I);
        const auto OMEGA = static_cast<size_t>(GenindInternalVariables::OMEGA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[E1R]   = true;
        tag_[E1I]   = true;
        tag_[E2R]   = true;
        tag_[E2I]   = true;
        tag_[OMEGA] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::setSignalIndices()
      {
        const auto PMECH = static_cast<size_t>(GenindExternalVariables::PMECH);

        ws_indices_[PMECH] = ports_.in.template get<GenindSignalInputs::pmech>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::evaluateResidual()
      {
        const auto PMECH = static_cast<size_t>(GenindExternalVariables::PMECH);

        auto* ws = ws_.getData();

        ws[PMECH] = ports_.in.template get<GenindSignalInputs::pmech>().readSignal();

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
      const Model::VariableMonitorBase* Genind<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Genind<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto E1R   = static_cast<size_t>(GenindInternalVariables::E1R);
        const auto E1I   = static_cast<size_t>(GenindInternalVariables::E1I);
        const auto E2R   = static_cast<size_t>(GenindInternalVariables::E2R);
        const auto E2I   = static_cast<size_t>(GenindInternalVariables::E2I);
        const auto OMEGA = static_cast<size_t>(GenindInternalVariables::OMEGA);
        const auto EMR   = static_cast<size_t>(GenindInternalVariables::EMR);
        const auto EMI   = static_cast<size_t>(GenindInternalVariables::EMI);
        const auto IR    = static_cast<size_t>(GenindInternalVariables::IR);
        const auto II    = static_cast<size_t>(GenindInternalVariables::II);
        const auto PBR   = static_cast<size_t>(GenindInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(GenindInternalVariables::QBR);

        const auto PMECH = static_cast<size_t>(GenindExternalVariables::PMECH);

        const ScalarT e1r   = y[E1R];
        const ScalarT e1i   = y[E1I];
        const ScalarT e2r   = y[E2R];
        const ScalarT e2i   = y[E2I];
        const ScalarT omega = y[OMEGA];
        const ScalarT emr   = y[EMR];
        const ScalarT emi   = y[EMI];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT e1r_dot   = yp[E1R];
        const ScalarT e1i_dot   = yp[E1I];
        const ScalarT e2r_dot   = yp[E2R];
        const ScalarT e2i_dot   = yp[E2I];
        const ScalarT omega_dot = yp[OMEGA];

        const ScalarT pmech = this->toComponentBase(ws[PMECH]);

        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT igr  = G_ * (emr - vr) - B_ * (emi - vi);
        const ScalarT igi  = B_ * (emr - vr) + G_ * (emi - vi);
        const ScalarT em   = std::sqrt(emr * emr + emi * emi + std::numeric_limits<RealT>::epsilon());
        const ScalarT ksat = ONE<RealT> + SB_ * Math::qramp(em - SA_) / em;
        const ScalarT lsat = ONE<RealT> / (ksat / Lm_ + b1_ + b2_);
        const ScalarT te   = emr * igr + emi * igi;

        f[E1R]   = -e1r_dot + a1_ * (emr - e1r) - w0 * omega * e1i;
        f[E1I]   = -e1i_dot + a1_ * (emi - e1i) + w0 * omega * e1r;
        f[E2R]   = -e2r_dot + a2_ * (emr - e2r) - w0 * omega * e2i;
        f[E2I]   = -e2i_dot + a2_ * (emi - e2i) + w0 * omega * e2r;
        f[OMEGA] = -omega_dot + ((pmech - D_ * omega) / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
        f[EMR]   = -emr + lsat * (b1_ * e1r + b2_ * e2r + igi);
        f[EMI]   = -emi + lsat * (b1_ * e1i + b2_ * e2i - igr);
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
      __attribute__((always_inline)) inline int Genind<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(GenindInternalVariables::IR);
        const auto II = static_cast<size_t>(GenindInternalVariables::II);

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
      void Genind<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Genind");
        const Model::ParameterReader    reader(data, "Genind");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pbranch_ = initial_values.readReal(InitialValue::pbranch).value_or(pbranch_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        bsh_     = initial_values.readReal(InitialValue::bsh).value_or(bsh_);
        pmech_   = initial_values.readReal(InitialValue::pmech).value_or(pmech_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        Ls_   = reader.readReal(Params::Ls).value_or(Ls_);
        Lp_   = reader.readReal(Params::Lp).value_or(Lp_);
        Ra_   = reader.readNonNegative(Params::Ra).value_or(Ra_);
        Tpo_  = reader.readReal(Params::Tpo).value_or(Tpo_);
        H_    = reader.readReal(Params::H).value_or(H_);
        D_    = reader.readNonNegative(Params::D).value_or(D_);
        SE1_  = reader.readNonNegative(Params::SE1).value_or(SE1_);
        SE2_  = reader.readNonNegative(Params::SE2).value_or(SE2_);
        Lpp_  = reader.readReal(Params::Lpp).value_or(Lpp_);
        Ll_   = reader.readReal(Params::Ll).value_or(Ll_);
        Tppo_ = reader.readNonNegative(Params::Tppo).value_or(Tppo_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Genind<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(GenindInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(GenindInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(GenindInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(GenindInternalVariables::QBR)]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[static_cast<size_t>(GenindInternalVariables::OMEGA)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Genind<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        // E S(E) = S_B qramp(E - S_A) through both points; zero when disabled or rejected by verify()
        const RealT E2 = static_cast<RealT>(1.2);
        if (SE1_ == ZERO<RealT>)
        {
          SA_ = ONE<RealT>;
          SB_ = SE2_ * E2 / ((E2 - ONE<RealT>) *(E2 - ONE<RealT>) );
        }
        else if (SE2_ > SE1_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2 / SE1_);
          SA_               = (ratio - E2) / (ratio - ONE<RealT>);
          SB_               = SE1_ / ((ONE<RealT> - SA_) * (ONE<RealT> - SA_));
        }
        Lm_ = Ls_ - Ll_;
        b1_ = ONE<RealT> / (Lp_ - Ll_) - ONE<RealT> / Lm_;
        if (Tppo_ > ZERO<RealT>)
        {
          b2_ = ONE<RealT> / (Lpp_ - Ll_) - ONE<RealT> / (Lp_ - Ll_);
        }
        a1_ = (ONE<RealT> + Lm_ * b1_) / Tpo_;
        a2_ = (ONE<RealT> + (Lp_ - Ll_) * b2_) / std::max(Tppo_, static_cast<RealT>(1.0e-3));
        G_  = Ra_ / (Ra_ * Ra_ + Ll_ * Ll_);
        B_  = -Ll_ / (Ra_ * Ra_ + Ll_ * Ll_);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genind<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genind<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genind<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Genind<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
