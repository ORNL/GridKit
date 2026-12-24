/**
 * @file Esst5bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST5B exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST5B/Esst5bData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a ESST5B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst5b<scalar_type, index_type>::Esst5b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esst5bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esst5bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esst5bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esst5b<scalar_type, index_type>::~Esst5b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Esst5bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESST5B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst5b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst5b");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Esst5bSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<Esst5bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esst5b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Esst5bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esst5bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT efd_max = ec * Vrmax_;
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT ek      = Kr_ * (vref - ec);
        const ScalarT vhv     = ek + vuel_on_ * (Math::max(ek, Kr_ * vuel) - ek);
        const ScalarT so      = voel_on_ * Math::sigmoid(vhv - Kr_ * voel);
        const ScalarT su      = (ONE<RealT> - so) * vuel_on_ * Math::sigmoid(Kr_ * vuel - ek);
        const ScalarT er      = vhv + voel_on_ * (Math::min(vhv, Kr_ * voel) - vhv) + Kr_ * vs;
        const ScalarT x1{std::clamp(static_cast<RealT>(er), Vrmin_, Vrmax_)};
        const ScalarT v1 = Math::clamp(Math::leadlag(er, x1, Tc1_, Tb1_), Vrmin_, Vrmax_);
        const ScalarT x2{std::clamp(static_cast<RealT>(v1), Vrmin_, Vrmax_)};
        const ScalarT v2 = Math::leadlag(v1, x2, Tc2_, Tb2_);
        const ScalarT xo1{std::clamp(static_cast<RealT>(er), Vrmin_, Vrmax_)};
        const ScalarT vo1 = Math::clamp(Math::leadlag(er, xo1, Toc1_, Tob1_), Vrmin_, Vrmax_);
        const ScalarT xo2{std::clamp(static_cast<RealT>(vo1), Vrmin_, Vrmax_)};
        const ScalarT vo2 = Math::leadlag(vo1, xo2, Toc2_, Tob2_);
        const ScalarT xu1{std::clamp(static_cast<RealT>(er), Vrmin_, Vrmax_)};
        const ScalarT vu1 = Math::clamp(Math::leadlag(er, xu1, Tuc1_, Tub1_), Vrmin_, Vrmax_);
        const ScalarT xu2{std::clamp(static_cast<RealT>(vu1), Vrmin_, Vrmax_)};
        const ScalarT vu2 = Math::leadlag(vu1, xu2, Tuc2_, Tub2_);
        const ScalarT vr  = Math::clamp(v2 + so * (vo2 - v2) + su * (vu2 - v2), Vrmin_, Vrmax_);

        y[XE]  = std::clamp(static_cast<RealT>(vr - Kc_ * ifd), static_cast<RealT>(efd_min), static_cast<RealT>(efd_max));
        y[VC]  = ec;
        y[X1]  = x1;
        y[X2]  = x2;
        y[XU1] = xu1;
        y[XU2] = xu2;
        y[XO1] = xo1;
        y[XO2] = xo2;
        y[ER]  = er;
        y[VR]  = vr;
        y[EFD] = efd_;

        w[IFD]  = ScalarT{ifd_};
        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[VUEL] = ScalarT{vuel_};
        w[VOEL] = ScalarT{voel_};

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
      int Esst5b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE]  = true;
        tag_[VC]  = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[XU1] = true;
        tag_[XU2] = true;
        tag_[XO1] = true;
        tag_[XO2] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esst5b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esst5b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xe  = y[XE];
        const ScalarT vc  = y[VC];
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT xu1 = y[XU1];
        const ScalarT xu2 = y[XU2];
        const ScalarT xo1 = y[XO1];
        const ScalarT xo2 = y[XO2];
        const ScalarT er  = y[ER];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT xe_dot  = yp[XE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT xu1_dot = yp[XU1];
        const ScalarT xu2_dot = yp[XU2];
        const ScalarT xo1_dot = yp[XO1];
        const ScalarT xo2_dot = yp[XO2];

        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT ek      = Kr_ * (vref - vc);
        const ScalarT vhv     = ek + vuel_on_ * (Math::max(ek, Kr_ * vuel) - ek);
        const ScalarT so      = voel_on_ * Math::sigmoid(vhv - Kr_ * voel);
        const ScalarT su      = (ONE<RealT> - so) * vuel_on_ * Math::sigmoid(Kr_ * vuel - ek);
        const ScalarT v1      = Math::clamp(Math::leadlag(er, x1, Tc1_, Tb1_), Vrmin_, Vrmax_);
        const ScalarT vu1     = Math::clamp(Math::leadlag(er, xu1, Tuc1_, Tub1_), Vrmin_, Vrmax_);
        const ScalarT vo1     = Math::clamp(Math::leadlag(er, xo1, Toc1_, Tob1_), Vrmin_, Vrmax_);
        const ScalarT v2      = Math::leadlag(v1, x2, Tc2_, Tb2_);
        const ScalarT vu2     = Math::leadlag(vu1, xu2, Tuc2_, Tub2_);
        const ScalarT vo2     = Math::leadlag(vo1, xo2, Toc2_, Tob2_);
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT efd_max = ec * Vrmax_;

        f[XE]  = -xe_dot + antiwindupMoving(xe, (vr - Kc_ * ifd - xe) / T1_, efd_min, efd_max);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[X1]  = -x1_dot + Math::antiwindup(x1, (er - x1) / Tb1_, Vrmin_, Vrmax_);
        f[X2]  = -x2_dot + Math::antiwindup(x2, (v1 - x2) / Tb2_, Vrmin_, Vrmax_);
        f[XU1] = -xu1_dot + Math::antiwindup(xu1, (er - xu1) / Tub1_, Vrmin_, Vrmax_);
        f[XU2] = -xu2_dot + Math::antiwindup(xu2, (vu1 - xu2) / Tub2_, Vrmin_, Vrmax_);
        f[XO1] = -xo1_dot + Math::antiwindup(xo1, (er - xo1) / Tob1_, Vrmin_, Vrmax_);
        f[XO2] = -xo2_dot + Math::antiwindup(xo2, (vo1 - xo2) / Tob2_, Vrmin_, Vrmax_);
        f[ER]  = -er + vhv + voel_on_ * (Math::min(vhv, Kr_ * voel) - vhv) + Kr_ * vs;
        f[VR]  = -vr + Math::clamp(v2 + so * (vo2 - v2) + su * (vu2 - v2), Vrmin_, Vrmax_);
        f[EFD] = -efd + Math::clamp(xe, efd_min, efd_max);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * Same rule as Math::antiwindup(), for limits that depend on the solution.
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Esst5b<scalar_type, index_type>::antiwindupMoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::sigmoid(x - lower);
        const ScalarT below = Math::sigmoid(upper - x);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst5b");
        const Model::ParameterReader    reader(data, "Esst5b");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kr_    = reader.readReal(Params::Kr).value_or(Kr_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc2_   = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_   = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Toc1_  = reader.readNonNegative(Params::Toc1).value_or(Toc1_);
        Tob1_  = reader.readNonNegative(Params::Tob1).value_or(Tob1_);
        Toc2_  = reader.readNonNegative(Params::Toc2).value_or(Toc2_);
        Tob2_  = reader.readNonNegative(Params::Tob2).value_or(Tob2_);
        Tuc1_  = reader.readNonNegative(Params::Tuc1).value_or(Tuc1_);
        Tub1_  = reader.readNonNegative(Params::Tub1).value_or(Tub1_);
        Tuc2_  = reader.readNonNegative(Params::Tuc2).value_or(Tuc2_);
        Tub2_  = reader.readNonNegative(Params::Tub2).value_or(Tub2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst5b<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESST5B_MANIFEST>({&Tr_, &T1_, &Tb1_, &Tb2_, &Tob1_, &Tob2_, &Tub1_, &Tub2_});
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
