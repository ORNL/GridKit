/**
 * @file ExbbcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXBBC exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBBC/Exbbc.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBBC/ExbbcData.hpp>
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
       * @brief Construct a EXBBC exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exbbc<scalar_type, index_type>::Exbbc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<ExbbcInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<ExbbcExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<ExbbcCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exbbc<scalar_type, index_type>::~Exbbc() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exbbc<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<ExbbcSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXBBC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exbbc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exbbc");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Sisig_ == static_cast<IdxT>(0) || Sisig_ == static_cast<IdxT>(1), "Sisig must be 0 or 1");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Eefmin_ < Eefmax_, "Eefmin must be less than Eefmax");
        checks.check(Xe_ == ZERO<RealT> || ports_.in.template get<ExbbcSignalInputs::ifd>().connected(), "ifd signal is required when Xe is nonzero");
        checks.check(ports_.out.template get<ExbbcSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exbbc<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exbbc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT efd{efd_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<ExbbcSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<ExbbcSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vsup   = vs + vuel_on_ * vuel + voel_on_ * voel;
        const ScalarT ev     = vref + (ONE<RealT> - sig1_) * vsup - ec;
        const ScalarT source = efd + Xe_ * ifd;
        const ScalarT vr     = source + sig1_ * vsup;

        y[VC]  = ec;
        y[XLL] = ev;
        y[XB]  = vr;
        y[EV]  = ev;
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
      int Exbbc<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VC]  = true;
        tag_[XLL] = true;
        tag_[XB]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exbbc<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exbbc<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exbbc<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exbbc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exbbc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT xb  = y[XB];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xb_dot  = yp[XB];

        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vsup    = vs + vuel_on_ * vuel + voel_on_ * voel;
        const ScalarT vll     = Math::leadlag(ev, xll, T3_, T4_);
        const ScalarT vfb     = (T1_ / T2_ - ONE<RealT>) / K_ * xb;
        const ScalarT efd_min = ec * Eefmin_;
        const ScalarT efd_max = ec * Eefmax_;

        f[VC]  = -vc_dot + (ec - vc) / Tf_;
        f[XLL] = -xll_dot + (ev - xll) / T4_;
        f[XB]  = -xb_dot + (vr - xb) / T2_;
        f[EV]  = -ev + vref + (ONE<RealT> - sig1_) * vsup - vc;
        f[VR]  = -vr + Math::clamp(Kt_ * (vll + vfb), Vrmin_, Vrmax_);
        f[EFD] = -efd + Math::clamp(vr - sig1_ * vsup, efd_min, efd_max) - Xe_ * ifd;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Exbbc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exbbc");
        const Model::ParameterReader    reader(data, "Exbbc");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_     = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        K_      = reader.readReal(Params::K).value_or(K_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Eefmin_ = reader.readReal(Params::Eefmin).value_or(Eefmin_);
        Eefmax_ = reader.readReal(Params::Eefmax).value_or(Eefmax_);
        Xe_     = reader.readNonNegative(Params::Xe).value_or(Xe_);
        Sisig_  = reader.readInteger(Params::Sisig).value_or(Sisig_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exbbc<scalar_type, index_type>::initializeMonitor()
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
      void Exbbc<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXBBC_MANIFEST>({&Tf_, &T1_, &T2_, &T4_});

        if (Sisig_ == static_cast<IdxT>(1))
        {
          sig1_ = ONE<RealT>;
        }
        Kt_ = K_ * T2_ / T1_;
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
