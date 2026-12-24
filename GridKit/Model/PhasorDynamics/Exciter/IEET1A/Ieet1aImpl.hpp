/**
 * @file Ieet1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEET1A exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1A/Ieet1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1A/Ieet1aData.hpp>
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
       * @brief Construct a IEET1A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieet1a<scalar_type, index_type>::Ieet1a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ieet1aInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ieet1aExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ieet1aCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieet1a<scalar_type, index_type>::~Ieet1a() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ieet1aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the IEET1A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieet1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieet1a");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (Efdmax_ > E1_ && SE2_ > SE1_) || (Efdmax_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && Efdmax_ > ZERO<RealT> && sb_ordered), "E1/Efdmax must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ieet1aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieet1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Ieet1aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ieet1aSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT saturation = SB_ * Math::qramp(efd - SA_);

        Keff_ = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Keff_ = static_cast<RealT>((Vrmax_ / static_cast<RealT>(10.0) - saturation) / efd);
        }

        const ScalarT vfe = Keff_ * efd + SB_ * Math::qramp(efd - SA_);
        const ScalarT ev  = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;

        y[EFDP] = efd;
        y[VR]   = std::clamp(static_cast<RealT>(Ka_ * ev), Vrmin_, Vrmax_);
        y[XF]   = vfe;
        y[EV]   = ev;
        y[VFE]  = vfe;
        y[EFD]  = efd_;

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
      int Ieet1a<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VR]   = true;
        tag_[XF]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ieet1a<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieet1a<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieet1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efdp = y[EFDP];
        const ScalarT vr   = y[VR];
        const ScalarT xf   = y[XF];
        const ScalarT ev   = y[EV];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vf = Kf_ / Tf_ * (vfe - xf);

        f[EFDP] = -efdp_dot + (vr - vfe) / Te_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * ev - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]   = -xf_dot + (vfe - xf) / Tf_;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec - vf;
        f[VFE]  = -vfe + Keff_ * efdp + SB_ * Math::qramp(efdp - SA_);
        f[EFD]  = -efd + Math::clamp(efdp, Efdmin_, Efdmax_);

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
      void Ieet1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieet1a");
        const Model::ParameterReader    reader(data, "Ieet1a");

        efd_  = initial_values.requireReal(InitialValue::efd);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieet1a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[VFE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieet1a<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<IEET1A_MANIFEST>({&Ta_, &Te_, &Tf_});

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && Efdmax_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * Efdmax_ / ((Efdmax_ - E1_) * (Efdmax_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && Efdmax_ != E1_)
        {
          SA_ = Efdmax_;
          SB_ = SE1_ * E1_ / ((Efdmax_ - E1_) * (Efdmax_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * Efdmax_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * Efdmax_)
        {
          const RealT ratio = std::sqrt(SE2_ * Efdmax_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - Efdmax_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
