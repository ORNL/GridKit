/**
 * @file Ieet1bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEET1B exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1bData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a IEET1B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieet1b<scalar_type, index_type>::Ieet1b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ieet1bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ieet1bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ieet1bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieet1b<scalar_type, index_type>::~Ieet1b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ieet1bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the IEET1B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieet1b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieet1b");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vsmin_ < ZERO<RealT> && Vsmax_ > ZERO<RealT>, "Vsmin must be negative and Vsmax positive");
        checks.check(Switch_ == static_cast<IdxT>(0) || Switch_ == static_cast<IdxT>(1), "Switch must be 0 or 1");
        checks.check(Xe_ == ZERO<RealT> || (ports_.in.template get<Ieet1bSignalInputs::ir>().connected() && ports_.in.template get<Ieet1bSignalInputs::ii>().connected()), "ir and ii signals are required when Xe is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ieet1bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieet1b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT efd{efd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};

        const ScalarT imag       = std::sqrt(ir * ir + ii * ii + std::numeric_limits<RealT>::epsilon());
        const ScalarT vt         = ec + Xe_ * imag;
        const ScalarT saturation = SB_ * Math::qramp(efd - SA_);

        Keff_ = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Keff_ = static_cast<RealT>((Vrmax_ / static_cast<RealT>(10.0) - saturation) / efd);
        }

        const ScalarT vfe    = Keff_ * efd + SB_ * Math::qramp(efd - SA_);
        const ScalarT source = vfe + sw_on_ * (efd - vfe);

        y[EFD]  = efd_;
        y[VT]   = vt;
        y[VR]   = vfe;
        y[VREG] = vfe;
        y[XF]   = source;
        y[EV]   = Math::clamp(vref - vt, Vsmin_, Vsmax_);
        y[VFE]  = vfe;

        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[VREF] = ScalarT{vref_};
        w[BIAS] = ScalarT{bias_};
        w[VS]   = ScalarT{vs_};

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
      int Ieet1b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD]  = true;
        tag_[VT]   = true;
        tag_[VR]   = true;
        tag_[VREG] = true;
        tag_[XF]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieet1b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieet1b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efd  = y[EFD];
        const ScalarT vt   = y[VT];
        const ScalarT vr   = y[VR];
        const ScalarT vreg = y[VREG];
        const ScalarT xf   = y[XF];
        const ScalarT ev   = y[EV];
        const ScalarT vfe  = y[VFE];

        const ScalarT efd_dot  = yp[EFD];
        const ScalarT vt_dot   = yp[VT];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT vreg_dot = yp[VREG];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT vref = w[VREF];
        const ScalarT bias = w[BIAS];
        const ScalarT vs   = w[VS];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT imag   = std::sqrt(ir * ir + ii * ii + std::numeric_limits<RealT>::epsilon());
        const ScalarT source = vreg + sw_on_ * (efd - vreg);
        const ScalarT vf     = KF1_ / Tf1_ * (source - xf);

        f[EFD]  = -efd_dot + (vreg - vfe) / Te_;
        f[VT]   = -vt_dot + (ec + Xe_ * imag - vt) / Tr_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * (ev + bias + vs - vf) - vr) / Ta1_, Vrmin_, Vrmax_);
        f[VREG] = -vreg_dot + (vr - vreg) / Ta2_;
        f[XF]   = -xf_dot + (source - xf) / Tf1_;
        f[EV]   = -ev + Math::clamp(vref - vt, Vsmin_, Vsmax_);
        f[VFE]  = -vfe + Keff_ * efd + SB_ * Math::qramp(efd - SA_);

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
      void Ieet1b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieet1b");
        const Model::ParameterReader    reader(data, "Ieet1b");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        bias_ = initial_values.readReal(InitialValue::bias).value_or(bias_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Vsmax_  = reader.readReal(Params::Vsmax).value_or(Vsmax_);
        Vsmin_  = reader.readReal(Params::Vsmin).value_or(Vsmin_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta1_    = reader.readNonNegative(Params::Ta1).value_or(Ta1_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ta2_    = reader.readNonNegative(Params::Ta2).value_or(Ta2_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Switch_ = reader.readInteger(Params::Switch).value_or(Switch_);
        Xe_     = reader.readNonNegative(Params::Xe).value_or(Xe_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::ev, [this]
                      { return y_.getData()[EV]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<IEET1B_MANIFEST>({&Tr_, &Ta1_, &Ta2_, &Tf1_, &Te_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (Switch_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
