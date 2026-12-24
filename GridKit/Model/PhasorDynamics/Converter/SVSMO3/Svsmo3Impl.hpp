/**
 * @file Svsmo3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVSMO3 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO3/Svsmo3.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO3/Svsmo3Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a SVSMO3 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svsmo3<scalar_type, index_type>::Svsmo3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Svsmo3InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo3ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo3CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Svsmo3<scalar_type, index_type>::~Svsmo3() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Svsmo3SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Svsmo3SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Svsmo3SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the SVSMO3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svsmo3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svsmo3");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "modbase must be positive");
        checks.check(dbd_ == ZERO<RealT>, "dbd must be zero; the voltage deadband is not modeled");
        checks.check(Ishrt_ == ONE<RealT>, "Ishrt must be 1; the short-term rating is not modeled");
        checks.check(!ecap_, "ecap must be 0; mechanically switched shunts are not modeled");
        checks.check(sdelay_ == ZERO<RealT>, "sdelay must be zero; the delay is not modeled");
        checks.check(Ki_ > ZERO<RealT>, "Ki must be positive");
        checks.check(Imax1_ > ZERO<RealT>, "Imax1 must be positive");
        checks.check(Idbd_ > ZERO<RealT>, "Idbd must be positive");
        checks.check(vemin_ < ZERO<RealT> && vemax_ > ZERO<RealT>, "vemin must be negative and vemax positive");
        checks.check(Vrmin_ < ZERO<RealT> && Vrmax_ > ZERO<RealT>, "Vrmin must be negative and Vrmax positive");
        checks.check(ZERO<RealT> <= UV2_ && UV2_ < UV1_ && UV1_ < OV1_ && OV1_ < OV2_, "UV2, UV1, OV1 and OV2 must be nonnegative and increasing");
        checks.check(V2_ < V1_, "V2 must be less than V1");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Svsmo3: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT qbr{qbranch_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT ilim  = Imax1_ * (Math::linseg(ec, UV2_, UV1_, ONE<RealT>) - Math::linseg(ec, OV1_, OV2_, ONE<RealT>));
        const ScalarT it    = this->toComponentBase(qbr / ec);
        const ScalarT vcomp = ec + it * (Xc0_ + nl_on_ * (Xc1_ - Xc0_ + (Xc2_ - Xc1_) * Math::below(ec, V1_) + (Xc3_ - Xc2_) * Math::below(ec, V2_)));
        const ScalarT ierr  = -Math::deadband2(it, -Idbd_, Idbd_);
        const ScalarT vrefc = vref + slow_on_ * (Math::clamp(vref + Math::clamp(Kpr_ * ierr, Vrmin_, Vrmax_), Vrefmin_, Vrefmax_) - vref);
        const ScalarT verr  = Math::clamp(vrefc + vs - vcomp, vemin_, vemax_);

        y[X1]    = ec;
        y[X2]    = it;
        y[IT]    = it;
        y[X4]    = ZERO<RealT>;
        y[X5]    = verr;
        y[VM]    = ec;
        y[VCOMP] = vcomp;
        y[VREFC] = vrefc;
        y[ILIM]  = ilim;
        y[IORD]  = Math::clamp(Kp_ * verr + it, -ilim, ilim);
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[QBR]   = qbranch_;

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};

        w_.setDataUpdated();
        auto* h = h_.getData();
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];
        h_.setDataUpdated();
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
      int Svsmo3<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = in_service_;
        tag_[X2] = in_service_;
        tag_[IT] = in_service_;
        tag_[X4] = in_service_;
        tag_[X5] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Svsmo3<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT it    = y[IT];
        const ScalarT x4    = y[X4];
        const ScalarT x5    = y[X5];
        const ScalarT vm    = y[VM];
        const ScalarT vcomp = y[VCOMP];
        const ScalarT vrefc = y[VREFC];
        const ScalarT ilim  = y[ILIM];
        const ScalarT iord  = y[IORD];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT it_dot = yp[IT];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT ierr     = -Math::deadband2(it, -Idbd_, Idbd_);
        const ScalarT verr     = Math::clamp(vrefc + vs - vcomp, vemin_, vemax_);
        const ScalarT y5       = Math::leadlag(verr, x5, Tc2_, Tb2_);
        const ScalarT rate_max = (ilim - x2) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT rate_min = (-ilim - x2) / TIME_CONSTANT_MINIMUM<RealT>;

        f[X1]    = -x1_dot + (ec - x1) / Tb1_;
        f[X2]    = -x2_dot + Math::min(Math::max(Ki_ * y5, rate_min), rate_max);
        f[IT]    = -it_dot + (iord - it) / To_;
        f[X4]    = -x4_dot + slow_on_ * Math::antiwindup(x4, Kir_ * ierr, Vrmin_, Vrmax_);
        f[X5]    = -x5_dot + (verr - x5) / Tb2_;
        f[VM]    = -vm + Math::leadlag(ec, x1, Tc1_, Tb1_);
        f[VCOMP] = -vcomp + vm + it * (Xc0_ + nl_on_ * (Xc1_ - Xc0_ + (Xc2_ - Xc1_) * Math::below(vm, V1_) + (Xc3_ - Xc2_) * Math::below(vm, V2_)));
        f[VREFC] = -vrefc + vref + slow_on_ * (Math::clamp(vref + Math::clamp(Kpr_ * ierr + x4, Vrmin_, Vrmax_), Vrefmin_, Vrefmax_) - vref);
        f[ILIM]  = -ilim + Imax1_ * (Math::linseg(vm, UV2_, UV1_, ONE<RealT>) - Math::linseg(vm, OV1_, OV2_, ONE<RealT>));
        f[IORD]  = -iord + Math::clamp(Kp_ * y5 + x2, -ilim, ilim);
        f[Y_IR]  = -this->toComponentBase(ec * ir) + vi * it;
        f[Y_II]  = -this->toComponentBase(ec * ii) - vr * it;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo3<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
        h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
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
      void Svsmo3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svsmo3");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Svsmo3");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        modbase_ = reader.readReal(Params::modbase).value_or(modbase_);
        Xc0_     = reader.readNonNegative(Params::Xc0).value_or(Xc0_);
        Tc1_     = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_     = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Kp_      = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_      = reader.readReal(Params::Ki).value_or(Ki_);
        vemax_   = reader.readReal(Params::vemax).value_or(vemax_);
        vemin_   = reader.readReal(Params::vemin).value_or(vemin_);
        To_      = reader.readNonNegative(Params::To).value_or(To_);
        Imax1_   = reader.readReal(Params::Imax1).value_or(Imax1_);
        dbd_     = reader.readNonNegative(Params::dbd).value_or(dbd_);
        Kpr_     = reader.readNonNegative(Params::Kpr).value_or(Kpr_);
        Kir_     = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Idbd_    = reader.readReal(Params::Idbd).value_or(Idbd_);
        Vrmax_   = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_   = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ishrt_   = reader.readReal(Params::Ishrt).value_or(Ishrt_);
        UV1_     = reader.readReal(Params::UV1).value_or(UV1_);
        UV2_     = reader.readReal(Params::UV2).value_or(UV2_);
        OV1_     = reader.readReal(Params::OV1).value_or(OV1_);
        OV2_     = reader.readReal(Params::OV2).value_or(OV2_);
        ecap_    = reader.readBool(Params::ecap).value_or(ecap_);
        sdelay_  = reader.readNonNegative(Params::sdelay).value_or(sdelay_);
        Flag1_   = reader.readBool(Params::Flag1).value_or(Flag1_);
        Flag2_   = reader.readBool(Params::Flag2).value_or(Flag2_);
        Xc1_     = reader.readNonNegative(Params::Xc1).value_or(Xc1_);
        Xc2_     = reader.readNonNegative(Params::Xc2).value_or(Xc2_);
        Xc3_     = reader.readNonNegative(Params::Xc3).value_or(Xc3_);
        V1_      = reader.readReal(Params::V1).value_or(V1_);
        V2_      = reader.readReal(Params::V2).value_or(V2_);
        Tc2_     = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_     = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Vrefmin_ = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Vrefmax_ = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::it, [this]
                      { return y_.getData()[IT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SVSMO3_MANIFEST>({&Tb1_, &To_, &Tb2_});

        this->setComponentBase(modbase_ * static_cast<RealT>(1.0e6));

        nl_on_   = static_cast<RealT>(Flag2_);
        slow_on_ = static_cast<RealT>(Flag1_);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
