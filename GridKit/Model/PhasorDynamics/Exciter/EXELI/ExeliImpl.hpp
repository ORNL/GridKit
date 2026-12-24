/**
 * @file ExeliImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXELI exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/Exeli.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/ExeliData.hpp>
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
       * @brief Construct a EXELI exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exeli<scalar_type, index_type>::Exeli(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<ExeliInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<ExeliExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<ExeliCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exeli<scalar_type, index_type>::~Exeli() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<ExeliSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXELI configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exeli<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exeli");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Vpu_ > ZERO<RealT>, "Vpu must be positive");
        checks.check(Vpi_ > ZERO<RealT>, "Vpi must be positive");
        checks.check(Efmin_ < Efmax_, "Efmin must be less than Efmax");
        checks.check((Ks1_ == ZERO<RealT> && Ks2_ == ZERO<RealT>) || ports_.in.template get<ExeliSignalInputs::pelec>().connected(), "pelec signal is required when Ks1 or Ks2 is nonzero");
        checks.check(ports_.out.template get<ExeliSignalOutputs::efd>().connected(), "efd output signal must be assigned");
        checks.check(ports_.in.template get<ExeliSignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exeli: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT efd{efd_};
        const ScalarT ifd{ifd_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<ExeliSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<ExeliSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ev = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;

        y[XR]  = ifd + (efd + Xe_ * ifd) / Vpi_ - Vpu_ * ev;
        y[VC]  = ec;
        y[IFF] = ifd;
        y[X1]  = pelec;
        y[X2]  = pelec;
        y[X3]  = pelec;
        y[X4]  = ZERO<RealT>;
        y[X5]  = ZERO<RealT>;
        y[VP]  = ZERO<RealT>;
        y[EV]  = ev;
        y[EFD] = efd_;

        w[IFD]   = ScalarT{ifd_};
        w[PELEC] = ScalarT{pelec_};
        w[VREF]  = ScalarT{vref_};
        w[VS]    = ScalarT{vs_};
        w[VUEL]  = ScalarT{vuel_};
        w[VOEL]  = ScalarT{voel_};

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
      int Exeli<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XR]  = true;
        tag_[VC]  = true;
        tag_[IFF] = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[X3]  = true;
        tag_[X4]  = true;
        tag_[X5]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exeli<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exeli<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exeli<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xr  = y[XR];
        const ScalarT vc  = y[VC];
        const ScalarT iff = y[IFF];
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT x5  = y[X5];
        const ScalarT vp  = y[VP];
        const ScalarT ev  = y[EV];
        const ScalarT efd = y[EFD];

        const ScalarT xr_dot  = yp[XR];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT iff_dot = yp[IFF];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x3_dot  = yp[X3];
        const ScalarT x4_dot  = yp[X4];
        const ScalarT x5_dot  = yp[X5];

        const ScalarT ifd   = w[IFD];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT vref  = w[VREF];
        const ScalarT vs    = w[VS];
        const ScalarT vuel  = w[VUEL];
        const ScalarT voel  = w[VOEL];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT pw = pelec - static_cast<RealT>(3.0) * (x1 - x2) - x3;

        f[XR]  = -xr_dot + (Vpu_ * ev + Vpnf_ * Math::deadband1(iff - xr, -Dpnf_, Dpnf_)) / Tnu_;
        f[VC]  = -vc_dot + (ec - vc) / Tfv_;
        f[IFF] = -iff_dot + (ifd - iff) / Tfi_;
        f[X1]  = -x1_dot + (pelec - x1) / Tw_;
        f[X2]  = -x2_dot + (x1 - x2) / Tw_;
        f[X3]  = -x3_dot + (x2 - x3) / Tw_;
        f[X4]  = -x4_dot + (Ks2_ * pw - x4) / Ts1_;
        f[X5]  = -x5_dot + (Ks1_ * pw + x4 - x5) / Ts2_;
        f[VP]  = -vp + Math::clamp(x5 - Ks1_ * pw - x4, -Smax_, Smax_);
        f[EV]  = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel + vp - vc;
        f[EFD] = -efd + Math::clamp(Vpi_ * (Vpu_ * ev + xr - iff) - Xe_ * ifd, Efmin_, Efmax_);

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
      void Exeli<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exeli");
        const Model::ParameterReader    reader(data, "Exeli");

        efd_   = initial_values.requireReal(InitialValue::efd);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Tfv_   = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Tfi_   = reader.readNonNegative(Params::Tfi).value_or(Tfi_);
        Tnu_   = reader.readNonNegative(Params::Tnu).value_or(Tnu_);
        Vpu_   = reader.readReal(Params::Vpu).value_or(Vpu_);
        Vpi_   = reader.readReal(Params::Vpi).value_or(Vpi_);
        Vpnf_  = reader.readNonNegative(Params::Vpnf).value_or(Vpnf_);
        Dpnf_  = reader.readNonNegative(Params::Dpnf).value_or(Dpnf_);
        Efmin_ = reader.readReal(Params::Efmin).value_or(Efmin_);
        Efmax_ = reader.readReal(Params::Efmax).value_or(Efmax_);
        Xe_    = reader.readReal(Params::Xe).value_or(Xe_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Ks1_   = reader.readReal(Params::Ks1).value_or(Ks1_);
        Ks2_   = reader.readReal(Params::Ks2).value_or(Ks2_);
        Ts1_   = reader.readNonNegative(Params::Ts1).value_or(Ts1_);
        Ts2_   = reader.readNonNegative(Params::Ts2).value_or(Ts2_);
        Smax_  = reader.readNonNegative(Params::Smax).value_or(Smax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exeli<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ifref, [this]
                      { return y_.getData()[XR]; });
        monitor_->set(Variable::vpss, [this]
                      { return y_.getData()[VP]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exeli<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXELI_MANIFEST>({&Tfv_, &Tfi_, &Tnu_, &Tw_, &Ts1_, &Ts2_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
