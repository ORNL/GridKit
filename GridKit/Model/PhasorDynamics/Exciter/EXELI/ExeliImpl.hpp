/**
 * @file ExeliImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXELI exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/Exeli.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/ExeliData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<ExeliInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exeli<scalar_type, index_type>::~Exeli()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(ExeliInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<ExeliExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ExeliSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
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

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Vpu_ > ZERO<RealT>, "Vpu must be positive");
        checks.check(Vpi_ > ZERO<RealT>, "Vpi must be positive");
        checks.check(Efmin_ < Efmax_, "Efmin must be less than Efmax");
        checks.check((Ks1_ == ZERO<RealT> && Ks2_ == ZERO<RealT>) || ports_.in.template get<ExeliSignalInputs::pelec>().connected(), "pelec signal is required when Ks1 or Ks2 is nonzero");
        checks.check(ports_.out.template get<ExeliSignalOutputs::efd>().connected(), "efd output signal must be assigned");
        checks.check(ports_.in.template get<ExeliSignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        auto check_attached_signal = [&]<ExeliSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<ExeliSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<ExeliSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<ExeliSignalInputs::vref>("vref");
        check_attached_signal.template operator()<ExeliSignalInputs::vs>("vs");
        check_attached_signal.template operator()<ExeliSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<ExeliSignalInputs::voel>("voel");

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
        const auto XR  = static_cast<size_t>(ExeliInternalVariables::XR);
        const auto VC  = static_cast<size_t>(ExeliInternalVariables::VC);
        const auto IFF = static_cast<size_t>(ExeliInternalVariables::IFF);
        const auto X1  = static_cast<size_t>(ExeliInternalVariables::X1);
        const auto X2  = static_cast<size_t>(ExeliInternalVariables::X2);
        const auto X3  = static_cast<size_t>(ExeliInternalVariables::X3);
        const auto X4  = static_cast<size_t>(ExeliInternalVariables::X4);
        const auto X5  = static_cast<size_t>(ExeliInternalVariables::X5);
        const auto VP  = static_cast<size_t>(ExeliInternalVariables::VP);
        const auto EV  = static_cast<size_t>(ExeliInternalVariables::EV);
        const auto EFD = static_cast<size_t>(ExeliInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Exeli: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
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

        ports_.in.template get<ExeliSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<ExeliSignalInputs::pelec>().writeValue(ScalarT{pelec_});
        ports_.in.template get<ExeliSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<ExeliSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<ExeliSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<ExeliSignalInputs::voel>().writeValue(ScalarT{voel_});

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
        const auto XR  = static_cast<size_t>(ExeliInternalVariables::XR);
        const auto VC  = static_cast<size_t>(ExeliInternalVariables::VC);
        const auto IFF = static_cast<size_t>(ExeliInternalVariables::IFF);
        const auto X1  = static_cast<size_t>(ExeliInternalVariables::X1);
        const auto X2  = static_cast<size_t>(ExeliInternalVariables::X2);
        const auto X3  = static_cast<size_t>(ExeliInternalVariables::X3);
        const auto X4  = static_cast<size_t>(ExeliInternalVariables::X4);
        const auto X5  = static_cast<size_t>(ExeliInternalVariables::X5);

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

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD   = static_cast<size_t>(ExeliExternalVariables::IFD);
        const auto PELEC = static_cast<size_t>(ExeliExternalVariables::PELEC);
        const auto VREF  = static_cast<size_t>(ExeliExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(ExeliExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(ExeliExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(ExeliExternalVariables::VOEL);

        ws_indices_[IFD]   = ports_.in.template get<ExeliSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[PELEC] = ports_.in.template get<ExeliSignalInputs::pelec>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<ExeliSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]    = ports_.in.template get<ExeliSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<ExeliSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<ExeliSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD   = static_cast<size_t>(ExeliExternalVariables::IFD);
        const auto PELEC = static_cast<size_t>(ExeliExternalVariables::PELEC);
        const auto VREF  = static_cast<size_t>(ExeliExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(ExeliExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(ExeliExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(ExeliExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]   = ports_.in.template get<ExeliSignalInputs::ifd>().readSignal();
        ws[PELEC] = ports_.in.template get<ExeliSignalInputs::pelec>().readSignal();
        ws[VREF]  = ports_.in.template get<ExeliSignalInputs::vref>().readSignal();
        ws[VS]    = ports_.in.template get<ExeliSignalInputs::vs>().readSignal();
        ws[VUEL]  = ports_.in.template get<ExeliSignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<ExeliSignalInputs::voel>().readSignal();

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exeli<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exeli<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XR  = static_cast<size_t>(ExeliInternalVariables::XR);
        const auto VC  = static_cast<size_t>(ExeliInternalVariables::VC);
        const auto IFF = static_cast<size_t>(ExeliInternalVariables::IFF);
        const auto X1  = static_cast<size_t>(ExeliInternalVariables::X1);
        const auto X2  = static_cast<size_t>(ExeliInternalVariables::X2);
        const auto X3  = static_cast<size_t>(ExeliInternalVariables::X3);
        const auto X4  = static_cast<size_t>(ExeliInternalVariables::X4);
        const auto X5  = static_cast<size_t>(ExeliInternalVariables::X5);
        const auto VP  = static_cast<size_t>(ExeliInternalVariables::VP);
        const auto EV  = static_cast<size_t>(ExeliInternalVariables::EV);
        const auto EFD = static_cast<size_t>(ExeliInternalVariables::EFD);

        const auto IFD   = static_cast<size_t>(ExeliExternalVariables::IFD);
        const auto PELEC = static_cast<size_t>(ExeliExternalVariables::PELEC);
        const auto VREF  = static_cast<size_t>(ExeliExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(ExeliExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(ExeliExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(ExeliExternalVariables::VOEL);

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

        const ScalarT ifd   = ws[IFD];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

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
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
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

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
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
                      { return y_.getData()[static_cast<size_t>(ExeliInternalVariables::EFD)]; });
        monitor_->set(Variable::ifref, [this]
                      { return y_.getData()[static_cast<size_t>(ExeliInternalVariables::XR)]; });
        monitor_->set(Variable::vpss, [this]
                      { return y_.getData()[static_cast<size_t>(ExeliInternalVariables::VP)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exeli<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exeli: Tfv, Tfi, Tnu, Tw, Ts1, and Ts2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exeli<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfv_ < TIME_CONSTANT_MINIMUM || Tfi_ < TIME_CONSTANT_MINIMUM || Tnu_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM || Ts1_ < TIME_CONSTANT_MINIMUM || Ts2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfv_ = std::max(Tfv_, TIME_CONSTANT_MINIMUM);
        Tfi_ = std::max(Tfi_, TIME_CONSTANT_MINIMUM);
        Tnu_ = std::max(Tnu_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);
        Ts1_ = std::max(Ts1_, TIME_CONSTANT_MINIMUM);
        Ts2_ = std::max(Ts2_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exeli<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exeli<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
