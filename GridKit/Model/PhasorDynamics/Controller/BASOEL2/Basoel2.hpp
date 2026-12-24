/**
 * @file Basoel2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BASOEL2 limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/BASOEL2/Basoel2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Basoel2`.
      enum class Basoel2InternalVariables : size_t
      {
        OELS, ///< \f$I_F\f$ Filtered field signal
        XI,   ///< \f$x_I\f$ Integral state
        FS,   ///< \f$f_M\f$ Filtered frequency
        X1,   ///< \f$x_1\f$ Timer of the short-time level
        X2,   ///< \f$x_2\f$ Timer of the medium-time level
        X3,   ///< \f$x_3\f$ Timer of the continuous level
        VTF,  ///< \f$V_\mathrm{TF}\f$ Measured terminal voltage
        EF,   ///< \f$e_F\f$ Amplified field-signal error
        VTOP, ///< \f$V_{\max}\f$ Upper limit of the regulator
        VOEL, ///< \f$V_\mathrm{oel}\f$ Limiter output
      };

      /// External variables of a `Basoel2`.
      enum class Basoel2ExternalVariables : size_t
      {
        EFD,  ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current signal
        FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
        VREF, ///< \f$V_\mathrm{ref}\f$ Exciter voltage reference
        VR,
        VI,
      };

      enum class Basoel2CouplingTerms : size_t
      {
      };

      /**
       * @brief Maximum excitation limiter model with three timed levels and a volts-per-hertz limit.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Basoel2 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Basoel2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Basoel2, Basoel2Data>;

        static constexpr auto OELS = static_cast<size_t>(Basoel2InternalVariables::OELS);
        static constexpr auto XI   = static_cast<size_t>(Basoel2InternalVariables::XI);
        static constexpr auto FS   = static_cast<size_t>(Basoel2InternalVariables::FS);
        static constexpr auto X1   = static_cast<size_t>(Basoel2InternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(Basoel2InternalVariables::X2);
        static constexpr auto X3   = static_cast<size_t>(Basoel2InternalVariables::X3);
        static constexpr auto VTF  = static_cast<size_t>(Basoel2InternalVariables::VTF);
        static constexpr auto EF   = static_cast<size_t>(Basoel2InternalVariables::EF);
        static constexpr auto VTOP = static_cast<size_t>(Basoel2InternalVariables::VTOP);
        static constexpr auto VOEL = static_cast<size_t>(Basoel2InternalVariables::VOEL);

        static constexpr auto EFD  = static_cast<size_t>(Basoel2ExternalVariables::EFD);
        static constexpr auto IFD  = static_cast<size_t>(Basoel2ExternalVariables::IFD);
        static constexpr auto VFE  = static_cast<size_t>(Basoel2ExternalVariables::VFE);
        static constexpr auto FREQ = static_cast<size_t>(Basoel2ExternalVariables::FREQ);
        static constexpr auto VREF = static_cast<size_t>(Basoel2ExternalVariables::VREF);
        static constexpr auto VR   = static_cast<size_t>(Basoel2ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Basoel2ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = BASOEL2_MANIFEST;

        explicit Basoel2(const ModelDataT& data);
        ~Basoel2() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        /// Smooth anti-windup derivative between 0 and a signal.
        static __attribute__((always_inline)) inline ScalarT integratorRate(ScalarT x, ScalarT f, ScalarT upper);

        RealT voel_{ZERO<RealT>};
        RealT efd_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vfe_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT vref_{ONE<RealT>};
        IdxT  OELFlag_{1};
        IdxT  VHzFlag_{1};
        IdxT  OELIn_{1};
        RealT TRoel_{static_cast<RealT>(0.02)};
        RealT Kp_{static_cast<RealT>(0.1)};
        RealT Ki_{ONE<RealT>};
        RealT OEL1_{static_cast<RealT>(4.0)};
        RealT OET1_{ZERO<RealT>};
        RealT OEL2_{static_cast<RealT>(3.4)};
        RealT OET2_{static_cast<RealT>(10.0)};
        RealT OEL3_{static_cast<RealT>(2.8)};
        RealT OET3_{static_cast<RealT>(20.0)};
        RealT TRVHz_{static_cast<RealT>(0.02)};
        RealT KVHz_{static_cast<RealT>(1.1)};
        RealT VHzmin_{static_cast<RealT>(0.9)};

        /// Derived from the parameters and the initial operating point
        RealT efd_on_{ZERO<RealT>};
        RealT ifd_on_{ZERO<RealT>};
        RealT vfe_on_{ZERO<RealT>};
        RealT oel_on_{ZERO<RealT>};
        RealT vhz_on_{ZERO<RealT>};
        RealT Tsum1_{ZERO<RealT>};
        RealT Tsum2_{ZERO<RealT>};
        RealT Tsum3_{ZERO<RealT>};
        RealT DROP_{ZERO<RealT>};
        RealT sharp_{ZERO<RealT>};
        RealT Tm_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
