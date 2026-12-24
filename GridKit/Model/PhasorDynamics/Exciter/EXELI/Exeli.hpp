/**
 * @file Exeli.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXELI exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXELI/ExeliData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exeli`.
      enum class ExeliInternalVariables : size_t
      {
        XR,  ///< \f$x_R\f$ Field-current reference integral state
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        IFF, ///< \f$I_F\f$ Filtered field current
        X1,  ///< \f$x_1\f$ First washout lag (component base)
        X2,  ///< \f$x_2\f$ Second washout lag (component base)
        X3,  ///< \f$x_3\f$ Third washout lag (component base)
        X4,  ///< \f$x_4\f$ Stabilizer lag state
        X5,  ///< \f$x_5\f$ Stabilizer output washout state
        VP,  ///< \f$V_P\f$ Limited stabilizer signal
        EV,  ///< \f$e_V\f$ Voltage error
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exeli`.
      enum class ExeliExternalVariables : size_t
      {
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VR,
        VI,
      };

      enum class ExeliCouplingTerms : size_t
      {
      };

      /**
       * @brief Static PI transformer-fed excitation-system model with a power stabilizer.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exeli : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename ExeliData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exeli, ExeliData>;

        static constexpr auto XR  = static_cast<size_t>(ExeliInternalVariables::XR);
        static constexpr auto VC  = static_cast<size_t>(ExeliInternalVariables::VC);
        static constexpr auto IFF = static_cast<size_t>(ExeliInternalVariables::IFF);
        static constexpr auto X1  = static_cast<size_t>(ExeliInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(ExeliInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(ExeliInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(ExeliInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(ExeliInternalVariables::X5);
        static constexpr auto VP  = static_cast<size_t>(ExeliInternalVariables::VP);
        static constexpr auto EV  = static_cast<size_t>(ExeliInternalVariables::EV);
        static constexpr auto EFD = static_cast<size_t>(ExeliInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(ExeliExternalVariables::IFD);
        static constexpr auto PELEC = static_cast<size_t>(ExeliExternalVariables::PELEC);
        static constexpr auto VREF  = static_cast<size_t>(ExeliExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(ExeliExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(ExeliExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(ExeliExternalVariables::VOEL);
        static constexpr auto VR    = static_cast<size_t>(ExeliExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(ExeliExternalVariables::VI);

      public:
        static constexpr const auto& manifest = EXELI_MANIFEST;

        explicit Exeli(const ModelDataT& data);
        ~Exeli() override;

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

        RealT efd_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tfv_{static_cast<RealT>(0.05)};
        RealT Tfi_{ZERO<RealT>};
        RealT Tnu_{static_cast<RealT>(2.0)};
        RealT Vpu_{static_cast<RealT>(34.5)};
        RealT Vpi_{static_cast<RealT>(12.45)};
        RealT Vpnf_{static_cast<RealT>(2.0)};
        RealT Dpnf_{ZERO<RealT>};
        RealT Efmin_{static_cast<RealT>(-5.0)};
        RealT Efmax_{static_cast<RealT>(5.0)};
        RealT Xe_{static_cast<RealT>(0.06)};
        RealT Tw_{static_cast<RealT>(3.0)};
        RealT Ks1_{ZERO<RealT>};
        RealT Ks2_{ZERO<RealT>};
        RealT Ts1_{ONE<RealT>};
        RealT Ts2_{ONE<RealT>};
        RealT Smax_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
