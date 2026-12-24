/**
 * @file St9c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST9C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST9C/St9cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St9c`.
      enum class St9cInternalVariables : size_t
      {
        VAS,  ///< \f$V_\mathrm{AS}\f$ Power converter control signal
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XI,   ///< \f$x_I\f$ Integral state
        XD,   ///< \f$x_D\f$ Differential part state
        VSUM, ///< \f$V_\Sigma\f$ High-value gate output plus integral state
        VB,   ///< \f$V_B\f$ Rectified source voltage
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `St9c`.
      enum class St9cExternalVariables : size_t
      {
        IR,      ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,      ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,     ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,    ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,      ///< \f$V_S\f$ Stabilizer input signal
        VUEL,    ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,    ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VSCL,    ///< \f$V_\mathrm{scl}\f$ Stator-current limiter summation input
        VSCLUEL, ///< \f$V_\mathrm{sclu}\f$ Stator-current limiter under-excitation gate input
        VSCLOEL, ///< \f$V_\mathrm{sclo}\f$ Stator-current limiter over-excitation gate input
        VR,
        VI,
      };

      enum class St9cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST9C static excitation-system model with a take-over dependent integral regulator and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St9c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St9cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St9c, St9cData>;

        static constexpr auto VAS  = static_cast<size_t>(St9cInternalVariables::VAS);
        static constexpr auto VC   = static_cast<size_t>(St9cInternalVariables::VC);
        static constexpr auto XI   = static_cast<size_t>(St9cInternalVariables::XI);
        static constexpr auto XD   = static_cast<size_t>(St9cInternalVariables::XD);
        static constexpr auto VSUM = static_cast<size_t>(St9cInternalVariables::VSUM);
        static constexpr auto VB   = static_cast<size_t>(St9cInternalVariables::VB);
        static constexpr auto EFD  = static_cast<size_t>(St9cInternalVariables::EFD);

        static constexpr auto IR      = static_cast<size_t>(St9cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(St9cExternalVariables::II);
        static constexpr auto IFD     = static_cast<size_t>(St9cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(St9cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St9cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St9cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St9cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St9cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St9cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St9cExternalVariables::VSCLOEL);
        static constexpr auto VR      = static_cast<size_t>(St9cExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(St9cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = ST9C_MANIFEST;

        explicit St9c(const ModelDataT& data);
        ~St9c() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT vscl_{ZERO<RealT>};
        RealT vscluel_{ZERO<RealT>};
        RealT vscloel_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  OEL_{1};
        IdxT  UEL_{1};
        IdxT  SCL_{1};
        IdxT  SW1_{1};
        RealT Tr_{ZERO<RealT>};
        RealT Tcd_{static_cast<RealT>(0.06)};
        RealT Tbd_{static_cast<RealT>(0.03)};
        RealT Za_{static_cast<RealT>(0.036)};
        RealT Ka_{static_cast<RealT>(12.0)};
        RealT Ku_{static_cast<RealT>(10000.0)};
        RealT Ta_{static_cast<RealT>(2.0)};
        RealT Tauel_{static_cast<RealT>(2.0)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-0.866)};
        RealT Kas_{static_cast<RealT>(6.1)};
        RealT Tas_{static_cast<RealT>(0.0018)};
        RealT Kp_{ONE<RealT>};
        RealT ThetaPDeg_{ZERO<RealT>};
        RealT Ki_{ZERO<RealT>};
        RealT Xl_{ZERO<RealT>};
        RealT Kc_{ZERO<RealT>};
        RealT VbMax_{static_cast<RealT>(11.63)};

        /// Derived from the parameters and the initial operating point
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT kp_re_{ZERO<RealT>};
        RealT kp_im_{ZERO<RealT>};
        RealT ki_re_{ZERO<RealT>};
        RealT ki_im_{ZERO<RealT>};
        RealT sw_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};
        RealT vscluel_on_{ZERO<RealT>};
        RealT vscloel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
