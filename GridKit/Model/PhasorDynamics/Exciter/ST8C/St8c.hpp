/**
 * @file St8c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST8C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST8C/St8cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St8c`.
      enum class St8cInternalVariables : size_t
      {
        VR,   ///< \f$VREAL\f$ Rectifier control signal
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XA,   ///< \f$x_A\f$ Field-current regulator integral state
        XR,   ///< \f$x_R\f$ Voltage-regulator integral state
        IFDF, ///< \f$I_\mathrm{FDF}\f$ Filtered field current
        IREF, ///< \f$I_\mathrm{FDref}\f$ Field-current reference
        VX,   ///< \f$V_X\f$ High-value gate output plus filtered field current
        VA,   ///< \f$V_A\f$ Limited field-current regulator output
        VB1,  ///< \f$V_{B1}\f$ Potential source voltage
        VB2,  ///< \f$V_{B2}\f$ Current source voltage
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `St8c`.
      enum class St8cExternalVariables : size_t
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
        VREAL,
        VIMAG,
      };

      enum class St8cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST8C static excitation-system model with an inner field-current regulator and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St8c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St8cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St8c, St8cData>;

        static constexpr auto VR   = static_cast<size_t>(St8cInternalVariables::VR);
        static constexpr auto VC   = static_cast<size_t>(St8cInternalVariables::VC);
        static constexpr auto XA   = static_cast<size_t>(St8cInternalVariables::XA);
        static constexpr auto XR   = static_cast<size_t>(St8cInternalVariables::XR);
        static constexpr auto IFDF = static_cast<size_t>(St8cInternalVariables::IFDF);
        static constexpr auto IREF = static_cast<size_t>(St8cInternalVariables::IREF);
        static constexpr auto VX   = static_cast<size_t>(St8cInternalVariables::VX);
        static constexpr auto VA   = static_cast<size_t>(St8cInternalVariables::VA);
        static constexpr auto VB1  = static_cast<size_t>(St8cInternalVariables::VB1);
        static constexpr auto VB2  = static_cast<size_t>(St8cInternalVariables::VB2);
        static constexpr auto EFD  = static_cast<size_t>(St8cInternalVariables::EFD);

        static constexpr auto IR      = static_cast<size_t>(St8cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(St8cExternalVariables::II);
        static constexpr auto IFD     = static_cast<size_t>(St8cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(St8cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St8cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St8cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St8cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St8cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St8cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St8cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(St8cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(St8cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ST8C_MANIFEST;

        explicit St8c(const ModelDataT& data);
        ~St8c() override;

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
        RealT Tr_{static_cast<RealT>(0.0226)};
        RealT Kpr_{static_cast<RealT>(6.6)};
        RealT Kir_{static_cast<RealT>(30.0)};
        RealT VPImax_{static_cast<RealT>(16.0)};
        RealT VPImin_{static_cast<RealT>(-16.0)};
        RealT Kpa_{static_cast<RealT>(2.38)};
        RealT Kia_{ZERO<RealT>};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-1.0)};
        RealT Ka_{static_cast<RealT>(4.295)};
        RealT Ta_{static_cast<RealT>(0.0017)};
        RealT Vrmax_{static_cast<RealT>(4.27)};
        RealT Vrmin_{static_cast<RealT>(-3.64)};
        RealT Kf_{ONE<RealT>};
        RealT Tf_{static_cast<RealT>(0.0226)};
        RealT KC1_{static_cast<RealT>(0.062)};
        RealT Kp_{ONE<RealT>};
        RealT KI1_{ZERO<RealT>};
        RealT Xl_{ZERO<RealT>};
        RealT ThetaPDeg_{ZERO<RealT>};
        RealT VB1max_{static_cast<RealT>(2.0)};
        RealT KC2_{ZERO<RealT>};
        RealT KI2_{ZERO<RealT>};
        RealT VB2max_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT b2_on_{ZERO<RealT>};
        RealT vi_min_{ZERO<RealT>};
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
