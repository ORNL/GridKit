/**
 * @file St2c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST2C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST2C/St2cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St2c`.
      enum class St2cInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Regulator output
        XF,  ///< \f$x_F\f$ Rate feedback state
        XI,  ///< \f$x_I\f$ Regulator integral state
        VPI, ///< \f$V_\mathrm{PI}\f$ Limited PI regulator output
        VX,  ///< \f$V_X\f$ High-value gate output plus filtered terminal voltage
        VB,  ///< \f$V_B\f$ Rectified source voltage
      };

      /// External variables of a `St2c`.
      enum class St2cExternalVariables : size_t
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

      enum class St2cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST2C compound-source static excitation-system model with selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St2c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St2cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St2c, St2cData>;

        static constexpr auto EFD = static_cast<size_t>(St2cInternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(St2cInternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(St2cInternalVariables::VR);
        static constexpr auto XF  = static_cast<size_t>(St2cInternalVariables::XF);
        static constexpr auto XI  = static_cast<size_t>(St2cInternalVariables::XI);
        static constexpr auto VPI = static_cast<size_t>(St2cInternalVariables::VPI);
        static constexpr auto VX  = static_cast<size_t>(St2cInternalVariables::VX);
        static constexpr auto VB  = static_cast<size_t>(St2cInternalVariables::VB);

        static constexpr auto IR      = static_cast<size_t>(St2cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(St2cExternalVariables::II);
        static constexpr auto IFD     = static_cast<size_t>(St2cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(St2cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St2cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St2cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St2cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St2cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St2cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St2cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(St2cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(St2cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ST2C_MANIFEST;

        explicit St2c(const ModelDataT& data);
        ~St2c() override;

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
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(120.0)};
        RealT Ta_{static_cast<RealT>(0.15)};
        RealT Vrmax_{static_cast<RealT>(1.2)};
        RealT Vrmin_{static_cast<RealT>(-1.2)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};
        RealT Kp_{static_cast<RealT>(4.88)};
        RealT ThetaPDeg_{ZERO<RealT>};
        RealT Ki_{static_cast<RealT>(8.0)};
        RealT Xl_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(1.82)};
        RealT Efdmax_{static_cast<RealT>(6.0)};
        RealT VbMax_{static_cast<RealT>(99.0)};
        RealT Kpr_{ONE<RealT>};
        RealT Kir_{ZERO<RealT>};
        RealT Vpidmax_{static_cast<RealT>(99.0)};
        RealT Vpidmin_{static_cast<RealT>(-99.0)};

        /// Derived from the parameters and the initial operating point
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT gate_gain_{ZERO<RealT>};
        RealT kp_re_{ZERO<RealT>};
        RealT kp_im_{ZERO<RealT>};
        RealT ki_re_{ZERO<RealT>};
        RealT ki_im_{ZERO<RealT>};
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
