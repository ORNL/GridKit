/**
 * @file Esst4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESST4B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST4B/Esst4bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esst4b`.
      enum class Esst4bInternalVariables : size_t
      {
        XM,  ///< \f$x_M\f$ Inner regulator integral state
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VA,  ///< \f$V_A\f$ Lagged outer regulator output
        XR,  ///< \f$x_R\f$ Outer regulator integral state
        VR,  ///< \f$VREAL\f$ Limited outer regulator output
        VG,  ///< \f$V_G\f$ Limited field-voltage feedback
        VM,  ///< \f$V_M\f$ Limited inner regulator output
        VLV, ///< \f$V_\mathrm{lv}\f$ Low-value gate output
        VE,  ///< \f$V_E\f$ Source voltage magnitude
        IN,  ///< \f$I_N\f$ Normalized rectifier loading current
        FEX, ///< \f$F_\mathrm{ex}\f$ Rectifier loading factor
        VB,  ///< \f$V_B\f$ Rectified source voltage
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esst4b`.
      enum class Esst4bExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREAL,
        VIMAG,
      };

      enum class Esst4bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST4B static excitation-system model with outer and inner proportional-integral regulators.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esst4b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esst4bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esst4b, Esst4bData>;

        static constexpr auto XM  = static_cast<size_t>(Esst4bInternalVariables::XM);
        static constexpr auto VC  = static_cast<size_t>(Esst4bInternalVariables::VC);
        static constexpr auto VA  = static_cast<size_t>(Esst4bInternalVariables::VA);
        static constexpr auto XR  = static_cast<size_t>(Esst4bInternalVariables::XR);
        static constexpr auto VR  = static_cast<size_t>(Esst4bInternalVariables::VR);
        static constexpr auto VG  = static_cast<size_t>(Esst4bInternalVariables::VG);
        static constexpr auto VM  = static_cast<size_t>(Esst4bInternalVariables::VM);
        static constexpr auto VLV = static_cast<size_t>(Esst4bInternalVariables::VLV);
        static constexpr auto VE  = static_cast<size_t>(Esst4bInternalVariables::VE);
        static constexpr auto IN  = static_cast<size_t>(Esst4bInternalVariables::IN);
        static constexpr auto FEX = static_cast<size_t>(Esst4bInternalVariables::FEX);
        static constexpr auto VB  = static_cast<size_t>(Esst4bInternalVariables::VB);
        static constexpr auto EFD = static_cast<size_t>(Esst4bInternalVariables::EFD);

        static constexpr auto VREF  = static_cast<size_t>(Esst4bExternalVariables::VREF);
        static constexpr auto VUEL  = static_cast<size_t>(Esst4bExternalVariables::VUEL);
        static constexpr auto VS    = static_cast<size_t>(Esst4bExternalVariables::VS);
        static constexpr auto VOEL  = static_cast<size_t>(Esst4bExternalVariables::VOEL);
        static constexpr auto IR    = static_cast<size_t>(Esst4bExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Esst4bExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(Esst4bExternalVariables::IFD);
        static constexpr auto VREAL = static_cast<size_t>(Esst4bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esst4bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESST4B_MANIFEST;

        explicit Esst4b(const ModelDataT& data);
        ~Esst4b() override;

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
        RealT vref_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Kpr_{static_cast<RealT>(10.75)};
        RealT Kir_{static_cast<RealT>(10.75)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-0.87)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Kpm_{ONE<RealT>};
        RealT Kim_{ZERO<RealT>};
        RealT VmMax_{static_cast<RealT>(99.0)};
        RealT VmMin_{static_cast<RealT>(-99.0)};
        RealT Kg_{ZERO<RealT>};
        RealT Kp_{static_cast<RealT>(9.3)};
        RealT Ki_{ZERO<RealT>};
        RealT VbMax_{static_cast<RealT>(11.63)};
        RealT Kc_{static_cast<RealT>(0.113)};
        RealT Xl_{static_cast<RealT>(0.124)};
        RealT ThetaPDeg_{ZERO<RealT>};
        RealT VgMax_{static_cast<RealT>(999.0)};

        /// Derived from the parameters and the initial operating point
        RealT kp_re_{ZERO<RealT>};
        RealT kp_im_{ZERO<RealT>};
        RealT ki_re_{ZERO<RealT>};
        RealT ki_im_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
