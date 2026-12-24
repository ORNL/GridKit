/**
 * @file Exst2a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXST2A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST2A/Exst2aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exst2a`.
      enum class Exst2aInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        XF,  ///< \f$x_F\f$ Rate feedback state
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        EV,  ///< \f$e_V\f$ Voltage error
        VB,  ///< \f$V_B\f$ Rectified source voltage
      };

      /// External variables of a `Exst2a`.
      enum class Exst2aExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exst2aCouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE type ST2 compound-source static excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exst2a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exst2aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exst2a, Exst2aData>;

        static constexpr auto EFD = static_cast<size_t>(Exst2aInternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(Exst2aInternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(Exst2aInternalVariables::VR);
        static constexpr auto XF  = static_cast<size_t>(Exst2aInternalVariables::XF);
        static constexpr auto XLL = static_cast<size_t>(Exst2aInternalVariables::XLL);
        static constexpr auto EV  = static_cast<size_t>(Exst2aInternalVariables::EV);
        static constexpr auto VB  = static_cast<size_t>(Exst2aInternalVariables::VB);

        static constexpr auto IR    = static_cast<size_t>(Exst2aExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Exst2aExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(Exst2aExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exst2aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exst2aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exst2aExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exst2aExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exst2aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exst2aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXST2A_MANIFEST;

        explicit Exst2a(const ModelDataT& data);
        ~Exst2a() override;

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
        RealT mva_{static_cast<RealT>(100.0)};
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
        RealT Ki_{static_cast<RealT>(8.0)};
        RealT Kc_{static_cast<RealT>(1.82)};
        RealT Efdmax_{static_cast<RealT>(6.0)};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT src_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
