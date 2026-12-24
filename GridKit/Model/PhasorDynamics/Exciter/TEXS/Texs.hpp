/**
 * @file Texs.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TEXS exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/TexsData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Texs`.
      enum class TexsInternalVariables : size_t
      {
        XG,   ///< \f$x_G\f$ Field-current feedback
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XD,   ///< \f$x_D\f$ Regulator derivative state
        XI,   ///< \f$x_I\f$ Regulator integral state
        EV,   ///< \f$e_V\f$ Limited voltage error
        VPID, ///< \f$V_\mathrm{PID}\f$ Voltage-regulator output
        VA,   ///< \f$V_A\f$ Limited converter control voltage
        VR,   ///< \f$VREAL\f$ Low-value gate output
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Texs`.
      enum class TexsExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class TexsCouplingTerms : size_t
      {
      };

      /**
       * @brief General-purpose transformer-fed excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Texs : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename TexsData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Texs, TexsData>;

        static constexpr auto XG   = static_cast<size_t>(TexsInternalVariables::XG);
        static constexpr auto VC   = static_cast<size_t>(TexsInternalVariables::VC);
        static constexpr auto XD   = static_cast<size_t>(TexsInternalVariables::XD);
        static constexpr auto XI   = static_cast<size_t>(TexsInternalVariables::XI);
        static constexpr auto EV   = static_cast<size_t>(TexsInternalVariables::EV);
        static constexpr auto VPID = static_cast<size_t>(TexsInternalVariables::VPID);
        static constexpr auto VA   = static_cast<size_t>(TexsInternalVariables::VA);
        static constexpr auto VR   = static_cast<size_t>(TexsInternalVariables::VR);
        static constexpr auto EFD  = static_cast<size_t>(TexsInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(TexsExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(TexsExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(TexsExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(TexsExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(TexsExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(TexsExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(TexsExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = TEXS_MANIFEST;

        explicit Texs(const ModelDataT& data);
        ~Texs() override;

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
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Kvp_{static_cast<RealT>(60.0)};
        RealT Kvi_{static_cast<RealT>(30.0)};
        RealT Kvd_{ZERO<RealT>};
        RealT Tvd_{static_cast<RealT>(0.02)};
        RealT ViMax_{static_cast<RealT>(0.1)};
        RealT Kff_{ZERO<RealT>};
        RealT Km_{ONE<RealT>};
        RealT Vrmax_{static_cast<RealT>(6.0)};
        RealT Vrmin_{static_cast<RealT>(-5.0)};
        RealT Kg_{ZERO<RealT>};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT Kcl_{ONE<RealT>};
        RealT Klr_{static_cast<RealT>(10.0)};
        RealT Ilr_{static_cast<RealT>(5.0)};
        RealT Xc_{static_cast<RealT>(0.05)};
        bool  Flag_{true};

        /// Derived from the parameters and the initial operating point
        RealT flag_on_{ZERO<RealT>};
        RealT vsrc_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
