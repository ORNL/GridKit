/**
 * @file Urst5t.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the URST5T exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/URST5T/Urst5tData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Urst5t`.
      enum class Urst5tInternalVariables : size_t
      {
        XE,  ///< \f$x_E\f$ Field-voltage state
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        X1,  ///< \f$x_1\f$ First lead-lag state
        X2,  ///< \f$x_2\f$ Second lead-lag state
        ER,  ///< \f$e_R\f$ Gated control error
        VR,  ///< \f$VREAL\f$ Regulator output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Urst5t`.
      enum class Urst5tExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Urst5tCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE proposed ST5B static excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Urst5t : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Urst5tData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Urst5t, Urst5tData>;

        static constexpr auto XE  = static_cast<size_t>(Urst5tInternalVariables::XE);
        static constexpr auto VC  = static_cast<size_t>(Urst5tInternalVariables::VC);
        static constexpr auto X1  = static_cast<size_t>(Urst5tInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Urst5tInternalVariables::X2);
        static constexpr auto ER  = static_cast<size_t>(Urst5tInternalVariables::ER);
        static constexpr auto VR  = static_cast<size_t>(Urst5tInternalVariables::VR);
        static constexpr auto EFD = static_cast<size_t>(Urst5tInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(Urst5tExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Urst5tExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Urst5tExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Urst5tExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Urst5tExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Urst5tExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Urst5tExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = URST5T_MANIFEST;

        explicit Urst5t(const ModelDataT& data);
        ~Urst5t() override;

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

        /// Smooth anti-windup derivative between moving limits.
        static __attribute__((always_inline)) inline ScalarT antiwindupMoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper);

        RealT efd_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Tc1_{static_cast<RealT>(0.8)};
        RealT Tb1_{static_cast<RealT>(6.0)};
        RealT Tc2_{static_cast<RealT>(0.08)};
        RealT Tb2_{static_cast<RealT>(0.01)};
        RealT Kr_{static_cast<RealT>(200.0)};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{static_cast<RealT>(-4.0)};
        RealT T1_{static_cast<RealT>(0.004)};
        RealT Kc_{static_cast<RealT>(0.004)};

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
