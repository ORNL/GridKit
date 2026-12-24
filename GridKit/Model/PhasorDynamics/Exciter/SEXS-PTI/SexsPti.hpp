/**
 * @file SexsPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SEXS-PTI exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `SexsPti`.
      enum class SexsPtiInternalVariables : size_t
      {
        XLL, ///< Input lead-lag state
        EFD, ///< Exciter field voltage output
        VTR, ///< Terminal voltage error signal
      };

      /// External variables of a `SexsPti`.
      enum class SexsPtiExternalVariables : size_t
      {
        VREF, ///< Voltage reference
        VS,   ///< Stabilizer output signal
        VUEL, ///< Under-excitation limiter signal
        VOEL, ///< Over-excitation limiter signal
        VR,   ///< Real bus voltage
        VI,   ///< Imaginary bus voltage
      };

      enum class SexsPtiCouplingTerms : size_t
      {
      };

      template <typename scalar_type, typename index_type>
      class SexsPti : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::time_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;

      private:
        using ScalarT             = scalar_type;
        using IdxT                = index_type;
        using RealT               = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT          = typename SexsPtiData<RealT, IdxT>::View;
        using SignalConnectorSetT = Signals::SignalConnectorSet<ScalarT, IdxT>;
        using SignalPortsT        = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT            = Model::VariableMonitor<SexsPti, SexsPtiData>;

        static constexpr auto XLL = static_cast<size_t>(SexsPtiInternalVariables::XLL);
        static constexpr auto EFD = static_cast<size_t>(SexsPtiInternalVariables::EFD);
        static constexpr auto VTR = static_cast<size_t>(SexsPtiInternalVariables::VTR);

        static constexpr auto VREF = static_cast<size_t>(SexsPtiExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(SexsPtiExternalVariables::VS);
        static constexpr auto VUEL = static_cast<size_t>(SexsPtiExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(SexsPtiExternalVariables::VOEL);
        static constexpr auto VR   = static_cast<size_t>(SexsPtiExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(SexsPtiExternalVariables::VI);

      public:
        static constexpr const auto& manifest = SEXSPTI_MANIFEST;

        explicit SexsPti(const ModelDataT& data);

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        ~SexsPti();

        int  setGridKitComponentID(IdxT) override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        RealT Ta_{0};
        RealT Tb_{0};
        RealT Te_{0};
        RealT K_{0};
        RealT Efdmax_{0};
        RealT Efdmin_{0};

        // Runtime connection masks keep the summing junction Enzyme sparse-solvable
        RealT uel_on_{0};
        RealT oel_on_{0};

        SignalPortsT ports_;

        std::unique_ptr<MonitorT> monitor_;

        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

        /// Device operating point on system base.
        RealT efd_{0};
        RealT vs_{0};
        RealT vuel_{0};
        RealT voel_{0};
        RealT vref_{0};
      };

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
