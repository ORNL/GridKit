/**
 * @file Psssh.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PSSSH stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSSSH/PssshData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Psssh`.
      enum class PssshInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Filtered electrical power (component base)
        X2,  ///< \f$x_2\f$ First integrator (component base)
        X3,  ///< \f$x_3\f$ Second integrator (component base)
        X4,  ///< \f$x_4\f$ Third integrator (component base)
        X5,  ///< \f$x_5\f$ Fourth integrator (component base)
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Psssh`.
      enum class PssshExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
      };

      enum class PssshCouplingTerms : size_t
      {
      };

      /**
       * @brief Siemens H-infinity stabilizer model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Psssh : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename PssshData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Psssh, PssshData>;

        static constexpr auto X1  = static_cast<size_t>(PssshInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(PssshInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(PssshInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(PssshInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(PssshInternalVariables::X5);
        static constexpr auto VSS = static_cast<size_t>(PssshInternalVariables::VSS);

        static constexpr auto PELEC = static_cast<size_t>(PssshExternalVariables::PELEC);

      public:
        static constexpr const auto& manifest = PSSSH_MANIFEST;

        explicit Psssh(const ModelDataT& data);
        ~Psssh() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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

        RealT output_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT K_{ONE<RealT>};
        RealT K0_{static_cast<RealT>(0.012)};
        RealT K1_{static_cast<RealT>(0.488)};
        RealT K2_{static_cast<RealT>(0.064)};
        RealT K3_{static_cast<RealT>(0.224)};
        RealT K4_{static_cast<RealT>(0.1)};
        RealT Td_{static_cast<RealT>(10.0)};
        RealT T1_{static_cast<RealT>(0.076)};
        RealT T2_{static_cast<RealT>(0.086)};
        RealT T3_{static_cast<RealT>(1.068)};
        RealT T4_{static_cast<RealT>(1.913)};
        RealT Vsmax_{static_cast<RealT>(0.1)};
        RealT Vsmin_{static_cast<RealT>(-0.1)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
