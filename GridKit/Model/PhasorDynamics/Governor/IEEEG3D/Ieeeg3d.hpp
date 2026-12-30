/**
 * @file Ieeeg3d.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEEG3D governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3D/Ieeeg3dData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Ieeeg3d`.
      enum class Ieeeg3dInternalVariables : size_t
      {
        XT, ///< \f$x_T\f$ Turbine and penstock state (component base)
        V,  ///< \f$v\f$ Gate velocity
        G,  ///< \f$g\f$ Gate position (component base)
        XR, ///< \f$x_R\f$ Transient droop state (component base)
      };

      /// External variables of a `Ieeeg3d`.
      enum class Ieeeg3dExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      /// Coupling terms of a `Ieeeg3d`.
      enum class Ieeeg3dCouplingTerms : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power output
      };

      /**
       * @brief IEEEG3D is the IEEEG3 hydro speed-governor model with a speed deadband.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieeeg3d : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Ieeeg3dData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieeeg3d, Ieeeg3dData>;

        static constexpr auto XT = static_cast<size_t>(Ieeeg3dInternalVariables::XT);
        static constexpr auto V  = static_cast<size_t>(Ieeeg3dInternalVariables::V);
        static constexpr auto G  = static_cast<size_t>(Ieeeg3dInternalVariables::G);
        static constexpr auto XR = static_cast<size_t>(Ieeeg3dInternalVariables::XR);

        static constexpr auto OMEGA = static_cast<size_t>(Ieeeg3dExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(Ieeeg3dExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Ieeeg3dExternalVariables::PAUX);

        static constexpr auto PMECH = static_cast<size_t>(Ieeeg3dCouplingTerms::PMECH);

      public:
        static constexpr const auto& manifest = IEEEG3D_MANIFEST;

        explicit Ieeeg3d(const ModelDataT& data);
        ~Ieeeg3d() override;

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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(const ScalarT* y, ScalarT* h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        __attribute__((always_inline)) inline ScalarT speedError(ScalarT omega) const;

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT Tg_{static_cast<RealT>(0.2)};
        RealT Tp_{static_cast<RealT>(0.04)};
        RealT Uo_{static_cast<RealT>(0.1)};
        RealT Uc_{static_cast<RealT>(-0.1)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT Rperm_{static_cast<RealT>(0.05)};
        RealT Rtemp_{static_cast<RealT>(0.3)};
        RealT Tr_{static_cast<RealT>(5.0)};
        RealT Tw_{ONE<RealT>};
        RealT A11_{static_cast<RealT>(0.5)};
        RealT A13_{ONE<RealT>};
        RealT A21_{static_cast<RealT>(1.5)};
        RealT A23_{ONE<RealT>};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT Tlead_{ZERO<RealT>};
        RealT Tlag_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
