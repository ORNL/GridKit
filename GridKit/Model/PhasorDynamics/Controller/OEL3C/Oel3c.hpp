/**
 * @file Oel3c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the OEL3C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Oel3c`.
      enum class Oel3cInternalVariables : size_t
      {
        XTF,   ///< \f$x_\mathrm{TF}\f$ Filtered field signal
        VIOEL, ///< \f$V_\mathrm{IOEL}\f$ Integrator output
        EF,    ///< \f$e_F\f$ Amplified field-signal error
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Limiter output
      };

      /// External variables of a `Oel3c`.
      enum class Oel3cExternalVariables : size_t
      {
        IFD, ///< \f$I_\mathrm{fd}\f$ Machine field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Machine field voltage
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current signal
      };

      enum class Oel3cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE OEL3C summation-point over-excitation limiter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Oel3c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Oel3cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Oel3c, Oel3cData>;

        static constexpr auto XTF   = static_cast<size_t>(Oel3cInternalVariables::XTF);
        static constexpr auto VIOEL = static_cast<size_t>(Oel3cInternalVariables::VIOEL);
        static constexpr auto EF    = static_cast<size_t>(Oel3cInternalVariables::EF);
        static constexpr auto VOEL  = static_cast<size_t>(Oel3cInternalVariables::VOEL);

        static constexpr auto IFD = static_cast<size_t>(Oel3cExternalVariables::IFD);
        static constexpr auto EFD = static_cast<size_t>(Oel3cExternalVariables::EFD);
        static constexpr auto VFE = static_cast<size_t>(Oel3cExternalVariables::VFE);

      public:
        static constexpr const auto& manifest = OEL3C_MANIFEST;

        explicit Oel3c(const ModelDataT& data);
        ~Oel3c() override;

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

        /// Raise a signal to the integer exponent K1.
        __attribute__((always_inline)) inline ScalarT powerK1(ScalarT u) const;

        RealT voel_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT efd_{ZERO<RealT>};
        RealT vfe_{ZERO<RealT>};
        IdxT  OELInput_{0};
        RealT ITFpu_{static_cast<RealT>(1.05)};
        RealT Kscale_{static_cast<RealT>(0.37)};
        RealT TF_{static_cast<RealT>(0.02)};
        IdxT  K1_{2};
        RealT Koel_{static_cast<RealT>(10.0)};
        RealT Toel_{static_cast<RealT>(30.0)};
        RealT KPoel_{static_cast<RealT>(0.02)};
        RealT VOELmax1_{static_cast<RealT>(10.0)};
        RealT VOELmin1_{static_cast<RealT>(-0.2)};
        RealT VOELmax2_{ZERO<RealT>};
        RealT VOELmin2_{static_cast<RealT>(-0.2)};

        /// Derived from the parameters and the initial operating point
        RealT ifd_on_{ZERO<RealT>};
        RealT efd_on_{ZERO<RealT>};
        RealT vfe_on_{ZERO<RealT>};
        RealT k2_{ZERO<RealT>};
        RealT k3_{ZERO<RealT>};
        RealT k4_{ZERO<RealT>};
        RealT cap_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
