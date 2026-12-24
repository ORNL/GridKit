/**
 * @file Scl1c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SCL1C limiter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL1C/Scl1cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Scl1c`.
      enum class Scl1cInternalVariables : size_t
      {
        IQ,    ///< \f$I_Q\f$ Filtered reactive current
        IT,    ///< \f$I_T\f$ Filtered stator current (component base)
        ITINV, ///< \f$I_\mathrm{TINV}\f$ Inverse-time stator current (component base)
        XOEX,  ///< \f$x_\mathrm{O}\f$ Overexcited integral state
        XUEX,  ///< \f$x_\mathrm{U}\f$ Underexcited integral state
        QTF,   ///< \f$Q_\mathrm{TF}\f$ Measured reactive power (component base)
        EOEX,  ///< \f$e_\mathrm{O}\f$ Overexcited error
        EUEX,  ///< \f$e_\mathrm{U}\f$ Underexcited error
        VOEX,  ///< \f$V_\mathrm{O}\f$ Overexcited PI controller output
        VUEX,  ///< \f$V_\mathrm{U}\f$ Underexcited PI controller output
        VSCL,  ///< \f$V_\mathrm{scl}\f$ Limiter output
      };

      /// External variables of a `Scl1c`.
      enum class Scl1cExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Machine terminal current, real component on system base
        II, ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VR,
        VI,
      };

      enum class Scl1cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE SCL1C stator current limiter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Scl1c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Scl1cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Scl1c, Scl1cData>;

        static constexpr auto IQ    = static_cast<size_t>(Scl1cInternalVariables::IQ);
        static constexpr auto IT    = static_cast<size_t>(Scl1cInternalVariables::IT);
        static constexpr auto ITINV = static_cast<size_t>(Scl1cInternalVariables::ITINV);
        static constexpr auto XOEX  = static_cast<size_t>(Scl1cInternalVariables::XOEX);
        static constexpr auto XUEX  = static_cast<size_t>(Scl1cInternalVariables::XUEX);
        static constexpr auto QTF   = static_cast<size_t>(Scl1cInternalVariables::QTF);
        static constexpr auto EOEX  = static_cast<size_t>(Scl1cInternalVariables::EOEX);
        static constexpr auto EUEX  = static_cast<size_t>(Scl1cInternalVariables::EUEX);
        static constexpr auto VOEX  = static_cast<size_t>(Scl1cInternalVariables::VOEX);
        static constexpr auto VUEX  = static_cast<size_t>(Scl1cInternalVariables::VUEX);
        static constexpr auto VSCL  = static_cast<size_t>(Scl1cInternalVariables::VSCL);

        static constexpr auto IR = static_cast<size_t>(Scl1cExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(Scl1cExternalVariables::II);
        static constexpr auto VR = static_cast<size_t>(Scl1cExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(Scl1cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = SCL1C_MANIFEST;

        explicit Scl1c(const ModelDataT& data);
        ~Scl1c() override;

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

        /// Raise a current to the exponent K and keep its sign.
        __attribute__((always_inline)) inline ScalarT signedPower(ScalarT u) const;

        RealT vscl_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT ISCLim_{static_cast<RealT>(1.05)};
        RealT TIT_{static_cast<RealT>(0.005)};
        RealT K_{ONE<RealT>};
        RealT TQSL_{ZERO<RealT>};
        RealT IQmin_{static_cast<RealT>(0.02)};
        RealT VSCLdb_{static_cast<RealT>(0.1)};
        RealT TINV_{static_cast<RealT>(10.0)};
        RealT TDSCL_{ZERO<RealT>};
        IdxT  SW1_{1};
        IdxT  SW2_{1};
        RealT KPoex_{static_cast<RealT>(0.1)};
        RealT KIoex_{static_cast<RealT>(0.1)};
        RealT KPuex_{static_cast<RealT>(0.1)};
        RealT KIuex_{static_cast<RealT>(0.1)};
        RealT VSCLmax_{static_cast<RealT>(0.2)};
        RealT VSCLmin_{static_cast<RealT>(-0.1)};

        /// Derived from the parameters and the initial operating point
        RealT q_on_{ZERO<RealT>};
        RealT inv_on_{ZERO<RealT>};
        RealT Imin_{ZERO<RealT>};
        RealT Tq_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
