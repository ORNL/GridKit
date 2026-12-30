/**
 * @file Svsmo2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SVSMO2 converter model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO2/Svsmo2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Svsmo2`.
      enum class Svsmo2InternalVariables : size_t
      {
        X1,   ///< \f$x_1\f$ Voltage measurement state
        X2,   ///< \f$x_2\f$ Voltage regulator integrator (component base)
        BSVC, ///< \f$B_\mathrm{svc}\f$ Susceptance (component base)
        X4,   ///< \f$x_4\f$ Slow regulator integrator
        X5,   ///< \f$x_5\f$ Transient gain reduction state
        S1,   ///< \f$s_{1}\f$ Level 1 reached
        S2,   ///< \f$s_{2}\f$ Level 2 reached
        S3,   ///< \f$s_{3}\f$ Level 3 reached
        S4,   ///< \f$s_{4}\f$ Level 4 reached
        S5,   ///< \f$s_{5}\f$ Level 5 reached
        S6,   ///< \f$s_{6}\f$ Level 6 reached
        S7,   ///< \f$s_{7}\f$ Level 7 reached
        S8,   ///< \f$s_{8}\f$ Level 8 reached
        S9,   ///< \f$s_{9}\f$ Level 9 reached
        S10,  ///< \f$s_{10}\f$ Level 10 reached
        S11,  ///< \f$s_{11}\f$ Level 11 reached
        S12,  ///< \f$s_{12}\f$ Level 12 reached
        S13,  ///< \f$s_{13}\f$ Level 13 reached
        S14,  ///< \f$s_{14}\f$ Level 14 reached
        S15,  ///< \f$s_{15}\f$ Level 15 reached
        XUV1, ///< \f$x_\mathrm{UV1}\f$ Normalized timer UV1
        XUVT, ///< \f$x_\mathrm{UVT}\f$ Normalized timer UVT
        XOV1, ///< \f$x_\mathrm{OV1}\f$ Normalized timer OV1
        XOV2, ///< \f$x_\mathrm{OV2}\f$ Normalized timer OV2
        SP,   ///< \f$s_P\f$ PLL recovery pending
        XP,   ///< \f$x_P\f$ Normalized timer of the PLL recovery
        SD,   ///< \f$s_D\f$ Voltage outside the deadband
        XD,   ///< \f$x_D\f$ Normalized timer of the voltage deadband
        S,    ///< \f$s\f$ Trip command
      };

      /// External variables of a `Svsmo2`.
      enum class Svsmo2ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        VR,   ///< \f$V_r\f$ Terminal voltage, real component
        VI,   ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      /// Coupling terms of a `Svsmo2`.
      enum class Svsmo2CouplingTerms : size_t
      {
        IR,      ///< \f$I_r\f$ Current into the bus, real component (system base)
        II,      ///< \f$I_i\f$ Current into the bus, imaginary component (system base)
        QBRANCH, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus
      };

      /**
       * @brief SVSMO2 is the WECC generic model of a static var system with thyristor switched capacitors and reactors.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Svsmo2 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;
        using Component<scalar_type, index_type>::in_service_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Svsmo2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Svsmo2, Svsmo2Data>;

        static constexpr auto X1   = static_cast<size_t>(Svsmo2InternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(Svsmo2InternalVariables::X2);
        static constexpr auto BSVC = static_cast<size_t>(Svsmo2InternalVariables::BSVC);
        static constexpr auto X4   = static_cast<size_t>(Svsmo2InternalVariables::X4);
        static constexpr auto X5   = static_cast<size_t>(Svsmo2InternalVariables::X5);
        static constexpr auto S1   = static_cast<size_t>(Svsmo2InternalVariables::S1);
        static constexpr auto S2   = static_cast<size_t>(Svsmo2InternalVariables::S2);
        static constexpr auto S3   = static_cast<size_t>(Svsmo2InternalVariables::S3);
        static constexpr auto S4   = static_cast<size_t>(Svsmo2InternalVariables::S4);
        static constexpr auto S5   = static_cast<size_t>(Svsmo2InternalVariables::S5);
        static constexpr auto S6   = static_cast<size_t>(Svsmo2InternalVariables::S6);
        static constexpr auto S7   = static_cast<size_t>(Svsmo2InternalVariables::S7);
        static constexpr auto S8   = static_cast<size_t>(Svsmo2InternalVariables::S8);
        static constexpr auto S9   = static_cast<size_t>(Svsmo2InternalVariables::S9);
        static constexpr auto S10  = static_cast<size_t>(Svsmo2InternalVariables::S10);
        static constexpr auto S11  = static_cast<size_t>(Svsmo2InternalVariables::S11);
        static constexpr auto S12  = static_cast<size_t>(Svsmo2InternalVariables::S12);
        static constexpr auto S13  = static_cast<size_t>(Svsmo2InternalVariables::S13);
        static constexpr auto S14  = static_cast<size_t>(Svsmo2InternalVariables::S14);
        static constexpr auto S15  = static_cast<size_t>(Svsmo2InternalVariables::S15);
        static constexpr auto XUV1 = static_cast<size_t>(Svsmo2InternalVariables::XUV1);
        static constexpr auto XUVT = static_cast<size_t>(Svsmo2InternalVariables::XUVT);
        static constexpr auto XOV1 = static_cast<size_t>(Svsmo2InternalVariables::XOV1);
        static constexpr auto XOV2 = static_cast<size_t>(Svsmo2InternalVariables::XOV2);
        static constexpr auto SP   = static_cast<size_t>(Svsmo2InternalVariables::SP);
        static constexpr auto XP   = static_cast<size_t>(Svsmo2InternalVariables::XP);
        static constexpr auto SD   = static_cast<size_t>(Svsmo2InternalVariables::SD);
        static constexpr auto XD   = static_cast<size_t>(Svsmo2InternalVariables::XD);
        static constexpr auto S    = static_cast<size_t>(Svsmo2InternalVariables::S);

        static constexpr auto VREF = static_cast<size_t>(Svsmo2ExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(Svsmo2ExternalVariables::VS);
        static constexpr auto VR   = static_cast<size_t>(Svsmo2ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Svsmo2ExternalVariables::VI);

        static constexpr auto IR      = static_cast<size_t>(Svsmo2CouplingTerms::IR);
        static constexpr auto II      = static_cast<size_t>(Svsmo2CouplingTerms::II);
        static constexpr auto QBRANCH = static_cast<size_t>(Svsmo2CouplingTerms::QBRANCH);

        static constexpr size_t LEVELS = 15;

      public:
        static constexpr const auto& manifest = SVSMO2_MANIFEST;

        explicit Svsmo2(const ModelDataT& data);
        ~Svsmo2() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        void scatter() override final;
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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();
        void setLevels();

        __attribute__((always_inline)) inline ScalarT terminalVoltage(ScalarT vr, ScalarT vi) const;
        __attribute__((always_inline)) inline ScalarT beyond(ScalarT v, RealT limit, RealT mask) const;
        __attribute__((always_inline)) inline ScalarT timer(ScalarT x, ScalarT p, RealT time) const;
        __attribute__((always_inline)) inline ScalarT capacitiveLimit(ScalarT puv1, ScalarT puv2, ScalarT pov1, ScalarT sp) const;
        __attribute__((always_inline)) inline ScalarT bandError(ScalarT bsvc) const;
        __attribute__((always_inline)) inline ScalarT reference(ScalarT vref, ScalarT bsvc, ScalarT x4) const;
        __attribute__((always_inline)) inline ScalarT voltageError(ScalarT vm, ScalarT vrefs, ScalarT bsvc, ScalarT sd) const;
        __attribute__((always_inline)) inline ScalarT susceptanceOrder(ScalarT y5, ScalarT x2, ScalarT blim) const;

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT bcmd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT UVSBmax_{ZERO<RealT>};
        RealT UV1_{static_cast<RealT>(0.5)};
        RealT UV2_{static_cast<RealT>(0.3)};
        RealT UVT_{static_cast<RealT>(0.5)};
        RealT OV1_{static_cast<RealT>(1.2)};
        RealT OV2_{static_cast<RealT>(1.3)};
        RealT UVtm1_{ONE<RealT>};
        RealT UVtm2_{static_cast<RealT>(7.0)};
        RealT OVtm1_{ONE<RealT>};
        RealT OVtm2_{static_cast<RealT>(0.25)};
        bool  Flag1_{false};
        bool  Flag2_{false};
        RealT Xc1_{static_cast<RealT>(0.02)};
        RealT Xc2_{static_cast<RealT>(0.02)};
        RealT Xc3_{static_cast<RealT>(0.02)};
        RealT Vup_{static_cast<RealT>(1.05)};
        RealT Vlow_{static_cast<RealT>(0.95)};
        RealT Tc1_{ZERO<RealT>};
        RealT Tb1_{static_cast<RealT>(0.01)};
        RealT Tc2_{static_cast<RealT>(0.05)};
        RealT Tb2_{static_cast<RealT>(0.05)};
        RealT Kpv_{ZERO<RealT>};
        RealT Kiv_{static_cast<RealT>(100.0)};
        RealT Vemax_{static_cast<RealT>(0.2)};
        RealT Vemin_{static_cast<RealT>(-0.2)};
        RealT T2_{static_cast<RealT>(0.01)};
        RealT Tshrt_{ZERO<RealT>};
        RealT Kps_{ZERO<RealT>};
        RealT Kis_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(0.1)};
        RealT Vrmin_{static_cast<RealT>(-0.1)};
        RealT Vdbd1_{ZERO<RealT>};
        RealT Vdbd2_{ZERO<RealT>};
        RealT Tdbd_{static_cast<RealT>(0.1)};
        RealT PLLdelay_{static_cast<RealT>(0.1)};
        RealT Eps_{ZERO<RealT>};
        RealT Bscs_{static_cast<RealT>(50.0)};
        RealT Bsis_{static_cast<RealT>(-25.0)};
        RealT dbe_{static_cast<RealT>(0.01)};
        RealT dbb_{static_cast<RealT>(0.02)};
        RealT Qbr1_{static_cast<RealT>(25.0)};
        RealT Qbr2_{static_cast<RealT>(50.0)};
        RealT Qbr3_{static_cast<RealT>(-50.0)};
        RealT Qbr4_{ZERO<RealT>};
        RealT Vrefmin_{static_cast<RealT>(0.8)};
        RealT Vrefmax_{static_cast<RealT>(1.2)};

        /// Derived from the parameters and the initial operating point
        RealT                     nl_on_{ZERO<RealT>};
        RealT                     slow_on_{ZERO<RealT>};
        RealT                     bhi_{ZERO<RealT>};
        RealT                     blo_{ZERO<RealT>};
        RealT                     m_uv1_{ZERO<RealT>};
        RealT                     m_uv2_{ZERO<RealT>};
        RealT                     m_uvt_{ZERO<RealT>};
        RealT                     m_ov1_{ZERO<RealT>};
        RealT                     m_ov2_{ZERO<RealT>};
        RealT                     m_dbd_{ZERO<RealT>};
        RealT                     h1_{ZERO<RealT>};
        RealT                     h2_{ZERO<RealT>};
        RealT                     bmin_{ZERO<RealT>};
        RealT                     bmax_{ZERO<RealT>};
        std::array<RealT, LEVELS> step_{};
        std::array<RealT, LEVELS> mid_{};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
