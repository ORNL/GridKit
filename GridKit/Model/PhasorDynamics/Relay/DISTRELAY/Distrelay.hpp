/**
 * @file Distrelay.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DISTRELAY relay model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/DISTRELAY/DistrelayData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Distrelay`.
      enum class DistrelayInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Normalized timer 1
        X2,  ///< \f$x_2\f$ Normalized timer 2
        X3,  ///< \f$x_3\f$ Normalized timer 3
        X4,  ///< \f$x_4\f$ Normalized timer 4
        XB1, ///< \f$x_{\mathrm{B}1}\f$ Normalized breaker timer 1
        XB2, ///< \f$x_{\mathrm{B}2}\f$ Normalized breaker timer 2
        XC1, ///< \f$x_{\mathrm{C}1}\f$ Reclosing clock 1
        XC2, ///< \f$x_{\mathrm{C}2}\f$ Reclosing clock 2
        S1,  ///< \f$s_1\f$ Trip command of the direct trip
        S2,  ///< \f$s_2\f$ Trip command of the transfer trip
        ZA1, ///< \f$z_{\mathrm{A}1}\f$ Zone 1 after its pickup time
        ZA2, ///< \f$z_{\mathrm{A}2}\f$ Zone 2 after its pickup time
        ZA3, ///< \f$z_{\mathrm{A}3}\f$ Zone 3 after its pickup time
      };

      /// External variables of a `Distrelay`.
      enum class DistrelayExternalVariables : size_t
      {
        IR,  ///< \f$I_r\f$ Measured current, real component
        II,  ///< \f$I_i\f$ Measured current, imaginary component
        ZB1, ///< \f$z_{\mathrm{B}1}\f$ Zone 1 of the far relay
        ZB2, ///< \f$z_{\mathrm{B}2}\f$ Zone 2 of the far relay
        ZB3, ///< \f$z_{\mathrm{B}3}\f$ Zone 3 of the far relay
        VR,  ///< \f$V_r\f$ Terminal voltage, real component
        VI,  ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class DistrelayCouplingTerms : size_t
      {
      };

      /**
       * @brief DISTRELAY is a distance relay with four zones, four blinders, load encroachment, transfer trip schemes, and one reclosure.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Distrelay : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::freq_system_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename DistrelayData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Distrelay, DistrelayData>;

        static constexpr auto X1  = static_cast<size_t>(DistrelayInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(DistrelayInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(DistrelayInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(DistrelayInternalVariables::X4);
        static constexpr auto XB1 = static_cast<size_t>(DistrelayInternalVariables::XB1);
        static constexpr auto XB2 = static_cast<size_t>(DistrelayInternalVariables::XB2);
        static constexpr auto XC1 = static_cast<size_t>(DistrelayInternalVariables::XC1);
        static constexpr auto XC2 = static_cast<size_t>(DistrelayInternalVariables::XC2);
        static constexpr auto S1  = static_cast<size_t>(DistrelayInternalVariables::S1);
        static constexpr auto S2  = static_cast<size_t>(DistrelayInternalVariables::S2);
        static constexpr auto ZA1 = static_cast<size_t>(DistrelayInternalVariables::ZA1);
        static constexpr auto ZA2 = static_cast<size_t>(DistrelayInternalVariables::ZA2);
        static constexpr auto ZA3 = static_cast<size_t>(DistrelayInternalVariables::ZA3);

        static constexpr auto IR  = static_cast<size_t>(DistrelayExternalVariables::IR);
        static constexpr auto II  = static_cast<size_t>(DistrelayExternalVariables::II);
        static constexpr auto ZB1 = static_cast<size_t>(DistrelayExternalVariables::ZB1);
        static constexpr auto ZB2 = static_cast<size_t>(DistrelayExternalVariables::ZB2);
        static constexpr auto ZB3 = static_cast<size_t>(DistrelayExternalVariables::ZB3);
        static constexpr auto VR  = static_cast<size_t>(DistrelayExternalVariables::VR);
        static constexpr auto VI  = static_cast<size_t>(DistrelayExternalVariables::VI);

        /// Smallest squared voltage and power of the zone comparison
        static constexpr RealT EPS_S = static_cast<RealT>(1.0e-6);

        /// Duration of a reclosing command
        static constexpr RealT RECLOSE_WINDOW = static_cast<RealT>(5.0e-2);

      public:
        static constexpr const auto& manifest = DISTRELAY_MANIFEST;

        explicit Distrelay(const ModelDataT& data);
        ~Distrelay() override;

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

        static bool isBlinder(IdxT type);

        __attribute__((always_inline)) inline ScalarT pickup(ScalarT p, ScalarT q, ScalarT s, ScalarT ec2, ScalarT im2, size_t k) const;
        __attribute__((always_inline)) inline ScalarT loadRegion(ScalarT p, ScalarT q, ScalarT s, ScalarT ec2, ScalarT im2, size_t l) const;
        __attribute__((always_inline)) inline ScalarT blinder(ScalarT p, ScalarT q, ScalarT s, ScalarT im2, size_t i) const;
        __attribute__((always_inline)) inline ScalarT timerRate(ScalarT started, ScalarT x, RealT time) const;
        __attribute__((always_inline)) inline ScalarT breakerRate(ScalarT a, ScalarT b, ScalarT xb, size_t j) const;
        __attribute__((always_inline)) inline ScalarT reclosing(ScalarT xc, size_t j) const;
        __attribute__((always_inline)) inline ScalarT clockRate(ScalarT opened, ScalarT xc, size_t j) const;

        RealT trip_{ZERO<RealT>};
        RealT transfer_{ZERO<RealT>};
        RealT za1_{ZERO<RealT>};
        RealT za2_{ZERO<RealT>};
        RealT za3_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT zb1_{ZERO<RealT>};
        RealT zb2_{ZERO<RealT>};
        RealT zb3_{ZERO<RealT>};
        RealT kv_{static_cast<RealT>(230.0)};
        IdxT  Notrip_{0};
        IdxT  TransferType_{0};
        IdxT  UseLoadEncroach_{0};
        IdxT  RecloseWithFault_{1};
        RealT DirectTrip_{static_cast<RealT>(4.0)};
        RealT DirectReclose_{ZERO<RealT>};
        RealT TransferTrip_{static_cast<RealT>(5.0)};
        RealT TransferReclose_{ZERO<RealT>};
        IdxT  Shape1_{0};
        IdxT  ZoneDir1_{0};
        RealT Angle1_{static_cast<RealT>(80.0)};
        RealT Wt1_{static_cast<RealT>(32.0)};
        RealT Rr1_{ZERO<RealT>};
        RealT InternalAng1_{static_cast<RealT>(90.0)};
        RealT Rb1_{static_cast<RealT>(20.0)};
        RealT T1_{ZERO<RealT>};
        RealT IThres1_{static_cast<RealT>(-1.0)};
        IdxT  Shape2_{0};
        IdxT  ZoneDir2_{0};
        RealT Angle2_{static_cast<RealT>(80.0)};
        RealT Wt2_{static_cast<RealT>(50.0)};
        RealT Rr2_{ZERO<RealT>};
        RealT InternalAng2_{static_cast<RealT>(90.0)};
        RealT Rb2_{static_cast<RealT>(20.0)};
        RealT T2_{static_cast<RealT>(0.35)};
        RealT IThres2_{static_cast<RealT>(-1.0)};
        IdxT  Shape3_{0};
        IdxT  ZoneDir3_{0};
        RealT Angle3_{static_cast<RealT>(80.0)};
        RealT Wt3_{static_cast<RealT>(80.0)};
        RealT Rr3_{ZERO<RealT>};
        RealT InternalAng3_{static_cast<RealT>(90.0)};
        RealT Rb3_{static_cast<RealT>(20.0)};
        RealT T3_{ONE<RealT>};
        RealT IThres3_{static_cast<RealT>(-1.0)};
        IdxT  Shape4_{0};
        IdxT  ZoneDir4_{0};
        RealT Angle4_{static_cast<RealT>(80.0)};
        RealT Wt4_{static_cast<RealT>(80.0)};
        RealT Rr4_{ZERO<RealT>};
        RealT InternalAng4_{static_cast<RealT>(90.0)};
        RealT Rb4_{static_cast<RealT>(20.0)};
        RealT T4_{static_cast<RealT>(-1.0)};
        RealT IThres4_{static_cast<RealT>(-1.0)};
        IdxT  BlindType0_{0};
        RealT BlindInt0_{ZERO<RealT>};
        RealT BlindRot0_{ZERO<RealT>};
        IdxT  BlindType1_{0};
        RealT BlindInt1_{ZERO<RealT>};
        RealT BlindRot1_{ZERO<RealT>};
        IdxT  BlindType2_{0};
        RealT BlindInt2_{ZERO<RealT>};
        RealT BlindRot2_{ZERO<RealT>};
        IdxT  BlindType3_{0};
        RealT BlindInt3_{ZERO<RealT>};
        RealT BlindRot3_{ZERO<RealT>};
        RealT Rf_{static_cast<RealT>(100.0)};
        RealT Rr_{static_cast<RealT>(100.0)};
        RealT PLAF_{static_cast<RealT>(30.0)};
        RealT NLAF_{static_cast<RealT>(-30.0)};
        RealT PLAR_{static_cast<RealT>(150.0)};
        RealT NLAR_{static_cast<RealT>(210.0)};

        /// Derived from the parameters and the initial operating point
        RealT s_trip_{ZERO<RealT>};
        RealT s_load_{ZERO<RealT>};
        RealT s_step_{ZERO<RealT>};
        RealT s_pott_{ZERO<RealT>};
        RealT s_putt_{ZERO<RealT>};
        RealT s_dcb_{ZERO<RealT>};

        /// Mode, reach, and time of the zones
        std::array<RealT, 4> used_{};
        std::array<RealT, 4> lens_{};
        std::array<RealT, 4> rectangle_{};
        std::array<RealT, 4> reactance_{};
        std::array<RealT, 4> directional_{};
        std::array<RealT, 4> detector_{};
        std::array<RealT, 4> threshold_{};
        std::array<RealT, 4> sign_{};
        std::array<RealT, 4> cos_{};
        std::array<RealT, 4> sin_{};
        std::array<RealT, 4> width_{};
        std::array<RealT, 4> r_{};
        std::array<RealT, 4> c_{};
        std::array<RealT, 4> kappa_{};
        std::array<RealT, 4> b_{};
        std::array<RealT, 4> time_{};

        /// Mode and line of the blinders
        std::array<RealT, 4> blinds_{};
        std::array<RealT, 4> nu_r_{};
        std::array<RealT, 4> nu_x_{};
        std::array<RealT, 4> nu_0_{};

        /// Impedance and angles of the forward and reverse load regions
        std::array<RealT, 2> load_{};
        std::array<RealT, 2> cos_upper_{};
        std::array<RealT, 2> sin_upper_{};
        std::array<RealT, 2> cos_lower_{};
        std::array<RealT, 2> sin_lower_{};

        /// Times of the direct and transfer trips
        std::array<RealT, 2> recloses_{};
        std::array<RealT, 2> breaker_time_{};
        std::array<RealT, 2> reclose_time_{};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
