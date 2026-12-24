/**
 * @file Cmld.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CMLD load model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CMLD/CmldData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Internal variables of a `Cmld`.
    enum class CmldInternalVariables : size_t
    {
      OMEGA_A, ///< \f$\omega_\mathrm{A}\f$ Motor A speed deviation
      EPR_A,   ///< \f$E'_{r,\mathrm{A}}\f$ Motor A transient voltage, real component
      EPI_A,   ///< \f$E'_{i,\mathrm{A}}\f$ Motor A transient voltage, imaginary component
      EPPR_A,  ///< \f$E''_{r,\mathrm{A}}\f$ Motor A sub-transient voltage, real component
      EPPI_A,  ///< \f$E''_{i,\mathrm{A}}\f$ Motor A sub-transient voltage, imaginary component
      OMEGA_B, ///< \f$\omega_\mathrm{B}\f$ Motor B speed deviation
      EPR_B,   ///< \f$E'_{r,\mathrm{B}}\f$ Motor B transient voltage, real component
      EPI_B,   ///< \f$E'_{i,\mathrm{B}}\f$ Motor B transient voltage, imaginary component
      EPPR_B,  ///< \f$E''_{r,\mathrm{B}}\f$ Motor B sub-transient voltage, real component
      EPPI_B,  ///< \f$E''_{i,\mathrm{B}}\f$ Motor B sub-transient voltage, imaginary component
      OMEGA_C, ///< \f$\omega_\mathrm{C}\f$ Motor C speed deviation
      EPR_C,   ///< \f$E'_{r,\mathrm{C}}\f$ Motor C transient voltage, real component
      EPI_C,   ///< \f$E'_{i,\mathrm{C}}\f$ Motor C transient voltage, imaginary component
      EPPR_C,  ///< \f$E''_{r,\mathrm{C}}\f$ Motor C sub-transient voltage, real component
      EPPI_C,  ///< \f$E''_{i,\mathrm{C}}\f$ Motor C sub-transient voltage, imaginary component
      VF_D,    ///< \f$V_\mathrm{fD}\f$ Motor D filtered voltage
      TEMP_D,  ///< \f$\theta_\mathrm{D}\f$ Motor D temperature
      FF,      ///< \f$f_\Delta\f$ Filtered frequency deviation
      GEL,     ///< \f$G_\mathrm{el}\f$ Electronic load conductance
      GS,      ///< \f$G_\mathrm{s}\f$ Static load conductance
      BS,      ///< \f$B_\mathrm{s}\f$ Static load susceptance
      VSR,     ///< \f$V_{\mathrm{s},r}\f$ Low-side bus voltage, real component
      VSI,     ///< \f$V_{\mathrm{s},i}\f$ Low-side bus voltage, imaginary component
      VLR,     ///< \f$V_{\mathrm{L},r}\f$ Load bus voltage, real component
      VLI,     ///< \f$V_{\mathrm{L},i}\f$ Load bus voltage, imaginary component
      IFR,     ///< \f$I_{\mathrm{f},r}\f$ Feeder current, real component
      IFI,     ///< \f$I_{\mathrm{f},i}\f$ Feeder current, imaginary component
      IR_A,    ///< \f$I_{r,\mathrm{A}}\f$ Motor A current, real component
      II_A,    ///< \f$I_{i,\mathrm{A}}\f$ Motor A current, imaginary component
      IR_B,    ///< \f$I_{r,\mathrm{B}}\f$ Motor B current, real component
      II_B,    ///< \f$I_{i,\mathrm{B}}\f$ Motor B current, imaginary component
      IR_C,    ///< \f$I_{r,\mathrm{C}}\f$ Motor C current, real component
      II_C,    ///< \f$I_{i,\mathrm{C}}\f$ Motor C current, imaginary component
      GM_D,    ///< \f$G_\mathrm{mD}\f$ Motor D conductance before contactors and relays
      BM_D,    ///< \f$B_\mathrm{mD}\f$ Motor D susceptance before contactors and relays
      IR_D,    ///< \f$I_{r,\mathrm{D}}\f$ Motor D current, real component
      II_D,    ///< \f$I_{i,\mathrm{D}}\f$ Motor D current, imaginary component
      IR,      ///< \f$I_r\f$ Terminal current, real component (system base)
      II,      ///< \f$I_i\f$ Terminal current, imaginary component (system base)
    };

    /// External variables of a `Cmld`.
    enum class CmldExternalVariables : size_t
    {
      FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      VR,
      VI,
    };

    enum class CmldCouplingTerms : size_t
    {
      IR,
      II,
    };

    /**
     * @brief Composite load model of three three-phase motors, one single-phase motor, electronic load, and static load behind a transformer and feeder.
     *
     * @tparam scalar_type Plain real or differentiable scalar type.
     * @tparam index_type Integer index type.
     */
    template <typename scalar_type, typename index_type>
    class Cmld : public Component<scalar_type, index_type>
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
      using Component<scalar_type, index_type>::va_system_base_;

    private:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename Component<ScalarT, IdxT>::RealT;
      using ModelDataT   = typename CmldData<RealT, IdxT>::View;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
      using MonitorT     = Model::VariableMonitor<Cmld, CmldData>;

      static constexpr auto OMEGA_A = static_cast<size_t>(CmldInternalVariables::OMEGA_A);
      static constexpr auto EPR_A   = static_cast<size_t>(CmldInternalVariables::EPR_A);
      static constexpr auto EPI_A   = static_cast<size_t>(CmldInternalVariables::EPI_A);
      static constexpr auto EPPR_A  = static_cast<size_t>(CmldInternalVariables::EPPR_A);
      static constexpr auto EPPI_A  = static_cast<size_t>(CmldInternalVariables::EPPI_A);
      static constexpr auto OMEGA_B = static_cast<size_t>(CmldInternalVariables::OMEGA_B);
      static constexpr auto EPR_B   = static_cast<size_t>(CmldInternalVariables::EPR_B);
      static constexpr auto EPI_B   = static_cast<size_t>(CmldInternalVariables::EPI_B);
      static constexpr auto EPPR_B  = static_cast<size_t>(CmldInternalVariables::EPPR_B);
      static constexpr auto EPPI_B  = static_cast<size_t>(CmldInternalVariables::EPPI_B);
      static constexpr auto OMEGA_C = static_cast<size_t>(CmldInternalVariables::OMEGA_C);
      static constexpr auto EPR_C   = static_cast<size_t>(CmldInternalVariables::EPR_C);
      static constexpr auto EPI_C   = static_cast<size_t>(CmldInternalVariables::EPI_C);
      static constexpr auto EPPR_C  = static_cast<size_t>(CmldInternalVariables::EPPR_C);
      static constexpr auto EPPI_C  = static_cast<size_t>(CmldInternalVariables::EPPI_C);
      static constexpr auto VF_D    = static_cast<size_t>(CmldInternalVariables::VF_D);
      static constexpr auto TEMP_D  = static_cast<size_t>(CmldInternalVariables::TEMP_D);
      static constexpr auto FF      = static_cast<size_t>(CmldInternalVariables::FF);
      static constexpr auto GEL     = static_cast<size_t>(CmldInternalVariables::GEL);
      static constexpr auto GS      = static_cast<size_t>(CmldInternalVariables::GS);
      static constexpr auto BS      = static_cast<size_t>(CmldInternalVariables::BS);
      static constexpr auto VSR     = static_cast<size_t>(CmldInternalVariables::VSR);
      static constexpr auto VSI     = static_cast<size_t>(CmldInternalVariables::VSI);
      static constexpr auto VLR     = static_cast<size_t>(CmldInternalVariables::VLR);
      static constexpr auto VLI     = static_cast<size_t>(CmldInternalVariables::VLI);
      static constexpr auto IFR     = static_cast<size_t>(CmldInternalVariables::IFR);
      static constexpr auto IFI     = static_cast<size_t>(CmldInternalVariables::IFI);
      static constexpr auto IR_A    = static_cast<size_t>(CmldInternalVariables::IR_A);
      static constexpr auto II_A    = static_cast<size_t>(CmldInternalVariables::II_A);
      static constexpr auto IR_B    = static_cast<size_t>(CmldInternalVariables::IR_B);
      static constexpr auto II_B    = static_cast<size_t>(CmldInternalVariables::II_B);
      static constexpr auto IR_C    = static_cast<size_t>(CmldInternalVariables::IR_C);
      static constexpr auto II_C    = static_cast<size_t>(CmldInternalVariables::II_C);
      static constexpr auto GM_D    = static_cast<size_t>(CmldInternalVariables::GM_D);
      static constexpr auto BM_D    = static_cast<size_t>(CmldInternalVariables::BM_D);
      static constexpr auto IR_D    = static_cast<size_t>(CmldInternalVariables::IR_D);
      static constexpr auto II_D    = static_cast<size_t>(CmldInternalVariables::II_D);
      static constexpr auto Y_IR    = static_cast<size_t>(CmldInternalVariables::IR);
      static constexpr auto Y_II    = static_cast<size_t>(CmldInternalVariables::II);

      static constexpr auto FREQ = static_cast<size_t>(CmldExternalVariables::FREQ);
      static constexpr auto VR   = static_cast<size_t>(CmldExternalVariables::VR);
      static constexpr auto VI   = static_cast<size_t>(CmldExternalVariables::VI);

      static constexpr auto H_IR = static_cast<size_t>(CmldCouplingTerms::IR);
      static constexpr auto H_II = static_cast<size_t>(CmldCouplingTerms::II);

      bool in_service_{true};

    public:
      static constexpr const auto& manifest = CMLD_MANIFEST;

      explicit Cmld(const ModelDataT& data);
      ~Cmld() override;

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

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      RealT speed_a_{ZERO<RealT>};
      RealT speed_b_{ZERO<RealT>};
      RealT speed_c_{ZERO<RealT>};
      RealT bf_{ZERO<RealT>};
      RealT freq_{ONE<RealT>};
      RealT Mbase_{ZERO<RealT>};
      RealT Bss_{ZERO<RealT>};
      RealT Rfdr_{static_cast<RealT>(0.04)};
      RealT Xfdr_{static_cast<RealT>(0.04)};
      RealT Fb_{static_cast<RealT>(0.75)};
      RealT Xxf_{static_cast<RealT>(0.08)};
      RealT Tfixhs_{ONE<RealT>};
      RealT Tfixls_{ONE<RealT>};
      IdxT  LTC_{0};
      RealT Tmin_{static_cast<RealT>(0.9)};
      RealT Tmax_{static_cast<RealT>(1.1)};
      RealT Step_{static_cast<RealT>(0.00625)};
      RealT Vmin_{static_cast<RealT>(1.025)};
      RealT Vmax_{static_cast<RealT>(1.04)};
      RealT FmA_{static_cast<RealT>(0.2)};
      RealT FmB_{static_cast<RealT>(0.1)};
      RealT FmC_{static_cast<RealT>(0.1)};
      RealT FmD_{static_cast<RealT>(0.2)};
      RealT Fel_{static_cast<RealT>(0.15)};
      RealT PFel_{ONE<RealT>};
      RealT Vd1_{static_cast<RealT>(0.7)};
      RealT Vd2_{static_cast<RealT>(0.5)};
      RealT PFs_{static_cast<RealT>(-0.998)};
      RealT P1e_{static_cast<RealT>(2.0)};
      RealT P1c_{static_cast<RealT>(0.4)};
      RealT P2e_{ONE<RealT>};
      RealT P2c_{static_cast<RealT>(0.6)};
      RealT Pfrq_{ZERO<RealT>};
      RealT Q1e_{static_cast<RealT>(2.0)};
      RealT Q1c_{static_cast<RealT>(-0.5)};
      RealT Q2e_{ONE<RealT>};
      RealT Q2c_{static_cast<RealT>(1.5)};
      RealT Qfrq_{static_cast<RealT>(-1.0)};
      IdxT  MtypA_{3};
      RealT LFmA_{static_cast<RealT>(0.75)};
      RealT RaA_{static_cast<RealT>(0.04)};
      RealT LsA_{static_cast<RealT>(1.8)};
      RealT LpA_{static_cast<RealT>(0.12)};
      RealT LppA_{static_cast<RealT>(0.104)};
      RealT TpoA_{static_cast<RealT>(0.095)};
      RealT TppoA_{static_cast<RealT>(0.0021)};
      RealT HA_{static_cast<RealT>(0.1)};
      RealT etrqA_{ZERO<RealT>};
      RealT Ftr1A_{ZERO<RealT>};
      RealT Ftrt2A_{ZERO<RealT>};
      IdxT  MtypB_{3};
      RealT LFmB_{static_cast<RealT>(0.75)};
      RealT RaB_{static_cast<RealT>(0.03)};
      RealT LsB_{static_cast<RealT>(1.8)};
      RealT LpB_{static_cast<RealT>(0.19)};
      RealT LppB_{static_cast<RealT>(0.14)};
      RealT TpoB_{static_cast<RealT>(0.2)};
      RealT TppoB_{static_cast<RealT>(0.0026)};
      RealT HB_{static_cast<RealT>(0.5)};
      RealT etrqB_{static_cast<RealT>(2.0)};
      RealT Ftr1B_{ZERO<RealT>};
      RealT Ftrt2B_{ZERO<RealT>};
      IdxT  MtypC_{3};
      RealT LFmC_{static_cast<RealT>(0.75)};
      RealT RaC_{static_cast<RealT>(0.03)};
      RealT LsC_{static_cast<RealT>(1.8)};
      RealT LpC_{static_cast<RealT>(0.19)};
      RealT LppC_{static_cast<RealT>(0.14)};
      RealT TpoC_{static_cast<RealT>(0.2)};
      RealT TppoC_{static_cast<RealT>(0.0026)};
      RealT HC_{static_cast<RealT>(0.1)};
      RealT etrqC_{static_cast<RealT>(2.0)};
      RealT Ftr1C_{ZERO<RealT>};
      RealT Ftrt2C_{ZERO<RealT>};
      RealT Tstall_{static_cast<RealT>(9999.0)};
      RealT Tv_{static_cast<RealT>(0.025)};
      RealT Tf_{static_cast<RealT>(0.05)};
      RealT CompLF_{ONE<RealT>};
      RealT CompPF_{static_cast<RealT>(0.98)};
      RealT Rstall_{static_cast<RealT>(0.1)};
      RealT Xstall_{static_cast<RealT>(0.1)};
      RealT LFadj_{ZERO<RealT>};
      RealT Kp1_{ZERO<RealT>};
      RealT Np1_{ONE<RealT>};
      RealT Kq1_{static_cast<RealT>(6.0)};
      RealT Nq1_{static_cast<RealT>(2.0)};
      RealT Kp2_{static_cast<RealT>(12.0)};
      RealT Np2_{static_cast<RealT>(3.2)};
      RealT Kq2_{static_cast<RealT>(11.0)};
      RealT Nq2_{static_cast<RealT>(2.5)};
      RealT Vbrk_{static_cast<RealT>(0.86)};
      RealT CmpKpf_{ONE<RealT>};
      RealT CmpKqf_{static_cast<RealT>(-3.3)};
      RealT Vc1off_{static_cast<RealT>(0.5)};
      RealT Vc2off_{static_cast<RealT>(0.4)};
      RealT Vc1on_{static_cast<RealT>(0.5)};
      RealT Vc2on_{static_cast<RealT>(0.4)};
      RealT Tth_{static_cast<RealT>(15.0)};
      RealT Th1t_{static_cast<RealT>(0.7)};
      RealT Th2t_{static_cast<RealT>(1.9)};
      RealT Fuvr_{ZERO<RealT>};
      RealT Frcel_{ONE<RealT>};

      /// Derived from the parameters and the initial operating point
      RealT MA_{ZERO<RealT>};
      RealT XsA_{ZERO<RealT>};
      RealT TkA_{ZERO<RealT>};
      RealT dXsA_{ZERO<RealT>};
      RealT dXpA_{ZERO<RealT>};
      RealT GzA_{ZERO<RealT>};
      RealT BzA_{ZERO<RealT>};
      RealT MB_{ZERO<RealT>};
      RealT XsB_{ZERO<RealT>};
      RealT TkB_{ZERO<RealT>};
      RealT dXsB_{ZERO<RealT>};
      RealT dXpB_{ZERO<RealT>};
      RealT GzB_{ZERO<RealT>};
      RealT BzB_{ZERO<RealT>};
      RealT MC_{ZERO<RealT>};
      RealT XsC_{ZERO<RealT>};
      RealT TkC_{ZERO<RealT>};
      RealT dXsC_{ZERO<RealT>};
      RealT dXpC_{ZERO<RealT>};
      RealT GzC_{ZERO<RealT>};
      RealT BzC_{ZERO<RealT>};
      RealT MD_{ZERO<RealT>};
      RealT GstD_{ZERO<RealT>};
      RealT BstD_{ZERO<RealT>};
      RealT KqD_{ZERO<RealT>};
      RealT Vbk_{ZERO<RealT>};
      RealT Fst_{ZERO<RealT>};
      RealT P3_{ZERO<RealT>};
      RealT Q3_{ZERO<RealT>};
      RealT kel_{ZERO<RealT>};
      RealT kst_{ZERO<RealT>};
      RealT Tg_{ZERO<RealT>};
      RealT Vlo_{ZERO<RealT>};
      RealT Xt_{ZERO<RealT>};
      RealT WA_{ZERO<RealT>};
      RealT TloadA_{ZERO<RealT>};
      RealT WB_{ZERO<RealT>};
      RealT TloadB_{ZERO<RealT>};
      RealT WC_{ZERO<RealT>};
      RealT TloadC_{ZERO<RealT>};
      RealT WD_{ZERO<RealT>};
      RealT PoD_{ZERO<RealT>};
      RealT QoD_{ZERO<RealT>};
      RealT Pel0_{ZERO<RealT>};
      RealT Pst_{ZERO<RealT>};
      RealT Qst_{ZERO<RealT>};
      RealT kt_{ZERO<RealT>};
      RealT Rf_{ZERO<RealT>};
      RealT Xf_{ZERO<RealT>};
      RealT Bf1_{ZERO<RealT>};
      RealT Bf2_{ZERO<RealT>};

      BusPortsT                 bus_ports_;
      SignalPortsT              ports_;
      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace PhasorDynamics
} // namespace GridKit
